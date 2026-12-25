#!/usr/bin/env python3
"""Spin-one Kondo crossover at fixed mean exchange, three plus two channels."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import time

import h5py
import numpy as np

from benchmark_sp2k import BETA, KEEP
from benchmark_sp2k_scattering import GTP, reconstruct
from sp2k_scaling import log_density
from validate_spin1_kondo import bath_correction, run_command, shell_scale
from validate_sp2k_groups import expand, multiplicity


GROUPS = (3, 2)
LAM = 7
LAST = 46  # run one extra site to obtain the last chain end
DELTAS = (0.0001, 0.0002, 0.0004, 0.0008, 0.0016)


def cases():
    yield "bath", (0., 0.)
    yield "equal", (0.4, 0.4)
    yield "sp10", (0.4, 0.4)
    yield "onlyA", (0.4, 0.)
    yield "onlyB", (0., 0.4)
    for d in DELTAS:
        for sign in (1, -1):
            delta = d*sign
            yield f"{delta:+.4f}", (0.4+2*delta/5, 0.4-3*delta/5)


def parameters(name, exchange, cutoff, last=LAST, safeguard="0.003", *, grouped_sym="SP2KGSU2", keep=KEEP, safeguardmax=None, partial=False):
    single = name in ("sp10", "bath")
    probes = ("ops=Channel_imp\nh5raw=true\nh5all=true\nh5ops=true" if name == "sp10" else
              "" if name == "bath" else "dump_f=true")
    if name == "equal":
        probes += "\nops=Channel_imp\nh5raw=true\nh5all=true\nh5ops=true"
    # Avoid dsyevd ordering warnings on highly degenerate control spectra.
    diag = ("dsyev" if name == "bath" else "dsyevr\ndiagratio=0.02" if partial or name in ("equal", "onlyA", "onlyB") else "dsyevd")
    # The exchange values are those of the discretized Hamiltonian, J_0 = A_Lambda J.
    correction = bath_correction(LAM)
    couplings = f"jz={0.4/correction}" if single else f"groups=3 2\nexchange={exchange[0]/correction:.17g} {exchange[1]/correction:.17g}"
    safeguard_limit = "" if safeguardmax is None else f"\nsafeguardmax={safeguardmax}"
    return f"""[param]
symtype={'SP2KSU2' if single else grouped_sym}
band=flat
bandrescale=1
Lambda={LAM}
z=1
discretization=Y
Nmax={last}
calc0=true
betabar={BETA}
keep={keep}{safeguard_limit}
keepenergy={cutoff}
fixeps=1e-10
safeguard={safeguard}
width_td=26
prec_td=17
diag={diag}
diag_mode=serial
strategy=kept
dumpgroups=false
dumpannotated={keep}
dumpprecision=17
{probes}
[extra]
channels=5
spin=1
{couplings}
"""


def solve(args, case, last=LAST):
    name, exchange = case
    work = args.work_root / name
    param = parameters(name, exchange, args.cutoff, last, args.safeguard)
    if not args.analyze:
        start = time.monotonic()
        work.mkdir()
        (work / "param").write_text(param)
        init = [args.build/"tools/instantiate", "--sp2k-kondo"]
        run_command(init+(["--bath-only"] if name == "bath" else []), work, "init.log")
        run_command([args.build/"c++/nrg"], work, "run.log")
        print(f"{name}: {time.monotonic()-start:.1f} s", flush=True)
    if (work / "param").read_text() != param or not (work / "DONE").is_file():
        raise ValueError(f"{work}: wrong inputs or incomplete run")
    log = (work / "run.log").read_text()
    counts = [int(n) for n in re.findall(r"\bnrkept=(\d+)", log)]
    if len(counts) != last or max(counts) >= KEEP or "WARNING:" in log:
        raise ValueError(f"{work}: check iterations, multiplet cap or solver warnings")
    return work


def spectra(work, last=LAST):
    log = (work / "run.log").read_text()
    counts = [int(n) for n in re.findall(r"\bnrkept=(\d+)", log)]
    blocks = (work / "annotated.dat").read_text().strip().split("\n\n")
    if len(blocks) != last+1:
        raise ValueError(f"{work}: missing annotated shell")
    result = []
    for n, (block, count) in enumerate(zip(blocks, [None, *counts], strict=True)):
        rows = block.splitlines()[:count]
        if not rows or (count is not None and len(rows) != count):
            raise ValueError(f"{work}: incomplete retained spectrum on shell {n}")
        result.append([(float(e), tuple(map(int, labels))) for e, *labels in map(str.split, rows)])
    return result


def td(work):
    path = work / "td"
    header, = [line.split()[1:] for line in path.read_text().splitlines() if line.split()[:2] == ["#", "T"]]
    data = np.loadtxt(path)
    if not np.isfinite(data).all():
        raise ValueError(f"{path}: nonfinite thermodynamic data")
    np.testing.assert_allclose(data[:, 0], [shell_scale(n, LAM)/BETA for n in range(LAST+1)], rtol=1e-13, atol=0)
    return data[:, [header.index("S"), header.index("Tchi_z")]]


def scattering(work, *, axial=False):
    rho = log_density(LAM)
    result = []
    for g, k in enumerate(GROUPS):
        x, y = reconstruct(work, k, LAM, (GTP,), group=g, axial=axial,
                           multiplicity=lambda s: multiplicity(s, GROUPS, axial=axial))[:, 0].T
        result.extend([1-2*np.pi**2*rho*y, x/rho+np.pi**2*rho*y-1])
    return np.array(result).T


def splitting(block, n):
    def level(labels):
        return next(e for e, s in block if s == (3-n%2, *labels))
    return level((1, 0, 0, 0, 0))-level((0, 0, 0, 1, 0))


def check_retention(equal, branch):
    for n, (a, b) in enumerate(zip(equal, branch, strict=True)):
        if sorted(s for _, s in a) != sorted(s for _, s in b):
            raise ValueError(f"Perturbation changed retained sector counts at shell {n}")


def prediction(path, last):
    with h5py.File(path) as f:
        if (f["params/symtype"][0] != b"SP2KSU2" or f["params/channels"][0] != 5
                or f["params/Lambda"][0] != LAM):
            raise ValueError(f"{path}: expected the symmetric five-channel calculation")
        slopes = []
        for n in range(last+1):
            key = f"{3-n%2}_1_0_0_0_0"
            r = f[f"{n}/tensor/Channel_imp/0/{key}/{key}/matrix"][0, 0]
            slopes.append(-np.sqrt(5/44)*r/shell_scale(n, LAM))
        return np.array(slopes)


def channel_weights(shell, block, grid, groups):
    """Sum one component over each ordered pair of retained energy projectors."""
    indices, dims = {}, {}
    for energy, labels in block:
        key = "_".join(map(str, labels))
        idx = np.searchsorted(grid, energy-1e-9)
        if idx == len(grid) or abs(grid[idx]-energy) > 1e-9:
            raise ValueError(f"{shell.name}: unmatched level at {energy}")
        indices.setdefault(key, []).append(idx)
        dims[key] = multiplicity(labels, groups)
    weights = np.zeros((len(grid), len(grid)))
    scalar = groups == GROUPS
    if scalar:
        copies = [shell["s/Channel_imp"]]
        # A scalar under the subgroup can accumulate a roundoff-size
        # identity component. Its exact full retained trace is zero at equality.
        trace = sum(dims[i]*np.trace(copies[0][i][i]["matrix"][:len(ix), :len(ix)]) for i, ix in indices.items())
        offset = trace/sum(dims[i]*len(ix) for i, ix in indices.items())
    else:
        tensor = shell["tensor/Channel_imp"]
        copies = [tensor[c] for c in tensor if c != "labels"]
        offset = 0.
    for copy in copies:
        for i in sorted(indices.keys() & copy.keys()):
            for j in sorted(indices.keys() & copy[i].keys()):
                a, b = indices[i], indices[j]
                m = copy[i][j]["matrix"][:len(a), :len(b)]
                if scalar:
                    m[np.diag_indices_from(m)] -= offset
                np.add.at(weights, np.ix_(a, b), dims[i]*m**2/(1 if scalar else 44))
    return weights, offset


def restoration(work, symmetric, equal, reference, predicted):
    """At equality evaluate the same perturbation in two symmetry bases."""
    errors, grouped, weights, offsets = [], [], [], []
    with h5py.File(work/"raw.h5") as f, h5py.File(symmetric/"raw.h5") as sp:
        np.testing.assert_array_equal(f["params/sp_groups"][:], GROUPS)
        for n, (a, b) in enumerate(zip(equal, reference, strict=True)):
            x, y = expand(a, GROUPS), expand(b, (5,))
            np.testing.assert_allclose(x, y, atol=1e-9, rtol=0)
            errors.append(np.max(abs(x-y)))
            energies = np.array([e for e, _ in b])
            grid = energies[np.r_[True, np.diff(energies) > 1e-9]]
            scalar, offset = channel_weights(f[str(n)], a, grid, GROUPS)
            tensor, _ = channel_weights(sp[str(n)], b, grid, (5,))
            weights.append(np.max(abs(scalar-tensor))/np.max(tensor))
            offsets.append(abs(offset))
            keys = (f"{3-n%2}_1_0_0_0_0", f"{3-n%2}_0_0_0_1_0")
            ra, rb = [f[f"{n}/s/Channel_imp/{key}/{key}/matrix"][0, 0] for key in keys]
            grouped.append(np.sqrt(6/5)*(ra-rb))
    slopes = predicted*np.array([shell_scale(n, LAM) for n in range(len(predicted))])
    np.testing.assert_allclose(grouped, slopes, rtol=0, atol=1e-10)
    np.testing.assert_allclose(weights, 0, atol=1e-8)
    np.testing.assert_allclose(offsets, 0, atol=1e-10)
    print("Maximum equal-exchange level error:", max(errors))
    print("Maximum scalar vs tensor splitting error (physical units):", np.max(abs(grouped-slopes)))
    print("Largest normalized weight error and identity offset:", max(weights), max(offsets))
    return errors


def linear_check(args, pool):
    last = 13
    h = 1e-5
    # Match the saved, independently generated Sp(10) run including the
    # discretization, cutoff and normalization of the exchange vertex.
    params = dict(line.split("=", 1) for line in (args.boundary/"param").read_text().splitlines() if "=" in line)
    for key, value in (("symtype", "SP2KSU2"), ("discretization", "Y"), ("spin", "2/2")):
        if params[key] != value:
            raise ValueError(f"Wrong reference {key}")
    for key, value in (("channels", 5), ("Lambda", LAM), ("z", 1), ("bandrescale", 1),
                       ("jz", 0.4/bath_correction(LAM)), ("jperp", 0.4/bath_correction(LAM)),
                       ("keepenergy", args.cutoff), ("keep", KEEP)):
        if float(params[key]) != value:
            raise ValueError(f"Wrong reference {key}")
    predicted = prediction(args.boundary/"raw.h5", last)
    reference = []
    with h5py.File(args.boundary/"raw.h5") as f:
        for n in range(last+1):
            reference.append(sorted((e, tuple(map(int, key.split("_")))) for key, eig in f[f"{n}/eigen"].items()
                                    for e in eig["value_corr"][:int(eig["nrkept"][0])]))
    selected = [("equal", (0.4, 0.4)), ("plus", (0.4+2*h/5, 0.4-3*h/5)), ("minus", (0.4-2*h/5, 0.4+3*h/5))]
    paths = list(pool.map(lambda case: solve(args, case, last), selected))
    equal, pos, neg = [spectra(p, last) for p in paths]
    errors = restoration(paths[0], args.boundary, equal, reference, predicted)
    for branch in (pos, neg):
        check_retention(equal, branch)
    measured = np.array([(splitting(p, n)-splitting(m, n))/(2*h) for n, (p, m) in enumerate(zip(pos, neg, strict=True))])
    np.savetxt(args.work_root/"linear.tsv", np.column_stack((np.arange(last+1), predicted, measured, errors)),
               header="N\tslope_tensor\tslope_grouped\tmax_level_error", delimiter="\t")
    print("Relative splitting errors:", measured/predicted-1)


def crossing(log_t, y, target, *, logarithmic=False):
    """First upward crossing on one parity; interpolate in log temperature."""
    indices = np.flatnonzero((y[:-1] < target) & (y[1:] >= target))
    if len(indices) != 1:
        raise ValueError(f"Expected one crossing of {target}, found {len(indices)}")
    i = indices[0]
    pair = y[i:i+2]
    if logarithmic:
        pair, target = np.log(pair), np.log(target)
    return np.interp(target, pair, log_t[i:i+2])


def contrast_scales(log_t, contrast):
    return [crossing(log_t, contrast, c) for c in (0.25, 0.5, 0.75)]


def cutoff_check(args, pool):
    """Repeat the scattering fit at three |delta J| without a bath subtraction."""
    deltas = DELTAS[::2]
    names = [f"{s*d:+.4f}" for s in (1, -1) for d in deltas]
    selected = [(name, dict(cases())[name]) for name in names]
    paths = list(pool.map(lambda case: solve(args, case), selected))
    log_t = np.log([shell_scale(n, LAM)*GTP for n in range(1, LAST)])
    logs = []
    with (args.work_root/"control.tsv").open("w") as out:
        print("deltaJ\tparity\tT_contrast25\tT_contrast50\tT_contrast75\tSA_IR\tSB_IR", file=out)
        for path in paths:
            delta = float(path.name)
            sa, _, sb, _ = scattering(path).T
            contrast = np.sign(delta)*(sb-sa)
            pair = []
            for start in (0, 1):
                sl = slice(start, None, 2)
                values = contrast_scales(log_t[sl], contrast[sl])
                print(delta, 1-start, *np.exp(values), sa[sl][-4:].mean(), sb[sl][-4:].mean(), sep="\t", file=out)
                pair.append(values)
            logs.append(np.mean(pair, axis=0))
    for sign, branch in zip((1, -1), np.split(np.array(logs), 2), strict=True):
        print("sign", sign, "powers (25, 50, 75):", np.polyfit(np.log(deltas), branch, 1)[0])
        print("T*:", np.exp(branch[:, 1]))


def scaling(root, flows, scales):
    # Rows 0,2,... correspond to odd Wilson sites. Temperatures for td
    # and for the transport integral differ even on the same Wilson site.
    log_t = np.log(scales[1:-1, None]*np.array([1/BETA, 1/BETA, GTP, GTP]))
    x = np.log(DELTAS)
    grid = np.linspace(-6, 4, 101)
    with (root/"crossings.tsv").open("w") as out, (root/"collapse.tsv").open("w") as curves:
        print("deltaJ\tparity\tD_split\tT_contrast25\tT_contrast50\tT_contrast75\tT_entropy", file=out)
        print("sign\tparity\tlog_T_over_Tstar\tS\tTchi\tSA\tSB\tsd_S\tsd_Tchi\tsd_SA\tsd_SB", file=curves)
        for sign, control in [(1, "onlyA"), (-1, "onlyB")]:
            runs = [flows[f"{sign*d:+.4f}"] for d in DELTAS]
            crossings = []
            for d, run in zip(DELTAS, runs, strict=True):
                by_parity = []
                for start in (0, 1):
                    sl = slice(start, None, 2)
                    contrast = sign*(run[sl, 3]-run[sl, 2])
                    entropy = run[sl, 0]
                    # Interpolate halfway between the two low-temperature
                    # plateaus measured on this same parity.
                    midpoint = (flows["equal"][sl, 0][-4:].mean()+flows[control][sl, 0][-4:].mean())/2
                    split = abs(run[sl, 6])
                    values = [crossing(np.log(scales[1:-1][sl]), split, 0.02, logarithmic=True),
                              *contrast_scales(log_t[sl, 2], contrast),
                              crossing(log_t[sl, 0], -entropy, -midpoint)]
                    print(sign*d, 1-start, *np.exp(values), sep="\t", file=out)
                    by_parity.append(values)
                crossings.append(by_parity)
            crossings = np.array(crossings)
            logs = crossings.mean(axis=1)
            powers, intercepts = np.polyfit(x, logs, 1)
            print("sign", sign, "powers (split, 25, 50, 75, entropy):", powers)
            print("contrast-0.5 prefactor:", np.exp(intercepts[2]))
            print("T*:", np.exp(logs[:, 2]), "parity powers (odd, even):", np.polyfit(x, crossings[:, :, 2], 1)[0])
            print("three-point powers (25, 50, 75):", np.polyfit(x[::2], logs[::2, 1:4], 1)[0])
            print("omit largest delta:", np.polyfit(x[:-1], logs[:-1, 2], 1)[0])
            # Use just the two fitted parameters for the entire branch.
            # Do not shift individual curves or fit their vertical scales.
            fitted = intercepts[2]+powers[2]*x
            print("max |log residual|:", np.max(abs(fitted-logs[:, 2])))
            spread = []
            for start in (0, 1):
                samples = []
                for run, scale in zip(runs, fitted, strict=True):
                    ts = log_t[start::2][::-1]-scale
                    if np.any(ts[0] > grid[0]) or np.any(ts[-1] < grid[-1]):
                        raise ValueError("Insufficient shells for the collapse window")
                    samples.append(np.column_stack([np.interp(grid, ts[:, i], run[start::2, i][::-1]) for i in range(4)]))
                mean, sd = np.mean(samples, axis=0), np.std(samples, axis=0)
                spread.append(sd)
                for z, row, err in zip(grid, mean, sd, strict=True):
                    print(sign, 1-start, z, *row, *err, sep="\t", file=curves)
            print("RMS spread (S, Tchi, SA, SB):", np.sqrt(np.mean(np.square(spread), axis=(0, 1))))


def analyze(root, paths):
    bath = td(paths["bath"])
    scales = np.array([shell_scale(n, LAM) for n in range(LAST+1)])
    reference = spectra(paths["sp10"])
    equal = spectra(paths["equal"])
    predicted = prediction(paths["sp10"]/"raw.h5", LAST)
    restoration(paths["equal"], paths["sp10"], equal, reference, predicted)
    error = np.max(abs(td(paths["equal"])-td(paths["sp10"])), axis=0)
    np.testing.assert_allclose(error, 0, atol=1e-9)
    print("Maximum equal-exchange thermodynamic errors (S, Tchi):", *error)
    flows = {}
    with (root / "flow.tsv").open("w") as out:
        print("case\tN\tD\tT_td\tT_gt\tS\tTchi\tSA\tSB\tXY_A-1\tXY_B-1\tsplit\tslope", file=out)
        for name, work in paths.items():
            if name in ("bath", "sp10"):
                continue
            edge = scattering(work)
            obs = td(work)-bath
            blocks = spectra(work)
            if name in (f"{DELTAS[0]:+.4f}", f"{-DELTAS[0]:+.4f}"):
                check_retention(equal[:14], blocks[:14])
            rows = []
            for n in range(1, LAST):
                sa, xa, sb, xb = edge[n-1]
                d = scales[n]
                rows.append([*obs[n], sa, sb, xa, xb, splitting(blocks[n], n)])
                print(name, n, d, d/BETA, d*GTP, *rows[-1], predicted[n], sep="\t", file=out)
            flows[name] = np.array(rows)
            print(name, "last eight:", flows[name][-8:, :6].mean(axis=0))
    diff = np.max(abs(flows["equal"][:, 2]-flows["equal"][:, 3]))
    np.testing.assert_allclose(diff, 0, atol=1e-9)
    print("Maximum symmetric group scattering difference:", diff)
    h = DELTAS[0]
    measured = (flows[f"{h:+.4f}"][:, 6]-flows[f"{-h:+.4f}"][:, 6])/(2*h)
    print("Relative splitting errors, N=1..13:", measured[:13]/predicted[1:14]-1)
    for parity in (0, 1):
        n = np.arange(11 if parity else 12, 24, 2)
        growth = -np.polyfit(np.log(scales[n]), np.log(abs(measured[n-1])), 1)[0]
        d, slope = scales[parity::2], abs(predicted[parity::2])
        dimension = 1+np.polyfit(np.log(d[-8:]), np.log(slope[-8:]), 1)[0]
        onset = np.exp(crossing(np.log(d), h*slope, 0.02, logarithmic=True))
        print("parity", parity, "finite-difference growth exponent, N=11..23:", growth)
        print("parity", parity, "projected x, 1/(1-x), D_split:", dimension, 1/(1-dimension), onset)
    scaling(root, flows, scales)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--work-root", type=Path, required=True)
    parser.add_argument("--cutoff", type=float, default=4.5)
    parser.add_argument("--safeguard", default="0.003")
    parser.add_argument("--jobs", type=int, default=1, help="concurrent single-threaded solver processes")
    parser.add_argument("--analyze", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--boundary", type=Path, help="only run the short linear check against this SP2KSU2 directory")
    mode.add_argument("--control", action="store_true", help="only repeat the three-point scattering fits")
    args = parser.parse_args()
    args.build = args.build.resolve()
    if not args.analyze:
        args.work_root.mkdir(parents=True)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[var] = "1"
    os.environ["LC_ALL"] = "C"
    with ThreadPoolExecutor(args.jobs) as pool:
        if args.boundary:
            return linear_check(args, pool)
        if args.control:
            return cutoff_check(args, pool)
        paths = list(pool.map(lambda case: solve(args, case), cases()))
    analyze(args.work_root, {p.name: p for p in paths})


if __name__ == "__main__":
    main()
