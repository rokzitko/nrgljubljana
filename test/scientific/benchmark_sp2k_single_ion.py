#!/usr/bin/env python3
"""Calibrate the single-ion crossover at equal five-channel exchange."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
from types import SimpleNamespace

import numpy as np

from benchmark_sp2k import BETA
from benchmark_sp2k_groups import GROUPS, LAM, LAST as CHANNEL_LAST, cases as channel_cases, crossing, solve as channel_run, spectra
from validate_sp2k_groups import multiplicity
from validate_spin1_kondo import bath_correction, run_command, shell_scale


KEEP = 6000
SAFEGUARDMAX = 2000
MAGNITUDES = (1.25e-5, 2.5e-5, 5e-5, 1e-4, 2e-4)


def directory(args, kind, d):
    return args.work_root / ("bath" if kind == "bath" else f"{kind}_{d:+.9g}")


def solve(args, kind, d, last):
    bath, grouped = kind == "bath", kind == "grouped"
    mode = "SP2KSU2" if bath else "SP2KGSZ" if grouped else "SP2KSZ"
    j = 0.4/bath_correction(LAM)
    couplings = f"groups=3 2\nexchange={j} {j}" if grouped else f"jz={j}"
    # The easy-plane flow develops nearly degenerate free-bath levels.
    diag = "dsyev" if bath else "dsyevr\ndiagratio=0.02"
    param = f"""[param]
symtype={mode}
band=flat
bandrescale=1
Lambda={LAM}
z=1
discretization=Y
Nmax={last}
calc0=true
betabar={BETA}
keep={KEEP}
keepenergy={args.cutoff}
safeguard=0.003
safeguardmax={SAFEGUARDMAX}
fixeps=1e-10
width_td=26
prec_td=17
diag={diag}
diag_mode=serial
strategy=kept
dumpgroups=false
dumpannotated={KEEP}
dumpprecision=17
[extra]
channels=5
spin=1
{couplings}
anisotropy={d:.17g}
"""
    work = directory(args, kind, d)
    if not args.analyze and not work.exists():
        work.mkdir()
        (work/"param").write_text(param)
        init = [args.build/"tools/instantiate", "--sp2k-kondo"]
        run_command(init+(["--bath-only"] if bath else []), work, "init.log")
        run_command([args.build/"c++/nrg"], work, "run.log")
    if not (work/"DONE").is_file() or (work/"param").read_text() != param:
        raise ValueError(f"{work}: incomplete run or different inputs; use a fresh directory")
    log = (work/"run.log").read_text()
    counts = np.array(re.findall(r"nrkept=(\d+) nrkeptmult=(\d+)", log), int)
    if (len(counts) != last or counts[:, 0].max() >= KEEP or "WARNING:" in log or
            any(int(x) >= SAFEGUARDMAX for x in re.findall(r"Safeguard: keep additional (\d+) states", log))):
        raise ValueError(f"{work}: check truncation, shell count or solver warnings")
    print(f"{work.name}: {re.search(r'All: ([0-9.]+) s', log)[1]} s, peak {counts[:, 0].max()} multiplets", flush=True)
    return counts[:, 1]


def thermo(work, last):
    path = work/"td"
    header, = [line.split()[1:] for line in path.read_text().splitlines() if line.split()[:2] == ["#", "T"]]
    values = np.loadtxt(path)
    if values.shape != (last+1, len(header)) or not np.isfinite(values).all():
        raise ValueError(f"{path}: missing or nonfinite thermodynamics")
    np.testing.assert_allclose(values[:, 0], [shell_scale(n, LAM)/BETA for n in range(last+1)], rtol=1e-13, atol=0)
    return dict(zip(header, values.T, strict=True))


def splitting(block):
    levels = {}
    for energy, (label, *bath) in block:
        if not any(bath):
            levels.setdefault(label, energy)
    if not {-1, 1, 3} <= levels.keys():
        return np.nan
    return (levels[3]+levels[-1])/2-levels[1]


def weighted_levels(block, groups):
    result = defaultdict(list)
    for energy, labels in block:
        result[labels[0]].append((energy, multiplicity(labels, groups, axial=True)))
    return result


def grouped_check(args, d, grouped_counts, full_counts):
    """Compare every retained physical energy at each M without expanding the bath irreps."""
    last = args.grouped_last
    full, group = directory(args, "sp10", d), directory(args, "grouped", d)
    np.testing.assert_array_equal(grouped_counts, full_counts[:last])
    a, b = thermo(full, args.last), thermo(group, last)
    td_err = max(np.max(abs(a[col][:last+1]-b[col])) for col in ("S", "Tchi_z", "C", "<Sz>"))
    np.testing.assert_allclose(td_err, 0, atol=1e-8)
    max_err = 0.
    for n, (x, y) in enumerate(zip(spectra(full, args.last)[:last+1], spectra(group, last), strict=True)):
        left, right = weighted_levels(x, (5,)), weighted_levels(y, GROUPS)
        if left.keys() != right.keys():
            raise ValueError(f"{group}: different spin sectors on shell {n}")
        for m in left:
            e1, w1 = zip(*sorted(left[m]))
            e2, w2 = zip(*sorted(right[m]))
            end1, end2 = np.cumsum(w1), np.cumsum(w2)
            if end1[-1] != end2[-1]:
                raise ValueError(f"{group}: unequal physical dimensions on shell {n}, 2M+1={m}")
            idx = np.union1d(np.r_[0, end1[:-1]], np.r_[0, end2[:-1]])
            energies1 = np.asarray(e1)[end1.searchsorted(idx, side="right")]
            energies2 = np.asarray(e2)[end2.searchsorted(idx, side="right")]
            np.testing.assert_allclose(energies1, energies2, rtol=0, atol=1e-8, equal_nan=False, err_msg=f"{group}: shell {n}, 2M+1={m}")
            max_err = max(max_err, np.max(abs(energies1-energies2)))
    print(f"{group.name} through shell {last}: maximum level difference {max_err:.3g}, thermodynamic difference {td_err:.3g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--work-root", type=Path, required=True)
    parser.add_argument("--last", type=int, default=80)
    parser.add_argument("--cutoff", type=float, default=4.5)
    parser.add_argument("--magnitudes", type=float, nargs="+", default=MAGNITUDES)
    parser.add_argument("--grouped", type=float, help="cross-check both signs of this magnitude in the 3+2 basis")
    parser.add_argument("--grouped-last", type=int, default=40)
    parser.add_argument("--check-magnitude", type=float, help="additional signed pair excluded from the fits")
    parser.add_argument("--channel-root", type=Path, help="compare entropy midpoints with the completed 3+2 channel sweep")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--analyze", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1 or args.last < 17 or not 0 < args.cutoff < np.inf or not all(0 < x < 1 for x in args.magnitudes):
        parser.error("require positive jobs and cutoff, at least 16 interior shells and magnitudes between 0 and 1")
    if args.check_magnitude is not None and (not 0 < args.check_magnitude < 1 or args.check_magnitude in args.magnitudes):
        parser.error("--check-magnitude must be positive, below one and outside the fitted sample")
    if args.grouped is not None and (args.grouped not in args.magnitudes or not 1 <= args.grouped_last <= args.last):
        parser.error("--grouped must be a selected magnitude with 1 <= --grouped-last <= --last")
    args.build = args.build.resolve()
    if not args.analyze:
        args.work_root.mkdir(parents=True, exist_ok=True)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ["LC_ALL"] = "C"
    ds = [sign*x for sign in (1, -1) for x in sorted(set(args.magnitudes))]
    if args.check_magnitude is not None:
        ds += [args.check_magnitude, -args.check_magnitude]
    cases = [("bath", 0., args.last), ("sp10", 0., args.last), *(("sp10", d, args.last) for d in ds)]
    if args.grouped:
        cases.extend(("grouped", sign*args.grouped, args.grouped_last) for sign in (1, -1))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        counts = dict(zip(cases, pool.map(lambda case: solve(args, *case), cases), strict=True))
    for kind, d, last in cases:
        if kind == "grouped":
            grouped_check(args, d, counts[kind, d, last], counts["sp10", d, args.last])
    analyze(args, ds)


def smoothed(s):
    # Average the current parity and the other parity linearly interpolated in ln T.
    return (s[:-2]+2*s[1:-1]+s[2:])/4


def entropy_times(t, ref, finite, terminal):
    # Subtract the D=0 flow at the same T to remove the high-temperature Kondo crossover.
    ref, terminal = smoothed(ref), smoothed(terminal)
    drop = ref[-8:].mean()-terminal[-8:].mean()
    if drop <= 0 or any(abs(s[-8:].mean()-s[-16:-8].mean()) > 0.05*drop for s in (ref, terminal)):
        raise ValueError("Entropy reference plateaus unresolved; extend the reference chains")
    change = (ref-smoothed(finite))/drop
    log_t = np.log(t[1:-1])
    return np.array([[np.exp(crossing(log_t[start::2], change[start::2], q)) for q in (0.25, 0.5, 0.75)] for start in (0, 1)])


def channel_check(args, d50):
    """Same entropy marker for the previously measured channel-only runs."""
    config = SimpleNamespace(work_root=args.channel_root, analyze=True, safeguard="0.003", cutoff=args.cutoff)
    cases = dict(channel_cases())
    def entropy(name):
        work = channel_run(config, (name, cases[name]))
        return thermo(work, CHANNEL_LAST)["S"]-bath["S"]
    bath = thermo(channel_run(config, ("bath", cases["bath"])), CHANNEL_LAST)
    ref = entropy("equal")
    for sign, ir in ((1, "onlyA"), (-1, "onlyB")):
        delta = sign*0.0002
        by_parity = entropy_times(bath["T"], ref, entropy(f"{delta:+.4f}"), entropy(ir))
        value = np.exp(np.mean(np.log(by_parity[:, 1])))
        print(f"deltaJ={delta:+g}: entropy T50={value:.5g}, T50(D alone)/T50(deltaJ alone)={d50/value}")


def analyze(args, ds):
    bath = thermo(directory(args, "bath", 0.), args.last)
    entropy, gaps = {}, {}
    with (args.work_root/"flow.tsv").open("w") as out:
        print("D\tN\tT\tS_imp\tTchi_imp\ttriplet_split\tSz", file=out)
        for d in [0., *ds]:
            work = directory(args, "sp10", d)
            td = thermo(work, args.last)
            np.testing.assert_allclose(td["<Sz>"], 0, atol=1e-8, err_msg=f"{work}: broken spin reversal")
            entropy[d] = td["S"]-bath["S"]
            gaps[d] = []
            for n, block in enumerate(spectra(work, args.last)):
                gap = splitting(block) if n%2 else np.nan
                if n%2:
                    gaps[d].append(gap)
                print(d, n, td["T"][n], entropy[d][n], td["Tchi_z"][n]-bath["Tchi_z"][n], gap, td["<Sz>"][n], sep="\t", file=out)
    np.testing.assert_allclose(gaps[0.], 0, atol=1e-8, err_msg="D=0 triplet splitting")
    t = bath["T"]
    scales = {}
    with (args.work_root/"crossings.tsv").open("w") as out:
        print("D\tD_N_split02\tT25\tT50\tT75\tT50_odd\tT50_even\tS_IR\tS_IR_drift", file=out)
        for d in ds:
            target = np.sign(d)*max(args.magnitudes)
            by_parity = entropy_times(t, entropy[0.], entropy[d], entropy[target])
            ts = np.exp(np.mean(np.log(by_parity), axis=0))
            onset = np.exp(crossing(np.log(t[1::2]*BETA), np.sign(d)*np.asarray(gaps[d]), 0.02, logarithmic=True))
            scales[d] = [onset, *ts]
            s = smoothed(entropy[d])
            print(d, onset, *ts, *by_parity[:, 1], s[-8:].mean(), s[-8:].mean()-s[-16:-8].mean(), sep="\t", file=out)
    magnitudes = sorted(set(args.magnitudes))
    x = np.log(magnitudes)
    with (args.work_root/"fits.tsv").open("w") as out:
        print("sign\tmarker\tpower\tlog_prefactor\tmax_log_residual\tpower_without_largest", file=out)
        for sign in (1, -1):
            if len(x) < 2:
                continue
            y = np.log([scales[sign*d] for d in magnitudes])
            power, intercept = np.polyfit(x, y, 1)
            residual = np.max(abs(y-x[:, None]*power-intercept), axis=0)
            reduced = np.polyfit(x[:-1], y[:-1], 1)[0] if len(x) > 2 else np.full(4, np.nan)
            for row in zip(("split02", "S25", "S50", "S75"), power, intercept, residual, reduced, strict=True):
                print(sign, *row, sep="\t", file=out)
            print(f"sign {sign}: powers (splitting, entropy 25/50/75%)", power)
            if args.check_magnitude:
                d = args.check_magnitude
                print(f"T50({sign*d:+g}) relative to extrapolation:", scales[sign*d][2]/np.exp(intercept[2]+power[2]*np.log(d)))
    if args.channel_root:
        d = args.check_magnitude or max(args.magnitudes)
        print(f"Comparable-axis test using D=+/-{d:g} (ratios in that order)")
        channel_check(args, np.array([scales[d][2], scales[-d][2]]))


if __name__ == "__main__":
    main()
