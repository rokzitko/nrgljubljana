#!/usr/bin/env python3
"""Check symplectic impurity tensors and fermionic responses against Fock ED."""

import argparse
from collections import defaultdict
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

from benchmark_sp2k_scattering import reconstruct
from validate_spin1_kondo import (
    compare, dimension, fermion_transitions, fock_hamiltonians, run_command, run_solver, shell_scale, thermal_fermions,
)
from validate_spin1_kondo_cross import LAMBDA, legacy_seed, read_native_seed, write_parameters


OPS = ("Sz_imp", "Qzz_imp")
TEMP = 0.17
BINS = 128
GOOD_E = 0.15
RESPONSE = f"""finite=true
finitemats=true
mats=4
prec_xy=17
prec_custom=17
T={TEMP}
savebins=true
broaden=false
discard_trim=0
discard_immediately=0
bins={BINS}
emin=1e-8
emax=10
goodE={GOOD_E}"""
SETTINGS = f"""ops={' '.join(OPS)}
specs=Sz_imp-Sz_imp Qzz_imp-Qzz_imp
{RESPONSE}
h5raw=true
h5all=true
h5ops=true"""
TENSOR_SETTINGS = SETTINGS.replace("Sz_imp", "S_imp").replace("Qzz_imp", "Q_imp").replace("specs=", "spect=")
FDM_SETTINGS = "fdm=true\nfdmmats=true\nfdmgt=true\nfdmls=true\ncheckrho=true"


def exact_blocks(k, sites, coupling, field, spin, d4):
    blocks = []
    for _, basis, h in fock_hamiltonians(k, sites, coupling, LAMBDA, field=field, spin=spin, d4=d4):
        levels, vectors = np.linalg.eigh(h)
        m = np.array([m for _, m in basis])
        blocks.append((levels, 1, [vectors.T @ (d[:, None] * vectors) for d in (m, m*m - spin*(spin+1)/3)]))
    return blocks


def solver_blocks(directory, shell, flow, mode, complex_data):
    """Read the actual propagated matrices; annotated energies are in shell units."""
    sectors = defaultdict(list)
    for level, labels in flow:
        sectors[labels].append(level * shell_scale(shell, LAMBDA))
    paths = []
    for labels in sectors:
        name = "_".join(map(str, labels))
        for op in OPS:
            path = f"/{shell}/s/{op}/{name}/{name}/matrix"
            paths.extend([path, path + "-imag"] if complex_data else [path])
    cmd = ["h5dump", "-y", "-m", "%.17g"]
    for path in paths:
        cmd.extend(["-d", path])
    text = subprocess.check_output([*cmd, directory / "raw.h5"], text=True)
    data = re.findall(r"DATA\s*\{([^}]+)\}", text)
    if len(data) != len(paths):
        raise AssertionError(f"{directory}, shell {shell}: missing operator matrices")
    values = iter(np.fromstring(item.strip().replace(",", " "), sep=" ") for item in data)
    blocks = []
    for labels, levels in sectors.items():
        matrices = []
        for op in OPS:
            matrix = next(values).reshape(len(levels), len(levels))
            if complex_data:
                matrix = matrix + 1j * next(values).reshape(matrix.shape)
            compare(matrix, matrix.conj().T, f"{directory.name} {shell} {labels} {op} Hermiticity", 2e-12)
            matrices.append(matrix)
        blocks.append((np.array(levels), dimension(labels[1:]) if mode == "SP2KSZ" else 1, matrices))
    return blocks


def summarize(blocks, energy_grid=None):
    """Trace P_E O and P_E O P_E' O over degenerate levels, including irrep partners."""
    all_levels = np.sort(np.concatenate([levels for levels, _, _ in blocks]))
    ground = all_levels[0]
    if energy_grid is None:
        energy_grid = all_levels[np.r_[True, np.diff(all_levels) > 1e-9]] - ground
    counts = np.zeros(len(energy_grid))
    traces = np.zeros((2, len(counts)))
    weights = np.zeros((2, len(counts), len(counts)))
    for levels, mult, matrices in blocks:
        idx = np.searchsorted(energy_grid, levels - ground - 1e-9)
        compare(energy_grid[idx], levels - ground, "energy projectors", 2e-9)
        np.add.at(counts, idx, mult)
        for n, matrix in enumerate(matrices):
            np.add.at(traces[n], idx, mult * matrix.diagonal().real)
            np.add.at(weights[n], (idx[:, None], idx[None, :]), mult * np.abs(matrix)**2)
    return energy_grid, counts, traces, weights


def check_responses(directory, k, shells, disconnected, spin, *, tensors=False, fdm=False):
    mesh = 10. ** (np.arange(9*BINS + 1) / BINS - 8)
    reference = np.zeros((len(OPS), len(mesh)))
    nu = 2*np.pi*TEMP*np.arange(4)
    matsubara = np.zeros((len(OPS), len(nu)))
    for shell, (levels, counts, _, weights) in enumerate(shells):
        if fdm and shell != len(shells) - 1:
            continue  # Untruncated FDM: only the last shell is discarded.
        boltzmann = np.exp(-levels / TEMP)
        p = boltzmann / (counts @ boltzmann)
        frequencies = levels[:, None] - levels
        positive = frequencies > 1e-9
        x = (np.log10(frequencies[positive]) + 8) * BINS
        indices = np.floor(x).astype(int)
        # calc0 includes the seed. Both steps have patch index zero on this
        # two-site chain (first and last), but their physical scales differ.
        lo = GOOD_E * shell_scale(shell, LAMBDA)
        hi = lo * (LAMBDA**2 if k == 1 else LAMBDA)
        window = np.ones_like(mesh, dtype=bool) if fdm else (mesh > lo) & (mesh < hi)
        for n, w in enumerate(weights):
            strength = (w * (p - p[:, None]))[positive]
            delta = frequencies[positive]
            for i, omega in enumerate(nu):
                matsubara[n, i] -= np.sum(2 * delta * strength / (omega**2 + delta**2))
            matsubara[n, 0] -= w.diagonal() @ p / TEMP
            bins = np.zeros_like(mesh)
            np.add.at(bins, indices, strength * (1 - (x-indices)))
            np.add.at(bins, indices+1, strength * (x-indices))
            reference[n, window] += bins[window]
    family = "spin" if tensors else "corr"
    algorithm = "FDM" if fdm else "FT"
    for op, expected, mats in zip(("S_imp", "Q_imp") if tensors else OPS, reference, matsubara):
        rank = 2 if op.startswith("Q") else 1
        if not disconnected and rank <= 2*spin and expected.sum() < 1e-5:
            raise AssertionError(f"{directory.name}: empty ED response for {op}")
        bins = np.fromfile(directory / f"{family}_{algorithm}_dens_{op}-{op}.bin").reshape(-1, 2)
        compare(bins[:, 0], np.r_[mesh, -mesh], f"{op} signed frequency grid", 1e-13)
        compare(bins[:, 1], np.r_[expected, -expected], f"{directory.name} {op} raw commutator bins", 3e-10)
        actual = np.loadtxt(directory / f"{family}_{algorithm}mats_dens_{op}-{op}.dat")
        compare(actual, np.column_stack((nu, mats, np.zeros_like(nu))), f"{directory.name} {op} Matsubara response", 3e-10)
        if fdm:
            w = weights[OPS.index(op)]
            greater, lesser = [np.fromfile(directory / f"corr_FDM{suffix}_dens_{op}-{op}.bin").reshape(-1, 2)[:, 1]
                               for suffix in ("gt", "ls")]
            compare(greater + lesser, bins[:, 1], f"{op} greater + lesser", 3e-12)
            compare(greater.sum(), w.sum(axis=0) @ p, f"{op} FDM equal-time weight", 3e-10)
            compare(greater[0] + greater[len(mesh)], w.diagonal() @ p, f"{op} FDM elastic weight", 3e-10)


def check_fermions(args, root, k, spin, j, complex_data=False, sites=2):
    pairs = ("f0-f0", "T_imp-T_imp", "f0-T_imp")
    names = " ".join(pairs)
    settings = f"ops=f0 T_imp\nspecgt={names}\ngtp=0.5\n"
    settings += f"specd={names}\n{RESPONSE}" if sites == 2 else "prec_xy=17\ndump_f=true"
    if complex_data:
        settings += "\noptions=COMPLEX"
    directory = root / f"fermions-{k}-{spin}-{j}-{sites}"
    directory.mkdir()
    write_parameters(directory, "SP2KSU2", k, sites, (j, j, 0), int(2*spin+1)*4**(sites*k), settings=settings, spin=spin, complex_data=complex_data)
    run_command([args.instantiate, "--sp2k-kondo"], directory, "init.log")
    _, _, kept = run_solver(args.nrg, directory, sites)
    assert kept == [int(2*spin+1)*4**(k*n) for n in range(2, sites+1)]
    omega = np.pi*TEMP*(2*np.arange(4)+1)
    mesh = 10. ** (np.arange(9*BINS + 1) / BINS - 8)
    mats = np.zeros((3, len(omega)), complex)
    bins = np.zeros((3, 2*len(mesh)))
    gt = []
    for shell in range(sites):
        levels, transitions = fermion_transitions(k, shell+1, j, spin, LAMBDA)
        scale = shell_scale(shell, LAMBDA)
        t = 0.5*scale
        gt.append([t, *thermal_fermions(levels, transitions, t)])
        if sites != 2:
            continue
        a, b = transitions[:2]
        weights = transitions[2:]
        delta = a-b
        strengths = weights * ((np.exp(-a/TEMP)+np.exp(-b/TEMP))/np.exp(-levels/TEMP).sum())
        compare(strengths[0].sum(), 1., "one-channel, one-spin fermion sum rule", 1e-12)
        mats += strengths @ (1/(1j*omega-delta[:, None]))
        lo = GOOD_E*scale
        window = (mesh > lo) & (mesh < lo*(LAMBDA**2 if k == 1 else LAMBDA))
        for side, sign in enumerate((1, -1)):
            select = sign*delta > 1e-9
            x = (np.log10(sign*delta[select])+8)*BINS
            idx = np.floor(x).astype(int)
            for n, strength in enumerate(strengths):
                row = np.zeros_like(mesh)
                np.add.at(row, idx, strength[select]*(1-(x-idx)))
                np.add.at(row, idx+1, strength[select]*(x-idx))
                bins[n, side*len(mesh) + np.flatnonzero(window)] += row[window]
    for n, pair in enumerate(pairs):
        data = np.loadtxt(directory / f"gt_GT_dens_{pair}.dat")
        compare(data, np.array(gt)[::-1, [0, n+1]], f"{pair} thermal average", 3e-11)
        if sites != 2:
            continue
        data = np.loadtxt(directory / f"spec_FTmats_dens_{pair}.dat")
        compare(data, np.column_stack((omega, mats[n].real, mats[n].imag)), f"{pair} Matsubara", 3e-11)
        data = np.fromfile(directory / f"spec_FT_dens_{pair}.bin").reshape(-1, 2)
        compare(data, np.column_stack((np.r_[mesh, -mesh], bins[n])), f"{pair} signed bins", 3e-10)
    if sites > 2:
        edge = reconstruct(directory, k, LAMBDA, (0.5,))
        compare(edge[:, 0], np.array(gt)[1:-1, 1:3], "open-end reconstruction vs Fock ED", 3e-11)


def check_tensors(args, root, tag, k, coupling, references, spin):
    directory = root / (tag + "-SP2KSU2")
    directory.mkdir()
    sites = len(references)
    mult = int(2*spin + 1)
    write_parameters(directory, "SP2KSU2", k, sites, coupling, mult * 4**(k*sites), settings=TENSOR_SETTINGS, spin=spin)
    run_command([args.instantiate, "--sp2k-kondo"], directory, "init.log")
    flow, _, _ = run_solver(args.nrg, directory, sites)
    raw = directory / "raw.h5"
    listing = subprocess.check_output(["h5dump", "-n", raw], text=True)
    for shell, (levels, counts, _, weights) in enumerate(references):
        sectors = defaultdict(list)
        for energy, labels in flow[shell]:
            sectors[labels].append(energy * shell_scale(shell, LAMBDA))
        ground = min(min(e) for e in sectors.values())
        indices = {}
        actual_counts = np.zeros_like(counts)
        for labels, energies in sectors.items():
            idx = np.searchsorted(levels, np.array(energies) - ground - 1e-9)
            compare(levels[idx], np.array(energies) - ground, "tensor energy projectors", 2e-9)
            indices[labels] = idx
            np.add.at(actual_counts, idx, dimension(labels[1:]) * labels[0])
        compare(actual_counts, counts, "tensor projector dimensions")
        for rank, (family, op) in enumerate((("t", "S_imp"), ("quint", "Q_imp")), 1):
            paths = re.findall(rf"dataset\s+(/{shell}/{family}/{op}/[^/]+/[^/]+/matrix)\s", listing)
            if rank > 2*spin:
                assert not paths and not np.any(weights[rank-1]), f"nonzero forbidden {op} for S={spin}"
                continue
            assert paths, f"missing matrices for {op} at {shell}"
            cmd = ["h5dump", "-y", "-m", "%.17g"]
            for path in paths:
                cmd.extend(["-d", path])
            data = subprocess.check_output([*cmd, raw], text=True)
            actual = np.zeros_like(weights[rank-1])
            for path, block in zip(paths, re.findall(r"DATA\s*\{([^}]+)\}", data), strict=True):
                bra, ket = [tuple(map(int, key.split("_"))) for key in path.split("/")[-3:-1]]
                assert bra[1:] == ket[1:]
                rows, cols = indices[bra], indices[ket]
                matrix = np.fromstring(block.strip().replace(",", " "), sep=" ").reshape(len(rows), len(cols))
                if shell == 0 and bra == ket == (k+mult, *(0,) * k):
                    # The seed's maximum-spin state has impurity m=+S.
                    j = spin + k/2
                    cg = np.sqrt(j/(j+1) if rank == 1 else j*(2*j-1)/((j+1)*(2*j+3)))
                    compare(cg * matrix, [[spin if rank == 1 else spin*(2*spin-1)/3]], f"{op} signed stretched-state seed", 1e-12)
                factor = dimension(bra[1:]) * bra[0] / (2*rank+1)
                np.add.at(actual, (rows[:, None], cols[None, :]), factor * matrix**2)
            compare(actual, weights[rank-1], f"{tag} {op} shell {shell} projector weights", 3e-10)
    check_responses(directory, k, references, coupling == (0, 0, 0), spin, tensors=True)


def check_case(args, root, tag, k, coupling, field, *, complex_data=False, cutoff=None, seed_only=False, spin=1, d4=0.):
    sites = 2
    states = int(2*spin + 1) * 4**(k*sites)
    native_dir = root / (tag + "-SP2KSZ")
    native_dir.mkdir()
    settings = SETTINGS + ("\noptions=COMPLEX" if complex_data else "")
    if not seed_only and cutoff is None:
        settings += "\n" + FDM_SETTINGS
    write_parameters(native_dir, "SP2KSZ", k, sites, coupling, states,
                     field=field, settings=settings, complex_data=complex_data, spin=spin, d4=d4)
    run_command([args.instantiate, "--sp2k-kondo"], native_dir, "init.log")
    if seed_only or cutoff is not None:
        seed = read_native_seed(native_dir / "data", "SP2KSZ", k, sites)
        if seed_only:
            blocks = [(e, dimension(key[1:]), [seed.scalars[op][key] for op in OPS]) for key, e in seed.energies.items()]
            expected = summarize(exact_blocks(k, 1, coupling, field, spin, d4))
            actual = summarize(blocks, expected[0])
            for a, b in zip(actual[1:], expected[1:]):
                compare(a, b, f"{tag} full seed", 3e-10)
            return
        seed = seed.project(cutoff, tag)
        seed.write(native_dir / "data")
    legacy_dir = root / (tag + "-QSZ")
    legacy_dir.mkdir()
    write_parameters(legacy_dir, "QSZ", k, sites, coupling, states, field=field, settings=SETTINGS, spin=spin, d4=d4)
    legacy = legacy_seed(k, sites, coupling, "QSZ", field=field, axial_ops=True, imp_spin=spin, d4=d4)
    if cutoff is not None:
        legacy = legacy.project(cutoff, tag)
        retained = sum(map(len, legacy.energies.values()))
        assert 1 < retained < int(2*spin + 1) * 4**k
    legacy.write(legacy_dir / "data")
    flows = [run_solver(args.nrg, directory, sites)[0] for directory in (native_dir, legacy_dir)]
    custom = np.genfromtxt(native_dir / "custom", names=True, skip_header=1)
    references = []
    for shell in range(sites):
        actual = solver_blocks(native_dir, shell, flows[0][shell], "SP2KSZ", complex_data)
        qsz = solver_blocks(legacy_dir, shell, flows[1][shell], "QSZ", False)
        reference = summarize(qsz if cutoff is not None else exact_blocks(k, shell + 1, coupling, field, spin, d4))
        references.append(reference)
        levels, counts, traces, _ = reference
        boltzmann = np.exp(-levels / custom["T"][shell])
        compare([custom[op][shell] for op in OPS], traces @ boltzmann / (counts @ boltzmann),
                f"{tag} shell {shell} impurity expectation values", 1e-11)
        for mode, blocks in (("SP2KSZ", actual), ("QSZ", qsz)):
            result = summarize(blocks, reference[0])
            levels, counts, traces, weights = result
            for label, a, b in zip(("multiplicities", "signed traces", "transition weights"), result[1:], reference[1:]):
                compare(a, b, f"{tag} {mode} shell {shell} {label}", 3e-10)
            p = np.exp(-levels / TEMP)
            p /= counts @ p
            if field:
                assert (traces[0] @ p) * field < 0, f"{tag}: wrong impurity magnetization"
            if not field and not d4 and coupling[0] == coupling[1] and coupling[2] == 0:
                c = spin*(spin+1)
                moments = [c/3, c*(4*c-3)/45]
                compare(weights.sum(axis=1) @ p, moments, f"{tag} equal-time fluctuations", 1e-11)
                if coupling[0] == 0:
                    compare(weights.diagonal(axis1=1, axis2=2) @ p, moments, f"{tag} elastic weights", 1e-11)
    check_responses(native_dir, k, references, coupling == (0, 0, 0), spin)
    if cutoff is None:
        check_responses(native_dir, k, references, coupling == (0, 0, 0), spin, fdm=True)
    if coupling[0] == coupling[1] and not coupling[2] and not field and not d4:
        check_tensors(args, root, tag, k, coupling, references, spin)


def check_quartic(args, directory):
    """For S <= 3/2, Sz^4 = a Sz^2 + b. Check the constant in absolute energies."""
    directory.mkdir()
    d4 = -0.016
    for spin, a, b in ((".50", 0, 1/16), ("1", 1, 0), ("3/2", 5/2, -9/16)):
        seeds = []
        for d, quartic in ((0.05, d4), (0.05 + a*d4, 0.)):
            write_parameters(directory, "SP2KSZ", 2, 2, (0.24, 0.18, d), 2000, field=0.07, spin=spin, d4=quartic)
            run_command([args.instantiate, "--sp2k-kondo"], directory, "init.log")
            seeds.append(read_native_seed(directory / "data", "SP2KSZ", 2, 2))
        actual, reduced = seeds
        compare(actual.ground, reduced.ground + b*d4, f"S={spin} quartic shift", 1e-13)
        assert actual.energies.keys() == reduced.energies.keys()
        for sector, energies in actual.energies.items():
            compare(energies, reduced.energies[sector], f"S={spin} quartic excitations {sector}", 1e-13)


def check_rejections(args, directory):
    directory.mkdir()
    generate = [args.instantiate, "--spin1-kondo"]
    coupling = (0.2, 0.2, 0)

    def reject(command, diagnostic):
        run = subprocess.run(command, cwd=directory, capture_output=True, text=True)
        if not run.returncode or diagnostic not in run.stdout + run.stderr:
            raise AssertionError(f"expected rejection '{diagnostic}': {run.stdout}\n{run.stderr}")

    write_parameters(directory, "SP2KSU2", 1, 2, coupling, 48, field=0.1)
    reject(generate, "B=0")
    write_parameters(directory, "SP2KSU2", 1, 2, coupling, 80, spin=2, d4=0.01)
    reject(generate, "D4=0")
    for spin in ("-1/2", "-0.5", "-1", "1/3", "0.499999999999999999", "1.25", "NaN", "1/2x", "9999999999"):
        write_parameters(directory, "SP2KSZ", 1, 2, coupling, 48, spin=spin)
        reject(generate, "spin")
    write_parameters(directory, "SP2KSZ", 1, 2, coupling, 48, d4="inf")
    reject(generate, "D4")
    write_parameters(directory, "SP2KSZ", 1, 2, coupling, 48)
    run_command(generate, directory, "init.log")
    write_parameters(directory, "SP2KSZ", 1, 2, coupling, 48, settings="ops=Sz_imp")
    reject([args.nrg], "Missing seed operator Sz_imp")
    reject([*generate, "--bath-only"], "no impurity spin operators")
    run_command(generate, directory, "init.log")
    data = directory / "data"
    seed = read_native_seed(data, "SP2KSZ", 1, 2)
    write_parameters(directory, "SP2KSZ", 1, 2, coupling, 48, settings="finite=true\nspecs=Sz_imp-Qzz_imp")
    reject([args.nrg], "Unknown SP2KSZ correlator")
    write_parameters(directory, "SP2KSZ", 1, 2, coupling, 48, settings="dmnrg=true\nspecs=Sz_imp-Sz_imp")
    reject([args.nrg], "density-matrix")
    write_parameters(directory, "SP2KSZ", 1, 2, coupling, 48, settings="ops=Sz_imp")
    block = next(m for m in seed.scalars["Sz_imp"].values() if len(m) > 1)
    block[0, 1] += 0.1
    seed.write(data)
    reject([args.nrg], "Invalid Hermitian SP2KSZ scalar block")
    write_parameters(directory, "SP2KSU2", 1, 2, coupling, 48, settings="ops=S_imp Q_imp")
    run_command(generate, directory, "init.log")
    write_parameters(directory, "SP2KSU2", 1, 2, coupling, 48, settings="finite=true\nspect=Q_imp-S_imp")
    reject([args.nrg], "Unknown SP2KSU2 correlator")
    write_parameters(directory, "SP2KSU2", 1, 2, coupling, 48, settings="fdm=true\nspect=S_imp-S_imp")
    reject([args.nrg], "density-matrix")
    write_parameters(directory, "SP2KSZ", 1, 2, coupling, 48, settings="ops=T_imp")
    reject(generate, "Unsupported SP2KSZ impurity operator")
    write_parameters(directory, "SP2KSU2", 1, 2, coupling, 48, settings="ops=T_imp\nfinite=true\nspecd=T_imp-S_imp")
    reject(generate, "Unknown SP2KSU2 fermion correlator")
    write_parameters(directory, "SP2KSU2", 1, 2, coupling, 48, settings="ops=T_imp\nspecgt=T_imp-T_imp")
    reject([args.nrg], "Missing seed operator T_imp")
    reject([*generate, "--bath-only"], "local fermion responses")


def check_truncated_spectra(args, root, modes, coupling, field, *, fdm=False):
    # Match an energy cutoff rather than the number of multiplets.
    sites, k = 5, 1
    algorithms = ("FDM", "FDMls", "FDMgt", "FDMmats") if fdm else ("FT", "FTmats")
    counts, results = [], []
    for mode in modes:
        directory = root / f"cut-{algorithms[0]}-{modes[0]}-{mode}"
        directory.mkdir()
        tensor = mode == "SP2KSU2"
        settings = TENSOR_SETTINGS if tensor else SETTINGS
        if fdm:
            settings = settings.replace("finite=true\nfinitemats=true", FDM_SETTINGS)
        write_parameters(directory, mode, k, sites, coupling, 2000, field=field, settings=settings, keepenergy=1.6)
        if mode == "QSZ":
            legacy_seed(k, sites, coupling, mode, field=field, axial_ops=True).write(directory / "data")
        else:
            run_command([args.instantiate, "--spin1-kondo"], directory, "init.log")
        _, _, kept = run_solver(args.nrg, directory, sites)
        counts.append(kept)
        prefix = "spin" if tensor else "corr"
        output = {}
        if "QSZ" in modes:
            output["shell expectations"] = np.loadtxt(directory / "custom")
        for n, op in enumerate(("S_imp", "Q_imp") if tensor else OPS):
            for algorithm in algorithms:
                name = directory / f"{prefix}_{algorithm}_dens_{op}-{op}"
                output[OPS[n], algorithm] = (np.loadtxt(name.with_suffix(".dat")) if algorithm.endswith("mats")
                                             else np.fromfile(name.with_suffix(".bin")))
        results.append(output)
    assert counts[0] == counts[1] and len(counts[0]) == sites - 1
    truncated = counts[0][:-1] if fdm else counts[0]  # FDM keeps the entire last shell.
    assert all(0 < n < prev * 4 for prev, n in zip([12] + truncated, truncated))
    for label in results[0]:
        compare(results[0][label], results[1][label], f"{modes} matched cutoff {label}", 3e-10)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instantiate", type=Path, required=True)
    parser.add_argument("--nrg", type=Path, required=True)
    args = parser.parse_args()
    args.instantiate, args.nrg = args.instantiate.resolve(), args.nrg.resolve()
    with tempfile.TemporaryDirectory(prefix="spin1-operators-") as directory:
        root = Path(directory)
        axial = (0.24, 0.18, 0.05)
        check_case(args, root, "positive-field", 2, axial, 0.071, complex_data=True)
        check_case(args, root, "negative-field", 2, axial, -0.071)
        check_case(args, root, "isotropic", 1, (0.2, 0.2, 0), 0)
        check_case(args, root, "isotropic-two-channel", 2, (0.2, 0.2, 0), 0)
        check_case(args, root, "overscreened-half", 2, (0.2, 0.2, 0), 0, spin=0.5)
        check_case(args, root, "three-halves", 2, (0.2, 0.2, 0), 0, spin=1.5)
        check_case(args, root, "spin-two-quartic", 2, axial, -0.071, spin=2, d4=0.013, complex_data=True)
        for spin in (0, 2, 2.5, 3):
            check_case(args, root, f"isotropic-S{spin}", 1, (0.2, 0.2, 0), 0, spin=spin)
        check_case(args, root, "decoupled", 1, (0, 0, 0), 0)
        check_case(args, root, "projected", 2, axial, 0.071, cutoff=0.25)
        check_case(args, root, "five-channel", 5, axial, -0.071, seed_only=True)
        check_truncated_spectra(args, root, ("SP2KSZ", "QSZ"), axial, 0.071)
        check_truncated_spectra(args, root, ("SP2KSU2", "SP2KSZ"), (0.2, 0.2, 0), 0)
        check_truncated_spectra(args, root, ("SP2KSZ", "QSZ"), axial, 0.071, fdm=True)
        check_fermions(args, root, 1, 1, 0.4, complex_data=True)
        check_fermions(args, root, 2, 0.5, 0.4)
        check_fermions(args, root, 3, 0.5, 0.4)
        check_fermions(args, root, 1, 0.5, 0.)
        check_fermions(args, root, 1, 1.5, 0.4, sites=4)
        check_fermions(args, root, 2, 0.5, 0.4, sites=3)
        check_quartic(args, root / "quartic")
        check_rejections(args, root / "invalid")


if __name__ == "__main__":
    main()
