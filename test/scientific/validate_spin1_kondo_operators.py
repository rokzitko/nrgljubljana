#!/usr/bin/env python3
"""Compare longitudinal spin-1 transition strengths with Fock ED and ordinary QSZ."""

import argparse
from collections import defaultdict
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

from validate_spin1_kondo import compare, dimension, fock_hamiltonians, run_command, run_solver, shell_scale
from validate_spin1_kondo_cross import LAMBDA, legacy_seed, read_native_seed, write_parameters


OPS = ("Sz_imp", "Qzz_imp")
TEMP = 0.17
BINS = 128
GOOD_E = 0.15
SETTINGS = f"""ops={' '.join(OPS)}
specs=Sz_imp-Sz_imp Qzz_imp-Qzz_imp
finite=true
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
goodE={GOOD_E}
h5raw=true
h5all=true
h5ops=true"""


def exact_blocks(k, sites, coupling, field):
    blocks = []
    for _, basis, h in fock_hamiltonians(k, sites, coupling, LAMBDA, field=field):
        levels, vectors = np.linalg.eigh(h)
        m = np.array([m for _, m in basis])
        blocks.append((levels, 1, [vectors.T @ (d[:, None] * vectors) for d in (m, m*m - 2/3)]))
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


def check_responses(directory, k, shells, disconnected):
    mesh = 10. ** (np.arange(9*BINS + 1) / BINS - 8)
    reference = np.zeros((len(OPS), len(mesh)))
    nu = 2*np.pi*TEMP*np.arange(4)
    matsubara = np.zeros((len(OPS), len(nu)))
    for shell, (levels, counts, _, weights) in enumerate(shells):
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
        window = (mesh > lo) & (mesh < hi)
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
    for op, expected, mats in zip(OPS, reference, matsubara):
        if not disconnected and expected.sum() < 1e-5:
            raise AssertionError(f"{directory.name}: empty ED response for {op}")
        bins = np.fromfile(directory / f"corr_FT_dens_{op}-{op}.bin").reshape(-1, 2)
        compare(bins[:, 0], np.r_[mesh, -mesh], f"{op} signed frequency grid", 1e-13)
        compare(bins[:, 1], np.r_[expected, -expected], f"{directory.name} {op} raw commutator bins", 3e-10)
        actual = np.loadtxt(directory / f"corr_FTmats_dens_{op}-{op}.dat")
        compare(actual, np.column_stack((nu, mats, np.zeros_like(nu))), f"{directory.name} {op} Matsubara response", 3e-10)


def check_case(args, root, tag, k, coupling, field, *, complex_data=False, cutoff=None, seed_only=False):
    sites = 2
    native_dir = root / (tag + "-SP2KSZ")
    native_dir.mkdir()
    settings = SETTINGS + ("\noptions=COMPLEX" if complex_data else "")
    write_parameters(native_dir, "SP2KSZ", k, sites, coupling, 3 * 4**(k*sites),
                     field=field, settings=settings, complex_data=complex_data)
    run_command([args.instantiate, "--spin1-kondo"], native_dir, "init.log")
    if seed_only or cutoff is not None:
        seed = read_native_seed(native_dir / "data", "SP2KSZ", k, sites)
        if seed_only:
            blocks = [(e, dimension(key[1:]), [seed.scalars[op][key] for op in OPS]) for key, e in seed.energies.items()]
            expected = summarize(exact_blocks(k, 1, coupling, field))
            actual = summarize(blocks, expected[0])
            for a, b in zip(actual[1:], expected[1:]):
                compare(a, b, f"{tag} full seed", 3e-10)
            return
        seed = seed.project(cutoff, tag)
        seed.write(native_dir / "data")
    legacy_dir = root / (tag + "-QSZ")
    legacy_dir.mkdir()
    write_parameters(legacy_dir, "QSZ", k, sites, coupling, 3 * 4**(k*sites), field=field, settings=SETTINGS)
    legacy = legacy_seed(k, sites, coupling, "QSZ", field=field, axial_ops=True)
    if cutoff is not None:
        legacy = legacy.project(cutoff, tag)
        retained = sum(map(len, legacy.energies.values()))
        assert 1 < retained < 3 * 4**k
    legacy.write(legacy_dir / "data")
    flows = [run_solver(args.nrg, directory, sites)[0] for directory in (native_dir, legacy_dir)]
    custom = np.genfromtxt(native_dir / "custom", names=True, skip_header=1)
    references = []
    for shell in range(sites):
        actual = solver_blocks(native_dir, shell, flows[0][shell], "SP2KSZ", complex_data)
        qsz = solver_blocks(legacy_dir, shell, flows[1][shell], "QSZ", False)
        reference = summarize(qsz if cutoff is not None else exact_blocks(k, shell + 1, coupling, field))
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
            if not field and coupling[0] == coupling[1] and coupling[2] == 0:
                compare(weights.sum(axis=1) @ p, [2/3, 2/9], f"{tag} equal-time fluctuations", 1e-11)
                if coupling[0] == 0:
                    compare(weights.diagonal(axis1=1, axis2=2) @ p, [2/3, 2/9], f"{tag} elastic weights", 1e-11)
    check_responses(native_dir, k, references, disconnected=coupling == (0, 0, 0))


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
    write_parameters(directory, "SP2KSZ", 1, 2, coupling, 48, settings="fdm=true\nspecs=Sz_imp-Sz_imp")
    reject([args.nrg], "density-matrix")
    write_parameters(directory, "SP2KSZ", 1, 2, coupling, 48, settings="ops=Sz_imp")
    block = next(m for m in seed.scalars["Sz_imp"].values() if len(m) > 1)
    block[0, 1] += 0.1
    seed.write(data)
    reject([args.nrg], "Invalid Hermitian SP2KSZ scalar block")


def check_truncated_flow(args, root, coupling):
    # Match the physical energy cutoff rather than the number of multiplets.
    # Compare the output after operators have passed through several truncations.
    sites, k, field = 5, 1, 0.071
    kept, observables = [], []
    for mode in ("SP2KSZ", "QSZ"):
        directory = root / ("truncated-" + mode)
        directory.mkdir()
        write_parameters(directory, mode, k, sites, coupling, 2000, field=field, settings=SETTINGS, keepenergy=1.6)
        if mode == "SP2KSZ":
            run_command([args.instantiate, "--spin1-kondo"], directory, "init.log")
        else:
            legacy_seed(k, sites, coupling, mode, field=field, axial_ops=True).write(directory / "data")
        _, _, counts = run_solver(args.nrg, directory, sites)
        kept.append(counts)
        outputs = [np.loadtxt(directory / "custom")]
        for op in OPS:
            outputs.append(np.fromfile(directory / f"corr_FT_dens_{op}-{op}.bin").reshape(-1, 2))
        observables.append(outputs)
    assert len(kept[0]) == sites - 1 and kept[0] == kept[1]
    assert all(0 < n < prev * 4 for prev, n in zip([12] + kept[0], kept[0]))
    for label, actual, expected in zip(("shell expectations", *OPS), *observables):
        compare(actual, expected, f"truncated SP2KSZ/QSZ {label}", 3e-10)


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
        check_case(args, root, "decoupled", 1, (0, 0, 0), 0)
        check_case(args, root, "projected", 2, axial, 0.071, cutoff=0.25)
        check_case(args, root, "five-channel", 5, axial, -0.071, seed_only=True)
        check_truncated_flow(args, root, axial)
        check_rejections(args, root / "invalid")


if __name__ == "__main__":
    main()
