#!/usr/bin/env python3
"""Compare native symplectic spin-1 Kondo runs with independently seeded QS and QSZ."""

import argparse
from collections import defaultdict
from dataclasses import dataclass, field, replace
from itertools import takewhile
import math
from pathlib import Path
import tempfile

import numpy as np

from validate_spin1_kondo import (
    bath_correction, compare, dimension, fock_hamiltonians, move, run_command, run_solver, shell_scale, wilson_hopping,
)


LAMBDA = 10
THERMO_ATOL = 1e-6


@dataclass
class Seed:
    header: tuple[str, ...]
    channels: int
    nmax: int
    energies: dict[tuple[int, ...], np.ndarray]
    fermions: list[dict[tuple[tuple[int, ...], tuple[int, ...]], np.ndarray]]
    ground: float
    xi: np.ndarray
    zeta: np.ndarray
    scalars: dict = field(default_factory=dict)

    def spectrum(self):
        return ((energy, labels) for labels, levels in self.energies.items() for energy in levels)

    def project(self, cutoff, context):
        indices = {}
        for labels, levels in self.energies.items():
            if np.any(np.abs(levels - cutoff) < 1e-6):
                raise AssertionError(f"{context}: seed cutoff is too close to a level in {labels}")
            retained = np.flatnonzero(levels < cutoff)
            if retained.size:
                indices[labels] = retained

        energies = {labels: self.energies[labels][retained] for labels, retained in indices.items()}
        fermions = []
        for channel, blocks in enumerate(self.fermions):
            selected = {(bra, ket): matrix[np.ix_(indices[bra], indices[ket])]
                        for (bra, ket), matrix in blocks.items() if bra in indices and ket in indices}
            if not any(np.any(np.abs(matrix) > 1e-12) for matrix in selected.values()):
                raise AssertionError(f"{context}: projected boundary fermion {channel} is zero")
            fermions.append(selected)
        scalars = {op: {key: block[np.ix_(indices[key], indices[key])] for key, block in blocks.items() if key in indices}
                   for op, blocks in self.scalars.items()}
        return replace(self, energies=energies, fermions=fermions, scalars=scalars)

    def write(self, path):
        with path.open("w") as stream:
            print(*self.header, sep="\n", file=stream)
            print(self.channels, self.nmax, len(self.energies), file=stream)
            print(f"# SCALE {shell_scale(0, LAMBDA):.17g}", file=stream)
            for labels, levels in sorted(self.energies.items()):
                print(*labels, file=stream)
                print(len(levels), file=stream)
                np.savetxt(stream, levels[None, :], fmt="%.17g")
            for channel, blocks in enumerate(self.fermions):
                print("f", channel, 0, file=stream)
                print(len(blocks), file=stream)
                for (bra, ket), matrix in sorted(blocks.items()):
                    print(*bra, *ket, file=stream)
                    np.savetxt(stream, matrix, fmt="%.17g")
            for name, blocks in self.scalars.items():
                print("s" + name, len(blocks), sep="\n", file=stream)
                for labels, matrix in sorted(blocks.items()):
                    print(*labels, *labels, file=stream)
                    np.savetxt(stream, matrix, fmt="%.17g")
            print("e", f"{self.ground:.17g}", "z", sep="\n", file=stream)
            for table in (self.xi, self.zeta):
                for row in table:
                    print(self.nmax, file=stream)
                    np.savetxt(stream, row, fmt="%.17g")


def read_native_seed(path, mode, channels, sites):
    lines = path.read_text().splitlines()
    header = tuple(takewhile(lambda line: line.startswith("#"), lines))
    tokens = iter(word for line in lines if not line.startswith("#") for word in line.split())

    def take(count, convert):
        return [convert(next(tokens)) for _ in range(count)]

    def expect(*words):
        if take(len(words), str) != list(words):
            raise ValueError(f"expected {' '.join(words)}")

    try:
        if "#!9" not in header or f"# symtype {mode}" not in header:
            raise ValueError("unexpected version or symmetry")
        rank, nmax, num_sectors = take(3, int)
        if rank != channels or nmax != sites - 1:
            raise ValueError("unexpected channel count or chain length")
        energies = {}
        for _ in range(num_sectors):
            labels = tuple(take(rank + 1, int))
            energies[labels] = np.array(take(int(next(tokens)), float))
        expect("f", "0", "0")
        blocks = {}
        for _ in range(int(next(tokens))):
            bra, ket = (tuple(take(rank + 1, int)) for _ in range(2))
            shape = (len(energies[bra]), len(energies[ket]))
            blocks[bra, ket] = np.array(take(math.prod(shape), float)).reshape(shape)
        scalars = {}
        tag = next(tokens)
        while tag.startswith("s"):
            scalar = {}
            for _ in range(int(next(tokens))):
                bra, ket = (tuple(take(rank + 1, int)) for _ in range(2))
                if bra != ket or bra in scalar:
                    raise ValueError(f"{tag}: invalid sector pair {bra}, {ket}")
                n = len(energies[bra])
                scalar[bra] = np.array(take(n*n, float)).reshape(n, n)
            scalars[tag[1:]] = scalar
            tag = next(tokens)
        if tag != "e":
            raise ValueError(f"expected e, found {tag}")
        ground = float(next(tokens))
        expect("z")
        rows = []
        for _ in range(2 * rank):
            if int(next(tokens)) != nmax:
                raise ValueError("unexpected Wilson table length")
            rows.append(take(nmax + 1, float))
        if next(tokens, None) is not None:
            raise ValueError("unexpected block after the Wilson tables")
    except (KeyError, StopIteration, ValueError) as error:
        raise AssertionError(f"{path.parent.name}: invalid native seed ({error})") from error
    return Seed(header, rank, nmax, energies, [blocks], ground, np.array(rows[:rank]), np.array(rows[rank:]), scalars)


def highest_weights(channels, basis, raised_basis, imp_spin):
    """Return the kernel of total S+ in a charge sector with nonnegative M."""
    if not raised_basis:
        return np.eye(len(basis))
    raising = np.zeros((len(raised_basis), len(basis)))
    for column, (state, m) in enumerate(basis):
        if m < imp_spin:
            raising[raised_basis[state, m + 1], column] = math.sqrt((imp_spin-m)*(imp_spin+m+1))
        for channel in range(channels):
            spin_flip = move(state, 2 * channel, 2 * channel + 1)
            if spin_flip is not None:
                state_up, sign = spin_flip
                raising[raised_basis[state_up, m], column] = sign
    # At M >= 0 the raising map is onto the M+1 sector. Its transpose
    # spans the orthogonal complement of the highest weights.
    orthogonal, _ = np.linalg.qr(raising.T, mode="complete")
    return orthogonal[:, len(raised_basis):]


def create_on_basis(orbital, basis, vectors, bra_basis):
    created = np.zeros((len(bra_basis), vectors.shape[1]))
    occupied = 1 << orbital
    for index, (state, m) in enumerate(basis):
        if (state & occupied) == 0:
            sign = (-1) ** ((state & (occupied - 1)).bit_count() % 2)
            created[bra_basis[state | occupied, m]] = sign * vectors[index]
    return created


def legacy_seed(channels, sites, coupling, mode, *, field=0., axial_ops=False, imp_spin=1, d4=0.):
    """Construct QS or QSZ input using the spin and fermion operators in the Fock basis."""
    sectors = {labels: (basis, h) for labels, basis, h in
               fock_hamiltonians(channels, 1, coupling, LAMBDA, total_charge=True, field=field, spin=imp_spin, d4=d4)}
    locations = {labels: {state: i for i, state in enumerate(basis)} for labels, (basis, _) in sectors.items()}
    eigenvalues, eigenvectors = {}, {}
    for (charge, twice_m), (basis, matrix) in sectors.items():
        if mode == "QS":
            if twice_m < 0:
                continue
            highest = highest_weights(channels, basis, locations.get((charge, twice_m + 2), {}), imp_spin)
            if highest.shape[1] == 0:
                continue
            levels, rotation = np.linalg.eigh(highest.T @ matrix @ highest)
            vectors = highest @ rotation
        else:
            levels, vectors = np.linalg.eigh(matrix)
        eigenvalues[charge, twice_m] = levels
        eigenvectors[charge, twice_m] = vectors

    # The second input label is 2J+1 or 2M+1 respectively. A creation
    # operator changes charge by one and twice the spin label by +/-1.
    operators = []
    for channel in range(channels):
        blocks = {}
        for (charge, twice_spin), ket_vectors in eigenvectors.items():
            basis, _ = sectors[charge, twice_spin]
            for spin, delta in enumerate((1, -1)):
                bra = (charge + 1, twice_spin + delta)
                if bra not in eigenvectors:
                    continue
                created = create_on_basis(2 * channel + spin, basis, ket_vectors, locations[bra])
                matrix = eigenvectors[bra].T @ created
                if mode == "QS" and delta == -1:
                    # <J,J; 1/2,-1/2 | J-1/2,J-1/2>. The upward branch has CG=1.
                    matrix /= math.sqrt(twice_spin / (twice_spin + 1))
                blocks[(bra[0], bra[1] + 1), (charge, twice_spin + 1)] = matrix
        operators.append(blocks)

    ground = min(levels[0] for levels in eigenvalues.values())
    energies = {(charge, spin + 1): levels - ground for (charge, spin), levels in eigenvalues.items()}
    xi = np.tile([wilson_hopping(n, LAMBDA) for n in range(sites)], (channels, 1))
    scalars = {}
    if axial_ops:
        assert mode == "QSZ"
        scalars = {"Sz_imp": {}, "Qzz_imp": {}}
        for (q, spin), vec in eigenvectors.items():
            m = np.array([m for _, m in sectors[q, spin][0]])
            for op, diagonal in zip(scalars, (m, m**2 - imp_spin*(imp_spin+1)/3)):
                scalars[op][q, spin + 1] = vec.T @ (diagonal[:, None] * vec)
    return Seed(("#!9", f"# symtype {mode}"), channels, sites - 1, energies, operators,
                ground, xi, np.zeros_like(xi), scalars)


def spin_spectra(rows, mode, channels, expected_states, context):
    native = mode in ("SP2KSU2", "SP2KSZ")
    su2 = mode in ("QS", "SP2KSU2")
    levels = defaultdict(list)
    for energy, labels in rows:
        if len(labels) != (channels + 1 if native else 2):
            raise AssertionError(f"{context} {mode}: unexpected labels {labels}")
        spin = labels[0] if native else labels[1]
        weight = dimension(labels[1:]) if native else 1
        if weight <= 0 or (su2 and spin <= 0):
            raise AssertionError(f"{context} {mode}: invalid multiplicity in {labels}")
        levels[spin - 1].extend([energy] * (spin * weight if su2 else weight))
    count = sum(map(len, levels.values()))
    if count != expected_states:
        raise AssertionError(f"{context} {mode}: expected {expected_states} physical states, found {count}")
    return {twice_spin: np.sort(energies) for twice_spin, energies in levels.items()}


def compare_spectra(native, legacy, modes, channels, expected_states, context):
    actual = spin_spectra(native, modes[0], channels, expected_states, context)
    expected = spin_spectra(legacy, modes[1], channels, expected_states, context)
    if actual.keys() != expected.keys():
        raise AssertionError(f"{context}: spin sectors {sorted(actual)} differ from {sorted(expected)}")
    for spin, energies in expected.items():
        compare(actual[spin], energies, f"{context}, twice spin label {spin}, energies and degeneracies")


def write_parameters(directory, mode, channels, sites, coupling, max_states, *, field=0., settings="", complex_data=False,
                     keepenergy=-1, spin=1, d4=0.):
    jz, jperp, anisotropy = coupling
    (directory / "param").write_text(f"""[param]
symtype={mode}
Lambda={LAMBDA}
z=1
band=flat
bandrescale=1
discretization=Y
Nmax={sites - 1}
data_has_rescaled_energies=false
calc0=true
done=true
diag={'zheevd' if complex_data else 'dsyevd'}
diag_mode=serial
diagratio=1
keep={max_states}
keepenergy={keepenergy}
fixeps=1e-10
dumpgroups=false
dumpannotated={max_states}
dumpprecision=17
prec_td=17
width_td=25
{settings}

[extra]
channels={channels}
spin={spin}
jz={jz/bath_correction(LAMBDA)}
jperp={jperp/bath_correction(LAMBDA)}
anisotropy={anisotropy}
B={field}
D4={d4}
""")


def check_pair(args, root, channels, modes, coupling, cutoff):
    native_mode, legacy_mode = modes
    context = f"k={channels} {native_mode}/{legacy_mode}"
    sites = 3 if channels <= 2 else 2
    full_seed_states = 3 * 4 ** channels
    seed_states = {4: 19, 5: 34}.get(channels, full_seed_states)
    counts = [seed_states * 4 ** (channels * n) for n in range(sites)]
    directories = [root / f"k{channels}-{native_mode}-vs-{legacy_mode}-{mode}" for mode in modes]
    for mode, directory in zip(modes, directories):
        directory.mkdir()
        write_parameters(directory, mode, channels, sites, coupling, counts[-1])
    native_dir, legacy_dir = directories

    run_command([args.instantiate, "--spin1-kondo"], native_dir, "init.log")
    native = read_native_seed(native_dir / "data", native_mode, channels, sites)
    legacy = legacy_seed(channels, sites, coupling, legacy_mode)
    compare(native.xi, legacy.xi, f"{context}, Wilson hoppings", 1e-14)
    compare(native.zeta, legacy.zeta, f"{context}, Wilson onsite energies", 1e-14)
    compare(native.ground, legacy.ground, f"{context}, seed ground energy")
    compare_spectra(native.spectrum(), legacy.spectrum(), modes, channels, full_seed_states, f"{context}, full seed")

    if channels >= 4:
        native = native.project(cutoff, f"{context} {native_mode}")
        legacy = legacy.project(cutoff, f"{context} {legacy_mode}")
        compare_spectra(native.spectrum(), legacy.spectrum(), modes, channels, seed_states, f"{context}, projected seed")
        native.write(native_dir / "data")
    legacy.write(legacy_dir / "data")

    actual_flow, actual_td, actual_kept = run_solver(args.nrg, native_dir, sites)
    expected_flow, expected_td, expected_kept = run_solver(args.nrg, legacy_dir, sites)
    for mode, kept in zip(modes, (actual_kept, expected_kept)):
        if kept != counts[1:]:
            raise AssertionError(f"{context} {mode}: kept {kept}, expected {counts[1:]} physical states by shell")
    observables = ("T", "S", "C", "<Sz^2>")
    legacy_columns = (*observables, "<Sz>") if legacy_mode == "QSZ" else observables
    for mode, td, fields in ((native_mode, actual_td, (*observables, "Tchi_z")),
                             (legacy_mode, expected_td, legacy_columns)):
        if missing := set(fields) - td.keys():
            raise AssertionError(f"{context} {mode}: missing shell thermodynamic columns {sorted(missing)}")
    expected_td["Tchi_z"] = expected_td["<Sz^2>"]
    if legacy_mode == "QSZ":
        expected_td["Tchi_z"] = expected_td["Tchi_z"] - expected_td["<Sz>"] ** 2
    for shell, (actual, expected) in enumerate(zip(actual_flow, expected_flow)):
        where = f"{context}, shell {shell}"
        compare_spectra(actual, expected, modes, channels, counts[shell], where)
        for observable in (*observables, "Tchi_z"):
            compare(actual_td[observable][shell], expected_td[observable][shell], f"{where}, {observable}", THERMO_ATOL)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, choices=range(1, 6), required=True)
    parser.add_argument("--nrg", type=Path, required=True)
    parser.add_argument("--instantiate", type=Path, required=True)
    parser.add_argument("--work-root", type=Path)
    args = parser.parse_args()
    args.nrg = args.nrg.resolve()
    args.instantiate = args.instantiate.resolve()
    if args.work_root is not None:
        args.work_root = args.work_root.resolve()
        args.work_root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="scientific-spin1-cross-", dir=args.work_root) as directory:
        root = Path(directory)
        check_pair(args, root, args.rank, ("SP2KSU2", "QS"), (0.20, 0.20, 0), 0.15)
        check_pair(args, root, args.rank, ("SP2KSZ", "QSZ"), (0.24, 0.18, 0.05), 0.19)


if __name__ == "__main__":
    main()
