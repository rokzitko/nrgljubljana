#!/usr/bin/env python3
"""Check physical matrix sidecars against exact spectra and solver startup contracts."""

import argparse
from itertools import product
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tempfile

import numpy as np


EXACT_PARAMETERS = """keep=5000
absolute=true
data_has_rescaled_energies=false
dumpannotated=5000
dumpscaled=false
dumpabs=true
dumpprecision=17
"""


def run(directory, command, error=None):
    if (directory / "DONE").exists():
        (directory / "DONE").unlink()
    proc = subprocess.run(command, cwd=directory, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=60, check=False)
    if error is not None:
        if proc.returncode == 0 or error not in proc.stdout or (directory / "DONE").exists():
            raise AssertionError(f"Expected {error!r} from {command}:\n{proc.stdout}")
    elif proc.returncode != 0:
        raise AssertionError(f"Command failed: {command}:\n{proc.stdout}")
    return proc.stdout


def solve(directory, command, expected=None, error=None):
    run(directory, command, error)
    if error is not None:
        return None
    if not (directory / "DONE").exists():
        raise AssertionError(f"No fresh DONE in {directory}")
    rows = (directory / "annotated.dat").read_text().strip().split("\n\n")[-1].splitlines()
    energies = []
    for row in rows:
        degeneracy = re.search(r"\[(\d+)\]$", row.rstrip())
        energies.extend([float(row.split()[0])] * int(degeneracy[1]))
    actual = np.asarray(energies)
    if expected is not None:
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)
    return actual


def write_chain(directory, lam, last, blocks, *, complex_values=True):
    dim = next(iter(blocks.values())).shape[0]
    with (directory / "chain.dat").open("w") as out:
        print("# mixchain Wilson chain", file=out)
        print(f"# channels={dim} Nmax={last} z=1 Lambda={lam} bandrescale=1 "
              f"complex={int(complex_values)} version=2 gauge=physical", file=out)
        for (kind, site), block in blocks.items():
            for i, j in product(range(dim), repeat=2):
                value = block[i, j]
                print(kind, site, i+1, j+1, f"{value.real:.17g}",
                      f"{value.imag:.17g}" if complex_values else "", file=out)


def fock_spectrum(onsite, hopping):
    """The many-body eigenvalues are the subset sums of a free one-body Hamiltonian."""
    one_body = np.block([[np.zeros_like(onsite), hopping.conj().T], [hopping, onsite]])
    levels = np.linalg.eigvalsh(one_body)
    return np.sort([levels[np.asarray(occupied)].sum() for occupied in product((False, True), repeat=len(levels))])


def orbital_checks(args, directory):
    # L.sigma also fixes the phase of the spin-orbit mixing matrix elements.
    ls = np.diag([1., -1., 0., 0., -1., 1.])
    ls[1, 2] = ls[2, 1] = ls[3, 4] = ls[4, 3] = np.sqrt(2)
    jhalf = (np.eye(6) - ls) / 3
    jthreehalf = np.eye(6) - jhalf
    cases = {
        "QJ": (-0.08*jhalf + 0.13*jthreehalf, (0.19+0.23j)*jhalf + (0.33-0.32j)*jthreehalf),
        "QSTZ": (np.diag([0.1]*2 + [0.2]*2 + [-0.1]*2),
                 np.diag([0.31+0.15j]*2 + [0.19+0.06j]*2 + [0.28-0.05j]*2)),
    }
    for sym, (onsite, hopping) in cases.items():
        work = directory / sym
        work.mkdir()
        shutil.copyfile(args.fixtures / f"conv_orbital_3ch_{sym}" / "data", work / "data")
        write_chain(work, 3, 1, {("E", 1): onsite, ("T", 0): hopping})
        (work / "param").write_text(f"[param]\nsymtype={sym}\nLambda=3\nchain_file=chain.dat\n" + EXACT_PARAMETERS)
        solve(work, [args.nrg], fock_spectrum(onsite, hopping))
        print(f"{sym}: all 4096 many-body energies agree with the exact free spectrum")


def mirror_checks(args, directory):
    # The prepared seeds contain the complete impurity and site-zero Fock space.
    # Flatten the seed so that the impurity modes are free spectators. The saved
    # edge matrices are still valid in their original symmetry-adapted basis.
    cases = {
        "QSLR": ("conv_lr_2ch_QSLR", 4,
                 [[0.08, -0.07], [-0.07, 0.08]], [[0.32+0.12j, 0.05-0.09j], [0.05-0.09j, 0.32+0.12j]]),
        "ISO2LR": ("conv_iso2lr_2ch_ISO2LR", 16,
                   [[0., 0.07], [0.07, 0.]], [[0.32, 0.11j], [0.11j, 0.32]]),
    }
    for sym, (fixture, degeneracy, onsite, hopping) in cases.items():
        work = directory / sym
        work.mkdir()
        lines = (args.fixtures / fixture / "data").read_text().splitlines()
        header = next(i for i, line in enumerate(lines) if not line.startswith("#"))
        sectors = int(lines[header].split()[2])
        energies = next(i for i in range(header+1, len(lines)) if not lines[i].startswith("#")) + 2
        for line in range(energies, energies+3*sectors, 3):
            assert len(lines[line].split()) == int(lines[line-1])
            lines[line] = " ".join("0" for _ in lines[line].split())
        lines[lines.index("e")+1] = "0"
        (work / "data").write_text("\n".join(lines)+"\n")
        onsite, hopping = (np.kron(m, np.eye(2)) for m in (onsite, hopping))
        write_chain(work, 3, 1, {("E", 1): onsite, ("T", 0): hopping})
        (work / "param").write_text(f"[param]\nsymtype={sym}\nLambda=3\nchain_file=chain.dat\n" + EXACT_PARAMETERS)
        solve(work, [args.nrg], np.repeat(fock_spectrum(onsite, hopping), degeneracy))
        print(f"{sym}: complex mirror hopping agrees with the exact free spectrum")


def symplectic_checks(args, directory):
    cases = {
        "SP2KSU2": (np.zeros((4, 4)), 0.3*np.eye(4)),
        "SP2KSZ": (np.diag([0.08, -0.08]*2), np.diag([0.3+0.2j, 0.3-0.2j]*2)),
    }
    for sym, (onsite, hopping) in cases.items():
        work = directory / sym
        work.mkdir()
        param = f"[param]\nsymtype={sym}\nLambda=4\nNmax=1\ndiscretization=Y\ntri=old\n"
        (work / "param").write_text(param + "[extra]\nchannels=2\n")
        run(work, [args.instantiate, "--spin1-kondo", "--bath-only"])
        write_chain(work, 4, 1, {("E", 1): onsite, ("T", 0): hopping})
        (work / "param").write_text(param + "chain_file=chain.dat\n" + EXACT_PARAMETERS)
        solve(work, [args.nrg], fock_spectrum(onsite, hopping))
        print(f"{sym}: all 256 many-body energies agree with the exact free spectrum")


def legacy_observables_check(args, directory):
    fixture = args.fixtures / "conv_doublet_1ch_NONE"
    seed = (fixture / "data").read_text()
    params = (fixture / "param").read_text()
    normal_block = seed.split("\nz\n", 1)[1].split()
    count = int(normal_block[0])+1
    assert int(normal_block[count+1])+1 == count
    hopping = [float(value) for value in normal_block[1:count+1]]
    onsite = [float(value) for value in normal_block[count+2:2*count+2]]
    assert not any(onsite)  # No constant shift between the two energy conventions.
    legacy, matrix = (directory / tag for tag in ("legacy", "matrix"))
    for work in (legacy, matrix):
        work.mkdir()
        (work / "data").write_text(seed)
        (work / "param").write_text(params)
    (matrix / "param").write_text(params + "\nchain_file=chain.dat\n")
    blocks = {(kind, n): np.eye(1)*value for kind, values in (("T", hopping), ("E", onsite))
              for n, value in enumerate(values)}
    write_chain(matrix, 3, count-1, blocks, complex_values=False)
    for work in (legacy, matrix):
        run(work, [args.nrg])
        assert (work / "DONE").exists()
    spectra = sorted(legacy.glob("spec_*.dat"))
    assert spectra
    for name in ("td", "tdfdm", "custom", "customfdm", *(path.name for path in spectra)):
        np.testing.assert_allclose(np.loadtxt(matrix / name), np.loadtxt(legacy / name), atol=1e-9, rtol=1e-9)
    print("Legacy and sidecar thermodynamics, local expectation values and FDM spectra agree")


def startup_checks(args, directory):
    work = directory / "startup"
    work.mkdir()
    shutil.copyfile(args.fixtures / "conv_doublet_1ch_NONE" / "data", work / "data")
    t, e = (0.35+0.1j)*np.eye(2), 0.04*np.eye(2)
    blocks = {("T", 0): t, ("T", 1): t/2, ("E", 1): e, ("E", 2): e}
    write_chain(work, 3, 2, blocks)
    param = "[param]\nsymtype=NONE\nLambda=3\nchain_file=chain.dat\n" + EXACT_PARAMETERS
    (work / "param").write_text(param + "Nmax=1\n")
    expected = solve(work, [args.nrg])
    if args.mpi:
        solve(work, [*args.mpi, args.nrg], expected)
        print("Two-rank MPI run agrees with the single-rank run")
    (work / "param").write_text(param + "Tmin=0.4\n")
    solve(work, [args.nrg], expected)
    (work / "param").write_text(param + "Nmax=3\n")
    solve(work, [args.nrg], error="requested final site 3")
    (work / "param").write_text(param + "Nmax=1\nresume=true\n")
    checkpoint_command = [args.nrg, "--checkpoint-dir", "saved"]
    solve(work, checkpoint_command, expected)
    solve(work, checkpoint_command, expected)
    write_chain(work, 3, 2, {**blocks, ("T", 0): t*1.1})
    solve(work, checkpoint_command, error="is incompatible with the current calculation")
    print("Explicit and temperature-derived cutoff, short-chain rejection and checkpoint identity passed")


def interleaved_check(args, directory):
    work = directory / "interleaved"
    work.mkdir()
    # Relabel this prepared seed's boundary as site 1. The earlier, projected-out
    # shell contributes only a fixed reference to the seed.
    shutil.copyfile(args.fixtures / "conv_substeps_2ch_QS" / "data", work / "data")
    write_chain(work, 3, 2, {("T", 1): np.diag([0.29, 0.26]), ("E", 2): np.diag([0.04, -0.08])}, complex_values=False)
    param = "[param]\nsymtype=QS\nLambda=3\nNinit=1\nNmax=2\nchain_file=chain.dat\n" + EXACT_PARAMETERS
    (work / "param").write_text(param)
    expected = solve(work, [args.nrg])
    (work / "param").write_text(param + "substeps=true\n")
    solve(work, [args.nrg], expected)
    print("Interleaving starts after the last complete shell of an extended seed")


def write_proportional_derivative(work, sym, first, last, blocks, factor):
    """Scale the entire Hamiltonian, including the prepared seed, with z."""
    data = work / "data"

    def fingerprint(path):
        state = 14695981039346656037
        for byte in path.read_bytes():
            state = (state ^ byte) * 1099511628211 % 2**64
        return state

    lines = [line for line in data.read_text().splitlines() if line.strip() and not line.startswith("#")]
    channels, _, count = map(int, lines[0].split())
    ground = float(lines[lines.index("e") + 1])
    with (work / "dhdz.in").open("w") as out:
        print("NRGLJUBLJANA-DHDZ 2", file=out)
        print(fingerprint(data), fingerprint(work / "chain.dat"), 1, 3, 1, sym, channels, first, last, file=out)
        print("seed", count, file=out)
        for index in range(1, 1 + 3 * count, 3):
            sector, dim, energies = lines[index:index + 3]
            print(sector, dim, file=out)
            derivative = np.diag((np.fromstring(energies, sep=" ") + ground) * factor)
            for row in derivative:
                print(" ".join(f"{value:.17g} 0" for value in row), file=out)
        print("matrix", file=out)
        for (kind, site), block in blocks.items():
            for i, j in np.ndindex(block.shape):
                value = factor * block[i, j]
                print(kind, site, i + 1, j + 1, f"{value.real:.17g} {value.imag:.17g}", file=out)


def check_proportional_slopes(work, shell, energies, factor, spin_multiplets):
    values = []
    for row in (work / "dhdz-states.dat").read_text().splitlines()[1:]:
        site, sector, _, slope = shlex.split(row)
        if int(site) == shell:
            multiplicity = int(sector.split("_")[-1]) if spin_multiplets else 1
            values.extend([float(slope)] * multiplicity)
    slopes = np.sort(values)
    np.testing.assert_allclose(slopes, factor * energies, rtol=1e-8, atol=1e-9)


def adaptive_matrix_checks(args, directory):
    factor = 0.21
    work = directory / "paired-adaptive"
    work.mkdir()
    shutil.copyfile(args.fixtures / "conv_doublet_1ch_NONE" / "data", work / "data")
    onsite = np.array([[0.08, 0.03j], [-0.03j, -0.07]])
    hopping = np.array([[0.29+0.07j, 0.04], [0.02j, 0.17]])
    pair = 0.03+0.02j
    blocks = {("E", 1): onsite, ("T", 0): hopping, ("D", 1): np.array([[0, pair], [-pair, 0]]),
              ("A", 0): np.array([[0.03, -0.01j], [0., 0.02j]]),
              ("E", 2): onsite/3, ("T", 1): hopping/3}
    write_chain(work, 3, 2, blocks)
    write_proportional_derivative(work, "NONE", 0, 2, blocks, factor)
    param = ("[param]\nsymtype=NONE\nLambda=3\nNmax=1\nchain_file=chain.dat\n"
             "fdm=true\nT=0.05\nspecd=A_d_1-A_d_1\nreim=true\n" + EXACT_PARAMETERS)
    (work / "param").write_text(param + "adaptive_broadening=true\nresume=true\n")
    command = [args.nrg, "--checkpoint-dir", "saved"]
    energies = solve(work, command)
    assert (work / "spec_FDM_dens_A_d_1-A_d_1.h5").is_file()
    check_proportional_slopes(work, 1, energies, factor, False)
    output = (work / "dhdz-states.dat").read_bytes()
    solve(work, command, energies)
    assert (work / "dhdz-states.dat").read_bytes() == output
    derivative = (work / "dhdz.in").read_text()
    (work / "dhdz.in").write_text(derivative + "\n")
    solve(work, command, error="is incompatible with the current calculation")

    (work / "param").write_text(param + "adaptive_broadening=true\n")
    (work / "dhdz.in").write_text(derivative.replace("NRGLJUBLJANA-DHDZ 2", "NRGLJUBLJANA-DHDZ 1"))
    solve(work, [args.nrg], error="dhdz.in: expected 2")
    matrix_start = derivative.index("\nmatrix\n")
    (work / "dhdz.in").write_text(derivative[:matrix_start] + "\nmatrix\n")
    solve(work, [args.nrg], error="required T 0 or E 1 block is missing")
    (work / "dhdz.in").write_text(derivative)
    with (work / "chain.dat").open("a") as out:
        print("# changed chain input", file=out)
    solve(work, [args.nrg], error="derivative input does not match chain_file")

    work = directory / "interleaved-adaptive"
    work.mkdir()
    shutil.copyfile(args.fixtures / "conv_substeps_2ch_QS" / "data", work / "data")
    blocks = {("T", 1): np.diag([0.29, 0.26]), ("E", 2): np.diag([0.04, -0.08])}
    write_chain(work, 3, 2, blocks, complex_values=False)
    physical = {key: np.kron(block, np.eye(2)) for key, block in blocks.items()}
    write_proportional_derivative(work, "QS", 1, 2, physical, factor)
    param = ("[param]\nsymtype=QS\nLambda=3\nNinit=1\nNmax=2\nchain_file=chain.dat\n"
             "fdm=true\nT=0.05\nspecs=n_d-n_d\n" + EXACT_PARAMETERS)
    for interleaved in (False, True):
        (work / "param").write_text(param + f"adaptive_broadening=true\nsubsteps={str(interleaved).lower()}\n")
        energies = solve(work, [args.nrg])
        first = 2 if interleaved else 1
        assert int((work / "dhdz-states.dat").read_text().splitlines()[1].split()[0]) == first
        check_proportional_slopes(work, 2 * first, energies, factor, True)
        assert (work / "corr_FDM_dens_n_d-n_d.h5").is_file()
    derivative = (work / "dhdz.in").read_text().splitlines()
    row = derivative.index("matrix") + 1
    derivative[row] = derivative[row].rsplit(" ", 1)[0] + " 0.1"
    (work / "dhdz.in").write_text("\n".join(derivative) + "\n")
    solve(work, [args.nrg], error="complex derivative requires complex solver arithmetic")
    print("Paired, extended-seed and interleaved matrix derivatives, validation and checkpoint replay passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nrg", required=True, type=Path)
    parser.add_argument("--instantiate", required=True, type=Path)
    parser.add_argument("--fixtures", required=True, type=Path)
    parser.add_argument("--mpi", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    args.nrg = args.nrg.resolve()
    args.instantiate = args.instantiate.resolve()
    args.fixtures = args.fixtures.resolve()
    with tempfile.TemporaryDirectory(prefix="matrix-chain-check-") as name:
        directory = Path(name)
        orbital_checks(args, directory)
        mirror_checks(args, directory)
        symplectic_checks(args, directory)
        legacy_observables_check(args, directory)
        startup_checks(args, directory)
        interleaved_check(args, directory)
        adaptive_matrix_checks(args, directory)


if __name__ == "__main__":
    main()
