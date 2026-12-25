#!/usr/bin/env python3
"""Symmetry-breaking probes in a symmetry-preserving calculation, checked in the physical Fock basis."""

import argparse
from importlib.util import find_spec
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

from sp2k_boundary import crossover, fit, measure, read_flow
from validate_spin1_kondo import bath_correction, compare, dimension, fock_hamiltonians, move, run_command, run_solver
from validate_sp2k_impurity import parameters, TEMP


OPS = ("S_imp", "Q_imp", "X_imp", "Channel_imp", "Potential_0")
PAIRS = [(i, i) for i in range(len(OPS))] + [(1, 2)]


def exact(k, sites):
    """Resolve energy projectors, including all degeneracies and both orientations of each transition."""
    blocks = {sector: (basis, *np.linalg.eigh(h)) for sector, basis, h in
              fock_hamiltonians(k, sites, (0.4, 0.4, 0), 10, total_charge=True)}
    levels = np.sort(np.concatenate([e for _, e, _ in blocks.values()]))
    grid = levels[np.r_[True, np.diff(levels) > 1e-9]]
    weights = np.zeros((len(PAIRS)+1, len(grid), len(grid)))
    for (q, sz), (basis, e, u) in blocks.items():
        rows = {state: i for i, state in enumerate(basis)}
        out, ep, up = blocks.get((q+2, sz), ([], np.empty(0), np.empty((0, 0))))
        target = {state: i for i, state in enumerate(out)}
        spin, quad, exchange, channel, potential = np.zeros((5, len(e), len(e)))
        pair = np.zeros((len(ep), len(e)))
        for col, (f, m) in enumerate(basis):
            spin[col, col] = m
            quad[col, col] = m*m-2/3
            potential[col, col] = ((f & ((1 << (2*k))-1)).bit_count()-k)/(2*np.sqrt(k))
            for i in range(k):
                sign = ((i == 0)-(i == 1))/np.sqrt(2)
                z = m*((f >> (2*i) & 1)-(f >> (2*i+1) & 1))/2
                exchange[col, col] += 2*z/3
                channel[col, col] += sign*z
                change = move(f, 2*i+1, 2*i)
                if m < 1 and change:
                    row = rows[change[0], m+1]
                    flip = change[1]/np.sqrt(2)
                    exchange[row, col] = exchange[col, row] = -flip/3
                    channel[row, col] = channel[col, row] = sign*flip
            # S.sigma i sigma_y = [[-S^-, Sz], [Sz, S^+]].
            for a, b, value in [(0, 0, -np.sqrt(2)), (0, 1, m), (1, 0, m), (1, 1, np.sqrt(2))]:
                mp = m-1+a+b
                if abs(mp) > 1 or f & ((1 << a) | (1 << (2+b))):
                    continue
                state = f | (1 << a) | (1 << (2+b))
                between = ((1 << (2+b)) - (1 << (a+1))) & f
                pair[target[state, mp], col] = (-1)**between.bit_count()*value/2
        matrices = [u.T @ op @ u for op in (spin, quad, exchange, channel, potential)]
        ix = np.searchsorted(grid, e-1e-9)
        iy = np.searchsorted(grid, ep-1e-9)
        for w, (a, b) in zip(weights[:-1], PAIRS):
            np.add.at(w, np.ix_(ix, ix), matrices[a]*matrices[b])
        np.add.at(weights[-1], np.ix_(iy, ix), (up.T @ pair @ u)**2)
    compare(weights[3], weights[-1], "channel anisotropy vs composite pairing", 2e-11)
    print(f"k={k}, sites={sites}: max channel/pair weight difference {np.max(abs(weights[3]-weights[-1])):.3g}")
    compare(weights[:5].sum(axis=(1, 2))/len(levels), [2/3, 2/9, k/18, 1/4, 1/8], "infinite-T sum rules", 1e-12)
    delta = grid[:, None]-grid
    p = np.exp(-(grid-grid.min())/TEMP)/np.exp(-(levels-levels.min())/TEMP).sum()
    mats = []
    for n in range(4):
        iw = 2j*np.pi*n*TEMP
        kernel = np.divide(p-p[:, None], iw-delta, out=np.zeros_like(delta, dtype=complex), where=iw != delta)
        if not n:
            np.fill_diagonal(kernel, -p/TEMP)
        mats.append((weights[:-1]*kernel).sum(axis=(1, 2)))
    return grid, weights[:-1], np.array(mats).T


def check_seed(work, spectrum, grid, reference):
    # Read the reduced HDF5 output independently of the solver's spectral sum.
    sectors = {}
    for energy, labels in spectrum:
        key = "_".join(map(str, labels))
        sectors.setdefault(key, []).append(np.searchsorted(grid, energy-1e-9))
    file = work / "raw.h5"
    listing = subprocess.check_output(["h5dump", "-n", file], text=True)
    paths = re.findall(r"dataset\s+(/0/(?:t|quint|tensor)/\w+/(?:\d+/)?[\d_]+/[\d_]+/matrix)\s", listing)
    assert paths
    cmd = ["h5dump", "-y", "-m", "%.17g"]
    for path in paths:
        cmd.extend(["-d", path])
    data = subprocess.check_output([*cmd, file], text=True)
    matrices = {}
    for path, block in zip(paths, re.findall(r"DATA\s*\{([^}]+)\}", data), strict=True):
        _, _, family, name, *copy, bra, ket, _ = path.split("/")
        if family == "tensor":
            assert copy and name in OPS[3:]
        key = (bra, ket, *copy)
        values = np.fromstring(block.replace(",", " "), sep=" ")
        matrices.setdefault(key, {})[name] = values.reshape(len(sectors[bra]), len(sectors[ket]))
    weights = np.zeros_like(reference)
    k = len(spectrum[0][1])-1
    dims = [3, 5, 5, (k-1)*(2*k+1), k*(2*k+1)]
    for (bra, ket, *_), ops in matrices.items():
        spin, *labels = map(int, bra.split("_"))
        for w, (a, b) in zip(weights, PAIRS):
            if OPS[a] in ops and OPS[b] in ops:
                product = spin*dimension(tuple(labels))/dims[a]*ops[OPS[a]]*ops[OPS[b]]
                np.add.at(w, np.ix_(sectors[bra], sectors[ket]), product)
    for w, expected, (a, b) in zip(weights, reference, PAIRS):
        compare(w, expected, f"k={k}: {OPS[a]}-{OPS[b]} seed", 3e-11)


def check_analysis():
    # Rotate two degenerate multiplets between shells. Two orthogonal outer
    # copies contribute incoherently, but the mixed response retains its phase.
    projector = ("1_1_1", 0, 2)
    labels = dict.fromkeys(("A", "B"), ("tensor", 0, 1, (2, 0)))
    flow = []
    for n in range(1, 13):
        scale = 2.**(-n)
        c, s = np.cos(n), np.sin(n)
        u = np.array([[c, 1j*s], [1j*s, c]])
        amplitude = (1+n%2)*scale**0.6
        a = {(projector, projector, i): amplitude*u.conj().T @ m @ u
             for i, m in enumerate((np.diag([1., -1.]), np.array([[0., 1j], [-1j, 0.]])))}
        b = {key: (2-1j)*m for key, m in a.items()}
        shell = measure(n, scale, {projector: 0.}, {"A": a, "B": b}, labels)
        assert shell.states == 32
        compare(shell.gram["A", "B"], (2-1j)*amplitude**2/8, "complex overlap", 1e-14)
        flow.append(shell)
    for parity in (0, 1):
        (x, log_a, _), _, transitions = fit(flow, "A", parity, 12)
        compare([x, np.exp(log_a), transitions[projector, projector][0]],
                [0.6, (1+parity)/np.sqrt(8), 0.6], "projector scaling", 1e-13)
    compare(crossover(0.5, np.log(3.), -0.02), 0.06**2, "crossover", 1e-15)


def check_limits(args, root):
    work = root / "limits"
    work.mkdir()
    settings = "ops=Channel_imp X_imp\nspect=Channel_imp-Channel_imp X_imp-X_imp\n[extra]\nchannels=2\nspin=0\njz=0.4"
    param = parameters("SP2KSU2", settings)
    (work / "param").write_text(param)
    command = [args.instantiate, "--sp2k-kondo"]
    run_command(command, work, "init.log")
    run_solver(args.nrg, work, 2)
    for name in ("X_imp", "Channel_imp"):
        data = np.loadtxt(work / f"spin_FTmats_dens_{name}-{name}.dat")
        compare(data[:, 1]+1j*data[:, 2], np.zeros(4), f"spin zero: {name}", 1e-14)
    (work / "param").write_text(param.replace("channels=2", "channels=1"))
    result = subprocess.run(command, cwd=work, capture_output=True, text=True)
    assert result.returncode and "at least two channels" in result.stderr


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--instantiate", type=Path, required=True)
    parser.add_argument("--nrg", type=Path, required=True)
    args = parser.parse_args()
    check_analysis()
    with tempfile.TemporaryDirectory() as tmp:
        check_limits(args, Path(tmp))
        for k in (2, 5):
            grid, weights, _ = exact(k, 1)
            work = Path(tmp) / str(k)
            work.mkdir()
            settings = "ops="+" ".join(OPS)+"\nh5raw=true\nh5all=true\nh5ops=true\n"
            if k == 2:
                settings += "spect="+" ".join(f"{OPS[a]}-{OPS[b]}" for a, b in PAIRS)+"\n"
            settings += f"[extra]\nchannels={k}\nspin=1\njz={0.4/bath_correction(10)}"
            param = parameters("SP2KSU2", settings)
            (work / "param").write_text(param if k == 2 else param.replace("keep=10000", "keep=20"))
            run_command([args.instantiate, "--sp2k-kondo"], work, "init.log")
            flow, _, kept = run_solver(args.nrg, work, 2)
            check_seed(work, flow[0], grid, weights)
            if k == 2:
                assert kept == [768]
                energies, full, mats = exact(k, 2)
                if find_spec("h5py"):
                    shell, = read_flow(work / "raw.h5", OPS, emax=100.)
                    assert shell.states == kept[0]
                    index = {p: np.searchsorted(energies, energies[0]+e*shell.scale-1e-9) for p, e in shell.levels.items()}
                    for op, expected in zip(OPS, full):
                        actual = np.zeros_like(expected)
                        for (bra, ket), value in shell.weights[op].items():
                            actual[index[bra], index[ket]] += value
                        compare(actual, expected, f"two-site projector weights: {op}", 3e-11)
                    for (a, b), w in zip(PAIRS, full):
                        compare(shell.gram[OPS[a], OPS[b]], w.sum()/shell.states, "full-shell trace", 2e-12)
                for (a, b), expected in zip(PAIRS, mats):
                    name = f"{OPS[a]}-{OPS[b]}"
                    data = np.loadtxt(work / f"spin_FTmats_dens_{name}.dat")
                    compare(data[:, 1]+1j*data[:, 2], expected, name, 2e-10)


if __name__ == "__main__":
    main()
