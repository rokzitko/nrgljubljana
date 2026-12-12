#!/usr/bin/env python3
"""Fit boundary-operator matrix elements from an SP2KSU2 raw.h5 file."""

import argparse
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import numpy as np

from validate_spin1_kondo import dimension


@dataclass
class Shell:
    n: int
    scale: float
    levels: dict
    states: int
    weights: dict
    gram: dict


def multiplicity(sector):
    spin, *dynkin = map(int, sector.split("_"))
    return spin*dimension(tuple(dynkin))


def descriptor(shell, name, k):
    """Return family, doubled rank, parity and orthogonal coordinates."""
    for family, spin in (("t", 2), ("quint", 4), ("d", 1), ("s", 0)):
        if f"{family}/{name}" in shell:
            return family, spin, -1 if family == "d" else 1, (int(family == "d"),)+(0,)*(k-1)
    if f"tensor/{name}/labels" not in shell:
        raise ValueError(f"{shell.name}: missing operator {name}; check ops, h5all and h5ops")
    spin, parity, *mu = map(int, shell[f"tensor/{name}/labels"][()])
    return "tensor", spin, parity, tuple(mu[:k])


def projectors(shell, scale, emax):
    """Group degenerate rows within each invariant, in order of excitation energy."""
    levels = {}
    for sector, eig in shell["eigen"].items():
        kept = int(eig["nrkept"][0])
        energy = eig["absenergy_zero"][:]/scale
        if not len(energy) or kept > len(energy) or not np.isfinite(energy).all() or np.any(np.diff(energy) < -1e-9):
            raise ValueError(f"{eig.name}: invalid energy order")
        if energy[0] > emax:
            continue
        # A projector is labelled by irrep and the half-open interval of
        # repeated levels it contains. Never select only part of a cluster.
        bounds = np.r_[0, np.flatnonzero(np.diff(energy) > 1e-9)+1, len(energy)]
        for i, j in zip(bounds, bounds[1:]):
            if energy[i] > emax:
                break
            if j > kept:
                raise ValueError(f"{eig.name}: requested energy window reaches discarded states")
            levels[sector, int(i), int(j)] = energy[i]
    if not levels:
        raise ValueError(f"{shell.name}: empty low-energy subspace")
    return levels


def blocks(shell, name, desc, levels):
    family, spin, _, w = desc
    dynkin = tuple(a-b for a, b in zip(w, (*w[1:], 0)))
    dim = (spin+1)*dimension(dynkin)
    group = shell[f"{family}/{name}"]
    copies = [(int(c), group[c]) for c in group if c != "labels"] if family == "tensor" else [(0, group)]
    sectors = {key[0] for key in levels}
    selections = {s: [key for key in levels if key[0] == s] for s in sectors}
    result = {}
    for copy, data in copies:
        for bra in sorted(sectors.intersection(data)):
            factor = np.sqrt(multiplicity(bra)/dim)
            for ket in sorted(sectors.intersection(data[bra])):
                block = data[bra][ket]
                m = block["matrix"][()]
                if "matrix-imag" in block:
                    m = m+1j*block["matrix-imag"][()]
                if not np.isfinite(m).all() or m.shape[0] < selections[bra][-1][2] or m.shape[1] < selections[ket][-1][2]:
                    raise ValueError(f"{block.name}: incomplete operator matrix")
                for a in selections[bra]:
                    for b in selections[ket]:
                        result[a, b, copy] = factor*m[a[1]:a[2], b[1]:b[2]]
    return result


def measure(n, scale, levels, matrices, labels):
    states = sum(multiplicity(s)*(j-i) for s, i, j in levels)
    weights, gram = {}, {}
    for name, blocks_ in matrices.items():
        w = {}
        for (a, b, _), m in blocks_.items():
            w[a, b] = w.get((a, b), 0.)+np.vdot(m, m).real
        weights[name] = w
        gram[name, name] = sum(w.values())/states
    for a, b in combinations(matrices, 2):
        if labels[a][1:] == labels[b][1:]:
            x, y = matrices[a], matrices[b]
            gram[a, b] = sum(np.vdot(x[key], y[key]) for key in sorted(x.keys() & y.keys()))/states
    return Shell(n, scale, levels, states, weights, gram)


def read_flow(path, names, emax=1.9):
    """Use physical shell scales and retained projectors, also for strategy=all."""
    import h5py

    if not np.isfinite(emax) or emax <= 0 or len(names) != len(set(names)) or not names:
        raise ValueError("Expected distinct operator names and a positive energy window")
    result = []
    with h5py.File(path) as f:
        if (f["params/symtype"][0] != b"SP2KSU2" or f["params/Ninit"][0] != 0
                or not all(f[f"params/{key}"][0] for key in ("h5all", "h5ops"))):
            raise ValueError("Require SP2KSU2 with Ninit=0, h5raw=true, h5all=true and h5ops=true")
        k = int(f["params/channels"][0])
        labels = {name: descriptor(f["0"], name, k) for name in names}
        for n in range(1, int(f["params/Nmax"][0])+1):
            shell = f[str(n)]
            scale = float(f[f"stats/{n}/energyscale"][0])
            if not np.isfinite(scale) or scale <= 0 or (result and scale >= result[-1].scale):
                raise ValueError(f"{shell.name}: inconsistent Wilson scale")
            levels = projectors(shell, scale, emax)
            matrices = {}
            for name in names:
                if descriptor(shell, name, k) != labels[name]:
                    raise ValueError(f"{shell.name}: changed tensor labels for {name}")
                matrices[name] = blocks(shell, name, labels[name], levels)
            result.append(measure(n, scale, levels, matrices, labels))
    return result


def slope(shells, values):
    """Free log-log fit: x, log amplitude at unit energy, maximum log residual."""
    d = np.log([s.scale for s in shells])
    if len(d) < 3 or not np.isfinite(values).all() or min(values) <= 0:
        raise ValueError("Need at least three nonzero, finite same-parity measurements")
    y = np.log(values)
    x, intercept = np.polyfit(d, y, 1)
    return x, intercept, max(abs(y-x*d-intercept))


def fit(flow, name, parity, window):
    shells = [s for s in flow[-window:] if s.n % 2 == parity]
    if len(shells) < 3 or any(s.levels.keys() != shells[0].levels.keys() for s in shells):
        raise ValueError(f"{name}, parity {parity}: insufficient shells or changing low-energy projectors")
    overall = slope(shells, [np.sqrt(s.gram[name, name]) for s in shells])
    drift = max(abs(s.levels[key]-shells[-1].levels[key]) for s in shells for key in s.levels)
    transitions = {}
    for pair in shells[-1].weights[name]:
        w = [s.weights[name].get(pair, 0.) for s in shells]
        # Ignore transitions carrying less than 1% of the projected norm
        # squared on any shell, including roundoff in forbidden transitions.
        if all(v > 0.01*s.states*s.gram[name, name] for v, s in zip(w, shells)):
            transitions[pair] = slope(shells, np.sqrt(w))
    return overall, drift, transitions


def crossover(x, log_amplitude, coupling, threshold=1.):
    """Energy where |g| times the projected matrix element reaches threshold times the shell scale."""
    if not 0 <= x < 1 or coupling == 0 or threshold <= 0 or not np.isfinite([x, log_amplitude, coupling, threshold]).all():
        raise ValueError("A linear crossover estimate needs a relevant field and nonzero coupling")
    return np.exp((np.log(abs(coupling)/threshold)+log_amplitude)/(1-x))


def matched_crossover(shells, fit_result, dimension, coupling):
    """Match the specified scaling dimension to the free fit at the geometric mean scale."""
    x, log_a, _ = fit_result
    ref = np.mean([np.log(s.scale) for s in shells])
    return np.exp(ref), crossover(dimension, log_a+(x-dimension)*ref, coupling)


def projector_name(key):
    return f"{key[0]}:{key[1]}-{key[2]}"


def analyze(flow, names, window, directory):
    if window < 6 or window > len(flow) or window % 2:
        raise ValueError("Choose an even fit window of at least six available iterations")
    directory.mkdir(exist_ok=True, parents=True)
    with ((directory/"flow.tsv").open("w") as out, (directory/"mixing.tsv").open("w") as mixed,
          (directory/"transitions.tsv").open("w") as pairs):
        print("N\tD\tstates\toperator\trms\tx_eff", file=out)
        print("N\tA\tB\tRe_G\tIm_G\tRe_overlap\tIm_overlap\tRe_B_over_A\tIm_B_over_A", file=mixed)
        print("N\toperator\tbra\tket\tE_bra\tE_ket\tweight", file=pairs)
        for i, s in enumerate(flow):
            for name, weights in s.weights.items():
                for (bra, ket), weight in sorted(weights.items()):
                    print(s.n, name, projector_name(bra), projector_name(ket), s.levels[bra], s.levels[ket], weight, sep="\t", file=pairs)
            for (a, b), v in s.gram.items():
                if a != b:
                    norm = np.sqrt(s.gram[a, a])*np.sqrt(s.gram[b, b])
                    r = v/norm if norm else complex(np.nan, np.nan)
                    ratio = v/s.gram[a, a] if s.gram[a, a] else complex(np.nan, np.nan)
                    print(s.n, a, b, v.real, v.imag, r.real, r.imag, ratio.real, ratio.imag, sep="\t", file=mixed)
                    continue
                x = np.nan
                if i >= 2 and flow[i-2].levels.keys() == s.levels.keys():
                    old = flow[i-2]
                    if min(v, old.gram[a, a]) > 0:
                        x = np.log(v/old.gram[a, a])/(2*np.log(s.scale/old.scale))
                print(s.n, s.scale, s.states, a, np.sqrt(v), x, sep="\t", file=out)
    results = {}
    with (directory/"fits.tsv").open("w") as out:
        print("operator\tparity\tbra\tket\tx\tamplitude\tmax_log_residual\tmax_level_drift", file=out)
        for name in names:
            for parity in (0, 1):
                overall, drift, transitions = fit(flow, name, parity, window)
                results[name, parity] = overall, drift, transitions
                x, log_a, error = overall
                print(name, parity, "rms", "rms", x, np.exp(log_a), error, drift, sep="\t", file=out)
                for (a, b), (x, log_a, error) in sorted(transitions.items()):
                    print(name, parity, projector_name(a), projector_name(b), x, np.exp(log_a), error, drift, sep="\t", file=out)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("operators", nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--emax", type=float, default=1.9, help="upper excitation energy in shell units")
    parser.add_argument("--window", type=int, default=16, help="last N iterations in fit, split by parity")
    parser.add_argument("--coupling", type=float, help="estimate crossover for a single relevant probe, in physical energy units")
    parser.add_argument("--dimension", type=float, help="known relevant x for the crossover estimate; the free fit is always reported")
    args = parser.parse_args()
    if args.coupling is not None or args.dimension is not None:
        if (len(args.operators) != 1 or args.coupling is None or not np.isfinite(args.coupling) or args.coupling == 0
                or args.dimension is None or not 0 <= args.dimension < 1):
            parser.error("specify one operator, a finite nonzero --coupling and a relevant --dimension in [0,1)")
    flow = read_flow(args.raw, args.operators, args.emax)
    for (name, p), ((x, log_a, error), drift, _) in analyze(flow, args.operators, args.window, args.out).items():
        line = f"{name} parity={p} x={x:.7g} rms amplitude={np.exp(log_a):.6g} log residual={error:.3g} level drift={drift:.3g}"
        if args.coupling is not None:
            shells = [s for s in flow[-args.window:] if s.n % 2 == p]
            ref, scale = matched_crossover(shells, (x, log_a, error), args.dimension, args.coupling)
            line += f" D_ref={ref:.6g} T*={scale:.6g}"
        print(line)


if __name__ == "__main__":
    main()
