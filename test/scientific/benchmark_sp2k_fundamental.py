#!/usr/bin/env python3
"""Compare fundamental Kondo spectra with single fusion and, for Sp(4) and Sp(6), Lotem et al., Fig. 7."""

import argparse
import math
from pathlib import Path
import time

import numpy as np

from benchmark_sp2k import BETA, KEEP, WINDOW, free_entropy
from validate_spin1_kondo import bath_correction, dimension, run_command, shell_scale


# Figure 7(b,c), https://arxiv.org/html/2407.12093v3/Fig7_NRG_Appendix.svg,
# leftmost black spectra. SVG coordinates increase downwards; the lines
# are 2 units thick. Odd/even counts bath sites, including site 0.
FIGURE_Y = {
    (2, "odd"): (504.449, 497.031, 472.926, 463.652),
    (2, "even"): (593.699, 586.281, 562.176, 552.902),
    (3, "odd"): (281, 274.766, 268.898, 250.199, 243.602, 236.633),
    (3, "even"): (370.25, 357.785, 332.852, 332.117),
}


def primary_levels(k, odd):
    """Single fusion with omega_1 in the Sp sector of the free towers."""
    levels = []
    for a in range(k+1):
        i = k-a if odd else a  # doubled charge isospin
        for b in (a-1, a+1):
            if 0 <= b <= k:
                dynkin = tuple(int(j == b) for j in range(1, k+1))
                h = (b*(2*k+2-b) + i*(i+2))/(4*(k+2))
                levels.append((h, (i+1, *dynkin)))
    return sorted(levels)


def parameters(k, last, lam, cutoff, bath):
    diag = "dsyev" if bath else "dsyevd"
    if k == 5 or (bath and k == 3 and cutoff <= 0):
        # All eigenvalues enter the entropy; only a subset of eigenvectors is needed for the next shell.
        diag = "dsyevr\ndiagratio=0.05"
    return f"""[param]
symtype=SP2KSU2
band=flat
bandrescale=1
Lambda={lam}
z=1
discretization=Y
Nmax={last}
calc0=true
betabar={BETA}
keep={KEEP}
keepenergy={cutoff}
fixeps=1e-10
diag={diag}
width_td=26
prec_td=17
dumpgroups=false
dumpannotated=20
dumpprecision=17
[extra]
channels={k}
jsp={0.4/bath_correction(lam)}
"""


def calculate(args, k, bath, *, existing=False):
    work = args.work_root / f"k{k}" / ("bath" if bath else "impurity")
    param = parameters(k, args.last, args.lam, args.cutoff, bath)
    if not (args.analyze or existing):
        work.mkdir(parents=True)
        (work/"param").write_text(param)
        start = time.monotonic()
        command = [args.build/"tools/instantiate", "--sp2k-fundamental-kondo"]
        run_command(command + (["--bath-only"] if bath else []), work, "init.log")
        run_command([args.build/"c++/nrg"], work, "run.log")
        print(f"{work.name}, k={k}: {time.monotonic()-start:.1f} s", flush=True)
    return work, read_entropy(args, work, param)


def read_entropy(args, work, param):
    if (work/"param").read_text() != param or not (work/"DONE").is_file() or "WARNING:" in (work/"run.log").read_text():
        raise ValueError(f"{work}: inputs, completion marker or solver warnings")
    header, = [line.split()[1:] for line in (work/"td").read_text().splitlines() if line.split()[:2] == ["#", "T"]]
    td = np.loadtxt(work/"td")
    if td.shape != (args.last+1,len(header)) or not np.isfinite(td).all():
        raise ValueError(f"{work}: invalid thermodynamics")
    expected = [shell_scale(n, args.lam)/BETA for n in range(args.last+1)]
    np.testing.assert_allclose(td[:, 0], expected, atol=0, rtol=2e-13)
    return td[:, header.index("S")]


def primary_energies(work, n, block, expected):
    rows = block.splitlines()[:len(expected)]
    levels = {tuple(map(int, labels)): float(e) for e, *labels in map(str.split, rows)}
    if levels.keys() != set(expected):
        raise ValueError(f"{work}, shell {n}: unexpected lowest multiplets; check approach to fixed point")
    energies = list(levels.values())
    if not np.isfinite(energies).all() or energies[1] <= energies[0] or energies != sorted(energies):
        raise ValueError(f"{work}, shell {n}: invalid primary energies")
    return levels


def analyze(args, k, work, full, bath):
    target = math.log(2*math.cos(math.pi/(k+2)))
    imp = full-bath
    with (work.parent/"entropy.tsv").open("w") as out:
        print("shell\tT\tS_full\tS_bath\tS_imp\tS_free_exact", file=out)
        for n, value in enumerate(imp):
            t = shell_scale(n, args.lam)/BETA
            print(n, t, full[n], bath[n], value, free_entropy(k, args.lam, n, t), sep="\t", file=out)
    plateau = imp[-WINDOW:].mean()
    drift = plateau-imp[-2*WINDOW:-WINDOW].mean()
    print(f"k={k}: S_imp={plateau:.8f}, CFT={target:.8f}, last-window drift={drift:+.3g}")
    shells = (work/"annotated.dat").read_text().strip().split("\n\n")
    if len(shells) != args.last+1:
        raise ValueError("Incomplete annotated flow")
    with (work.parent/"levels.tsv").open("w") as out:
        print("shell\tsites\t2I+1\tSp_Dynkin\tdegeneracy\tE_shell\tgap_ratio\tCFT_ratio\tFig7_ratio\tFig7_offset_svg", file=out)
        for n in range(len(shells)-WINDOW, len(shells)):
            odd = (n+1)%2
            parity = "odd" if odd else "even"
            y = np.array(FIGURE_Y.get((k, parity), ()))
            primary = primary_levels(k, odd)
            h0, h1 = primary[0][0], primary[1][0]
            if y.size:
                primary = primary[:len(y)]
            else:
                # The first conformal descendant lies one unit above the ground primary.
                primary = [(h, labels) for h, labels in primary if h < h0+1]
            reference = {labels: (h-h0)/(h1-h0) for h, labels in primary}
            levels = primary_energies(work, n, shells[n], reference)
            sectors = list(levels)
            energies = np.array(list(levels.values()))
            gaps = energies-energies[0]
            ratios = gaps/gaps[1]
            summary = f"{parity} bath sites: ratios={ratios.round(4)}"
            figure_columns = [("", "")] * len(primary)
            if y.size:
                figure = (y[0]-y)/(y[0]-y[1])
                # Fix the ground position and fit only the vertical energy scale.
                scale = np.dot(gaps, y[0]-y)/np.dot(gaps, gaps)
                offset = y[0]-scale*gaps-y
                figure_columns = list(zip(figure, offset))
                summary += f", Fig. 7={figure.round(4)}, max line-center offset={abs(offset).max():.3f} SVG units"
            for idx, (ss, *labels) in enumerate(sectors):
                mult = ss*dimension(tuple(labels))
                print(n, n+1, ss, ",".join(map(str, labels)), mult, energies[idx], ratios[idx],
                      reference[sectors[idx]], *figure_columns[idx], sep="\t", file=out)
            if n >= len(shells)-2:
                print(summary)


def compare_spin(args, k, work, full, bath):
    """Compare two independently initialized impurities on the same Wilson shells."""
    spin = work.with_name("spin-half")
    chain = (work/"param").read_text().split("[extra]", 1)[0]
    param = chain + f"[extra]\nchannels={k}\nspin=1/2\njz={0.4/bath_correction(args.lam)}\n"
    if not args.analyze:
        spin.mkdir()
        (spin/"param").write_text(param)
        run_command([args.build/"tools/instantiate", "--sp2k-kondo"], spin, "init.log")
        run_command([args.build/"c++/nrg"], spin, "run.log")
    spin_entropy = read_entropy(args, spin, param)
    shells = [(directory/"annotated.dat").read_text().strip().split("\n\n") for directory in (work, spin)]
    if any(len(flow) != args.last+1 for flow in shells):
        raise ValueError(f"k={k}: incomplete annotated flow")

    rows = []
    for n in range(args.last+1-WINDOW, args.last+1):
        primary = primary_levels(k, (n+1)%2)
        expected = {sector for h, sector in primary if h < primary[0][0]+1}
        gaps = []
        for flow, directory in zip(shells, (work, spin)):
            levels = primary_energies(directory, n, flow[n], expected)
            ground = min(levels.values())
            gaps.append({sector: e-ground for sector, e in levels.items()})
        for sector in sorted(expected):
            sym_gap, spin_gap = (g[sector] for g in gaps)
            rows.append((n, n+1, sector[0], ",".join(map(str, sector[1:])),
                         sector[0]*dimension(sector[1:]), sym_gap, spin_gap, sym_gap-spin_gap))
    with (work.parent/"spin-comparison.tsv").open("w") as out:
        print("shell\tsites\tSU2_dim\tSp_Dynkin\tdegeneracy\tgap_fundamental\tgap_spin_half\tdifference", file=out)
        for row in rows:
            print(*row, sep="\t", file=out)
    print(f"k={k}: S_fund={(full-bath)[-WINDOW:].mean():.8f}, S_spin={(spin_entropy-bath)[-WINDOW:].mean():.8f}, "
          f"max final-window gap difference={max(abs(row[-1]) for row in rows):.4g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, type=Path)
    parser.add_argument("--work-root", required=True, type=Path)
    parser.add_argument("--rank", nargs="+", type=int, choices=(2, 3, 4, 5), default=[2, 3])
    parser.add_argument("--last", type=int, default=63)
    parser.add_argument("--lambda", dest="lam", type=float, default=4.)
    parser.add_argument("--cutoff", type=float, default=-1., help="keepenergy, default: 2000 multiplets without an energy cutoff")
    parser.add_argument("--analyze", action="store_true", help="regenerate tables from matching existing runs")
    parser.add_argument("--spin-control", action="store_true",
                        help="compare a conventional spin-1/2 run with a completed fundamental benchmark in --work-root")
    args = parser.parse_args()
    if args.last+1 < 2*WINDOW:
        parser.error("need at least two entropy windows")
    args.build = args.build.resolve()
    for k in args.rank:
        work, full = calculate(args, k, False, existing=args.spin_control)
        _, bath = calculate(args, k, True, existing=args.spin_control)
        if args.spin_control:
            compare_spin(args, k, work, full, bath)
        else:
            analyze(args, k, work, full, bath)
