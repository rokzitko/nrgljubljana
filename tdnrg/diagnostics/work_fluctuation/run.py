#!/usr/bin/env python3
"""Crooks and Jarzynski for a pair of truncated Anderson chains at the same temperature.

Usage: python3 run.py [BINDIR] [JOBS]   (nrg and nrginit++ from BINDIR or PATH)
Use the FDM free energies, independently of the work distributions. The reverse quench has its own
thermal initial state. All calculations have z=1: the fluctuation relations apply separately to each chain.
"""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "tdnrg"))
from quench import QuenchSetup, free_energy_change, run_one  # noqa: E402
from tdnrgavg import read_work  # noqa: E402

INITIAL = dict(eps=-0.17, U=0.7, Gamma=0.08)
FINAL = dict(eps=0.05, U=0.3, Gamma=0.08)
TEMPERATURES = (0.01, 0.02, 0.05, 0.1, 0.25)
BINS = (10, 100, 1000, 100000)
EDGES = np.arange(-61, 72, 2) / 100  # common work intervals for the Crooks comparison


def calculate(bindir, T, bins, reverse):
    param = dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0,
                 discretization="Z", Lambda=3.0, Nmax=6, tri="old", keep=30, keepenergy=-1, keepmin=0, T=T)
    initial, final = (FINAL, INITIAL) if reverse else (INITIAL, FINAL)
    setup = QuenchSetup(param, initial, final, extra_final=dict(tdnrg_work="true", tdnrg_bins=bins, tdnrg_tmax=10))
    name = "reverse" if reverse else "forward"
    d = run_one(HERE / f"run_T{T:g}/{name}_{bins}", setup, bindir)
    return read_work(Path(d) / "tdnrg_work.bin"), free_energy_change(d)


def masses(w, p):
    # Accumulate directly (no subtraction of nearly equal cumulative probabilities). Include both overflow intervals.
    return np.bincount(np.searchsorted(EDGES, w, side="right"), weights=p, minlength=len(EDGES) + 1)


def analyze(forward, reverse, T):
    (wr, pr), df_rev = reverse
    r = masses(-wr, pr)
    if any(abs(df + df_rev) > 1e-12 for _, df in forward):
        raise ValueError("forward and reverse FDM free energies disagree")
    # Form p exp((Delta F - W)/T) without overflowing the exponential separately.
    tilted = [np.exp(np.log(p) + (df - w) / T) for (w, p), df in forward]
    errors = [abs(q.sum() - 1) for q in tilted]
    # The last (finest) resolution is used for Crooks and the tail diagnostic.
    (w, p), df = forward[-1]
    q = tilted[-1]
    f = masses(w, p)
    crooks = np.abs(masses(w, q) - r).sum()
    return df, f, r, crooks, errors, p[w < 0].sum(), q[w < 0].sum()


def main():
    bindir = str(Path(sys.argv[1]).resolve()) if len(sys.argv) > 1 else None
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    results = {}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for T in TEMPERATURES:
            forward = [pool.submit(calculate, bindir, T, n, False) for n in BINS]
            reverse = pool.submit(calculate, bindir, T, BINS[-1], True)
            results[T] = analyze([task.result() for task in forward], reverse.result(), T)
            print(f"T={T:g}: forward and reverse done", flush=True)

    with open(HERE / "summary.dat", "w") as out:
        out.write("# SIAM (eps,U)=(-0.17,0.7) -> (0.05,0.3) Gamma=0.08 Lambda=3 z=1 Nmax=6 keep=30\n")
        out.write("# J=sum p exp((Delta_F-W)/T); Crooks_L1 and negative-work contributions use the finest bins\n")
        out.write("# T Delta_F Pr(W<0) J(W<0) Crooks_L1 " + " ".join(f"|J-1|_{b}" for b in BINS) + "\n")
        for T, (df, f, r, err, errors, prob, tail) in results.items():
            out.write(f"{T:g} {df:.9g} {prob:.6e} {tail:.6e} {err:.4e} " + " ".join(f"{e:.4e}" for e in errors) + "\n")
    print((HERE / "summary.dat").read_text())

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(10.8, 3.5), constrained_layout=True)
    mid = (EDGES[1:] + EDGES[:-1]) / 2
    colors = ("#2a7ab0", "#d1495b", "#3b9e5a", "#8e5ba8", "#cf810f")
    for (T, (df, f, r, err, errors, prob, tail)), color in zip(results.items(), colors):
        if T in (0.05, 0.25):
            mask = (f[1:-1] > 0) & (r[1:-1] > 0)
            ratio = np.log(f[1:-1][mask]) - np.log(r[1:-1][mask])
            a.plot(mid, (mid - df) / T, color=color, lw=1.2)
            a.plot(mid[mask], ratio, "o", ms=3, mfc="white", color=color, label=f"$T={T:g}$")
        b.loglog(BINS, errors, "o-", color=color, ms=3.5, lw=1.2, label=f"${T:g}$")
    a.set(xlabel=r"$W/D$", ylabel=r"$\ln[P_F(B)/P_R(-B)]$", title="Crooks relation")
    a.legend(frameon=False, fontsize=8)
    b.set(xlabel="Bins per decade", ylabel=r"$|J-1|$", title="Jarzynski error")
    b.legend(title=r"$T/D$", frameon=False, fontsize=8, title_fontsize=9, ncol=2)
    c.loglog(TEMPERATURES, [x[-2] for x in results.values()], "o-", color=colors[0], label=r"$\mathrm{Pr}_F(W<0)$")
    c.loglog(TEMPERATURES, [x[-1] for x in results.values()], "s-", color=colors[1], label=r"$J(W<0)$")
    c.set(xlabel=r"$T/D$", ylabel="Contribution", title="Negative work")
    c.legend(frameon=False, fontsize=9)
    fig.savefig(HERE / "figure.png", dpi=150)
    shutil.copy(HERE / "figure.png", REPO / "docs/docs/images/tdnrg/work_fluctuation.png")


if __name__ == "__main__":
    main()
