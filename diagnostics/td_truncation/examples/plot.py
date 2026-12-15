#!/usr/bin/env python3
"""Figure and summary table for the td truncation estimate: python3 plot.py [01_keepenergy_sweep]

Compares the estimates dS, dC of td_truncation.dat with the actual single-shell errors of S and C in td, taken as the
difference from the run with the largest keepenergy (ek12).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
TEXT2 = "#666666"


def td(d):
    a = np.loadtxt(d / "td", comments="#")
    return a[:, 0], a[:, -1], a[:, -3]  # T, S, C


def est(d):
    a = np.loadtxt(d / "td_truncation.dat", comments="#")
    return a[:, 4], a[:, 5], a[:, 6]  # w, dS, dC


def eps_D(d):
    for l in (d / "discarded_weight.dat").read_text().splitlines():
        if l.startswith("# eps_D(chi)="):
            return float(l.split("=")[1].split()[0])


def case01(case):
    runs = [l.split()[0] for l in (case / "runs").read_text().splitlines() if l.strip()]
    ref = case / runs[-1]
    T, Sref, Cref = td(ref)
    rows = []
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4))
    for i, name in enumerate(["ek5", "ek7", "ek9"]):
        _, S, C = td(case / name)
        _, dS, _ = est(case / name)
        a1.plot(T, np.abs(S - Sref), color=SERIES[i], lw=2, label=f"$E_K={name[2:]}$ actual")
        a1.plot(T, np.abs(dS), color=SERIES[i], lw=1.2, ls="--", label=f"$E_K={name[2:]}$ estimate")
    a1.set_xscale("log")
    a1.set_yscale("log")
    a1.set_ylim(1e-6, 2)
    a1.set_xlabel("$T_N$")
    a1.set_ylabel(r"$|\Delta S|$")
    a1.set_title("(a) entropy error per shell", fontsize=10, loc="left")
    a1.legend(frameon=False, fontsize=8, ncol=1)
    for name in runs[:-1]:
        _, S, C = td(case / name)
        w, dS, dC = est(case / name)
        rows.append((float(name[2:]), eps_D(case / name), np.max(np.abs(S - Sref)), np.max(np.abs(dS)),
                     np.max(np.abs(C - Cref)), np.max(np.abs(dC)), np.max(w)))
    r = np.array(rows)
    a2.plot(r[:, 0], r[:, 2], "o-", color=SERIES[0], lw=2, ms=8, label=r"max $|\Delta S|$ actual")
    a2.plot(r[:, 0], r[:, 3], "o--", color=SERIES[0], lw=1.2, ms=8, mfc="white", label=r"max $|\Delta S|$ estimate")
    a2.plot(r[:, 0], r[:, 4], "s-", color=SERIES[1], lw=2, ms=8, label=r"max $|\Delta C|$ actual")
    a2.plot(r[:, 0], r[:, 5], "s--", color=SERIES[1], lw=1.2, ms=8, mfc="white", label=r"max $|\Delta C|$ estimate")
    a2.set_yscale("log")
    a2.set_xlabel("$E_K$ (keepenergy)")
    a2.set_title(f"(b) largest error over $T$ (reference {runs[-1]})", fontsize=10, loc="left")
    a2.legend(frameon=False, fontsize=8)
    for a in (a1, a2):
        a.grid(alpha=0.25, lw=0.5)
    fig.tight_layout()
    fig.savefig(case / "figure.png", dpi=150)
    with open(case / "summary.dat", "w") as F:
        F.write("# E_K eps_D(chi) max|dS|_actual max|dS|_estimate max|dC|_actual max|dC|_estimate max_w\n")
        for x in rows:
            F.write(f"{x[0]:g} {x[1]:.3e} {x[2]:.3e} {x[3]:.3e} {x[4]:.3e} {x[5]:.3e} {x[6]:.3e}\n")
    print((case / "summary.dat").read_text())


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    for c in sys.argv[1:] or ["01_keepenergy_sweep"]:
        case01(here / c)
