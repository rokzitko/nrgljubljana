#!/usr/bin/env python3
"""Figure and summary table for the z-spread example: python3 plot.py [bindir]

Averages the impurity thermodynamics of 01_siam_lambda4 over Nz = 2, 4, 8, 16 equally spaced twist parameters with
tdavg -e (z = k/Nz, k = 1..Nz, a subset of the 16 computed values) and compares the spread estimates of tdavg with
the actual error of each average, taken as its difference from the Nz=16 average.
"""
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
TEXT2 = "#666666"
WINDOW = (1e-7, 1e-2)  # temperatures for the summary (below the band edge, above the end of the chain)


def averages(case, tdavg):
    out = {}
    for Nz in (2, 4, 8, 16):
        d = case / f"Nz{Nz}"
        d.mkdir(exist_ok=True)
        idx = [k * 16 // Nz for k in range(1, Nz + 1)]  # z = k/Nz
        with open(d / "td.dat", "w") as A, open(d / "td-ref.dat", "w") as B:
            for i in idx:
                A.write((case / f"imp_{i}" / "td").read_text())
                B.write((case / f"ref_{i}" / "td").read_text())
        subprocess.run([tdavg, "-e", "-c", "-j"], cwd=d, check=True, capture_output=True)
        load = lambda f: np.loadtxt(d / f, comments="#")
        out[Nz] = (load("td-avg.dat"), load("td-avg-std.dat"), load("td-avg-split.dat"))
    return out


def main():
    here = Path(__file__).resolve().parent
    bindir = sys.argv[1] if len(sys.argv) > 1 else None
    tdavg = str(Path(bindir) / "tdavg") if bindir else shutil.which("tdavg")
    case = here / "01_siam_lambda4"
    av = averages(case, tdavg)
    col = -1  # S
    truth = av[16][0]
    o = np.argsort(truth[:, 0])
    exact = lambda T: np.interp(np.log(T), np.log(truth[o, 0]), truth[o, col])

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.6))
    for i in range(1, 17, 3):
        t = np.loadtxt(case / f"imp_{i}" / "td", comments="#")
        r = np.loadtxt(case / f"ref_{i}" / "td", comments="#")
        a1.plot(t[:, 0], t[:, col] - r[:, col], color=TEXT2, lw=0.6, alpha=0.6, label="single z" if i == 1 else None)
    avg4, _, split4 = av[4]
    a1.fill_between(avg4[:, 0], avg4[:, col] - split4[:, col], avg4[:, col] + split4[:, col], color=SERIES[0],
                    alpha=0.3, lw=0, label="$N_z=4$ split estimate")
    a1.plot(avg4[:, 0], avg4[:, col], color=SERIES[0], lw=2, label="$N_z=4$ average")
    a1.axhline(np.log(2), color=TEXT2, lw=0.5, ls=":")
    a1.set_xscale("log")
    a1.set_xlabel("$T$")
    a1.set_ylabel(r"$S_{\rm imp}/k_B$")
    a1.set_title("(a) impurity entropy, SIAM, $\\Lambda=4$", fontsize=10, loc="left")
    a1.legend(frameon=False, fontsize=8)

    rows = []
    for k, Nz in enumerate((2, 4, 8)):
        avg, sd, split = av[Nz]
        T = avg[:, 0]
        err = np.abs(avg[:, col] - exact(T))
        sel = (T > WINDOW[0]) & (T < WINDOW[1])
        rows.append((Nz, err[sel].max(), split[sel, col].max(), sd[sel, col].max()))
        if Nz == 2:
            continue
        a2.plot(T, err, color=SERIES[k], lw=2, label=f"$N_z={Nz}$ actual error")
        a2.plot(T, split[:, col], color=SERIES[k], lw=1.2, ls="--", label=f"$N_z={Nz}$ split")
        a2.plot(T, sd[:, col], color=SERIES[k], lw=0.8, ls=":", label=f"$N_z={Nz}$ std over $z$")
    a2.set_xscale("log")
    a2.set_yscale("log")
    a2.set_ylim(1e-8, 1)
    a2.set_xlabel("$T$")
    a2.set_ylabel(r"$|\Delta S_{\rm imp}|$")
    a2.set_title("(b) error of the $z$ average (reference $N_z=16$)", fontsize=10, loc="left")
    a2.legend(frameon=False, fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16))
    for a in (a1, a2):
        a.grid(alpha=0.25, lw=0.5)
    fig.tight_layout()
    fig.savefig(case / "figure.png", dpi=150)
    with open(case / "summary.dat", "w") as F:
        F.write(f"# Largest values for {WINDOW[0]:g} < T < {WINDOW[1]:g}: Nz actual_error split std\n")
        for r in rows:
            F.write(f"{r[0]} {r[1]:.3e} {r[2]:.3e} {r[3]:.3e}\n")
    print((case / "summary.dat").read_text())


if __name__ == "__main__":
    main()
