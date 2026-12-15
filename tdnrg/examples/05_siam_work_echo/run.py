#!/usr/bin/env python3
"""Kondo to mixed valence: thermal work tail, dissipated work and Loschmidt echo of the Anderson model.

Usage: python3 run.py [BINDIR] [JOBS]   (nrg and nrginit++ from BINDIR or PATH)
Use the unbroadened cumulative distribution so that smoothing cannot generate a negative-work tail.
"""

from pathlib import Path
import shutil
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "tdnrg"))
from quench import QuenchSetup, free_energy_change, run_quench  # noqa: E402
from tdnrgavg import read_work  # noqa: E402

GAMMA, U, LAMBDA, NMAX, KEEP, NZ = 0.04, 0.4, 3.0, 20, 160, 4
TEMPERATURES = (0.01 * GAMMA, GAMMA)


def calculate(T, bindir, jobs):
    param = dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0,
                 discretization="Z", Lambda=LAMBDA, Nmax=NMAX, tri="old", keep=KEEP, keepenergy=-1, keepmin=0,
                 ops="n_d", T=T)
    setup = QuenchSetup(param, dict(U=U, eps=-U / 2, Gamma=GAMMA), dict(U=U, eps=0, Gamma=GAMMA),
                        extra_final=dict(tdnrg_work="true", tdnrg_bins=4000, tdnrg_tmax=100 / GAMMA, tdnrg_ppd=100))
    root = HERE / f"run_T{T:g}"
    finals = run_quench(root, setup, bindir, Nz=NZ, jobs=jobs)
    lines, edges, curves = [], [], []
    for d in map(Path, finals):
        lines.append(read_work(d / "tdnrg_work.bin"))
        with open(d / "tdnrg_work.bin") as f:
            edges.append(float(f.readline().split("Delta_E0=")[1].split()[0]))
        curves.append(np.loadtxt(d / "tdnrg_echo.dat"))
    w, p = np.concatenate(lines, axis=1)
    order = np.argsort(w)
    w, p = w[order], p[order] / NZ
    df = np.mean([free_energy_change(d) for d in finals])
    t = curves[0][:, 0]
    if not all(np.array_equal(c[:, 0], t) for c in curves):
        raise ValueError("inconsistent time grids across twists")
    _, re, im, mean_echo = np.mean(curves, axis=0).T
    coherent = re**2 + im**2
    np.savetxt(root / "echo.dat", np.column_stack((t, re, im, coherent, mean_echo)), header="t Re_mean_G Im_mean_G |mean_G|^2 mean_L")
    print(f"T={T:g}: {NZ} twists done", flush=True)
    return w, p, edges, df, t, coherent, mean_echo


def main():
    bindir = str(Path(sys.argv[1]).resolve()) if len(sys.argv) > 1 else None
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    results = [calculate(T, bindir, jobs) for T in TEMPERATURES]
    with open(HERE / "summary.dat", "w") as f:
        f.write(f"# SIAM eps={-U / 2:g} -> 0 U={U:g} Gamma={GAMMA:g} Lambda={LAMBDA:g} Nmax={NMAX} keep={KEEP} Nz={NZ}\n")
        f.write("# T min_Delta_E0 max_Delta_E0 mean_W Delta_F W_diss Pr(W<0) |mean_G|^2_at_Gamma*t=100 mean_L_at_Gamma*t=100\n")
        for T, (w, p, edges, df, t, coherent, mean_echo) in zip(TEMPERATURES, results):
            mean = w @ p
            f.write(f"{T:g} {min(edges):.9g} {max(edges):.9g} {mean:.9g} {df:.9g} {mean - df:.9g} "
                    f"{p[w < 0].sum():.6e} {coherent[-1]:.6g} {mean_echo[-1]:.6g}\n")
    print((HERE / "summary.dat").read_text())

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.7), constrained_layout=True)
    a.axvline(0, color="0.6", lw=0.8, ls=":", ymax=0.65)
    a.axvline(np.mean(results[0][2]) / GAMMA, color="0.3", lw=1, ls="--", label=r"$\overline{\Delta E_0}$")
    for T, (w, p, edges, df, t, coherent, mean_echo), color in zip(TEMPERATURES, results, ("#2a7ab0", "#d1495b")):
        label = rf"$T/\Gamma={T / GAMMA:g}$"
        a.step(w / GAMMA, np.cumsum(p), where="post", lw=1.4, color=color, label=label)
        a.plot(0, p[w < 0].sum(), "o", ms=4, color=color)
        b.semilogx(t[1:] * GAMMA, coherent[1:], lw=1.5, color=color, label=label)
        b.semilogx(t[1:] * GAMMA, mean_echo[1:], lw=1, ls="--", color=color)
    a.set(xlim=(-2.5, 8), yscale="log", ylim=(1e-6, 1.5), xlabel=r"$W/\Gamma$", ylabel=r"$\mathrm{Pr}(W'\leq W)$")
    a.legend(frameon=False, fontsize=9, loc="upper left")
    b.set(xlim=(0.01, 100), ylim=(-0.03, 1.04), xlabel=r"$\Gamma t$", ylabel="Loschmidt echo")
    b.plot([], [], color="0.2", lw=1.5, label=r"$|\overline{G}|^2$")
    b.plot([], [], color="0.2", lw=1, ls="--", label=r"$\overline{L}$")
    b.legend(frameon=False, fontsize=9)
    fig.suptitle(rf"Anderson model, $\varepsilon_d:\,-U/2\to 0$, $U=10\Gamma$, $N_z={NZ}$")
    fig.savefig(HERE / "figure.png", dpi=150)
    shutil.copy(HERE / "figure.png", REPO / "docs/docs/images/tdnrg/siam_work_echo.png")


if __name__ == "__main__":
    main()
