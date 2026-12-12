#!/usr/bin/env python3
"""Spin-degenerate resonant level: work and echo against the exact determinant on the same Wilson chain.

Usage: python3 run.py [BINDIR]   (nrg and nrginit++ from BINDIR or PATH; one twist z=1)
Only the plotted work densities are convolved with a Gaussian. The amplitudes and echoes are undamped.
"""

from pathlib import Path
import shutil
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "tdnrg"))
sys.path.insert(0, str(REPO / "test/scientific"))
from quench import QuenchSetup, read_customfdm, run_quench, wilson_chain  # noqa: E402
from quench_free import chain_matrix, fermi_correlation, loschmidt  # noqa: E402
from tdnrgavg import read_work  # noqa: E402

GAMMA, T, LAMBDA, NMAX, KEEP = 0.02, 0.002, 2.0, 24, 240
EPS_I, EPS_F = -GAMMA, GAMMA
SIGMA = 0.15 * GAMMA
BINS = 4000


def exact_density(hi, hf, grid):
    """Inverse transform of exp(-sigma^2 t^2/2) G(t), using G(-t) = G(t)*."""
    # Bound |W| by the greatest possible difference in two-spin many-body energies.
    ei, ef = np.linalg.eigvalsh(hi), np.linalg.eigvalsh(hf)
    bound = 2 * max(ef[ef > 0].sum() - ei[ei < 0].sum(), ei[ei > 0].sum() - ef[ef < 0].sum())
    dt = np.pi / (bound + 8 * SIGMA)  # periodic replicas outside the broadened spectrum
    t = np.arange(0, 8 / SIGMA + dt, dt)
    g = loschmidt(hi, hf, T, t)**2 * np.exp(-0.5 * (SIGMA * t)**2)
    g[[0, -1]] *= 0.5
    return dt / np.pi * np.array([np.sum(g * np.exp(1j * w * t)).real for w in grid])


def main():
    bindir = str(Path(sys.argv[1]).resolve()) if len(sys.argv) > 1 else None
    param = dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0,
                 discretization="Z", Lambda=LAMBDA, Nmax=NMAX, tri="old", keep=KEEP, keepenergy=-1, keepmin=0,
                 T=T, ops="n_d")
    setup = QuenchSetup(param, dict(U=0, eps=EPS_I, Gamma=GAMMA), dict(U=0, eps=EPS_F, Gamma=GAMMA),
                        extra_final=dict(tdnrg_work="true", tdnrg_bins=BINS, tdnrg_tmax=6 / GAMMA, tdnrg_ppd=160))
    final = Path(run_quench(HERE / "run", setup, bindir)[0])
    w, p = read_work(final / "tdnrg_work.bin")
    t, re, im, echo = np.loadtxt(final / "tdnrg_echo.dat").T
    xi, zeta = wilson_chain(final / "data")
    # f_0 is part of the seed, f_1 through f_Nmax are added in the NRG iterations.
    hi, hf = (chain_matrix(eps, np.sqrt(2 * GAMMA / np.pi), zeta[:NMAX + 1], xi[:NMAX]) for eps in (EPS_I, EPS_F))
    exact = loschmidt(hi, hf, T, t)**2  # two independent spin species
    exact_mean = (EPS_F - EPS_I) * 2 * fermi_correlation(hi, T)[0, 0]
    local_mean = (EPS_F - EPS_I) * read_customfdm(final.parent / "i/customfdm")["n_d"]
    # The centroid cancels the linear phase error. Each bin has width <= (10^(1/BINS)-1)*|centroid|
    # and variance at most width^2/4, also for bins centred around the ground-state threshold.
    bin_bound = (t[-1] * np.expm1(np.log(10) / BINS))**2 * (p @ w**2) / 8
    grid = GAMMA * np.linspace(-0.5, 6, 521)
    density = np.array([np.sum(p * np.exp(-0.5 * ((x - w) / SIGMA)**2)) for x in grid]) / (np.sqrt(2 * np.pi) * SIGMA)
    reference = exact_density(hi, hf, grid)
    np.savetxt(HERE / "run/density.dat", np.column_stack((grid, density, reference)), header="W P_TDNRG P_exact")
    np.savetxt(HERE / "run/echo.dat", np.column_stack((t, re, im, echo, exact.real, exact.imag, np.abs(exact)**2)),
               header="t Re_G Im_G L Re_G_exact Im_G_exact L_exact")
    with open(HERE / "summary.dat", "w") as f:
        f.write(f"# RLM eps={EPS_I:g} -> {EPS_F:g} Gamma={GAMMA:g} T={T:g} Lambda={LAMBDA:g} z=1 Nmax={NMAX} keep={KEEP}\n")
        f.write(f"# mean_W: TDNRG {w @ p:.9g} exact {exact_mean:.9g} Delta_eps*<n_d>_FDM {local_mean:.9g}\n")
        f.write(f"# {BINS} bins/decade: upper bound on binning error in G for Gamma*t <= 6: {bin_bound:.5g}\n")
        f.write(f"# Gaussian sigma={SIGMA:g}: max Gamma*|P-P_exact| on plotted grid {GAMMA * np.max(abs(density - reference)):.5g}\n")
        f.write("# Gamma*t_min Gamma*t_max max|G-G_exact| max|L-L_exact|\n")
        for start, end in ((0, 1), (1, 2), (2, 6)):
            mask = (GAMMA * t >= start) & (GAMMA * t <= end + 1e-12)
            err_g = np.abs(re + 1j * im - exact)[mask]
            err_l = np.abs(echo - np.abs(exact)**2)[mask]
            f.write(f"{start} {end} {err_g.max():.6g} {err_l.max():.6g}\n")
    print((HERE / "summary.dat").read_text())

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 2, figsize=(8.0, 5.2), constrained_layout=True)
    for ax, x, y, ref, label in (
            (axes[0, 0], grid / GAMMA, GAMMA * density, GAMMA * reference, r"$\Gamma P_\sigma(W)$"),
            (axes[0, 1], t * GAMMA, echo, np.abs(exact)**2, r"$L(t)$"),
            (axes[1, 0], t * GAMMA, re, exact.real, r"$\mathrm{Re}\,G(t)$"),
            (axes[1, 1], t * GAMMA, im, exact.imag, r"$\mathrm{Im}\,G(t)$")):
        ax.axhline(0, color="0.7", lw=0.6)
        ax.plot(x, ref, color="black", lw=1.8, label="Exact determinant")
        ax.plot(x, y, color="#d1495b", ls="--", lw=1.5, label="TDNRG")
        ax.set(xlim=(x[0], x[-1]), ylabel=label, xlabel=r"$\Gamma t$")
    axes[0, 0].set_xlabel(r"$W/\Gamma$")
    axes[0, 0].legend(frameon=False, fontsize=9)
    fig.suptitle(r"Resonant level, $\varepsilon_d:\,-\Gamma\to+\Gamma$, $T=0.1\Gamma$, $z=1$")
    fig.savefig(HERE / "figure.png", dpi=150)
    shutil.copy(HERE / "figure.png", REPO / "docs/docs/images/tdnrg/rlm_work_echo.png")


if __name__ == "__main__":
    main()
