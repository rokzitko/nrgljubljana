#!/usr/bin/env python3
"""Anders and Schiller, PRB 74, 245113 (2006), Fig. 3: charge relaxation of the resonant-level model.

Usage: run.py [BINDIR] [JOBS]    (nrg, nrginit++, instantiate from BINDIR or PATH; JOBS parallel runs)

Paper: spinless level, E_d: 0 -> -2 Gamma at t=0 with Gamma unchanged, D/Gamma = 500,
Lambda = 1.3, 1.3^2, 1.3^3, 1.3^4 with N = 96, 48, 36, 24 (T_N/Gamma ~ 0.0018), N_s = 1000
kept states, N_z = 16, no damping; one further curve at Lambda = 1.3^4 without z-averaging.
Exact reference: Eqs. (49)-(51), wide-band limit (test/scientific/quench_free.py).

Here: the SIAM template with U=0 (two independent spin species, n_d/2 is the spinless
occupation), Gamma = 0.002, D = 1, the same Lambda, N and N_z, T = 0.0018 Gamma with the
full-density-matrix initial state, and keep = 2000 states (spinful, so a coarser truncation per
spin species than N_s = 1000 for a spinless chain). Writes summary.dat and figure.png.
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "test", "scientific"))
from quench import QuenchSetup, averaged, run_quench  # noqa: E402
from quench_free import rlm_wide_band  # noqa: E402

GAMMA, E0, E1 = 0.002, 0.0, -0.004
T = 0.0018 * GAMMA
CASES = [(1.3, 96, 16), (1.3 ** 2, 48, 16), (1.3 ** 3, 36, 16), (1.3 ** 4, 24, 16), (1.3 ** 4, 24, 1)]
KEEP = 2000


def setup(Lambda, Nmax):
    param = dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0,
                 discretization="Z", Lambda=f"{Lambda:.10g}", Nmax=Nmax, tri="old", keep=KEEP, keepenergy=-1,
                 keepmin=0, ops="n_d", T=f"{T:.10g}", tdnrg_tmin=1, tdnrg_tmax=1e7)
    return QuenchSetup(param=param, initial=dict(U=0, eps=E0, Gamma=GAMMA), final=dict(U=0, eps=E1, Gamma=GAMMA),
                       final_fdmexpv=False)


def main():
    bindir = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    times = np.concatenate(([0.0], np.logspace(-2, 3, 301) / GAMMA))  # t = 0 first: O(0) is checked
    exact = rlm_wide_band(E0, E1, GAMMA, T, times)
    n1 = 0.5 - np.arctan(E1 / GAMMA) / np.pi
    curves = {}
    for Lambda, Nmax, Nz in CASES:
        root = os.path.join(HERE, f"run_L{Lambda:.4g}_Nz{Nz}")
        if Nz == 1 and os.path.isdir(os.path.join(HERE, f"run_L{Lambda:.4g}_Nz16", "z16")):
            finals = [os.path.join(HERE, f"run_L{Lambda:.4g}_Nz16", "z16", "f")]  # z = 1 of the averaged set
        else:
            finals = run_quench(root, setup(Lambda, Nmax), bindir, Nz=Nz, jobs=jobs)
        O, static = averaged(finals, "n_d", times)
        curves[(Lambda, Nz)] = (O / 2, static / 2)  # spinless occupation
        print(f"Lambda={Lambda:.4g} Nz={Nz}: n(t->inf)={static / 2:.4f}, exact {n1:.4f}", flush=True)

    short = times * GAMMA <= 2
    late = (times * GAMMA >= 10) & (times * GAMMA <= 1000)
    with open(os.path.join(HERE, "summary.dat"), "w") as f:
        f.write(f"# RLM E_d {E0:g} -> {E1:g}, Gamma={GAMMA:g}, T={T:.3g}, keep={KEEP}; spinless n_d\n")
        f.write("# Lambda N Nz n(0) max|n-exact|(Gamma*t<=2) <n>(10<=Gamma*t<=1000) n(t->inf) exact_n(inf)\n")
        for (Lambda, Nz), (O, static) in curves.items():
            Nmax = next(N for L, N, _ in CASES if L == Lambda)
            err = np.max(np.abs(O[short] - exact[short]))
            f.write(f"{Lambda:.4g} {Nmax} {Nz} {O[0]:.6f} {err:.2e} {O[late].mean():.4f} {static:.4f} {n1:.4f}\n")
    print(open(os.path.join(HERE, "summary.dat")).read())

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a, b) = plt.subplots(2, 1, figsize=(6.0, 6.4), sharex=True, constrained_layout=True)
    a.semilogx(times[1:] * GAMMA, exact[1:], color="black", lw=2.5, label="exact (wide band)")
    a.axhline(n1, color="gray", lw=0.8, ls=":")
    colors = ("#2a7ab0", "#d1495b", "#3b9e5a", "#8e5ba8", "#e08a1e")
    for ((Lambda, Nz), (O, _)), color in zip(curves.items(), colors):
        label = rf"$\Lambda=1.3^{{{round(np.log(Lambda) / np.log(1.3))}}}$, $N_z={Nz}$"
        ls = ":" if Nz == 1 else "--"
        a.semilogx(times[1:] * GAMMA, O[1:], color=color, lw=1.3, ls=ls, label=label)
        b.loglog(times[1:] * GAMMA, np.abs(O - exact)[1:] + 1e-16, color=color, lw=1.1, ls=ls, label=label)
    a.set_ylabel(r"$n_d(t)$ (per spin)")
    a.set_title(r"Resonant level, $E_d$: $0\to-2\Gamma$, $D/\Gamma=500$, $T=0.0018\,\Gamma$")
    a.legend(frameon=False, fontsize=8.5, loc="lower right")
    b.axvline(2, color="gray", lw=0.8, ls=":")
    b.set_xlabel(r"$\Gamma t$")
    b.set_ylabel(r"$|n_d-n_d^{\rm exact}|$")
    b.set_ylim(1e-5, 1)
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=150)


if __name__ == "__main__":
    main()
