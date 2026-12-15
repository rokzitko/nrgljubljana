#!/usr/bin/env python3
"""Nghiem and Costi, PRB 89, 075118 (2014), Fig. 2: n_d(t) of the Anderson model at finite T.

Usage: run.py [BINDIR] [JOBS]    (nrg, nrginit++, instantiate from BINDIR or PATH; JOBS parallel runs)

Paper: U = 12 Gamma, Gamma = 1e-3 D, the level is switched from the mixed-valence point
eps_d = 0 to the symmetric Kondo point eps_d = -6 Gamma (T_K ~ 2e-5 D), Lambda = 2, 660 kept
states, temperatures T = 0.1 T_K, 100 T_K and 1e5 T_K; (a) without z-averaging, (b) N_z = 32.
The long-time error delta n_d = 100 [n_d(t->inf) - n_f] / n_f of their Eq. (34), with n_f = 1
the thermodynamic value of the final, particle-hole symmetric Hamiltonian, is 2-3% for the two
lower temperatures.

Here: the same model and parameters, keep = 660 states, full-density-matrix initial state.
Writes summary.dat (n_d(0) against the initial thermodynamic value, n_d(t->inf) against n_f and
the relative error of Eq. (34)) and figure.png.
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from quench import QuenchSetup, averaged, read_customfdm, run_quench  # noqa: E402

GAMMA = 1e-3
U = 12 * GAMMA
EPS_I, EPS_F = 0.0, -6 * GAMMA
TK = np.sqrt(U * GAMMA / 2) * np.exp(np.pi * EPS_F * (EPS_F + U) / (2 * GAMMA * U))
TEMPERATURES = (0.1, 100.0, 1e5)  # in units of T_K
NZ = 32
KEEP = 660


def setup(T):
    param = dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0,
                 discretization="Z", Lambda=2.0, Nmax=44, tri="old", keep=KEEP, keepenergy=-1, keepmin=0,
                 ops="n_d", T=f"{T:.10g}", tdnrg_tmin=1, tdnrg_tmax=1e7)
    return QuenchSetup(param=param, initial=dict(U=U, eps=EPS_I, Gamma=GAMMA), final=dict(U=U, eps=EPS_F, Gamma=GAMMA))


def main():
    bindir = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    times = np.concatenate(([0.0], np.logspace(-1, 3, 241) / GAMMA))  # t = 0 first: O(0) is checked
    results = {}
    for factor in TEMPERATURES:
        finals = run_quench(os.path.join(HERE, f"run_T{factor:g}TK"), setup(factor * TK), bindir, Nz=NZ, jobs=jobs)
        single = [finals[-1]]  # z = 1
        thermo = lambda dirs, run: np.mean([read_customfdm(os.path.join(d, run, "customfdm"))["n_d"] for d in dirs])
        results[factor] = dict(avg=averaged(finals, "n_d", times), single=averaged(single, "n_d", times),
                               n_i=dict(avg=thermo(finals, "../i"), single=thermo(single, "../i")),
                               n_f=dict(avg=thermo(finals, "."), single=thermo(single, ".")))
        print(f"T={factor:g} T_K done", flush=True)

    with open(os.path.join(HERE, "summary.dat"), "w") as f:
        f.write(f"# SIAM U={U:g} Gamma={GAMMA:g} eps {EPS_I:g} -> {EPS_F:g}, T_K={TK:.3e}, Lambda=2, keep={KEEP}\n")
        f.write("# T/T_K Nz n_d(0) n_i(thermo) n_d(t->inf) n_f(thermo) delta_n_d[%] <n_d>(10<=Gamma*t<=1000)\n")
        late = (times * GAMMA >= 10) & (times * GAMMA <= 1000)
        for factor, r in results.items():
            for label, Nz in (("single", 1), ("avg", NZ)):
                O, static = r[label]
                n_i, n_f = r["n_i"][label], r["n_f"][label]
                f.write(f"{factor:g} {Nz} {O[0]:.10f} {n_i:.10f} {static:.5f} {n_f:.5f} "
                        f"{100 * (static - n_f) / n_f:+.2f} {O[late].mean():.5f}\n")
    print(open(os.path.join(HERE, "summary.dat")).read())

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.8), sharey=True, constrained_layout=True)
    colors = ("#2a7ab0", "#d1495b", "#3b9e5a")
    for ax, label, title in zip(axes, ("single", "avg"), ("(a) no z-averaging", f"(b) $N_z={NZ}$")):
        for (factor, r), color in zip(results.items(), colors):
            O, static = r[label]
            ax.semilogx(times[1:] * GAMMA, O[1:], color=color, lw=1.2, label=rf"$T={factor:.3g}\,T_K$".replace("1e+05", "10^5"))
            ax.axhline(r["n_f"][label], color=color, lw=0.8, ls=":")
        ax.set_xlabel(r"$\Gamma t$")
        ax.set_title(title)
    axes[0].set_ylabel(r"$n_d(t)$")
    axes[0].legend(frameon=False, fontsize=9)
    fig.suptitle(r"Anderson model, $U=12\Gamma$, $\varepsilon_d$: $0\to-6\Gamma$, $\Lambda=2$ (dotted: thermodynamic $n_f$)")
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=150)


if __name__ == "__main__":
    main()
