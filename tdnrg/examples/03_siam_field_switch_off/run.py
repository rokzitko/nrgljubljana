#!/usr/bin/env python3
"""Spin relaxation after a magnetic field is switched off in the Kondo regime (QSZ).

Usage: run.py [BINDIR] [JOBS]    (nrg, nrginit++, instantiate from BINDIR or PATH; JOBS parallel runs)

Symmetric Anderson model, U = 12 Gamma, eps_d = -U/2, Gamma = 1e-3, D = 1 (T_K = 2.2e-5 from the
formula of Nghiem and Costi), T = 0.01 T_K, Lambda = 2, keep = 1500, N_z = 8. The local field
B S_z^d is switched from B_i to 0 at t = 0, for B_i = 10 T_K and 100 T_K (variant=MAGFIELDEPS,
symtype=QSZ). The impurity spin <S_z^d>(t) starts from the polarized equilibrium value and decays
on the Kondo time scale 1/T_K; with B_f = 0 its thermodynamic value is zero. Writes summary.dat
and figure.png.
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from quench import QuenchSetup, averaged, read_customfdm, run_quench  # noqa: E402

GAMMA = 1e-3
U = 12 * GAMMA
EPS = -U / 2
TK = np.sqrt(U * GAMMA / 2) * np.exp(np.pi * EPS * (EPS + U) / (2 * GAMMA * U))
T = 0.01 * TK
NZ = 8
FIELDS = (10.0, 100.0)  # B_i in units of T_K


def setup(B):
    param = dict(symtype="QSZ", model="SIAM", variant="MAGFIELDEPS", Ninit=0, band="flat", bandrescale=1.0,
                 discretization="Z", Lambda=2.0, Nmax=60, tri="old", keep=1500, keepenergy=-1, keepmin=0,
                 ops="SZd n_d_ud", T=f"{T:.10g}")
    return QuenchSetup(param=param, initial=dict(U=U, eps=EPS, Gamma=GAMMA, B=f"{B:.10g}"),
                       final=dict(U=U, eps=EPS, Gamma=GAMMA, B=0))


def main():
    bindir = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    times = np.concatenate(([0.0], np.logspace(-3, 3, 241) / TK))
    results = {}
    for factor in FIELDS:
        finals = run_quench(os.path.join(HERE, f"run_B{factor:g}TK"), setup(factor * TK), bindir, Nz=NZ, jobs=jobs)
        initial = np.mean([read_customfdm(os.path.join(d, "..", "i", "customfdm"))["SZd"] for d in finals])
        final = np.mean([read_customfdm(os.path.join(d, "customfdm"))["SZd"] for d in finals])
        results[factor] = dict(avg=averaged(finals, "SZd", times), smooth=averaged(finals, "SZd", times, 0.4),
                               single=averaged(finals[-1:], "SZd", times), initial=initial, final=final)
        print(f"B_i={factor:g} T_K done", flush=True)

    with open(os.path.join(HERE, "summary.dat"), "w") as f:
        f.write(f"# SIAM U={U:g} eps=-U/2 Gamma={GAMMA:g} T_K={TK:.3e} T={T:.3e}, QSZ, Lambda=2, keep=1500, Nz={NZ}\n")
        f.write("# B_i/T_K Sz(0) Sz_i(thermo) Sz(t->inf) Sz_f(thermo) t_half*T_K\n")
        for factor, r in results.items():
            O, static = r["avg"]
            half = times[np.argmax(O / O[0] <= 0.5)] * TK  # first time at which |Sz| has fallen to half
            f.write(f"{factor:g} {O[0]:.8f} {r['initial']:.8f} {static:+.2e} {r['final']:+.2e} {half:.3f}\n")
    print(open(os.path.join(HERE, "summary.dat")).read())

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.0, 3.9), constrained_layout=True)
    colors = {FIELDS[0]: "#2a7ab0", FIELDS[1]: "#d1495b"}
    for factor, r in results.items():
        norm = r["avg"][0][0]
        ax.semilogx(times[1:] * TK, r["single"][0][1:] / norm, color=colors[factor], lw=0.7, alpha=0.4)
        ax.semilogx(times[1:] * TK, r["avg"][0][1:] / norm, color=colors[factor], lw=1.2, label=rf"$B_i={factor:g}\,T_K$, $N_z={NZ}$")
        ax.semilogx(times[1:] * TK, r["smooth"][0][1:] / norm, color=colors[factor], lw=1.6, ls="--", label=rf"$B_i={factor:g}\,T_K$, $b=0.4$")
    ax.axhline(0, color="gray", lw=0.8)
    ax.set_xlabel(r"$T_K\,t$")
    ax.set_ylabel(r"$\langle S_z^d\rangle(t)/\langle S_z^d\rangle(0)$")
    ax.set_title(r"Field switched off, $U=12\Gamma$, $\varepsilon_d=-U/2$, $T=0.01\,T_K$ (thin: $z=1$)")
    ax.legend(frameon=False, fontsize=8.5)
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=150)


if __name__ == "__main__":
    main()
