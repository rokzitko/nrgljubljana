#!/usr/bin/env python3
"""Resonant-level quench: TDNRG against the exact result on the same Wilson chain.

Usage: run.py [BINDIR]    (nrg, nrginit++ and instantiate from BINDIR or PATH)

U=0, Gamma=0.02, the level is switched from eps=-0.02 to +0.02 at t=0, T=1e-5, Lambda=2,
Nmax=40. For U=0 the exact time evolution on the Wilson chain follows from the one-body
Hamiltonian (test/scientific/quench_free.py), so the comparison isolates the TDNRG error:
the NRG approximation for H_f and the truncation (keepenergy). Writes summary.dat and figure.png.
"""

import os
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "test", "scientific"))
from quench_free import chain_matrix, occupation  # noqa: E402

GAMMA, EPS_I, EPS_F, T, LAMBDA, NMAX = 0.02, -0.02, 0.02, 1e-5, 2.0, 40
KEEPENERGY = (5.0, 7.0, 9.0, 11.0)

PARAM = f"""[param]
symtype=QS
model=SIAM
variant=EPS
Ninit=0
band=flat
bandrescale=1.0
discretization=Z
Lambda={LAMBDA}
z=1.0
Nmax={NMAX}
tri=old
keep=100000
keepenergy={{keepenergy}}
keepmin=20
ops=n_d
T={T}
tdnrg_tmin=0.1
tdnrg_tmax=100000
{{lines}}
[extra]
U=0
eps={{eps}}
Gamma={GAMMA}
"""


def tool(bindir, name):
    if bindir:
        for sub in ("c++", "nrginit++", "tools", ""):
            path = os.path.join(bindir, sub, name)
            if os.path.isfile(path):
                return path
    found = shutil.which(name)
    if not found:
        sys.exit(f"{name} not found")
    return found


def run_case(bindir, keepenergy):
    root = os.path.join(HERE, f"run_E{keepenergy:g}")
    shutil.rmtree(root, ignore_errors=True)
    for sub in ("bundle", "i", "f"):
        os.makedirs(os.path.join(root, sub))
    settings = {
        "bundle": (EPS_I, "options=GENERATE_TEMPLATE"),
        "i": (EPS_I, "tdnrg=initial\nresume=true"),
        "f": (EPS_F, "tdnrg=final\ntdnrg_initial=../i/ckpt"),
    }
    for sub, (eps, lines) in settings.items():
        with open(os.path.join(root, sub, "param"), "w") as f:
            f.write(PARAM.format(keepenergy=keepenergy, eps=eps, lines=lines))
    quiet = dict(check=True, stdout=subprocess.DEVNULL)
    subprocess.run([tool(bindir, "nrginit++")], cwd=os.path.join(root, "bundle"), **quiet)
    for sub in ("i", "f"):
        subprocess.run([tool(bindir, "instantiate"), "--template-dir", "../bundle", "--seed-vectors"],
                       cwd=os.path.join(root, sub), **quiet)
    with open(os.path.join(root, "i", "log"), "w") as log:
        subprocess.run([tool(bindir, "nrg"), "--checkpoint-dir", "ckpt"], cwd=os.path.join(root, "i"), check=True, stdout=log)
    with open(os.path.join(root, "f", "log"), "w") as log:
        subprocess.run([tool(bindir, "nrg")], cwd=os.path.join(root, "f"), check=True, stdout=log)
    shutil.rmtree(os.path.join(root, "i", "ckpt"))  # unitaries and density matrices: large and recomputable
    return root


def wilson_chain(data_file):
    """xi_n and zeta_n (n = 0..Nmax) from the z block of a data file."""
    lines = [l.strip() for l in open(data_file)]
    k = lines.index("z")
    n = int(lines[k + 1]) + 1
    xi = np.array(lines[k + 2:k + 2 + n], dtype=float)
    m = int(lines[k + 2 + n]) + 1
    zeta = np.array(lines[k + 3 + n:k + 3 + n + m], dtype=float)
    return xi, zeta


def main():
    bindir = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
    roots = {E: run_case(bindir, E) for E in KEEPENERGY}
    xi, zeta = wilson_chain(os.path.join(roots[KEEPENERGY[0]], "f", "data"))
    sites = NMAX + 1                             # f_0 ... f_Nmax
    V = np.sqrt(2 * GAMMA / np.pi)               # flat band of half width 1: Gamma = pi V^2 / 2
    h = lambda eps: chain_matrix(eps, V, zeta[:sites], xi[:sites - 1])
    curves = {E: np.loadtxt(os.path.join(roots[E], "f", "tdnrg_n_d.dat")) for E in KEEPENERGY}
    t = curves[KEEPENERGY[0]][:, 0]
    exact = 2 * occupation(h(EPS_I), h(EPS_F), T, t)
    # Relaxation window Gamma*t <= 2, and averages over the irregular long-time oscillations of a single chain.
    relax = t * GAMMA <= 2
    late = (t * GAMMA >= 10) & (t * GAMMA <= 1000)
    continuum = 2 * (0.5 - np.arctan(EPS_F / GAMMA) / np.pi)  # final equilibrium for T << Gamma
    with open(os.path.join(HERE, "summary.dat"), "w") as f:
        f.write("# keepenergy n_d(0) max|n_d-exact|(Gamma*t<=2) <n_d>(10<=Gamma*t<=1000) <exact> continuum\n")
        for E, c in curves.items():
            err = np.max(np.abs(c[relax, 1] - exact[relax]))
            f.write(f"{E:g} {c[0, 1]:.6f} {err:.2e} {c[late, 1].mean():.4f} {exact[late].mean():.4f} {continuum:.4f}\n")
    print(open(os.path.join(HERE, "summary.dat")).read())

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a, b) = plt.subplots(2, 1, figsize=(6.0, 6.2), sharex=True, constrained_layout=True)
    a.semilogx(t * GAMMA, exact, color="black", lw=2.5, label="exact, same Wilson chain")
    colors = ("#2a7ab0", "#d1495b", "#3b9e5a", "#8e5ba8")
    for (E, c), color in zip(curves.items(), colors):
        a.semilogx(c[:, 0] * GAMMA, c[:, 1], color=color, lw=1.3, ls="--", label=f"TDNRG, $E_K={E:g}$")
        b.loglog(c[:, 0] * GAMMA, np.abs(c[:, 1] - exact) + 1e-16, color=color, lw=1.3, label=f"$E_K={E:g}$")
    a.set_ylabel(r"$n_d(t)$")
    a.set_title(rf"Resonant level, $\varepsilon_d$: {EPS_I}$\to${EPS_F}, $\Gamma={GAMMA}$, $T=10^{{-5}}$, $\Lambda={LAMBDA:g}$")
    a.legend(frameon=False, fontsize=9)
    b.axvline(2, color="gray", lw=0.8, ls=":")
    b.set_xlabel(r"$\Gamma t$")
    b.set_ylabel(r"$|n_d^{\rm TDNRG}-n_d^{\rm exact}|$")
    b.legend(frameon=False, fontsize=9)
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=150)


if __name__ == "__main__":
    main()
