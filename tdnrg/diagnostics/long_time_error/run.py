#!/usr/bin/env python3
"""Long-time error of TDNRG against Lambda, N_z and the truncation.

Usage: run.py [BINDIR] [JOBS]    (nrg, nrginit++, instantiate from BINDIR or PATH; JOBS parallel runs)

Resonant level (U=0), E_d: 0 -> -2 Gamma with Gamma = 0.01, D = 1, T = 0.01 Gamma. The
t -> infinity limit n_d(inf) of TDNRG (the static part, from the discarded states) is compared
with the thermodynamic occupation n_f of the final Hamiltonian at T (customfdm of the final
run), as 100 (n_d(inf) - n_f)/n_f [Nghiem and Costi, PRB 89, 075118 (2014), Eq. (34)]. The
same n_f follows from the continuum, 2 [1/2 + arctan(2)/pi] = 1.7048 at T = 0.

The scan separates three possible sources:
  - the Wilson-chain discretization, Lambda = 1.5, 2, 3, 4;
  - the twist z: the static part averaged over N_z = 1, 4, 16 values of z;
  - the truncation: keep = 500, 1000, 2000 states at Lambda = 2.
Writes summary.dat and figure.png.
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from quench import QuenchSetup, read_customfdm, read_header, run_quench  # noqa: E402

GAMMA, E0, E1 = 0.01, 0.0, -0.02
T = 0.01 * GAMMA
NZ = 16
SCAN = [(1.5, 1000), (2.0, 1000), (3.0, 1000), (4.0, 1000), (2.0, 500), (2.0, 2000)]


def nmax(Lambda):
    """Chain long enough that the last shell scale, ~Lambda^(-N/2), is below T/10."""
    return int(np.ceil(2 * np.log(10 / T) / np.log(Lambda)))


def setup(Lambda, keep):
    param = dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0,
                 discretization="Z", Lambda=Lambda, Nmax=nmax(Lambda), tri="old", keep=keep, keepenergy=-1,
                 keepmin=0, ops="n_d", T=f"{T:.10g}")
    return QuenchSetup(param=param, initial=dict(U=0, eps=E0, Gamma=GAMMA), final=dict(U=0, eps=E1, Gamma=GAMMA))


def main():
    bindir = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    rows = []
    for Lambda, keep in SCAN:
        finals = run_quench(os.path.join(HERE, f"run_L{Lambda:g}_keep{keep}"), setup(Lambda, keep), bindir, Nz=NZ, jobs=jobs)
        static = np.array([read_header(os.path.join(d, "tdnrg_n_d.dat"))[0] for d in finals])
        n_f = np.array([read_customfdm(os.path.join(d, "customfdm"))["n_d"] for d in finals])
        # finals[k-1] has z = k/NZ; the N_z-point subsets use z = j/N_z, i.e. every (NZ/N_z)-th run.
        for Nz in (1, 4, NZ):
            pick = slice(NZ // Nz - 1, None, NZ // Nz)
            err = 100 * (static[pick].mean() - n_f[pick].mean()) / n_f[pick].mean()
            rows.append((Lambda, keep, Nz, static[pick].mean(), n_f[pick].mean(), err))
        print(f"Lambda={Lambda:g} keep={keep}: done", flush=True)
    with open(os.path.join(HERE, "summary.dat"), "w") as f:
        f.write(f"# RLM E_d {E0:g} -> {E1:g}, Gamma={GAMMA:g}, T={T:g}; n_d summed over spin\n")
        f.write("# Lambda keep Nz n_d(inf) n_f delta[%]\n")
        for r in rows:
            f.write(f"{r[0]:g} {r[1]} {r[2]} {r[3]:.5f} {r[4]:.5f} {r[5]:+.2f}\n")
    print(open(os.path.join(HERE, "summary.dat")).read())

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (a, b) = plt.subplots(1, 2, figsize=(8.0, 3.4), constrained_layout=True)
    colors = {1: "#2a7ab0", 4: "#d1495b", NZ: "#3b9e5a"}
    for Nz, color in colors.items():
        pts = [(r[0], r[5]) for r in rows if r[1] == 1000 and r[2] == Nz]
        a.plot(*zip(*pts), "o-", color=color, ms=5, lw=1.2, label=f"$N_z={Nz}$")
        pts = [(r[1], r[5]) for r in rows if r[0] == 2.0 and r[2] == Nz]
        b.semilogx(*zip(*sorted(pts)), "o-", color=color, ms=5, lw=1.2, label=f"$N_z={Nz}$")
    a.axhline(0, color="gray", lw=0.8)
    b.axhline(0, color="gray", lw=0.8)
    a.set_xlabel(r"$\Lambda$ (keep = 1000)")
    b.set_xlabel(r"kept states ($\Lambda=2$)")
    a.set_ylabel(r"$100\,[n_d(\infty)-n_f]/n_f$")
    a.legend(frameon=False, fontsize=9)
    fig.suptitle(r"Long-time error, resonant level $E_d$: $0\to-2\Gamma$, $T=0.01\,\Gamma$")
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=150)


if __name__ == "__main__":
    main()
