#!/usr/bin/env python3
"""Weymann, von Delft and Weichselbaum, PRB 92, 155435 (2015), Sec. III C: switching on the hybridization.

Usage: run.py [BINDIR] [JOBS]    (nrg, nrginit++, instantiate from BINDIR or PATH; JOBS parallel runs)

Anderson model, flat band D = 1, U = 0.12, eps_d = -U/3, the dot is coupled at t = 0: Gamma = 0 -> 0.01
(T_K = 3.7e-4). The paper: Lambda = 2, N = 50, M_K = 1024 kept states, the decoupled ground state |G>_{Gamma=0} as
the initial state. The long-time spectral function, from the diagonal ensemble, has a Kondo resonance of height
pi Gamma A(0) ~ 0.7 (their Figs. 8(d) and 10), against ~0.99 in the ground state of the coupled system: the injected
energy corresponds to an effective temperature below, but close to, T_K. The resonance forms for t ~ 1/T_K.

Here: QSZ (keep counts states), Lambda = 2, Nmax = 50, keep = 1024, T = 1e-9 (the initial state is the degenerate
ground doublet of the free spin), reference time t = t2 > 0, log-Gaussian broadening b = 0.4, A(0, t) evaluated
at |omega| = (0.01, 0.03, 0.1, 0.3) T_K (mean of +-omega; shown: 0.1 T_K); for z = 1 as in the paper and averaged over N_z = 8.
Their long-time spectral function is that of the diagonal ensemble in the complete Anders-Schiller basis, while the
t -> inf limit here is that of Nghiem and Costi (diagonal elements of rho^{i->f}(m) on all states of each shell,
docs/docs/tdnrg.md): the two treat the coherences of kept states differently, so close but not identical values are
expected. At omega <~ 1e-2 T_K the long-time spectrum has spikes (pi Gamma A up to ~5 for z = 1): they do not change
with T (1e-9, 1e-10) or the chain length (50, 60 sites), and mostly disappear with keep = 2048, so they come from the
truncation; at |omega| >~ 0.03 T_K the two truncations agree within ~0.05. Writes summary.dat and figure.png (copied to docs/docs/images/tdnrg/).
"""

import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from quench import QuenchSetup, run_one  # noqa: E402
from tdnrgavg import equilibrium_cells, read_spec, spec_broadened, spec_weights  # noqa: E402

U, GAMMA = 0.12, 0.01
EPS = -U / 3
TK = np.sqrt(U * GAMMA / 2) * np.exp(np.pi * EPS * (EPS + U) / (2 * GAMMA * U))
B = 0.4
NZ = 8
SNAPS = (1e-2, 1.0, 1e2)  # t T_K
CURVE = np.logspace(-3, 4, 29)
NAME = "A_d-A_d-u"
PROBE = np.array([1e-2, 3e-2, 1e-1, 3e-1])  # |omega|/T_K for the height at the Fermi level
SHOWN = 2  # 0.1 T_K


def setup():
    param = dict(symtype="QSZ", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0, discretization="Z",
                 Lambda=2.0, Nmax=50, tri="old", keep=1024, keepenergy=-1, keepmin=0, T=1e-9, ops="n_d A_d",
                 tdnrg_spec=NAME, tdnrg_tmin=1.0, tdnrg_tmax=1e8, specd=NAME, fdm="true", savebins="true", broaden="false")
    return QuenchSetup(param=param, initial=dict(U=U, eps=EPS, Gamma=0.0), final=dict(U=U, eps=EPS, Gamma=GAMMA))


def grid():
    w = TK * np.logspace(-3, 3.5, 261)
    return w, np.concatenate((-w[::-1], w))


def reduce(final):
    path = os.path.join(final, "reduced.npz")
    if os.path.isfile(path):
        return dict(np.load(path))
    w, omega = grid()
    cells = read_spec(os.path.join(final, f"tdnrg_spec_{NAME}.bin"))
    zero = np.concatenate((-PROBE[::-1], PROBE)) * TK

    def height(A):  # mean of +-omega for each probe
        return (A[len(PROBE):] + A[len(PROBE) - 1::-1]) / 2

    times = np.array(list(SNAPS) + [np.inf])
    eq = equilibrium_cells(os.path.join(final, f"spec_FDM_dens_{NAME}.bin"))
    out = dict(snaps=np.array([spec_broadened(cells, omega, t / TK, B) for t in times]),
               curve=np.array([height(spec_broadened(cells, zero, t / TK, B)) for t in CURVE]),
               inf0=height(spec_broadened(cells, zero, np.inf, B)),
               rule=np.array([spec_weights(cells, t / TK)[1].sum() for t in np.concatenate(([0.0], CURVE, [np.inf]))]),
               eq=spec_broadened(eq, omega, 0.0, B), eq0=height(spec_broadened(eq, zero, 0.0, B)))
    np.savez(path, **out)
    os.remove(os.path.join(final, f"tdnrg_spec_{NAME}.bin"))
    return out


def main():
    bindir = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    s = setup()
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        parts = list(pool.map(lambda k: reduce(run_one(os.path.join(HERE, "run", f"z{k}"), s, bindir, z=k / NZ)), range(1, NZ + 1)))
    avg = {key: np.mean([p[key] for p in parts], axis=0) for key in parts[0]}
    single = parts[-1]  # z = 1
    pg = np.pi * GAMMA
    w, omega = grid()
    times = list(SNAPS) + [np.inf]
    probes = ", ".join(f"{p:g}" for p in PROBE)
    fmt = lambda v: ", ".join(f"{pg * x:.3f}" for x in v)
    lines = [f"# Weymann, von Delft, Weichselbaum, PRB 92, 155435 (2015): U={U:g}, eps_d={EPS:g}, Gamma 0 -> {GAMMA:g}, "
             f"T_K={TK:.3g}, Lambda=2, Nmax=50, keep=1024 (QSZ), T=1e-9, log-Gaussian b={B}",
             f"# pi Gamma A at |omega| = ({probes}) T_K, mean of +-omega:",
             f"#   ground state (equilibrium FDM of H_f): {fmt(avg['eq0'])} (N_z={NZ}), {fmt(single['eq0'])} (z=1); paper ~0.99",
             f"#   t -> inf: {fmt(avg['inf0'])} (N_z={NZ}), {fmt(single['inf0'])} (z=1); paper ~0.7",
             f"# sum rule: max |integral A - 1| over t > 0: {np.max(np.abs(single['rule'][1:] - 1)):.4f} (z=1), "
             f"{np.max(np.abs(avg['rule'][1:] - 1)):.4f} (N_z={NZ}); t -> inf: {avg['rule'][-1] - 1:+.4f} (N_z={NZ}); "
             f"t=0: {avg['rule'][0] - 1:.1e}"]
    lines.append(f"# t*T_K, pi Gamma A at |omega| = ({probes}) T_K: N_z={NZ} ({len(PROBE)} columns), z=1 ({len(PROBE)}); "
                 f"sum rule: N_z={NZ}, z=1")
    for k, t in enumerate(CURVE):
        row = np.concatenate((avg["curve"][k], single["curve"][k])) * pg
        lines.append(f"{t:.4e} " + " ".join(f"{v:.5f}" for v in row) + f" {avg['rule'][k + 1]:.5f} {single['rule'][k + 1]:.5f}")
    with open(os.path.join(HERE, "summary.dat"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(l for l in lines if l.startswith("#")))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors = ("#2a7ab0", "#d1495b", "#3b9e5a", "#7a5195")
    fig, ax = plt.subplots(1, 3, figsize=(13.0, 3.9), constrained_layout=True)
    for a, r, title in ((ax[0], single, "(a) $z=1$"), (ax[1], avg, f"(b) $N_z={NZ}$")):
        x = omega[len(w):] / TK
        a.semilogx(x, pg * r["eq"][len(w):], color="k", lw=2.4, alpha=0.3, label=r"ground state of $H_f$")
        for k, (t, c) in enumerate(zip(times, colors)):
            a.semilogx(x, pg * r["snaps"][k][len(w):], color=c, lw=1.2, label=rf"$tT_K={t:g}$")
        a.axhline(0.7, color="0.5", lw=0.7, ls="--")
        a.set_ylim(-0.6, 2.2)
        a.set_xlabel(r"$\omega/T_K$, $\omega>0$")
        a.set_title(title + rf", log-Gaussian $b={B}$ (dashed: 0.7, Weymann et al.)", fontsize=9)
    ax[0].set_ylabel(r"$\pi\Gamma A(\omega,t)$")
    ax[0].legend(frameon=False, fontsize=8)
    a = ax[2]
    a.semilogx(CURVE, pg * single["curve"][:, SHOWN], color=colors[0], lw=0.9, alpha=0.5, label="$z=1$")
    a.semilogx(CURVE, pg * avg["curve"][:, SHOWN], color=colors[0], lw=1.6, label=f"$N_z={NZ}$")
    a.axhline(pg * avg["inf0"][SHOWN], color=colors[0], lw=0.8, ls=":", label=r"$t\to\infty$")
    a.axhline(0.7, color="0.5", lw=0.7, ls="--", label="Weymann et al., long time")
    a.axhline(pg * avg["eq0"][SHOWN], color="k", lw=2.4, alpha=0.3, label="ground state")
    a.set_xlabel(r"$tT_K$")
    a.set_ylabel(r"$\pi\Gamma A(\omega=0.1\,T_K,t)$")
    a.set_title(r"(c) height at the Fermi level", fontsize=9)
    a.legend(frameon=False, fontsize=8, loc="lower right")
    fig.suptitle(rf"Weymann et al., PRB 92, 155435 (2015): $\Gamma=0\to{GAMMA:g}$, $U={U:g}$, $\varepsilon_d=-U/3$, $\Lambda=2$, $M_K=1024$")
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=130)
    shutil.copy(os.path.join(HERE, "figure.png"), os.path.join(REPO, "docs", "docs", "images", "tdnrg", "weymann_2015.png"))


if __name__ == "__main__":
    main()
