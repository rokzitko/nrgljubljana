#!/usr/bin/env python3
"""Nghiem and Costi, PRL 119, 156601 (2017), Figs. 1 and 2: the spectral function A(omega, t) after a quench.

Usage: run.py [BINDIR] [JOBS] [CASE ...]    (nrg, nrginit++, instantiate from BINDIR or PATH; JOBS parallel runs;
                                              CASE: A and/or B, default both)

Anderson model, flat band D = 1, Gamma = 1e-3, T -> 0 (here T = 1e-12), Lambda = 4, E_cut = 18, reference time
t = t2 > 0 [docs/docs/tdnrg.md, Spectral Function After the Quench]:
  quench A: eps = -15 Gamma, U = 30 Gamma (T_K^i = 3e-8) -> eps = -6 Gamma, U = 12 Gamma (T_K = 2.5e-5), N_z = 32;
  quench B: eps = -Gamma, U = 8 Gamma (mixed valence) -> eps = -4 Gamma, U = 8 Gamma (T_K = 1.0e-4), N_z = 64.
T_K = sqrt(Gamma U/2) exp(-pi U/(8 Gamma) + pi Gamma/(2U)) for the symmetric final Hamiltonians.

The paper reports: satellite peaks at omega = +-eps_f (= +-240 T_K for A, +-40 T_K for B) for all t > 0; a
structure on the scale T_K at the Fermi level that becomes the Kondo resonance for t >~ 1/T_K; pi Gamma A(0, t -> inf)
within 15% of the unitary value 1 (incomplete thermalization on the Wilson chain); for B, a low-energy structure that
initially exceeds 1/(pi Gamma) and asymmetric satellite weights at t T_K = 1e-4, equalized for t >~ 1/Gamma; the
Friedel sum rule of the initial state, pi Gamma A_i(0) = sin^2(pi n_i/2), within 3%.

Difference from the paper: E_cut = 18 instead of 24. With E_cut = 24 at Lambda = 4, the shells keep 500-1200 multiplets
(up to 2800 on shells 4-6, scales 0.26-0.06) and the n_a^2 n_b cost of the spectral weights is about 25 minutes per z;
E_cut = 18 takes about 1.5 minutes. The number of kept multiplets is also capped at 1200.
Each z is reduced to broadened spectra (reduced.npz in its run directory) and its weight file
tdnrg_spec_A_d-A_d.bin (about 0.2 GB) is deleted; the averages over z are averages of the reduced spectra (all
quantities are linear in the weights). Log-Gaussian broadening b = 0.3 (eta_0 = 0.3 of Nghiem and Costi, PRB 101,
075118 (2020)); A(0, t) also with Lorentzians of width |x|/N_z (their Lorentzian scheme). A(0, t) is evaluated at
|omega| = (0.01, 0.03, 0.1, 0.3) T_K (shown: 0.1 T_K), that of the initial equilibrium state at the same multiples of
T_K^i (T_K^i = 3e-8 for A; T_K for B). At t > 0, A(omega, t) is resolved only for omega >~ 1/t: below, single-z
spectra oscillate strongly in omega and the average over z converges slowly. Writes summary_<case>.dat and figure.png (copied to docs/docs/images/tdnrg/).
"""

import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from quench import QuenchSetup, read_customfdm, run_one  # noqa: E402
from tdnrgavg import equilibrium_cells, read_spec, spec_broadened, spec_lorentzian, spec_weights  # noqa: E402

GAMMA = 1e-3
B = 0.3


def kondo_temperature(U):
    return np.sqrt(GAMMA * U / 2) * np.exp(-np.pi * U / (8 * GAMMA) + np.pi * GAMMA / (2 * U))


CASES = {
    "A": dict(initial=dict(U=30 * GAMMA, eps=-15 * GAMMA), final=dict(U=12 * GAMMA, eps=-6 * GAMMA), TK=2.5e-5, TKi=3e-8, Nz=32,
              snaps=(1e-3, 1.0, 1e3)),
    "B": dict(initial=dict(U=8 * GAMMA, eps=-GAMMA), final=dict(U=8 * GAMMA, eps=-4 * GAMMA), TK=1.0e-4, TKi=1.0e-4, Nz=64,
              snaps=(1e-4, 1.0, 1e4)),
}
CURVE = np.logspace(-4, 4, 33)  # t T_K for A(0, t)
PROBE = np.array([1e-2, 3e-2, 1e-1, 3e-1])  # |omega|/T_K for the height at the Fermi level
SHOWN = 2  # 0.1 T_K


def setup(case):
    c = CASES[case]
    param = dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0, discretization="Z",
                 Lambda=4.0, Nmax=42, tri="old", keep=1200, keepenergy=18.0, keepmin=0, T=1e-12, ops="n_d A_d",
                 tdnrg_spec="A_d-A_d", tdnrg_tmin=1.0, tdnrg_tmax=1e9, specd="A_d-A_d", fdm="true", savebins="true",
                 broaden="false")
    return QuenchSetup(param=param, initial=dict(c["initial"], Gamma=GAMMA), final=dict(c["final"], Gamma=GAMMA))


def grid(TK):
    w = TK * np.logspace(-3, 4.5, 301)
    return w, np.concatenate((-w[::-1], w))


def reduce(final, case, Nz):
    """Broadened spectra of one z; deletes the weight file."""
    path = os.path.join(final, "reduced.npz")
    if os.path.isfile(path):
        return dict(np.load(path))
    c = CASES[case]
    TK = c["TK"]
    w, omega = grid(TK)
    cells = read_spec(os.path.join(final, "tdnrg_spec_A_d-A_d.bin"))
    times = np.array(list(c["snaps"]) + [np.inf])
    zero = np.concatenate((-PROBE[::-1], PROBE)) * TK

    def height(A):  # mean of +-omega for each probe
        return (A[len(PROBE):] + A[len(PROBE) - 1::-1]) / 2

    out = dict(times=times, omega=omega,
               snaps=np.array([spec_broadened(cells, omega, t / TK, B) for t in times]),
               curve=np.array([height(spec_broadened(cells, zero, t / TK, B)) for t in CURVE]),
               curve_inf=height(spec_broadened(cells, zero, np.inf, B)),
               curve_lor=np.array([height(spec_lorentzian(cells, zero, t / TK, 1 / Nz, relative=True)) for t in CURVE]),
               curve_lor_inf=height(spec_lorentzian(cells, zero, np.inf, 1 / Nz, relative=True)),
               rule=np.array([spec_weights(cells, t / TK)[1].sum() for t in np.concatenate(([0.0], CURVE, [np.inf]))]))
    for run, key, scale in ((".", "eq_f", TK), ("../i", "eq_i", c["TKi"])):
        eq = equilibrium_cells(os.path.join(final, run, "spec_FDM_dens_A_d-A_d.bin"))
        out[key] = spec_broadened(eq, omega, 0.0, B)
        out[key + "0"] = height(spec_broadened(eq, zero / TK * scale, 0.0, B))
        out["n_" + key[-1]] = read_customfdm(os.path.join(final, run, "customfdm"))["n_d"]
    np.savez(path, **out)
    os.remove(os.path.join(final, "tdnrg_spec_A_d-A_d.bin"))
    return out


def run_case(case, bindir, jobs):
    c = CASES[case]
    s = setup(case)
    root = os.path.join(HERE, f"run_{case}")

    def one(k):
        final = run_one(os.path.join(root, f"z{k}"), s, bindir, z=k / c["Nz"])
        return reduce(final, case, c["Nz"])

    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        parts = list(pool.map(one, range(1, c["Nz"] + 1)))
    avg = {key: np.mean([p[key] for p in parts], axis=0) for key in parts[0] if key not in ("times", "omega")}
    avg["times"], avg["omega"] = parts[0]["times"], parts[0]["omega"]
    avg["single"] = parts[-1]  # z = 1
    return avg


def summary(case, r):
    c = CASES[case]
    TK, pg = c["TK"], np.pi * GAMMA
    w, omega = grid(TK)
    eps_f = c["final"]["eps"]
    probes = ", ".join(f"{p:g}" for p in PROBE)
    fmt = lambda v: ", ".join(f"{pg * x:.3f}" for x in v)
    lines = [f"# Nghiem and Costi PRL 119, 156601 (2017), quench {case}: eps {c['initial']['eps'] / GAMMA:g} Gamma, U "
             f"{c['initial']['U'] / GAMMA:g} Gamma -> eps {eps_f / GAMMA:g} Gamma, U {c['final']['U'] / GAMMA:g} Gamma; "
             f"Gamma={GAMMA:g}, T_K={TK:.3g} (formula {kondo_temperature(c['final']['U']):.3g}), Lambda=4, E_cut=18 (paper: 24), "
             f"N_z={c['Nz']}, T=1e-12, log-Gaussian b={B}",
             f"# pi Gamma A at |omega| = ({probes}) T_K (initial state: the same multiples of T_K^i = {c['TKi']:.3g}):",
             f"#   initial state, equilibrium FDM: {fmt(r['eq_i0'])}; n_d = {r['n_i']:.4f}, Friedel sin^2(pi n_d/2) = {np.sin(np.pi * r['n_i'] / 2) ** 2:.4f}",
             f"#   final state, equilibrium FDM: {fmt(r['eq_f0'])}; n_d = {r['n_f']:.4f}",
             f"#   t -> inf, log-Gaussian: {fmt(r['curve_inf'])} (N_z avg), {fmt(r['single']['curve_inf'])} (z=1)",
             f"#   t -> inf, Lorentzian |x|/N_z: {fmt(r['curve_lor_inf'])} (N_z avg)",
             f"# sum rule: max |integral A - 1| over t > 0 = {np.max(np.abs(r['rule'][1:] - 1)):.4f} (N_z avg), "
             f"{np.max(np.abs(r['single']['rule'][1:] - 1)):.4f} (z=1); t -> inf: {r['rule'][-1] - 1:+.4f}; t=0: {r['rule'][0] - 1:.1e}"]
    pos, neg = omega > 30 * TK, omega < -30 * TK
    for label, A in [(f"t T_K = {t:g}", r["snaps"][k]) for k, t in enumerate(r["times"])] + [("equilibrium H_f", r["eq_f"])]:
        wp, wn = omega[pos][np.argmax(A[pos])], omega[neg][np.argmax(A[neg])]
        lines.append(f"# {label}: satellites at {wn / GAMMA:+.2f} Gamma ({wn / TK:+.0f} T_K), {wp / GAMMA:+.2f} Gamma "
                     f"({wp / TK:+.0f} T_K), heights pi Gamma A = {pg * A[neg].max():.3f}, {pg * A[pos].max():.3f}; "
                     f"max pi Gamma A(|omega| < 10 T_K) = {pg * A[np.abs(omega) < 10 * TK].max():.3f}")
    lines.append(f"# t*T_K, pi Gamma A at |omega| = ({probes}) T_K: log-Gaussian (N_z avg, {len(PROBE)} columns), "
                 f"Lorentzian (N_z avg, {len(PROBE)}), log-Gaussian (z=1, {len(PROBE)}); sum rule (N_z avg)")
    for k, t in enumerate(CURVE):
        row = np.concatenate((r["curve"][k], r["curve_lor"][k], r["single"]["curve"][k])) * pg
        lines.append(f"{t:.4e} " + " ".join(f"{v:.5f}" for v in row) + f" {r['rule'][k + 1]:.5f}")
    with open(os.path.join(HERE, f"summary_{case}.dat"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(l for l in lines if l.startswith("#")))


def figure(results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors = ("#2a7ab0", "#d1495b", "#3b9e5a", "#7a5195")
    fig, ax = plt.subplots(2, 3, figsize=(13.5, 7.6), constrained_layout=True)
    for row, case in enumerate(("A", "B")):
        if case not in results:
            continue
        r, c = results[case], CASES[case]
        TK, pg = c["TK"], np.pi * GAMMA
        w, omega = grid(TK)
        n = len(w)
        for a, side, label in ((ax[row, 0], slice(None, n), r"\omega<0"), (ax[row, 1], slice(n, None), r"\omega>0")):
            x = np.abs(omega[side]) / TK
            a.semilogx(x, pg * r["eq_f"][side], color="k", lw=2.4, alpha=0.3, label="equilibrium $H_f$")
            a.semilogx(x, pg * r["eq_i"][side], color="k", lw=1.0, ls=":", label="equilibrium $H_i$")
            for k, (t, col) in enumerate(zip(r["times"], colors)):
                a.semilogx(x, pg * r["snaps"][k][side], color=col, lw=1.2, label=rf"$tT_K={t:g}$")
            a.axvline(abs(c["final"]["eps"]) / TK, color="0.5", lw=0.6, ls="--")
            a.set_xlabel(rf"$|\omega|/T_K$, ${label}$")
            letter = ("ab", "de")[row][0 if side.start is None else 1]
            a.set_title(rf"({letter}) quench {case}, ${label}$, $N_z={c['Nz']}$, log-Gaussian $b={B}$", fontsize=9)
        ax[row, 0].set_ylabel(r"$\pi\Gamma A(\omega,t)$")
        ax[row, 0].legend(frameon=False, fontsize=7.5, loc="upper right")
        a = ax[row, 2]
        a.semilogx(CURVE, pg * r["curve"][:, SHOWN], color=colors[0], lw=1.5, label=rf"log-Gaussian $b={B}$, $N_z={c['Nz']}$")
        a.semilogx(CURVE, pg * r["curve_lor"][:, SHOWN], color=colors[1], lw=1.2, label=rf"Lorentzian $|x|/N_z$")
        a.axhline(pg * r["eq_f0"][SHOWN], color="k", lw=2.4, alpha=0.3, label="equilibrium $H_f$")
        a.axhline(pg * r["curve_inf"][SHOWN], color=colors[0], lw=0.8, ls="--", label=r"$t\to\infty$")
        a.set_xlabel(r"$tT_K$")
        a.set_ylabel(r"$\pi\Gamma A(\omega=0.1\,T_K,t)$")
        a.set_title(rf"({'cf'[row]}) quench {case}: height at the Fermi level", fontsize=9)
        a.legend(frameon=False, fontsize=7.5)
    fig.suptitle(r"Nghiem and Costi, PRL 119, 156601 (2017): $A(\omega,t)$ for $t>0$, $\Gamma=10^{-3}$, $\Lambda=4$, $E_{\rm cut}=18$")
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=130)
    shutil.copy(os.path.join(HERE, "figure.png"), os.path.join(REPO, "docs", "docs", "images", "tdnrg", "nghiem_costi_2017.png"))


def main():
    bindir = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    cases = sys.argv[3:] or ["A", "B"]
    results = {}
    for case in cases:
        results[case] = run_case(case, bindir, jobs)
        summary(case, results[case])
    figure(results)


if __name__ == "__main__":
    main()
