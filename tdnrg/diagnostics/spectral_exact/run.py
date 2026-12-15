#!/usr/bin/env python3
"""Spectral function after a quench: exact references and the effects of truncation (docs/docs/tdnrg-spectral-tests.md).

Usage: run.py [BINDIR] [JOBS]    (nrg, nrginit++, instantiate from BINDIR or PATH; JOBS parallel runs)

Anderson model, flat band D = 1, Gamma = 0.08; quench eps_d = -0.17, U = 0.7 -> eps_d = 0.05, U = 0.3 (as in
test/tdnrg/check_spectral.py).
1. Without truncation (Lambda = 2, three bath sites, T = 0.05): A(omega, t) of TDNRG against dense exact
   diagonalization, Lorentzian width eta = 0.05, for QS and for a complex U1 calculation (field rotated from x to
   the y-z plane, two bath sites).
2. With truncation (Lambda = 3, T = 1e-4, keepenergy E_cut = 6 and 10): the sum rule against t with and without
   a quench, for one z and averaged over N_z = 8; without a quench, A(omega, t) against the equilibrium FDM
   spectral function; for U = 0, A(omega, t) against the equilibrium spectral function of H_f, which it equals
   exactly in the continuum; for comparison, the equilibrium spectral function of the U = 0 final Hamiltonian at
   T = 0.01 and 0.03, which is also independent of T in the continuum. Log-Gaussian broadening b = 0.4.
Writes summary.dat and figure.png (copied to docs/docs/images/tdnrg/spectral_exact.png).
"""

import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "test", "tdnrg"))
sys.path.insert(0, os.path.join(REPO, "test", "scientific"))
from quench import QuenchSetup, run_quench, tool  # noqa: E402
from tdnrgavg import equilibrium_cells, read_spec, spec_broadened, spec_lorentzian, spec_weights  # noqa: E402
import check_quench as cq  # noqa: E402
from ed_siam import creation_operator, dense_hamiltonian, dense_quench_spectral, flat_band_model  # noqa: E402

GAMMA = 0.08
INITIAL, FINAL = cq.INITIAL, cq.FINAL
EXACT_TIMES = (0.0, 7.3, 50.0, np.inf)
OMEGA = np.linspace(-1.5, 1.5, 301)
ETA = 0.05
B = 0.4
NZ = 8


def concat(dirs, name):
    cells = []
    for d in dirs:
        c = read_spec(os.path.join(d, f"tdnrg_spec_{name}.bin"))
        c[:, 2:] /= len(dirs)
        cells.append(c)
    return np.concatenate(cells)


def equilibrium(dirs, sub="."):
    cells = []
    for d in dirs:
        c = equilibrium_cells(os.path.join(d, sub, "spec_FDM_dens_A_d-A_d.bin"))
        c[:, 2] /= len(dirs)
        cells.append(c)
    return np.concatenate(cells)


def truncated_setup(final, Ecut, initial=INITIAL):
    param = dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0, discretization="Z",
                 Lambda=3.0, Nmax=16, tri="old", keep=100000, keepenergy=Ecut, keepmin=20, T=1e-4, ops="A_d n_d",
                 tdnrg_spec="A_d-A_d", specd="A_d-A_d", fdm="true", savebins="true", broaden="false")
    return QuenchSetup(param=param, initial=initial, final=final, final_fdmexpv=False)


def main():
    bindir = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    tools = (tool(bindir, "nrg"), tool(bindir, "nrginit++"), tool(bindir, "instantiate"))
    work = os.path.join(HERE, "run_exact")
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    lines = []

    # 1. Exact references.
    spec = "tdnrg_spec_bins=1000000\ntdnrg_bins=10000000\n"
    exact = dict(Lambda=2.0, Nmax=2, keep=100000, keepenergy=-1, keepmin=0, T=0.05, ops="A_d n_d")
    root = cq.quench_case(tools, work, "qs", exact, FINAL, "tdnrg_spec=A_d-A_d\n" + spec)
    base = dict(D=1.0, Lambda=2.0, z=1.0, bath_sites=3)
    H = lambda p: dense_hamiltonian(flat_band_model(dict(base, epsilon_d=p["eps"], U=p["U"], Gamma=p["Gamma"])), (0, 0, 0))
    qs = dict(cells=read_spec(os.path.join(root, "f", "tdnrg_spec_A_d-A_d.bin")),
              ed=dense_quench_spectral(H(INITIAL), H(FINAL), 0.05, creation_operator(4, 0).T, EXACT_TIMES, OMEGA, ETA))
    field_i = dict(U=0.7, delta=0.05, Gamma=GAMMA, Bx=0.3, By=0, Bz=0)
    field_f = dict(U=0.7, delta=0.05, Gamma=GAMMA, Bx=0, By=0.4, Bz=0.1)
    common = cq.COMMON.format(**dict(dict(symtype="U1", variant="MAGFIELDXYZ", ops="A_d_u", band="flat", tri="old"),
                                     **dict(exact, Nmax=1, ops="A_d_u"))) + "options=COMPLEX\n"
    root = cq.direct_case(tools, work, "complex", common, field_i, field_f, "tdnrg_spec=A_d_u-A_d_u\n" + spec)
    m = flat_band_model(dict(base, bath_sites=2, epsilon_d=-0.3, U=0.7, Gamma=GAMMA))
    cx = dict(cells=read_spec(os.path.join(root, "f", "tdnrg_spec_A_d_u-A_d_u.bin")),
              ed=dense_quench_spectral(dense_hamiltonian(m, (0.3, 0, 0)), dense_hamiltonian(m, (0, 0.4, 0.1)), 0.05,
                                       creation_operator(3, 0).T, EXACT_TIMES, OMEGA, ETA))
    for label, r in (("QS, untruncated", qs), ("complex U1, untruncated", cx)):
        r["nrg"] = np.array([spec_lorentzian(r["cells"], OMEGA, t, ETA) for t in EXACT_TIMES])
        dev = np.max(np.abs(r["nrg"] - r["ed"]))
        rule = max(abs(spec_weights(r["cells"], t)[1].sum() - 1) for t in EXACT_TIMES)
        lines.append(f"{label}: max |A - ED| = {dev:.1e}, max |sum rule - 1| = {rule:.1e}")

    # 2. Truncation.
    times = np.concatenate(([0.0], np.logspace(-1, 6, 57), [np.inf]))
    trunc = {}
    for key, final, Ecut, initial in (("quench6", FINAL, 6.0, INITIAL), ("quench10", FINAL, 10.0, INITIAL),
                                      ("noquench6", INITIAL, 6.0, INITIAL),
                                      ("rlm6", dict(FINAL, U=0.0), 6.0, dict(INITIAL, U=0.0)),
                                      ("rlm10", dict(FINAL, U=0.0), 10.0, dict(INITIAL, U=0.0))):
        finals = run_quench(os.path.join(HERE, f"run_{key}"), truncated_setup(final, Ecut, initial), bindir, Nz=NZ, jobs=jobs)
        single, avg = concat(finals[-1:], "A_d-A_d"), concat(finals, "A_d-A_d")
        trunc[key] = dict(single=single, avg=avg, eq=equilibrium(finals), eq1=equilibrium(finals[-1:]),
                          rule1=np.array([spec_weights(single, t)[1].sum() - 1 for t in times]),
                          rule=np.array([spec_weights(avg, t)[1].sum() - 1 for t in times]))
        r = trunc[key]
        lines.append(f"{key}: sum rule - 1 at t=0: {r['rule'][0]:.1e}; max over t>0: {np.max(np.abs(r['rule1'][1:])):.3f} (z=1), "
                     f"{np.max(np.abs(r['rule'][1:])):.3f} (N_z={NZ}); t->inf: {r['rule1'][-1]:+.3f} (z=1), {r['rule'][-1]:+.3f} (N_z={NZ})")
    # Equilibrium spectral function of the U=0 final Hamiltonian at higher temperatures: A is independent of T for U=0,
    # so the deviations show the resolution of NRG spectra at |omega| < T, which also limits A(omega, t) of a hot state.
    hot = {}
    for T in (0.01, 0.03):
        rlm = dict(FINAL, U=0.0)
        s = truncated_setup(rlm, 6.0, rlm)
        s.param["T"] = T
        hot[T] = equilibrium(run_quench(os.path.join(HERE, f"run_hot_T{T:g}"), s, bindir, Nz=NZ, jobs=jobs))
    w = np.logspace(-4, 0.5, 181)
    omega = np.concatenate((-w[::-1], w))
    sel = np.abs(omega) >= 1e-3  # the reference itself has the artifact of log-Gaussian broadening at |omega| ~ T = 1e-4
    spectra = {}
    for key, snaps in (("noquench6", (0.0, 1e2, 1e4, np.inf)), ("rlm6", (0.0, 1e2, 1e4, np.inf)), ("rlm10", (0.0, 1e2, 1e4, np.inf))):
        r = trunc[key]
        eq = spec_broadened(r["eq"], omega, 0.0, B)
        cur = {t: spec_broadened(r["avg"], omega, t, B) for t in snaps}
        spectra[key] = (eq, cur)
        for t in snaps:
            lines.append(f"{key}: max over |omega| >= 1e-3 of |A(omega,t={t:g}) - A_eq| / max A_eq = "
                         f"{np.max(np.abs(cur[t] - eq)[sel]) / np.max(eq):.3f} (N_z={NZ}, b={B})")
    eq_rlm = spectra["rlm6"][0]
    for T, cells in hot.items():
        A = spec_broadened(cells, omega, 0.0, B)
        spectra[f"hot{T:g}"] = A
        lines.append(f"U=0 equilibrium FDM at T={T:g}: max over |omega| >= 1e-3 of |A - A(T=1e-4)| / max = "
                     f"{np.max(np.abs(A - eq_rlm)[sel]) / np.max(eq_rlm):.3f} (N_z={NZ}, b={B})")
    with open(os.path.join(HERE, "summary.dat"), "w") as f:
        f.write("# TDNRG spectral function after a quench: exact references and truncation (run.py)\n")
        f.write("".join(f"# {l}\n" for l in lines))
        f.write("# t  sum_rule-1: quench Ecut=6 (z=1, Nz)  quench Ecut=10 (z=1, Nz)  no quench Ecut=6 (z=1, Nz)  U=0 Ecut=6 (z=1, Nz)\n")
        for k, t in enumerate(times):
            f.write(f"{t:.4e} " + " ".join(f"{trunc[key]['rule1'][k]:+.4e} {trunc[key]['rule'][k]:+.4e}"
                                           for key in ("quench6", "quench10", "noquench6", "rlm6")) + "\n")
    print(open(os.path.join(HERE, "summary.dat")).read().split("# t ")[0])

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors = ("#2a7ab0", "#d1495b", "#3b9e5a", "#7a5195")
    fig, ax = plt.subplots(2, 3, figsize=(13.0, 7.4), constrained_layout=True)
    for a, (title, r) in zip(ax[0, :2], (("(a) QS, no truncation", qs), ("(b) complex U1, no truncation", cx))):
        for k, (t, c) in enumerate(zip(EXACT_TIMES, colors)):
            a.plot(OMEGA, r["nrg"][k], color=c, lw=1.2, label=f"$t={t:g}$")
            a.plot(OMEGA[::6], r["ed"][k][::6], "o", ms=3.5, mfc="none", color=c)
        a.set_xlabel(r"$\omega/D$")
        a.set_title(title + r": TDNRG (lines), ED (circles), $\eta=0.05$", fontsize=9)
    ax[0, 0].set_ylabel(r"$A_\uparrow(\omega,t)$")
    ax[0, 0].legend(frameon=False, fontsize=8)
    a = ax[0, 2]
    for key, c, label in (("quench6", colors[0], r"quench, $E_{\rm cut}=6$"), ("quench10", colors[1], r"quench, $E_{\rm cut}=10$"),
                          ("noquench6", colors[2], r"no quench, $E_{\rm cut}=6$"), ("rlm6", colors[3], r"$U=0$, $E_{\rm cut}=6$")):
        a.semilogx(times[1:-1], trunc[key]["rule1"][1:-1], color=c, lw=0.8, alpha=0.45)
        a.semilogx(times[1:-1], trunc[key]["rule"][1:-1], color=c, lw=1.5, label=label)
    a.axhline(0, color="k", lw=0.6)
    a.set_xlabel(r"$t\,D$")
    a.set_ylabel(r"$\int A(\omega,t)\,d\omega-1$")
    a.set_title(rf"(c) sum rule with truncation, $\Lambda=3$ (thin: $z=1$, thick: $N_z={NZ}$)", fontsize=9)
    a.legend(frameon=False, fontsize=8)
    for a, (key, title) in zip(ax[1], (("noquench6", r"(d) no quench, $E_{\rm cut}=6$"), ("rlm6", r"(e) $U=0$, $E_{\rm cut}=6$"))):
        eq, cur = spectra[key]
        a.semilogx(w, np.pi * GAMMA * eq[len(w):], color="k", lw=2.2, alpha=0.35, label="equilibrium FDM")
        for (t, A), c in zip(cur.items(), colors):
            a.semilogx(w, np.pi * GAMMA * A[len(w):], color=c, lw=1.1, label=rf"$tD={t:g}$")
        a.set_xlabel(r"$\omega/D$")
        a.set_title(title + rf", $N_z={NZ}$, $b={B}$", fontsize=9)
    a = ax[1, 2]
    a.semilogx(w, np.pi * GAMMA * eq_rlm[len(w):], color="k", lw=2.2, alpha=0.35, label=r"$T=10^{-4}$")
    for (T, c) in zip(hot, colors[1:]):
        a.semilogx(w, np.pi * GAMMA * spectra[f"hot{T:g}"][len(w):], color=c, lw=1.1, label=rf"$T={T:g}$")
    a.set_xlabel(r"$\omega/D$")
    a.set_title(rf"(f) $U=0$, equilibrium FDM of $H_f$ at $T$, $N_z={NZ}$, $b={B}$", fontsize=9)
    a.legend(frameon=False, fontsize=8)
    ax[1, 0].set_ylabel(r"$\pi\Gamma A(\omega>0,t)$")
    ax[1, 0].legend(frameon=False, fontsize=8)
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=130)
    shutil.copy(os.path.join(HERE, "figure.png"), os.path.join(REPO, "docs", "docs", "images", "tdnrg", "spectral_exact.png"))


if __name__ == "__main__":
    main()
