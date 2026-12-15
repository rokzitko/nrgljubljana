#!/usr/bin/env python3
"""Figures and summary tables for the discarded-weight examples.

    plot.py [CASE ...]     (default: all cases that have been run with run.sh)

For each case, writes CASE/summary.dat (one line per run) and CASE/figure.png. Needs numpy and matplotlib.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]  # fixed categorical order
TEXT2 = "#666666"
THRESHOLD = 1e-12  # Weichselbaum (2011): eps_D(chi=5%) <~ 1e-12 for converged SIAM data

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 150, "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "legend.fontsize": 8, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": TEXT2, "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.grid": True,
    "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "lines.linewidth": 1.6, "lines.markersize": 4,
})


def runs(case):
    out = []
    for line in (HERE / case / "runs").read_text().splitlines():
        if not line.strip():
            continue
        name, *ov = line.split()
        if (HERE / case / name / "discarded_weight.dat").exists():
            out.append((name, dict(kv.split("=", 1) for kv in ov)))
    return out


def read_dw(path):
    """Rows of discarded_weight.dat as a dict of numpy arrays, plus the header summary."""
    head = {}
    for line in path.read_text().splitlines():
        if line.startswith("# eps_D("):
            key, rest = line[2:].split("=", 1)
            head[key] = float(rest.split()[0])
    a = np.loadtxt(path, comments="#", ndmin=2)
    cols = "N ndx omega truncated kept total trace Emax window eps_chi eps_min rank_bound".split()
    d = {c: a[:, i] for i, c in enumerate(cols)}
    d["eps_D_chi"], d["eps_D_min"] = head["eps_D(chi)"], head["eps_D(min)"]
    return d


def read_table(path):
    """td, custom or customfdm: columns named by the last header row."""
    lines = path.read_text().splitlines()
    names = [l for l in lines if l.startswith("#")][-1][1:].split()
    a = np.loadtxt(path, comments="#", ndmin=2)
    return {n: a[:, i] for i, n in enumerate(names)}


def eps_profile(d, key="eps_chi"):
    """eps_n per Eq. (20): zero where no truncation occurred (shown as gaps on a log axis)."""
    e = np.where(d["truncated"] > 0, d[key], np.nan)
    return np.where(e > 0, e, np.nan)


def save(fig, case):
    fig.savefig(HERE / case / "figure.png", bbox_inches="tight")
    plt.close(fig)


def write_summary(case, header, rows):
    with open(HERE / case / "summary.dat", "w") as f:
        f.write("# " + " ".join(header) + "\n")
        for r in rows:
            f.write(" ".join(f"{x:.4e}" if isinstance(x, float) else str(x) for x in r) + "\n")


def threshold_line(ax):
    ax.axhline(THRESHOLD, color=TEXT2, lw=0.8, ls="--")
    ax.text(ax.get_xlim()[0], THRESHOLD * 1.6, " 1e-12", color=TEXT2, fontsize=7, va="bottom")


def impurity_td(case, name):
    """Impurity thermodynamics: td minus the band-only reference run with the same truncation (run.sh, ref.param)."""
    td, ref = read_table(HERE / case / name / "td"), read_table(HERE / case / name / "ref" / "td")
    if not np.allclose(td["T"], ref["T"], rtol=1e-9):
        raise SystemExit(f"{case}/{name}: td and ref/td have different temperatures")
    return {k: td[k] - ref[k] if k != "T" else td[k] for k in ("T", "<Sz^2>", "S")}


def max_td_error(td, ref, col):
    return float(np.max(np.abs(td[col] - ref[col])))


def case01():
    case = "01_keepenergy_sweep"
    rr = runs(case)
    ref_name = rr[-1][0]  # the largest keepenergy is the reference
    ref_imp, ref_fdm = impurity_td(case, ref_name), read_table(HERE / case / ref_name / "customfdm")
    rows = []
    for name, ov in rr:
        d = read_dw(HERE / case / name / "discarded_weight.dat")
        imp, fdm = impurity_td(case, name), read_table(HERE / case / name / "customfdm")
        rows.append((name, float(ov["keepenergy"]), d["eps_D_chi"], d["eps_D_min"], float(np.mean(d["kept"])),
                     int(np.max(d["kept"])), float(abs(fdm["n_d^2"][0] - ref_fdm["n_d^2"][0])),
                     max_td_error(imp, ref_imp, "<Sz^2>"), max_td_error(imp, ref_imp, "S"),
                     float(abs(fdm["n_d"][0] - 1.0)), float(imp["S"][-1]), float(imp["<Sz^2>"][-1])))
    write_summary(case, ["run", "keepenergy", "eps_D(chi)", "eps_D(min)", "mean_kept", "max_kept",
                         "|d<n_d^2>|_FDM", "max_N|dTchi_imp|", "max_N|dS_imp|", "|<n_d>-1|", "S_imp(last)",
                         "Tchi_imp(last)"], rows)
    rows = [r for r in rows if r[0] != ref_name]
    ek = np.array([r[1] for r in rows])
    eps, epsm = np.array([r[2] for r in rows]), np.array([r[3] for r in rows])
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13, 3.6))
    a.semilogy(ek, eps, "o-", color=SERIES[0], label=r"$\varepsilon_D(\chi=5\%)$")
    a.semilogy(ek, np.where(epsm > 0, epsm, np.nan), "s--", color=SERIES[1], label=r"$\varepsilon_D(\min)$")
    a.set_xlabel(r"keepenergy $E_K$ (units of $\omega_N$)")
    a.set_ylabel("discarded weight")
    a.set_title("(a) discarded weight vs truncation energy")
    threshold_line(a)
    a.legend(loc="upper right")
    err = np.array([r[6] for r in rows])
    b.loglog(eps, np.where(err > 0, err, np.nan), "o", color=SERIES[0], label=r"$|\Delta\langle n_d^2\rangle|$")
    x = np.logspace(np.log10(eps.min()), np.log10(eps.max()), 10)
    b.loglog(x, np.sqrt(x), color=TEXT2, lw=0.8, ls=":", label=r"$\sqrt{\varepsilon_D}$")
    b.set_xlabel(r"$\varepsilon_D(\chi=5\%)$")
    b.set_ylabel(f"error relative to {ref_name}")
    b.set_title(r"(b) FDM $\langle n_d^2\rangle$ at $T=10^{-8}$ vs $\varepsilon_D$")
    b.legend(loc="lower right")
    for k, (col, lab) in enumerate([(7, r"$\max_N|\Delta T\chi_\mathrm{imp}|$"), (8, r"$\max_N|\Delta S_\mathrm{imp}|$")]):
        e = np.array([r[col] for r in rows])
        c.semilogy(ek, np.where(e > 0, e, np.nan), "o-", color=SERIES[k + 1], label=lab)
    c.set_xlabel(r"keepenergy $E_K$")
    c.set_ylabel(f"error relative to {ref_name}")
    c.set_title("(c) single-shell impurity thermodynamics (td)")
    c.legend(loc="upper right")
    save(fig, case)


def case02():
    case = "02_keep_vs_keepenergy"
    rr = runs(case)
    fig, (a, b) = plt.subplots(2, 1, figsize=(7, 5.2), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
    rows = []
    for k, (name, ov) in enumerate(rr):
        d = read_dw(HERE / case / name / "discarded_weight.dat")
        lab = f"keep={ov['keep']}" if float(ov["keepenergy"]) < 0 else f"keepenergy={ov['keepenergy']}"
        a.semilogy(d["N"], eps_profile(d), ".-", color=SERIES[k], label=lab, lw=1.0)
        b.plot(d["N"], d["kept"], "-", color=SERIES[k], lw=1.2)
        rows.append((name, lab, d["eps_D_chi"], int(d["N"][np.nanargmax(eps_profile(d))]),
                     float(np.nanmax(eps_profile(d)) / np.nanmin(eps_profile(d))), float(np.mean(d["kept"]))))
    write_summary(case, ["run", "truncation", "eps_D(chi)", "N_max", "max/min_eps_n", "mean_kept"], rows)
    a.set_ylabel(r"$\varepsilon_N(\chi=5\%)$")
    a.set_title("discarded weight along the Wilson chain: fixed number of states vs fixed energy")
    threshold_line(a)
    a.legend(loc="lower left", ncol=2)
    b.set_xlabel("iteration $N$")
    b.set_ylabel("kept states")
    save(fig, case)


def case03():
    case = "03_n0_and_chi"
    rr = runs(case)
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    rows = []
    n0s = [(n, ov) for n, ov in rr if "discarded_weight_n0" in ov]
    chis = [(n, ov) for n, ov in rr if "discarded_weight_chi" in ov]
    ramp = plt.get_cmap("Blues")(np.linspace(0.35, 0.95, len(n0s)))
    for k, (name, ov) in enumerate(n0s):
        d = read_dw(HERE / case / name / "discarded_weight.dat")
        deficient = "# WARNING" in (HERE / case / name / "discarded_weight.dat").read_text()
        a.semilogy(d["N"], eps_profile(d), ":" if deficient else "-", color="#bbbbbb" if deficient else ramp[k],
                   lw=0.8 if deficient else 1.0, zorder=1 if deficient else 2,
                   label=f"$n_0$={ov['discarded_weight_n0']}" + (" (rank-deficient)" if deficient else ""))
        rows.append((name, int(ov["discarded_weight_n0"]), 0.05, d["eps_D_chi"], d["eps_D_min"],
                     int(np.sum((d["truncated"] > 0) & (d["eps_min"] == 0)))))
    ref = read_dw(HERE / case / "n0_6" / "discarded_weight.dat")
    ramp = plt.get_cmap("Oranges")(np.linspace(0.35, 0.95, len(chis) + 1))
    allchi = sorted([(float(ov["discarded_weight_chi"]), name) for name, ov in chis] + [(0.05, "n0_6")])
    for k, (chi, name) in enumerate(allchi):
        d = read_dw(HERE / case / name / "discarded_weight.dat")
        b.semilogy(d["N"], eps_profile(d), "-", color=ramp[k], lw=1.0, label=rf"$\chi$={chi:g}")
        if name != "n0_6":
            rows.append((name, 6, chi, d["eps_D_chi"], d["eps_D_min"],
                         int(np.sum((d["truncated"] > 0) & (d["eps_min"] == 0)))))
    b.semilogy(ref["N"], eps_profile(ref, "eps_min"), ":", color=SERIES[0], lw=1.2, label=r"$\min\rho_r$ ($\chi\to0$)")
    write_summary(case, ["run", "n0", "chi", "eps_D(chi)", "eps_D(min)", "shells_with_zero_min"], rows)
    a.set_ylim(1e-20, 1e-9)
    a.set_title(r"(a) number of traced-out shells $n_0$ ($\chi=5\%$)")
    b.set_title(r"(b) window fraction $\chi$ ($n_0=6$)")
    a.set_ylabel(r"$\varepsilon_N$")
    for ax in (a, b):
        ax.set_xlabel("iteration $N$")
        threshold_line(ax)
        ax.legend(loc="lower left", ncol=2)
    save(fig, case)


def last_levels(case, name, count=20):
    """Lowest level energies (units of omega_N) of the last two iterations, from flow.jsonl."""
    import json
    recs = [json.loads(l) for l in (HERE / case / name / "flow.jsonl").read_text().splitlines() if l.strip()]
    out = []
    for r in recs[-2:]:
        e = sorted(x[0] for x in r["levels"])[:count]
        out.append(np.array(e))
    return out


def level_error(case, name, ref):
    a, b = last_levels(case, name), last_levels(case, ref)
    return float(max(np.max(np.abs(x[:min(len(x), len(y))] - y[:min(len(x), len(y))])) for x, y in zip(a, b)))


def case04():
    case = "04_two_channel_kondo"
    rr = runs(case)
    ref_name = rr[-1][0]
    rows = []
    for name, ov in rr:
        d = read_dw(HERE / case / name / "discarded_weight.dat")
        rows.append((name, float(ov["keepenergy"]), d["eps_D_chi"], int(d["N"][np.nanargmax(eps_profile(d))]),
                     float(np.mean(d["kept"])), int(np.max(d["kept"])), level_error(case, name, ref_name)))
    write_summary(case, ["run", "keepenergy", "eps_D(chi)", "N_max", "mean_kept", "max_kept",
                         "max|dE|_last_levels"], rows)
    siam = HERE / "01_keepenergy_sweep" / "summary.dat"
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13, 3.6))
    a.semilogy([r[1] for r in rows], [r[2] for r in rows], "o-", color=SERIES[0], label="two-channel Kondo, $\\Lambda=3$")
    if siam.exists():
        s = np.genfromtxt(siam, comments="#", dtype=None, encoding=None)
        a.semilogy([r[1] for r in s][:-1], [r[2] for r in s][:-1], "s--", color=SERIES[1], label="SIAM (01), $\\Lambda=2$")
    a.set_xlabel(r"keepenergy $E_K$")
    a.set_ylabel(r"$\varepsilon_D(\chi=5\%)$")
    a.set_title("(a) discarded weight vs truncation energy")
    threshold_line(a)
    a.legend(loc="upper right")
    ramp = plt.get_cmap("Blues")(np.linspace(0.35, 0.95, len(rr)))
    for k, (name, ov) in enumerate(rr):
        d = read_dw(HERE / case / name / "discarded_weight.dat")
        b.semilogy(d["N"], eps_profile(d), "-", color=ramp[k], lw=1.0, label=f"$E_K$={ov['keepenergy']}")
    b.set_xlabel("iteration $N$")
    b.set_ylabel(r"$\varepsilon_N(\chi=5\%)$")
    b.set_title("(b) profile along the chain")
    threshold_line(b)
    b.set_ylim(bottom=1e-18)
    b.legend(loc="lower left", ncol=3)
    pts = [(r[2], r[6]) for r in rows if r[0] != ref_name and r[6] > 0]
    c.loglog([p[0] for p in pts], [p[1] for p in pts], "o", color=SERIES[0])
    for r in rows:
        if r[0] != ref_name and r[6] > 0:
            c.annotate(f"$E_K$={r[1]:g}", (r[2], r[6]), textcoords="offset points", xytext=(5, -3), fontsize=7,
                       color=TEXT2)
    c.set_xlabel(r"$\varepsilon_D(\chi=5\%)$")
    c.set_ylabel(f"max |$\\Delta E$| (units of $\\omega_N$)")
    c.set_title(f"(c) lowest 20 levels of the last two shells vs {ref_name}")
    save(fig, case)


def flow_lines(path, emax, parity):
    """Levels below emax of the records with N of the given parity, as {(sector, k): ([N], [E])}."""
    import json
    lines = {}
    for l in path.read_text().splitlines():
        if not l.strip():
            continue
        r = json.loads(l)
        if r["N"] % 2 != parity:
            continue
        count = {}
        for E, I, _mult, _kept in r["levels"]:
            key = tuple(I)
            k = count.get(key, 0)
            count[key] = k + 1
            if E <= emax:
                xs, ys = lines.setdefault((key, k), ([], []))
                xs.append(r["N"])
                ys.append(E)
    return lines


def case05():
    case = "05_entanglement_flow"
    name = runs(case)[0][0]
    d = HERE / case / name
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.5, 3.8))
    # (|Q|, 2S+1) of the sectors at even N; +Q and -Q are degenerate by particle-hole symmetry and share a colour
    sectors = [(0, 1), (0, 3), (1, 2), (2, 1)]
    labels = {(0, 1): "Q=0, S=0", (0, 3): "Q=0, S=1", (1, 2): "Q=±1, S=1/2", (2, 1): "Q=±2, S=0"}
    for ax, path, emax, ylabel, title in (
            (a, d / "flow.jsonl", 2.5, r"$E/\omega_N$", "(a) energy flow, even $N$"),
            (b, d / "entanglement" / "flow.jsonl", 14, r"$\xi_r-\xi_0=-\ln(\rho_r/\rho_{\max})$",
             r"(b) entanglement flow of $\rho^{[n;6]}$, even $N$")):
        seen = set()
        for (I, k), (xs, ys) in sorted(flow_lines(path, emax, 0).items(), key=lambda t: t[0][1]):
            I = (abs(I[0]), I[1])
            if I in sectors:
                c = SERIES[sectors.index(I)]
                lab = labels[I] if I not in seen else None
                seen.add(I)
                ax.plot(xs, ys, color=c, lw=1.2, label=lab)
            else:
                ax.plot(xs, ys, color="#c8c8c8", lw=0.6, zorder=0)
        ax.set_xlabel("$N$")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.set_ylim(-0.05 * emax, emax)
    handles, labs = a.get_legend_handles_labels()
    hb, lb = b.get_legend_handles_labels()
    order = [l for l in labels.values() if l in labs or l in lb]
    hl = dict(zip(labs + lb, handles + hb))
    fig.legend([hl[l] for l in order], order, loc="upper center", ncol=len(order), bbox_to_anchor=(0.5, 1.04))
    fig.tight_layout()
    save(fig, case)
    dw = read_dw(d / "discarded_weight.dat")
    write_summary(case, ["run", "eps_D(chi)", "eps_D(min)"], [(name, dw["eps_D_chi"], dw["eps_D_min"])])


CASES = {"01_keepenergy_sweep": case01, "02_keep_vs_keepenergy": case02, "03_n0_and_chi": case03,
         "04_two_channel_kondo": case04, "05_entanglement_flow": case05}

if __name__ == "__main__":
    for c in sys.argv[1:] or [c for c in CASES if runs(c)]:
        CASES[c]()
        print(f"{c}: figure.png, summary.dat")
