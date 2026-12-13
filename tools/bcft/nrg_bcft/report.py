"""Render the saved analysis; no assignments or fits are recomputed here."""

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory


def label(row):
    return f"({row['spin2']};{row['dynkin']})"


def number(x):
    return "--" if x is None else f"{x:.5f}"


def parent_labels(text):
    labels = []
    for entry in text.split(";"):
        if entry:
            tower, copies = entry.split(":")
            j, a, grade = tower.split(",")
            labels.append(f"$({j},{a})_{{{grade}}}$" + (rf"$\times {copies}$" if copies != "1" else ""))
    return ", ".join(labels) or "--"


def tex_tables(data, directory):
    run = data["runs"][0]
    layout = r"\begingroup\small\setlength{\tabcolsep}{2.5pt}"
    end = r"\bottomrule\end{longtable}\endgroup"
    with (directory/"levels.tex").open("w") as out:
        print(layout, r"\begin{longtable}{@{}rlp{2.6cm}rrrl@{}}\toprule", file=out)
        print(r"Sites & $(2j;\mathbf a)$ & Parent $(2j,a)_g$ & $h-h_0$ & $E/\gamma$ & Residual & Assignment \\\midrule\endhead", file=out)
        last = {p: max(c["shell"] for c in run["coverage"] if c["parity"] == p)
                for p in {c["parity"] for c in run["coverage"]}}
        for row in run["matches"]:
            if row["shell"] != last[row["parity"]]:
                continue
            print(f"{row['shell']+1} & ${label(row)}$ & {parent_labels(row['parents'])} & {row['gap'] or '--'} & "
                  f"{number(row['measured'])} & {number(row['residual'])} & {row['status']} " + r"\\", file=out)
        print(end, file=out)
    with (directory/"fits.tex").open("w") as out:
        print(layout, r"\begin{longtable}{@{}llrlrrr@{}}\toprule", file=out)
        print(r"Parity & $(2j;\mathbf a)$ & $h-h_0$ & Fit & Gap limit & $\Delta$ & Window shift \\\midrule\endhead", file=out)
        for r in run["fits"]:
            print(f"{r['parity']} & ${label(r)}$ & {r['gap']} & {r['model']} & {number(r['gap_limit'])} & "
                  f"{number(r['exponent'])} & {number(r['window_shift'])} " + r"\\", file=out)
        print(end, file=out)
    with (directory/"operators.tex").open("w") as out:
        print(layout, r"\begin{longtable}{@{}llrlp{3.4cm}@{}}\toprule", file=out)
        print(r"$(2j;\mathbf a)$ & $x$ & Grade & Classification & Perturbation \\\midrule\endhead", file=out)
        for row in data["operators"]:
            if row["fermion_parity"] == "even" and (Fraction(row["weight"]) <= 1 or row["leading_irrelevant"]):
                probe = row["probe"] or ("leading symmetric" if row["leading_irrelevant"] else "")
                print(f"${label(row)}$ & {row['weight']} & {row['grade']} & {row['classification']} & {probe} " + r"\\", file=out)
        print(end, file=out)


def diagrams(data, directory, formats):
    from matplotlib.figure import Figure
    from matplotlib import rc_context

    def save(figure, name):
        for ext in formats:
            figure.savefig(directory/f"{name}.{ext}", bbox_inches="tight")

    colors = ("#0072b2", "#d55e00", "#009e73", "#cc79a7", "#e69f00", "#332288")
    run = data["runs"][0]
    with rc_context({"font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none"}):
        flow = Figure(figsize=(8, 5), layout="constrained")
        axes = flow.subplots(2, 2, sharex="col", squeeze=False)
        towers = Figure(figsize=(8, 4), layout="constrained")
        tower_axes = towers.subplots(1, 2, sharey=True)
        for col, parity in enumerate(("even", "odd")):
            ax, residual = axes[:, col]
            rows = [r for r in run["matches"] if r["parity"] == parity and r["measured"] is not None]
            ax.scatter([r["shell"] for r in rows], [r["measured"] for r in rows], s=1.5, color=".7", rasterized=True)
            groups = defaultdict(list)
            for r in rows:
                if r["status"] in ("matched", "shared"):
                    groups[Fraction(r["gap"]), r["spin2"], r["dynkin"], r["shell"]].append(r)
            series = defaultdict(dict)
            for (gap, spin, bath, n), group in groups.items():
                if len(group) == group[0]["expected"]:
                    series[gap, spin, bath][n] = sum(r["measured"] for r in group)/len(group)
            # Label a small number of branches directly in the legend. Keep all
            # other measured multiplets as points to show coverage and crossover.
            for i, ((gap, j, bath), shells) in enumerate(sorted(series.items())[:6]):
                ns = range(min(shells), max(shells)+1, 2)
                y = [shells.get(n, float("nan")) for n in ns]
                color = colors[i]
                ax.axhline(float(gap), lw=.5, ls=":", color=color)
                ax.plot(ns, y, lw=1, color=color, label=f"({j};{bath})  {gap}")
                residual.plot(ns, [v-float(gap) for v in y], color=color, lw=1)
            if series:
                ax.legend(fontsize=6, ncol=2, loc="upper left", framealpha=.9)
            ax.set(title=f"{parity.capitalize()} bath sites", ylim=(-.05, data["limit"]+.15))
            residual.axhline(0, color=".4", ls=":", lw=.7)
            residual.set_xlabel("Wilson shell $n$")
            if col == 0:
                ax.set_ylabel(r"$E/\gamma_n$")
                residual.set_ylabel(r"$E/\gamma_n-(h-h_0)$")
            panel = tower_axes[col]
            columns = defaultdict(lambda: defaultdict(int))
            for r in data["towers"][parity]:
                g = Fraction(r["gap"])
                if g <= data["limit"]:
                    columns[r["primary_2j"], r["primary_a"]][g] += r["copies"]
            for i, (primary, grades) in enumerate(sorted(columns.items())):
                for gap, copies in grades.items():
                    panel.plot([i-.25, i+.25], [float(gap)]*2, lw=1.4, color=colors[i%6])
                    panel.annotate(str(copies), (i, float(gap)), xytext=(0, 3), textcoords="offset points", ha="center", fontsize=7)
            panel.set_xticks(range(len(columns)), [f"{j},{a}" for j, a in sorted(columns)], rotation=60)
            panel.set(title=f"{parity.capitalize()} bath sites", xlabel=r"Parent $(2j,a)$")
        tower_axes[0].set_ylabel(r"$h-h_0$  (labels: multiplet copies)")
        flow.suptitle(f"Spin Kondo strip: k={data['channels']}, S={data['spin']}, Λ={run['lambda']}")
        save(flow, "flow")
        save(towers, "towers")


def render(data, directory, formats):
    formats = set(formats.split(","))
    if not formats or formats - {"pdf", "svg", "tex"}:
        raise ValueError("Formats must be selected from pdf,svg,tex")
    with TemporaryDirectory(dir=directory) as tmp:
        staged = Path(tmp)
        if "tex" in formats:
            tex_tables(data, staged)
        if formats - {"tex"}:
            diagrams(data, staged, formats - {"tex"})
        for file in staged.iterdir():
            file.replace(directory/file.name)
