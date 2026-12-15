#!/usr/bin/env python3
"""Render a flowviewer figure with matplotlib.

The flowviewer exports figure.json: the viewer state (settings that reproduce the plot in the viewer, with the input
file hashes) and the resolved figure description (sizes in points, data coordinates, ticks, labels, colours). This
script renders the resolved figure, so the output matches the viewer without recomputing anything.

    python3 flowfigure.py figure.json [-o figure.pdf] [--usetex]

Without arguments, the script renders the JSON file with its own base name (the viewer saves base.py next to
base.json), writing base.pdf.

Requires numpy and matplotlib. Edit the returned Figure in your own script by importing render():

    from flowfigure import render
    fig = render(json.load(open("figure.json")))
"""

import argparse
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import patheffects  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

LEGEND_LOC = {"upper right": "upper right", "upper left": "upper left", "lower right": "lower right",
              "lower left": "lower left"}
FAMILIES = {"serif": ["Times New Roman", "Times", "STIXGeneral", "DejaVu Serif"],
            "sans-serif": ["Helvetica", "Arial", "DejaVu Sans"]}


def _ls(dash, solid="-"):
    """matplotlib line style of an SVG dash array "a,b,..." (in pt; dashes are not scaled by the line width)."""
    if not dash:
        return solid
    v = [float(x) for x in str(dash).replace(",", " ").split()]
    return (0, tuple(v + v if len(v) % 2 else v))


def _layout(fig):
    """Panel rectangles in figure fractions (left, bottom, width, height), as FV.layout in plot.js."""
    m = fig["margins"]
    W, H = fig["width_pt"], fig["height_pt"]
    w = W - m["left"] - m["right"]
    h = H - m["top"] - m["bottom"] - fig["gap_pt"] * (len(fig["panels"]) - 1)
    tot = sum(p.get("ratio", 1) for p in fig["panels"])
    y = m["top"]
    rects = []
    for p in fig["panels"]:
        ph = h * p.get("ratio", 1) / tot
        rects.append((m["left"] / W, 1 - (y + ph) / H, w / W, ph / H))
        y += ph + fig["gap_pt"]
    return rects


def render(spec, usetex=False):
    """Return a matplotlib Figure for a figure description or a full figure.json (with key "figure")."""
    fig = spec["figure"] if "figure" in spec and "panels" not in spec else spec
    generic = fig["font"].get("generic", "serif")
    fs = fig["font"]["size"]
    rc = {"font.size": fs, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
          "xtick.minor.width": 0.5, "ytick.minor.width": 0.5, "xtick.major.size": 3.0, "ytick.major.size": 3.0,
          "xtick.minor.size": 1.6, "ytick.minor.size": 1.6, "xtick.direction": "in", "ytick.direction": "in",
          "xtick.top": True, "ytick.right": True, "text.usetex": usetex, "pdf.fonttype": 42, "ps.fonttype": 42,
          "lines.scale_dashes": False,
          "svg.fonttype": "none"}
    if generic in FAMILIES:
        rc["font.family"] = generic
        rc["font." + generic] = FAMILIES[generic]
        rc["mathtext.fontset"] = "stix" if generic == "serif" else "dejavusans"
    with plt.rc_context(rc):
        f = plt.figure(figsize=(fig["width_pt"] / 72, fig["height_pt"] / 72))
        xa = fig["xaxis"]
        rects = _layout(fig)
        axes = []
        for k, (p, r) in enumerate(zip(fig["panels"], rects)):
            ax = f.add_axes(r)
            axes.append(ax)
            ya = p["yaxis"]
            for hl in p.get("hlines", []):
                ax.axhline(hl["y"], color=hl["color"], lw=hl["lw"], ls=_ls(hl.get("dash")))
            for vl in fig.get("vlines", []):
                ax.axvline(vl["x"], color=vl["color"], lw=vl["lw"], ls=_ls(vl.get("dash")))
            for s in p["series"]:
                ms = s.get("ms", 0) or 0
                marker = s.get("marker") if ms > 0 else None
                ax.plot(s["x"], s["y"], color=s["color"], lw=s.get("lw", 0) or 0,
                        ls=_ls(s.get("dash")) if (s.get("lw", 0) or 0) > 0 else "none", marker=marker,
                        ms=ms, mew=0.6, mfc=s["color"] if s.get("filled", True) else "none", solid_joinstyle="round",
                        solid_capstyle="round", clip_on=True)
            if xa["log"]:
                ax.set_xscale("log")
            if ya["log"]:
                ax.set_yscale("log")
            ax.set_xlim(xa["min"], xa["max"])
            ax.set_ylim(ya["min"], ya["max"])
            ax.set_xticks(xa["ticks"])
            ax.set_xticks(xa.get("minor", []), minor=True)
            ax.set_yticks(ya["ticks"])
            ax.set_yticks(ya.get("minor", []), minor=True)
            ax.set_yticklabels(ya["ticklabels"])
            # all labelled ticks come from the description: no automatic labels at the minor ticks of log axes
            ax.xaxis.set_minor_formatter(NullFormatter())
            ax.yaxis.set_minor_formatter(NullFormatter())
            if k == len(fig["panels"]) - 1:
                ax.set_xticklabels(xa["ticklabels"])
                ax.set_xlabel(xa["label"])
                ax.xaxis.set_label_coords(0.5, -(3 + 2.2 * fs + 2 - 0.8 * fs) / (r[3] * fig["height_pt"]))
            else:
                ax.set_xticklabels([])
            ax.set_ylabel(ya["label"])
            ax.yaxis.set_label_coords(-(ya.get("labelpad", 30)) / (r[2] * fig["width_pt"]), 0.5)
            ax.yaxis.label.set_verticalalignment("center")
            for t in p.get("texts", []):
                tr = {"data": ax.transData, "axes": ax.transAxes, "ydata": ax.get_yaxis_transform(),
                      "xdata": ax.get_xaxis_transform()}[t.get("coords", "axes")]
                halo = [patheffects.withStroke(linewidth=2.5, foreground="white")] if t.get("halo") else None
                ax.text(t["x"], t["y"], t["text"], transform=tr, color=t.get("color", "#000"), fontsize=t.get("size", fs),
                        ha=t.get("ha", "left"), va="center", clip_on=False, path_effects=halo)
            lg = p.get("legend")
            if lg and lg["entries"] and lg.get("loc", "none") != "none":
                handles = [Line2D([], [], color=e["color"], lw=max(e.get("lw", 0), 1) if e.get("lw", 0) else 0,
                                  ls=_ls(e.get("dash")) if e.get("lw", 0) else "none", marker=e.get("marker") or None,
                                  mfc=e["color"] if e.get("filled", True) else "none",
                                  ms=e.get("ms", 4) if e.get("marker") else 0) for e in lg["entries"]]
                kw = dict(fontsize=lg.get("fontsize", fs), ncol=lg.get("ncol", 1), frameon=True, framealpha=0.85,
                          edgecolor="#cccccc", fancybox=False, handlelength=1.4, borderpad=0.3, labelspacing=0.25,
                          handletextpad=0.4, borderaxespad=0.3)
                if lg["loc"] == "outside right":
                    leg = ax.legend(handles, [e["label"] for e in lg["entries"]], loc="upper left",
                                    bbox_to_anchor=(1.01, 1.0), **kw)
                else:
                    leg = ax.legend(handles, [e["label"] for e in lg["entries"]], loc=LEGEND_LOC.get(lg["loc"], "best"), **kw)
                leg.get_frame().set_linewidth(0.5)
        return f


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    default = os.path.splitext(os.path.abspath(sys.argv[0]))[0] + ".json"
    ap.add_argument("figure", nargs="?", default=default, help="figure.json exported by the flowviewer (default: %(default)s)")
    ap.add_argument("-o", "--output", help="output file (format from the extension; default: figure.pdf)")
    ap.add_argument("--usetex", action="store_true", help="typeset labels with LaTeX")
    ap.add_argument("--dpi", type=float, default=300, help="resolution of raster output")
    a = ap.parse_args(argv)
    with open(a.figure, encoding="utf-8") as fh:
        spec = json.load(fh)
    out = a.output or (a.figure[:-5] if a.figure.endswith(".json") else a.figure) + ".pdf"
    render(spec, usetex=a.usetex).savefig(out, dpi=a.dpi)
    print(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
