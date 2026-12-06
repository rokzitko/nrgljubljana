// Parameter sweeps: quantities of a set of runs as functions of a parameter. Each point is one run; the quantities
// are the plateau values of the Fermi-liquid fit (analysis.js) or the levels at a fixed iteration N.
"use strict";
var FV = (typeof FV !== "undefined") ? FV : (typeof require !== "undefined" ? require("./plot.js") : {});
if (typeof module !== "undefined") module.exports = FV;

(function (FV) {
  // Sweep settings (state.view.sweep). show: draw the sweep figure instead of the flow; pattern: glob of run paths
  // (* within a path component, ** across), runs: the matched paths; x: expression of the x value (empty: the first
  // parameter that differs between the runs); panels: null for the defaults; N: iteration of "levels" panels (null:
  // the largest N of the selected parity present in all runs).
  FV.defaultSweep = function () {
    return { show: false, pattern: "", runs: [], x: "", xlog: false, xmin: null, xmax: null, xlabel: null, panels: null, N: null };
  };
  FV.defaultSweepPanels = function () {
    const p = (expr, log) => ({ expr: expr, label: null, log: !!log, min: null, max: null });
    return [p("delta"), p("TK", true), p("R")];
  };

  // Glob of run paths: * and ? within a path component, ** across components.
  FV.globMatch = function (pattern, path) {
    const re = String(pattern).trim().replace(/[.+^${}()|[\]\\]/g, "\\$&").replace(/\*\*/g, "\u0000").replace(/\*/g, "[^/]*")
      .replace(/\?/g, "[^/]").replace(/\u0000/g, ".*");
    return new RegExp("^" + re + "$").test(path);
  };

  // Expressions of a sweep: plateau values of the Fermi-liquid fit by their names (delta, TK, ...), parameters of the
  // param file as p.NAME (p.U, p.Gamma, p.delta), pi.
  FV.compileSweepExpr = function (expr) {
    const ids = Object.keys(FV.QP_VARS);
    // eslint-disable-next-line no-new-func
    const f = new Function("p", ...ids, "pi", "return (" + expr + ");");
    return (v) => {
      try { return Number(f(v.p, ...ids.map((k) => (v.qp[k] === undefined ? NaN : v.qp[k])), Math.PI)); } catch (e) { return NaN; }
    };
  };

  // Axis label of an expression: p.U -> $U$, p.Gamma -> $\Gamma$, p.delta -> delta (upright: in the Anderson model
  // delta is the asymmetry parameter, not the phase shift), a quantity of the fit -> its label.
  FV.sweepLabel = function (expr) {
    const e = String(expr).replace(/\s+/g, "");
    const m = e.match(/^p\.([A-Za-z]+)(\d*)$/);
    if (m) {
      const base = m[1] === "Gamma" || m[1] === "Lambda" ? "\\" + m[1] : m[1].length === 1 ? m[1] : "\\mathrm{" + m[1] + "}";
      return "$" + base + (m[2] ? "_{" + m[2] + "}" : "") + "$";
    }
    if (FV.QP_VARS[e]) return FV.qpLabel(e);
    return "$\\mathrm{" + e.replace(/p\./g, "").replace(/[{}\\$]/g, "") + "}$";
  };

  // Values of every run: parameters, plateau values of the fit, and the summary (for the table).
  function runValues(run, set) {
    const S = FV.qpSummary(run, { parity: set.parity === "auto" || set.parity === undefined ? null : Number(set.parity) });
    const qp = {};
    for (const [k, v] of Object.entries(S.values)) qp[k] = v.value;
    return { run: run, p: FV.runParams(run), qp: qp, summary: S };
  }

  // Break a series at non-finite values: [{x, y, info}] -> list of segments.
  function segments(pts) {
    const out = [[]];
    for (const q of pts) {
      if (Number.isFinite(q.x) && Number.isFinite(q.y)) out[out.length - 1].push(q);
      else if (out[out.length - 1].length) out.push([]);
    }
    return out.filter((s) => s.length);
  }

  function axisPanel(ps, series, xr, ratio, fs, defaultLabel) {
    let y0 = Infinity, y1 = -Infinity;
    for (const s of series) s.x.forEach((x, i) => {
      const y = s.y[i];
      if (Number.isFinite(y) && x >= xr[0] && x <= xr[1] && (!ps.log || y > 0)) { y0 = Math.min(y0, y); y1 = Math.max(y1, y); }
    });
    if (!Number.isFinite(y0)) { y0 = ps.log ? 0.1 : 0; y1 = 1; }
    const num = (v) => (v === null || v === undefined || v === "" || !Number.isFinite(Number(v)) ? null : Number(v));
    let a = num(ps.min), b = num(ps.max);
    const pad = FV.autoPad(y0, y1);
    if (a === null) a = ps.log ? y0 / 1.3 : y0 - pad;
    if (b === null) b = ps.log ? y1 * 1.3 : y1 + pad;
    if (!(b > a)) { a -= 0.5 * (Math.abs(a) || 1); b = a + (Math.abs(a) || 1); }
    const ticks = FV.parseTickList(ps.ticks) || (ps.log ? FV.logTicks(a, b) : FV.niceTicks(a, b, 4));
    return {
      ratio: ratio,
      yaxis: { min: a, max: b, log: !!ps.log, label: ps.label || defaultLabel, ticks: ticks,
               ticklabels: ticks.map((t) => FV.tickLabel(t, !!ps.log)), minor: ps.log ? FV.minorLogTicks(a, b) : [] },
      series: series,
      legend: { entries: [], loc: "none", ncol: 1, fontsize: fs * 0.85 },
      texts: [],
      hlines: (FV.parseTickList(ps.hlines) || []).map((yv) => ({ y: yv, color: "#888888", lw: 0.5, dash: "2,2" })),
    };
  }

  // Sweep figure. runs: run objects of state.view.sweep.runs (null where not loaded). Returns {fig, warnings, table}
  // with table = {columns, rows} (one row per run, sorted by x) for export.
  FV.buildSweepFigure = function (runs, state) {
    const set = state.view.sweep, st = state.style, F = state.figure, view0 = state.view;
    const fs = Number(F.font_size) || 9;
    const warnings = [];
    const missing = set.runs.filter((p, i) => !runs[i]);
    if (missing.length) warnings.push("Sweep: " + missing.length + " run(s) not loaded (" + missing.slice(0, 3).join(", ") + (missing.length > 3 ? ", …" : "") + ").");
    let rs = runs.filter(Boolean);
    if (rs.length) {
      const sym = rs[0].symtype;
      const bad = rs.filter((r) => r.symtype !== sym);
      if (bad.length) warnings.push("Sweep: runs with a symmetry other than " + sym + " skipped (" + bad.map((r) => r.path).join(", ") + ").");
      rs = rs.filter((r) => r.symtype === sym);
    }
    const varied = FV.variedParams(rs);
    const xexpr = set.x && String(set.x).trim() ? String(set.x).trim() : varied.length ? "p." + (varied.find((k) => !FV.TECHNICAL_PARAMS.has(k)) || varied[0]) : "";
    if (!xexpr) warnings.push("Sweep: no parameter differs between the runs; give the x expression.");
    let fx;
    try { fx = xexpr ? FV.compileSweepExpr(xexpr) : () => NaN; } catch (e) { warnings.push("Sweep x: " + e.message); fx = () => NaN; }
    const an = view0.an || FV.defaultAnalysis();
    const vals = rs.map((r) => Object.assign(runValues(r, an), {})).map((v) => Object.assign(v, { x: fx(v) }));
    vals.sort((a, b) => a.x - b.x);
    for (const v of vals) if (!Number.isFinite(v.x)) warnings.push("Sweep: x is not a number for " + v.run.path + ".");
    const xs = vals.map((v) => v.x).filter(Number.isFinite);
    let xlo = Math.min(...xs), xhi = Math.max(...xs);
    if (!xs.length) { xlo = set.xlog ? 0.1 : 0; xhi = 1; }
    const num = (v) => (v === null || v === undefined || v === "" || !Number.isFinite(Number(v)) ? null : Number(v));
    if (set.xlog) {
      const pos = xs.filter((x) => x > 0);
      xlo = pos.length ? Math.min(...pos) / 1.2 : 0.1; xhi = pos.length ? Math.max(...pos) * 1.2 : 1;
    } else { const pad = 0.04 * (xhi - xlo || Math.abs(xhi) || 1); xlo -= pad; xhi += pad; }
    if (num(set.xmin) !== null) xlo = num(set.xmin);
    if (num(set.xmax) !== null) xhi = num(set.xmax);
    if (!(xhi > xlo)) xhi = xlo + 1;
    const xr = [xlo, xhi];

    const panels = [];
    const tableCols = ["path", "x"], tableVals = vals.map((v) => [v.run.path, v.x]);
    const specs = set.panels && set.panels.length ? set.panels : FV.defaultSweepPanels();
    const nPanels = specs.length;
    for (const ps of specs) {
      const expr = String(ps.expr || "").trim();
      if (expr === "levels") {
        const lv = levelsPanel(vals, ps, set, view0, st, fs, xr, warnings);
        if (lv) { panels.push(lv.panel); lv.columns.forEach((c, j) => { tableCols.push(c); vals.forEach((v, i) => tableVals[i].push(lv.rows[i][j])); }); }
        continue;
      }
      let f;
      try { f = FV.compileSweepExpr(expr); } catch (e) { warnings.push("Sweep panel '" + expr + "': " + e.message); continue; }
      const pts = vals.map((v) => {
        const y = f(v);
        return { x: v.x, y: y, info: { text: v.run.path + "\n" + xexpr + " = " + v.x + "\n" + expr + " = " + (Number.isFinite(y) ? y.toPrecision(7) : "–") +
          (v.summary.window ? "\nplateau N = " + v.summary.window.join("…") : "\nno Fermi-liquid plateau") } };
      });
      tableCols.push(expr);
      pts.forEach((q, i) => tableVals[i].push(Number.isFinite(q.y) ? q.y : null));
      const series = segments(pts).map((seg) => ({ x: seg.map((q) => q.x), y: seg.map((q) => q.y), color: "#000000", lw: st.lw,
                                                 marker: "o", ms: st.ms, filled: true, info: seg.map((q) => q.info) }));
      panels.push(axisPanel(ps, series, xr, 1, fs, FV.sweepLabel(expr)));
      if (pts.every((q) => !Number.isFinite(q.y))) warnings.push("Sweep panel '" + expr + "': no values (no Fermi-liquid plateau in the runs?).");
    }
    if (!panels.length) panels.push(axisPanel({}, [], xr, 1, fs, ""));
    // common y-label position
    const tl = 3;
    const maxyt = Math.max(...panels.flatMap((p) => p.yaxis.ticklabels).map((t) => FV.textWidth(t, fs)), fs);
    const labelpad = +(tl + 1 + maxyt + 0.75 * fs).toFixed(2);
    for (const p of panels) p.yaxis.labelpad = labelpad;
    const ylabelAscent = Math.max(...panels.map((p) => FV.textAscent(p.yaxis.label, fs)));
    const xticks = set.xlog ? FV.logTicks(xlo, xhi) : FV.niceTicks(xlo, xhi, 6);
    const rightw = Math.max(0, ...panels.flatMap((p) => p.texts.filter((t) => t.coords === "ydata").map((t) => FV.textWidth(t.text, t.size || fs) + 6)));
    const fig = {
      width_pt: FV.figureWidthPt(F),
      height_pt: +(F.height_cm * 72 / 2.54).toFixed(2),
      font: { family: FV.FONTS[F.font_family] || F.font_family, generic: F.font_family, size: fs },
      margins: { left: +(labelpad + ylabelAscent + 2).toFixed(2), right: +(6 + rightw).toFixed(2), top: F.title ? 1.8 * fs : 6, bottom: +(tl + 2.4 * fs + 4).toFixed(2) },
      gap_pt: 4,
      title: F.title || "",
      xaxis: { min: xlo, max: xhi, log: !!set.xlog, label: set.xlabel || FV.sweepLabel(xexpr || "x"), ticks: xticks,
               ticklabels: xticks.map((t) => FV.tickLabel(t, !!set.xlog)), minor: set.xlog ? FV.minorLogTicks(xlo, xhi) : [] },
      panels: panels,
    };
    fig.margins.right = +(fig.margins.right + FV.outsideLegendWidth(panels, fs)).toFixed(2);
    if (fig.title) panels[0].texts.push({ coords: "axes", x: 0.5, y: 1 + fs / FV.layout(fig)[0].h, text: fig.title, ha: "center" });
    if (nPanels > 1 && F.height_cm < 3 * nPanels) warnings.push("Sweep: increase the figure height for " + nPanels + " panels.");
    return { fig: fig, warnings: warnings, x: xexpr, table: { columns: tableCols, rows: tableVals } };
  };

  // Levels at iteration N vs the parameter: one line per (sector, rank), styled as in the flow (colour and marker
  // classes of the first run), with the selection of the flow view (parity, hidden sectors, filter, levels per
  // sector, y scaling, Emax).
  function levelsPanel(vals, ps, set, view0, st, fs, xr, warnings) {
    if (!vals.length) return null;
    const parity = view0.parity === "odd" ? 1 : 0;
    let N = Number.isFinite(Number(ps.N)) && ps.N !== null && ps.N !== "" ? Number(ps.N) : set.N !== null && set.N !== "" && Number.isFinite(Number(set.N)) ? Number(set.N) : null;
    if (N === null) {
      const lastN = vals.map((v) => Math.max(...v.run.records.filter((r) => r.parity === parity || view0.parity === "both").map((r) => r.N)));
      N = Math.min(...lastN);
    }
    const lines = new Map();
    const first = FV.effectiveRun(vals[0].run, view0);
    const cls = FV.styleClasses(first, FV.resolveView(first, view0), st.colors);
    const cols = [], rowsOut = vals.map(() => []);
    vals.forEach((v, i) => {
      const r = FV.effectiveRun(v.run, view0);
      const vw = FV.resolveView(r, Object.assign({}, view0, { parity: "both", x: { quantity: "N", min: N, max: N } }));
      const rec = r.records.find((q) => q.N === N);
      if (!rec) { warnings.push("Sweep levels: no record N=" + N + " in " + v.run.path + "."); return; }
      for (const line of FV.computeSeries(r, vw).lines) {
        const p = line.segments[0][0];
        const sec = r.sectorMap.get(line.sector);
        const k = line.sector + "|" + line.rank;
        if (!lines.has(k)) lines.set(k, { sec: sec, rank: line.rank, pts: [] });
        lines.get(k).pts.push({ x: v.x, y: p.y, info: { text: v.run.path + "\n" + sec.label + "  rank " + line.rank + "\nN = " + N + "   y = " + p.y.toPrecision(7) } });
      }
    });
    const series = [];
    const usedC = new Set(), usedM = new Set();
    for (const [k, l] of lines) {
      usedC.add(cls.colorClassOf(l.sec, parity));
      if (view0.markerBy !== "none") usedM.add(cls.markerOf(l.sec, parity));
      l.pts.sort((a, b) => a.x - b.x);
      const color = cls.colorOf(l.sec, parity), marker = view0.markerBy === "none" ? null : cls.markerOf(l.sec, parity);
      series.push({ x: l.pts.map((q) => q.x), y: l.pts.map((q) => q.y), color: color, lw: st.lw, marker: marker || "o", ms: 0.8 * st.ms,
                    filled: true, info: l.pts.map((q) => q.info) });
      if (l.rank === 0) {
        cols.push("E[" + l.sec.label + "]");
        vals.forEach((v, i) => { const q = l.pts.find((pp) => pp.x === v.x); rowsOut[i].push(q ? q.y : null); });
      }
    }
    const rv = FV.resolveView(first, view0);
    const ylab = "$" + FV.YSCALINGS[rv.y.scaling].tex.replace("@REF@", rv.y.refTex) + "\\ (N=" + N + ")$";
    const panel = axisPanel(ps, series, xr, 1, fs, ylab);
    if (st.legend.show) {
      const entries = [];
      for (const c of cls.colorClasses) if (usedC.has(c.id)) entries.push({ label: "$" + c.tex + "$", color: c.color, lw: st.lw, marker: null, ms: st.ms });
      for (const c of cls.markerClasses) if (usedM.has(c.marker)) entries.push({ label: "$" + c.tex + "$", color: "#000000", lw: 0, marker: c.marker, ms: st.ms });
      panel.legend = { entries: entries, loc: st.legend.loc, ncol: st.legend.ncol || 1, fontsize: fs * 0.85 };
    }
    return { panel: panel, columns: cols, rows: rowsOut };
  }
})(FV);
