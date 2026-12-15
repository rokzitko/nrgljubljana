// Build the resolved figure description (see plot.js) from a run and the viewer state.
"use strict";
var FV = (typeof FV !== "undefined") ? FV : (typeof require !== "undefined" ? require("./sweep.js") : {});
if (typeof module !== "undefined") module.exports = FV;

(function (FV) {
  FV.STATE_FORMAT = "nrgljubljana-flowviewer-state";
  FV.STATE_VERSION = 1;

  FV.defaultState = function () {
    return {
      format: FV.STATE_FORMAT,
      format_version: FV.STATE_VERSION,
      view: FV.defaultView(),
      style: { lw: 0.8, ms: 3.0, colors: {}, legend: { loc: "outside right", ncol: 1, show: true }, rightLabels: false },
      figure: { width_cm: null, height_cm: 6.5, font_family: "serif", font_size: 9, xlabel: null, ylabel: null, title: "",
                xticks: null, yticks: null },
    };
  };

  const CM = 72 / 2.54;
  // width_cm null: as wide as the plot area of the viewer allows (app.js); this width elsewhere (headless rendering).
  FV.DEFAULT_WIDTH_CM = 8.6;
  FV.figureWidthPt = (F) => +((F.width_cm || FV.DEFAULT_WIDTH_CM) * CM).toFixed(2);
  const FONTS = { serif: "Times New Roman, Times, STIXGeneral, serif", "sans-serif": "Helvetica, Arial, DejaVu Sans, sans-serif" };
  FV.FONTS = FONTS;

  const parseTickList = FV.parseTickList;

  // Thermodynamics panels (td: prepared data from FV.prepareTd or FV.tdFromAverage). x of each row from its temperature:
  // N(T) interpolated from the records of the run, T, or omega = T * betabar.
  function tdPanels(run, view, td, st, fs, xr) {
    const set = view.td, panels = [], warnings = td.warnings.slice();
    const xq = view.x.quantity;
    const nOfT = xq === "N" ? FV.nOfT(run) : null;
    const xOf = (T) => (xq === "N" ? nOfT(T) : xq === "omega" ? T * (run.meta.betabar || 1) : T);
    const inX = (x) => x >= xr[0] && x <= xr[1];
    const specs = set.panels && set.panels.length ? set.panels : FV.defaultTdPanels(td.columns);
    const cols = td.columns || (td.rows[0] || []).map((_, i) => (i ? "c" + i : "T"));
    for (const ps of specs) {
      let f;
      try { f = FV.compileTdExpr(ps.expr, cols); } catch (e) { warnings.push("Panel '" + ps.expr + "': " + e.message); continue; }
      const ev = FV.tdEvaluate(td, f);
      for (const w of ev.warnings) warnings.push("Panel '" + ps.expr + "': " + w);
      // the average, and on top of it (thinner) the curves of the individual z values
      const curves = [{ rows: ev.avg, color: "#000000", lw: 1.25 * st.lw, label: td.Nz > 1 ? "average" : null }];
      if (set.showZ) ev.individual.forEach((c, i) => curves.push({ rows: c.rows, color: FV.PALETTE[i % FV.PALETTE.length], lw: 0.6 * st.lw, label: "$z=" + +(+c.z).toPrecision(4) + "$" }));
      const series = [];
      let y0 = Infinity, y1 = -Infinity;
      for (const c of curves) {
        const x = [], y = [], info = [];
        for (const r of c.rows) {
          const v = r[1];
          const xv = xOf(r[0]);
          x.push(xv); y.push(v);
          info.push({ text: (c.label ? c.label.replace(/\$/g, "") + "   " : "") + "T = " + r[0].toPrecision(6) + (xq === "N" ? "   N = " + xv.toFixed(2) : "") + "\n" + ps.expr + " = " + (Number.isFinite(v) ? v.toPrecision(6) : v) });
          if (Number.isFinite(v) && inX(xv) && (!ps.log || v > 0)) { y0 = Math.min(y0, v); y1 = Math.max(y1, v); }
        }
        series.push({ x: x, y: y, color: c.color, lw: c.lw, marker: null, ms: 0, info: info });
      }
      if (!Number.isFinite(y0)) { y0 = ps.log ? 0.1 : 0; y1 = 1; }
      let a = numOr(ps.min, null), b = numOr(ps.max, null);
      const pad = autoPad(y0, y1);
      if (a === null) a = ps.log ? y0 : y0 - pad;
      if (b === null) b = ps.log ? y1 : y1 + pad;
      if (!(b > a)) b = a + 1;
      const ticks = parseTickList(ps.ticks) || (ps.log ? FV.logTicks(a, b) : FV.niceTicks(a, b, 4));
      const entries = set.showZ ? curves.filter((c) => c.label).map((c) => ({ label: c.label, color: c.color, lw: c.lw, marker: null, ms: 0 })) : [];
      panels.push({
        ratio: Number(set.ratio) > 0 ? Number(set.ratio) : 0.5,
        yaxis: { min: a, max: b, log: !!ps.log, label: ps.label || FV.tdLabel(ps.expr, td.imp), ticks: ticks,
                 ticklabels: ticks.map((t) => FV.tickLabel(t, !!ps.log)), minor: ps.log ? FV.minorLogTicks(a, b) : [] },
        series: series,
        legend: { entries: panels.length === 0 ? entries : [], loc: entries.length ? "upper right" : "none", ncol: 1, fontsize: fs * 0.85 },
        texts: [],
        hlines: (parseTickList(ps.hlines) || []).map((yv) => ({ y: yv, color: "#888888", lw: 0.5, dash: "2,2" })),
      });
    }
    if (!td.imp) warnings.push("Thermodynamics without reference subtraction: the values include the conduction band.");
    return { panels: panels, warnings: warnings };
  }
  // Panels of the Fermi-liquid quasiparticle fit (records of one parity with a valid, consistent fit). The plateau
  // value of each quantity is drawn as a dashed line.
  function qpPanels(raw, view, st, fs, xr, compared) {
    const set = view.an, panels = [];
    const S = FV.qpSummary(raw, { parity: set.parity === "auto" ? null : Number(set.parity), Nmin: set.Nmin, Nmax: set.Nmax });
    const warnings = S.qp.warnings.slice();
    const rows = S.qp.rows.filter((r) => r.parity === S.parity && r.valid && r.consistent);
    if (!rows.length) {
      if (FV.analysisKind(raw) && raw.source === "flow") warnings.push("Fermi-liquid fit: no records with a nondegenerate singlet ground state.");
      return { panels: panels, warnings: warnings, summary: S };
    }
    const xq = view.x.quantity;
    const xOfRun = (r) => { const m = new Map(r.records.map((q) => [q.N, q])); return (N) => (xq === "N" ? N : xq === "T" ? m.get(N).T : m.get(N).omega); };
    const xOf = xOfRun(raw);
    const inX = (x) => x >= xr[0] && x <= xr[1];
    const specs = set.panels && set.panels.length ? set.panels : FV.defaultQpPanels(S.qp.kind);
    // rows of the compared runs (same parity choice, each run its own automatic parity)
    const others = (compared || []).map((c) => {
      const So = FV.qpSummary(c.run, { parity: set.parity === "auto" ? null : Number(set.parity) });
      return { c: c, xOf: xOfRun(c.run), rows: So.qp.rows.filter((r) => r.parity === So.parity && r.valid && r.consistent) };
    }).filter((o) => o.rows.length);
    const win = S.window ? rows.filter((r) => r.N >= S.window[0] && r.N <= S.window[1]) : [];
    for (const ps of specs) {
      let f;
      try { f = FV.compileQpExpr(ps.expr); } catch (e) { warnings.push("Panel '" + ps.expr + "': " + e.message); continue; }
      const val = (r) => { try { return Number(f(r)); } catch (e) { return NaN; } };
      const x = [], y = [], info = [];
      let y0 = Infinity, y1 = -Infinity;
      for (const r of rows) {
        const v = val(r), xv = xOf(r.N);
        x.push(xv); y.push(v);
        info.push({ text: "N = " + r.N + "\n" + ps.expr + " = " + (Number.isFinite(v) ? v.toPrecision(7) : v) + "\ncondition number " + r.cond.toExponential(1) +
                    (r.illcond ? " (ill-conditioned)" : "") });
        if (Number.isFinite(v) && inX(xv) && (!ps.log || v > 0) && !r.illcond) { y0 = Math.min(y0, v); y1 = Math.max(y1, v); }
      }
      // ill-conditioned records: open symbols without the connecting line, not used for the automatic range
      const ill = rows.map((r) => r.illcond);
      const pick = (arr, want) => arr.map((v, i) => (ill[i] === want ? v : NaN));
      const oseries = others.map((o) => {
        const ox = [], oy = [], oinfo = [];
        for (const r of o.rows) {
          const v = r.illcond ? NaN : val(r), xv = o.xOf(r.N);
          ox.push(xv); oy.push(v);
          oinfo.push({ text: o.c.label + "\nN = " + r.N + "\n" + ps.expr + " = " + (Number.isFinite(v) ? v.toPrecision(7) : v) });
          if (Number.isFinite(v) && inX(xv) && (!ps.log || v > 0)) { y0 = Math.min(y0, v); y1 = Math.max(y1, v); }
        }
        return { x: ox, y: oy, color: "#000000", lw: st.lw, dash: o.c.dash, marker: "o", ms: 0.7 * st.ms, filled: false, info: oinfo };
      });
      const pv = win.map(val).filter(Number.isFinite);
      const plateau = pv.length === win.length && pv.length ? pv.reduce((a, b) => a + b, 0) / pv.length : null;
      if (!Number.isFinite(y0)) { y0 = ps.log ? 0.1 : 0; y1 = 1; }
      let a = numOr(ps.min, null), b = numOr(ps.max, null);
      const pad = autoPad(y0, y1);
      if (a === null) a = ps.log ? y0 / 1.5 : y0 - pad;
      if (b === null) b = ps.log ? y1 * 1.5 : y1 + pad;
      if (!(b > a)) { a -= 0.5 * (Math.abs(a) || 1); b = a + (Math.abs(a) || 1); }
      const ticks = parseTickList(ps.ticks) || (ps.log ? FV.logTicks(a, b) : FV.niceTicks(a, b, 4));
      const hl = (parseTickList(ps.hlines) || []).map((yv) => ({ y: yv, color: "#888888", lw: 0.5, dash: "2,2" }));
      if (plateau !== null) hl.push({ y: plateau, color: "#d62728", lw: 0.6, dash: "4,2" });
      panels.push({
        ratio: Number(set.ratio) > 0 ? Number(set.ratio) : 0.5,
        yaxis: { min: a, max: b, log: !!ps.log, label: ps.label || FV.qpLabel(ps.expr), ticks: ticks,
                 ticklabels: ticks.map((t) => FV.tickLabel(t, !!ps.log)), minor: ps.log ? FV.minorLogTicks(a, b) : [] },
        series: oseries.concat([{ x: x, y: pick(y, false), color: "#000000", lw: st.lw, marker: "o", ms: 0.7 * st.ms, filled: true, info: info },
                                { x: x, y: pick(y, true), color: "#000000", lw: 0, marker: "o", ms: 0.7 * st.ms, filled: false, info: info }]),
        legend: { entries: [], loc: "none", ncol: 1, fontsize: fs * 0.85 },
        texts: [], hlines: hl,
      });
    }
    return { panels: panels, warnings: warnings, summary: S };
  }

  // Fixed-point labels on the flow panel: segment names centred on their N ranges, dotted lines at the boundaries.
  function fpMarks(raw, view, fs, xr) {
    const fp = FV.identifyFixedPoints(raw, { Ecut: Number(view.an.Ecut) || 2.5 });
    const recOf = new Map(raw.records.map((r) => [r.N, r]));
    const xq = view.x.quantity;
    const xOf = (N) => {
      if (xq === "N") return N;
      const lo = recOf.get(Math.floor(N)), hi = recOf.get(Math.ceil(N));
      const v = (r) => (xq === "T" ? r.T : r.omega);
      if (!lo || !hi) return NaN;
      return lo === hi ? v(lo) : Math.sqrt(v(lo) * v(hi)); // geometric mean between neighbouring records
    };
    const texts = [], vlines = [];
    for (const s of fp.segments) {
      const xm = xOf(xq === "N" ? (s.Nmin + s.Nmax) / 2 : Math.round((s.Nmin + s.Nmax) / 2));
      if (Number.isFinite(xm) && xm >= xr[0] && xm <= xr[1])
        texts.push({ coords: "xdata", x: xm, y: 1, text: (s.approximate ? "~" : "") + s.text, ha: "center", size: fs * 0.8, color: "#444444", halo: true });
      for (const b of [s.Nmin - 0.5, s.Nmax + 0.5]) {
        const xb = xOf(b);
        if (Number.isFinite(xb) && xb > xr[0] && xb < xr[1] && !vlines.some((v) => v.x === xb)) vlines.push({ x: xb, color: "#999999", lw: 0.5, dash: "1,2" });
      }
    }
    return { texts: texts, vlines: vlines, fp: fp };
  }

  const autoPad = FV.autoPad;
  const numOr = (v, d) => (v === null || v === undefined || v === "" || !Number.isFinite(Number(v)) ? d : Number(v));

  // Runs compared with the active one (state.view.compare.runs, resolved by the caller into run objects; null for
  // runs that are not loaded). Returns [{run, label, dash}] of the usable runs, and warnings.
  function comparedRuns(rawRun, view, others) {
    const cmp = view.compare || { runs: [] }, out = [], warnings = [];
    (cmp.runs || []).forEach((path, i) => {
      const o = others ? others[i] : null;
      if (!o) { warnings.push("Compared run " + path + " is not loaded."); return; }
      if (o === rawRun) return;
      if (o.symtype !== rawRun.symtype || o.qn.map((q) => q.name).join() !== rawRun.qn.map((q) => q.name).join()) {
        warnings.push("Compared run " + path + " has symmetry " + o.symtype + ", not " + rawRun.symtype + "; skipped.");
        return;
      }
      out.push({ run: o, path: path, dash: FV.DASHES[out.length % FV.DASHES.length] });
    });
    const varied = FV.variedParams([rawRun].concat(out.map((c) => c.run)));
    const lab = (r, path) => (cmp.labels && cmp.labels[path]) || FV.runLabel(r, varied);
    for (const c of out) c.label = lab(c.run, c.path);
    return { list: out, warnings: warnings, mainLabel: lab(rawRun, rawRun.path) };
  }

  const given = (v) => v !== null && v !== undefined && v !== "";
  // others: run objects of state.view.compare.runs (same order; null where not loaded).
  FV.buildFigure = function (rawRun, state, td, others) {
    const st = state.style, F = state.figure;
    const run = FV.effectiveRun(rawRun, state.view);
    const view = FV.resolveView(run, state.view);
    const fs = Number(F.font_size) || 9;
    const res = FV.computeSeries(run, view);
    const cls = FV.styleClasses(run, view, st.colors);
    const xq = FV.XQUANTITIES[view.x.quantity];
    const drawLines = view.mode !== "points", drawMarkers = view.mode !== "lines";
    const series = [];
    const usedColor = new Set(), usedMarker = new Set();
    let ymin = Infinity, ymax = -Infinity, xmin = Infinity, xmax = -Infinity;
    const cmp = comparedRuns(rawRun, state.view, others);
    // lines of the compared runs (dashed, open markers) first, the active run on top
    const lineSets = cmp.list.map((c) => {
      const r = FV.effectiveRun(c.run, state.view);
      return { run: r, lines: FV.computeSeries(r, FV.resolveView(r, state.view)).lines, dash: c.dash, label: c.label };
    }).concat([{ run: run, lines: res.lines, dash: null, label: cmp.list.length ? cmp.mainLabel : null }]);
    for (const set of lineSets) for (const line of set.lines) {
      const sec = set.run.sectorMap.get(line.sector);
      const color = cls.colorOf(sec, line.parity);
      const marker = cls.markerOf(sec, line.parity);
      usedColor.add(cls.colorClassOf(sec, line.parity));
      if (view.markerBy !== "none") usedMarker.add(marker);
      for (const seg of line.segments) {
        const x = seg.map((p) => p.x), y = seg.map((p) => p.y);
        for (const p of seg) {
          if (p.y < ymin) ymin = p.y;
          if (p.y > ymax) ymax = p.y;
          if (p.x < xmin) xmin = p.x;
          if (p.x > xmax) xmax = p.x;
        }
        const ser = {
          x: x, y: y, color: color, lw: drawLines ? st.lw : 0, marker: drawMarkers || view.markerBy !== "none" ? marker : null,
          ms: drawMarkers || view.markerBy !== "none" ? st.ms : 0, filled: !set.dash,
          info: seg.map((p) => ({ N: p.N, E: p.E, y: p.y, omega: p.omega, mult: p.mult, kept: p.kept, rank: p.rank, sector: sec.label, run: set.label })),
          sector: line.sector, rank: line.rank, parity: line.parity,
        };
        if (set.dash) { ser.dash = set.dash; ser.compared = true; }
        series.push(ser);
      }
    }
    // axes ranges
    if (!Number.isFinite(ymin)) { ymin = 0; ymax = 1; }
    if (!Number.isFinite(xmin)) { xmin = 0; xmax = 1; }
    const ylog = !!view.y.log;
    let y0 = given(view.y.min) ? Number(view.y.min) : ylog ? ymin : Math.min(0, ymin);
    let y1 = given(view.y.max) ? Number(view.y.max) : ymax;
    // pad the automatic range so that levels at the limits (e.g. the ground state at 0) do not hide under the frame
    if (!ylog && !given(view.y.max)) y1 = y1 + 0.03 * (y1 - y0 || 1);
    if (!ylog && !given(view.y.min)) y0 = y0 - 0.03 * (y1 - y0 || 1);
    if (ylog && y0 <= 0) y0 = Math.max(1e-30, ymin);
    if (!(y1 > y0)) y1 = y0 + 1;
    let x0, x1;
    if (xq.log) {
      // temperature/energy axis, decreasing from left to right so that the flow runs as with N
      const lo = given(view.x.min) ? Number(view.x.min) : xmin;
      const hi = given(view.x.max) ? Number(view.x.max) : xmax;
      x0 = hi; x1 = lo;
    } else {
      x0 = given(view.x.min) ? Number(view.x.min) : xmin;
      x1 = given(view.x.max) ? Number(view.x.max) : xmax;
      if (!(x1 > x0)) x1 = x0 + 1;
    }
    const xlo = Math.min(x0, x1), xhi = Math.max(x0, x1);
    const xticks = parseTickList(F.xticks) || (xq.log ? FV.logTicks(xlo, xhi) : FV.niceTicks(xlo, xhi, 6).filter((t) => Number.isInteger(t) || view.x.quantity !== "N"));
    const yticks = parseTickList(F.yticks) || (ylog ? FV.logTicks(y0, y1) : FV.niceTicks(y0, y1, 5));
    const xticklabels = xticks.map((t) => FV.tickLabel(t, xq.log));
    const yticklabels = yticks.map((t) => FV.tickLabel(t, ylog));
    // legend
    const entries = [];
    if (st.legend.show) {
      for (const c of cls.colorClasses) if (usedColor.has(c.id)) entries.push({ label: "$" + c.tex + "$", color: c.color, lw: drawLines ? st.lw : 0, marker: drawLines && view.markerBy === "none" ? null : view.markerBy === "none" ? "o" : null, ms: st.ms });
      for (const c of cls.markerClasses) if (usedMarker.has(c.marker)) entries.push({ label: "$" + c.tex + "$", color: "#000000", lw: 0, marker: c.marker, ms: st.ms });
      // the active run, then the compared runs in their order
      for (const s of [lineSets[lineSets.length - 1]].concat(lineSets.slice(0, -1))) if (s.label) entries.push({ label: s.label, color: "#000000", lw: st.lw, dash: s.dash || null, marker: null, ms: 0 });
    }
    // right-edge labels: lowest level of each sector at the last plotted iteration of each parity
    const texts = [];
    let rightw = 0;
    if (st.rightLabels) {
      const lastByParity = {};
      for (const s of series) {
        const n = s.info[s.info.length - 1].N;
        if (lastByParity[s.parity] === undefined || n > lastByParity[s.parity]) lastByParity[s.parity] = n;
      }
      const target = Math.max(...Object.values(lastByParity));
      for (const s of series) {
        const last = s.info[s.info.length - 1];
        if (last.N !== target || s.rank !== 0 || s.compared) continue;
        const sec = run.sectorMap.get(s.sector);
        const lbl = "$" + sec.tex + "$";
        texts.push({ coords: "ydata", x: 1.02, y: last.y, text: lbl, color: s.color, ha: "left", size: fs * 0.8 });
        rightw = Math.max(rightw, FV.textWidth(lbl, fs * 0.8) + 6);
      }
    }
    const warnings = res.warnings.concat(cmp.warnings);
    let extra = [];
    if (view.td && view.td.show && td) {
      const t = tdPanels(run, view, td, st, fs, [xlo, xhi]);
      extra = t.panels;
      warnings.push(...t.warnings);
    } else if (view.td && view.td.show) warnings.push("No thermodynamics data (td) for this run.");
    const an = view.an || FV.defaultAnalysis();
    const analysis = {};
    if (an.qp) {
      const q = qpPanels(rawRun, view, st, fs, [xlo, xhi], cmp.list);
      extra = extra.concat(q.panels);
      warnings.push(...q.warnings);
      analysis.summary = q.summary;
    }
    let marks = null;
    if (an.fp) {
      marks = fpMarks(rawRun, view, fs, [xlo, xhi]);
      warnings.push(...marks.fp.warnings);
      analysis.fixed_points = marks.fp.segments;
    }
    // common y-label position, from the widest tick labels of all panels
    const tl = 3;
    const maxyt = Math.max(...yticklabels.concat(...extra.map((p) => p.yaxis.ticklabels)).map((t) => FV.textWidth(t, fs)), fs);
    const labelpad = tl + 1 + maxyt + 0.75 * fs;
    for (const p of extra) p.yaxis.labelpad = +labelpad.toFixed(2);
    const ylabel = F.ylabel || "$" + FV.YSCALINGS[view.y.scaling].tex.replace("@REF@", view.y.refTex) + "$";
    const ylabelAscent = Math.max(...[ylabel].concat(extra.map((p) => p.yaxis.label)).map((l) => FV.textAscent(l, fs)));
    const title = F.title || "";
    const fig = {
      width_pt: FV.figureWidthPt(F),
      height_pt: +(F.height_cm * CM).toFixed(2),
      font: { family: FONTS[F.font_family] || F.font_family, generic: F.font_family, size: fs },
      margins: { left: +(labelpad + ylabelAscent + 2).toFixed(2), right: +(6 + rightw).toFixed(2), top: title ? 1.8 * fs : 6, bottom: +(tl + 2.4 * fs + 4).toFixed(2) },
      gap_pt: 4,
      title: title,
      xaxis: { min: x0, max: x1, log: xq.log, label: F.xlabel || "$" + xq.tex + "$", ticks: xticks, ticklabels: xticklabels,
               minor: xq.log ? FV.minorLogTicks(xlo, xhi) : [] },
      panels: [{
        ratio: 1,
        yaxis: { min: y0, max: y1, log: ylog, label: ylabel, ticks: yticks,
                 ticklabels: yticklabels, labelpad: +labelpad.toFixed(2), minor: ylog ? FV.minorLogTicks(y0, y1) : [] },
        series: series,
        legend: { entries: entries, loc: st.legend.show ? st.legend.loc : "none", ncol: st.legend.ncol || 1, fontsize: fs * 0.85 },
        texts: texts,
        hlines: [],
      }].concat(extra),
    };
    if (marks) { // labels in a strip above the flow panel
      fig.margins.top = +(fig.margins.top + 1.3 * fs).toFixed(2);
      const h = FV.layout(fig)[0].h;
      for (const t of marks.texts) t.y = 1 + (0.75 * fs) / h;
      fig.panels[0].texts.push(...marks.texts);
      fig.vlines = marks.vlines;
    }
    fig.margins.right = +(fig.margins.right + FV.outsideLegendWidth(fig.panels, fs)).toFixed(2);
    if (title) fig.panels[0].texts.push({ coords: "axes", x: 0.5, y: 1 + ((marks ? 2.3 : 1.0) * fs) / FV.layout(fig)[0].h, text: title, ha: "center" });
    return { fig: fig, warnings: warnings, classes: cls, analysis: analysis };
  };

  // Analysis results for figure.json: plateau values of the Fermi-liquid fit and the fixed-point segments.
  FV.analysisRecord = function (a) {
    a = a || {};
    const out = {};
    if (a.summary) out.fermi_liquid = { parity: a.summary.parity, plateau_N: a.summary.window || null, values: a.summary.values,
                                        method: "Hewson, Oguri, Meyer, Eur. Phys. J. B 40, 177 (2004); flat band, rho0 = 1/(2 bandrescale)" };
    if (a.fixed_points) out.fixed_points = a.fixed_points.map((s) => ({ label: s.label, text: FV.texPlain(s.text), N: [s.Nmin, s.Nmax],
                                                                        rms: s.cost, approximate: !!s.approximate, delta_over_pi: s.delta }));
    return out;
  };

  // Figure description without the interactive data (for export).
  FV.exportFigure = function (fig) {
    const f = JSON.parse(JSON.stringify(fig));
    for (const p of f.panels) for (const s of p.series) { delete s.info; }
    return f;
  };
})(FV);
