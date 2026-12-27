// Run assembly (from flow.json/flow.jsonl or legacy annotated.dat) and construction of the plotted RG-flow series.
"use strict";
var FV = (typeof FV !== "undefined") ? FV : (typeof require !== "undefined" ? require("./parse.js") : {});
if (typeof module !== "undefined") module.exports = FV;

(function (FV) {
  const bool = (s, def) => (s === undefined ? def : /^(1|true|yes|on)$/i.test(String(s).trim()));

  // Energy scale omega_N = SCALE(N), as Params::SCALE in c++/params.hpp.
  FV.scaleN = function (N, p) {
    let s;
    const L = p.Lambda;
    if (p.discretization === "Y") s = 0.5 * (1 + 1 / L);
    else s = (1 - 1 / L) / Math.log(L); // C and Z
    if (!p.substeps) s *= Math.pow(L, -(N - 1) / 2 + 1 - p.z);
    else s *= Math.pow(L, -N / (2 * p.channels) + 1.5 - p.z);
    return s * p.bandrescale;
  };

  const CHARGE_QN = { Q: true, Q1: true, Q2: true, Q3: true };
  // Symmetry types whose stored charge is not measured from half filling (Q = N_el - K grows with the chain length).
  FV.RELCHARGE_DEFAULT = { SL: true, SL3: true };

  // Run with the charge quantum numbers of every record measured from those of the record's ground state (the lowest
  // level; ties are broken by the sector order). Cached on the run.
  FV.relativeChargeRun = function (run) {
    if (run._relcharge) return run._relcharge;
    const idx = run.qn.map((q, i) => (CHARGE_QN[q.name] && q.type !== "multiplicative" ? i : -1)).filter((i) => i >= 0);
    if (!idx.length) return run;
    const qn = run.qn.map((q, i) => (idx.includes(i) ? Object.assign({}, q, { sym: "dQ" + q.sym.slice(1), tex: "\\Delta " + q.tex, var: "d" + q.var }) : q));
    const rel = Object.assign({}, run, { qn: qn, relcharge: true });
    rel.records = run.records.map((rec) => {
      let g = null;
      for (const l of rec.levels) if (!g || l.E < g.E - 1e-12 || (Math.abs(l.E - g.E) <= 1e-12 && l.key < g.key)) g = l;
      return Object.assign({}, rec, {
        levels: rec.levels.map((l) => Object.assign({}, l, { I: l.I.map((v, i) => (idx.includes(i) && g ? v - g.I[i] : v)) })),
      });
    });
    run._relcharge = finishRun(rel);
    return run._relcharge;
  };

  // The run as seen with the given view settings.
  FV.effectiveRun = function (run, view) {
    const rc = view.relcharge === null || view.relcharge === undefined ? !!FV.RELCHARGE_DEFAULT[run.symtype] : view.relcharge;
    return rc ? FV.relativeChargeRun(run) : run;
  };

  function finishRun(run) {
    for (const rec of run.records) {
      for (const l of rec.levels) l.key = FV.sectorKey(l.I);
      rec.parity = ((rec.N % 2) + 2) % 2;
    }
    const sectors = new Map();
    for (const rec of run.records)
      for (const l of rec.levels) {
        let s = sectors.get(l.key);
        if (!s) {
          s = { key: l.key, I: l.I, mult: l.mult, label: FV.sectorLabel(run.qn, l.I), tex: FV.sectorTex(run.qn, l.I), vars: FV.sectorVars(run.qn, l.I), count: 0 };
          sectors.set(l.key, s);
        }
        s.count++;
      }
    run.sectors = Array.from(sectors.values()).sort((a, b) => {
      for (let i = 0; i < a.I.length; i++) if (a.I[i] !== b.I[i]) return a.I[i] - b.I[i];
      return 0;
    });
    run.sectorMap = sectors;
    return run;
  }

  // Run from flow.json (header object) and flow.jsonl (text).
  FV.runFromFlow = function (name, header, recordsText) {
    const names = header.quantum_numbers.map((q) => q.name);
    const types = header.quantum_numbers.map((q) => q.type);
    const run = {
      name: name, source: "flow", symtype: header.symtype, header: header, warnings: [],
      qn: FV.describeQN(names, types, header.symtype),
      meta: { Lambda: header.Lambda, z: header.z, discretization: header.discretization, betabar: header.betabar,
              channels: header.channels, bandrescale: header.bandrescale, Nmax: header.Nmax, version: header.version },
      param: header.param_file ? FV.parseParam(header.param_file) : null,
      hasE0: true, hasKept: true,
    };
    if (header.quantity === "entanglement") {
      // Written by nrg with entanglement_flow > 0: levels are entanglement energies xi_r - xi0, xi_r = -ln rho_r.
      run.entanglement = true;
      run.hasE0 = false;
      run.warnings.push("Entanglement spectrum (n0=" + header.n0 + "): the levels are xi_r - xi_0 with xi_r = -ln rho_r of the " +
        "reduced density matrix of shell N, not energies E/ω_N. Fixed-point and Fermi-liquid analyses do not apply.");
    }
    run.records = FV.parseFlowRecords(recordsText).map((r) => ({
      N: r.N, omega: r.omega, T: r.T, E0: r.E0, Ecut: r.Ecut, Edisc: r.Edisc, last: r.last,
      levels: r.levels.map((l) => ({ E: l[0], I: l[1], mult: l[2], kept: !!l[3] })),
    }));
    return finishRun(run);
  };

  // Run from legacy annotated.dat, using param (text) and the data header (text) when available.
  FV.runFromAnnotated = function (name, annotatedText, paramText, dataText) {
    const warnings = [];
    const sections = paramText ? FV.parseParam(paramText) : {};
    const P = sections.param || {};
    const dh = dataText ? FV.parseDataHeader(dataText) : {};
    const symtype = P.symtype || dh.symtype;
    if (!paramText) warnings.push("No param file: default Lambda=2, z=1, discretization=Z assumed for the energy scale.");
    const channels = dh.channels || 1;
    const p = {
      Lambda: Number(P.Lambda || 2), z: Number(P.z || 1), discretization: P.discretization || "Z",
      substeps: bool(P.substeps, false), channels: channels, bandrescale: Number(P.bandrescale || 1),
      betabar: Number(P.betabar || 1),
    };
    if (p.discretization === "Yoshida") p.discretization = "Y";
    const Ninit = Number(P.Ninit || 0);
    const calc0 = bool(P.calc0, true);
    const dumpscaled = bool(P.dumpscaled, true), dumpabs = bool(P.dumpabs, false);
    const Escale = Number(P.dumpEscale || 1);
    if (dumpabs) warnings.push("annotated.dat was written with dumpabs=true: energies include the total ground-state energy and are shown unconverted.");
    if (p.substeps) warnings.push("substeps=true: the iteration numbering of legacy annotated.dat is not verified; use dumpflow.");
    let names = FV.symtypeQN(symtype, channels);
    const blocks = FV.parseAnnotated(annotatedText);
    const width = blocks.length && blocks[0].length ? blocks[0][0].sectors[0].length : 0;
    if (!names || names.length !== width) {
      warnings.push("Unknown quantum-number layout for symtype " + symtype + "; generic names used.");
      names = Array.from({ length: width }, (_, i) => "q" + (i + 1));
    }
    const qn = FV.describeQN(names, null, symtype);
    if (symtype && symtype.startsWith("SP2K")) warnings.push("Multiplicities of SP2K sectors are not available from annotated.dat; use dumpflow.");
    const N0 = Ninit + (calc0 ? 0 : 1);
    const records = blocks.map((blk, k) => {
      const N = N0 + k;
      const omega = FV.scaleN(N, p);
      const levels = [];
      for (const ent of blk) {
        let E = ent.E * Escale;
        if (!dumpscaled && !dumpabs) E /= omega;
        for (const I of ent.sectors) levels.push({ E: E, I: I, mult: FV.legacyMultiplicity(qn, I, symtype), kept: null });
      }
      return { N: N, omega: omega, T: omega / p.betabar, E0: null, Ecut: null, levels: levels };
    });
    const run = { name: name, source: "annotated", symtype: symtype, warnings: warnings, qn: qn, meta: p, param: sections,
                  hasE0: false, hasKept: false, records: records };
    return finishRun(run);
  };

  // ---------------------------------------------------------------------------------------------------------------
  // View settings and series

  FV.defaultView = function () {
    return {
      parity: "even",          // both | even | odd
      x: { quantity: "N", min: null, max: null }, // N | T | omega
      // ref: reference sector key; refMode: "sector" | "value" (null: "value" if the run has a superconducting gap);
      // refValue: fixed reference energy in the units of the model parameters (null: the gap Delta)
      y: { scaling: "omega", ref: null, refMode: null, refValue: null, log: false, min: null, max: null },
      Emax: 3.0,               // in units of the y scaling (applied to the plotted quantity)
      maxPerSector: 4,         // multiplets per sector and iteration (0: no limit)
      hidden: [],              // hidden sector keys
      filter: "",              // expression, e.g. "Q==0 && S>=1/2"
      colorBy: null,           // QN name, "sector", "parity", "none" (null: first QN)
      markerBy: null,          // QN name or "none" (null: second QN, if any)
      mode: "both",            // lines | points | both
      degtol: 1e-6,            // tolerance for E_1 detection
      relcharge: null,         // charges relative to the ground state of each record (null: symtype default)
      td: FV.defaultTd(),      // thermodynamics panels (td.js)
      an: FV.defaultAnalysis(), // Fermi-liquid fit and fixed points (analysis.js)
      compare: { runs: [], labels: {} }, // runs (paths) overlaid on the flow and Fermi-liquid panels; labels: path -> text
      sweep: FV.defaultSweep ? FV.defaultSweep() : null, // parameter sweep figure (sweep.js)
    };
  };

  // Superconducting gap Delta of a run in the units of the model parameters (bcsgap times bandrescale), or null.
  // Taken from bcsgap (or bcsgap1) in param; for complex or expression-valued gaps from the on-site pairing
  // coefficient of the Wilson chain in flow.json.
  FV.gapOf = function (run) {
    const br = (run.meta && run.meta.bandrescale) || 1;
    const p = (run.param && run.param.param) || {};
    for (const k of ["bcsgap", "bcsgap1"]) {
      if (p[k] === undefined) continue;
      const x = Number(String(p[k]).replace(/^!/, ""));
      if (Number.isFinite(x) && x !== 0) return Math.abs(x) * br;
    }
    const d = run.header && run.header.chain && run.header.chain.delta;
    if (d && d[0] && d[0].length) {
      const v = d[0][Math.min(1, d[0].length - 1)];
      const a = Array.isArray(v) ? Math.hypot(v[0], v[1]) : Math.abs(v);
      if (a > 0) return a * br;
    }
    return null;
  };

  // View with the automatic choices (null entries) resolved for a given run.
  FV.resolveView = function (run, view) {
    const v = JSON.parse(JSON.stringify(view));
    if (v.colorBy === null || v.colorBy === undefined) v.colorBy = run.qn[0] ? run.qn[0].name : "none";
    if (v.markerBy === null || v.markerBy === undefined) v.markerBy = run.qn[1] ? run.qn[1].name : "none";
    const gap = FV.gapOf(run);
    if (!v.y.refMode) v.y.refMode = gap !== null ? "value" : "sector";
    v.y.refTex = "E_{\\mathrm{ref}}";
    if (v.y.refMode === "value" && (v.y.refValue === null || v.y.refValue === undefined || v.y.refValue === "")) {
      v.y.refValue = gap;
      if (gap !== null) v.y.refTex = "\\Delta";
    }
    return v;
  };

  FV.YSCALINGS = {
    omega: { name: "E / ω_N", tex: "E/\\omega_N" },
    abs: { name: "E (absolute)", tex: "E" },
    total: { name: "E + E_0 (total)", tex: "E+E_0" },
    first: { name: "E / E_1 (lowest excitation)", tex: "E/E_1" },
    refratio: { name: "E / E_ref", tex: "E/@REF@" },
    refshift: { name: "(E − E_ref) / ω_N", tex: "(E-@REF@)/\\omega_N" },
  };

  FV.XQUANTITIES = { N: { name: "N", tex: "N", log: false }, T: { name: "T_N", tex: "T_N", log: true }, omega: { name: "ω_N", tex: "\\omega_N", log: true } };

  function compileFilter(expr, qn) {
    if (!expr || !expr.trim()) return null;
    const vars = Array.from(new Set(qn.flatMap((q) => [q.var, q.name])));
    // eslint-disable-next-line no-new-func
    const f = new Function(...vars, "return (" + expr + ");");
    return (sv) => !!f(...vars.map((v) => sv[v]));
  }
  FV.compileFilter = compileFilter;

  // Value of the plotted y quantity for level energy E (units of omega) in record rec. ctx holds per-record references.
  function yValue(scaling, E, rec, ctx) {
    switch (scaling) {
      case "omega": return E;
      case "abs": return E * rec.omega;
      case "total": return rec.E0 === null ? NaN : E * rec.omega + rec.E0;
      case "first": return ctx.E1 > 0 ? E / ctx.E1 : NaN;
      case "refratio": return ctx.Eref > 0 ? E / ctx.Eref : NaN;
      case "refshift": return Number.isFinite(ctx.Eref) ? E - ctx.Eref : NaN;
    }
    return E;
  }
  FV.yValue = yValue;

  // Group the levels of a record by sector; sorted by energy within each sector.
  function bySector(rec) {
    const m = new Map();
    for (const l of rec.levels) {
      if (!m.has(l.key)) m.set(l.key, []);
      m.get(l.key).push(l);
    }
    for (const v of m.values()) v.sort((a, b) => a.E - b.E);
    return m;
  }
  FV.bySector = bySector;

  // Lines: one per (sector, rank within sector, parity of N). Points of consecutive same-parity records are joined.
  FV.computeSeries = function (run, view) {
    const filt = compileFilter(view.filter, run.qn);
    const hidden = new Set(view.hidden);
    const xq = view.x.quantity;
    const lines = new Map();
    const warnings = [];
    for (const rec of run.records) {
      if (view.parity === "even" && rec.parity !== 0) continue;
      if (view.parity === "odd" && rec.parity !== 1) continue;
      const x = xq === "N" ? rec.N : xq === "T" ? rec.T : rec.omega;
      if (view.x.min !== null && x < view.x.min && xq === "N") continue;
      if (view.x.max !== null && x > view.x.max && xq === "N") continue;
      const groups = bySector(rec);
      const ctx = { E1: NaN, Eref: NaN };
      let e1 = Infinity;
      for (const l of rec.levels) if (l.E > view.degtol && l.E < e1) e1 = l.E;
      ctx.E1 = Number.isFinite(e1) ? e1 : NaN;
      // reference energy in units of omega: lowest level of the reference sector, or a fixed energy
      if (view.y.refMode === "value") ctx.Eref = Number.isFinite(Number(view.y.refValue)) && view.y.refValue !== null ? Number(view.y.refValue) / rec.omega : NaN;
      else if (view.y.ref && groups.has(view.y.ref)) ctx.Eref = groups.get(view.y.ref)[0].E;
      for (const [key, levels] of groups) {
        if (hidden.has(key)) continue;
        const sec = run.sectorMap.get(key);
        if (filt) {
          let ok;
          try { ok = filt(sec.vars); } catch (e) { throw new Error("Filter expression: " + e.message); }
          if (!ok) continue;
        }
        const n = view.maxPerSector > 0 ? Math.min(view.maxPerSector, levels.length) : levels.length;
        for (let r = 0; r < n; r++) {
          const l = levels[r];
          const y = yValue(view.y.scaling, l.E, rec, ctx);
          if (!Number.isFinite(y)) continue;
          if (view.Emax !== null && view.Emax !== undefined && y > view.Emax) continue;
          const lk = key + "|" + r + "|" + rec.parity;
          let line = lines.get(lk);
          if (!line) {
            line = { id: lk, sector: key, rank: r, parity: rec.parity, segments: [[]], lastN: null };
            lines.set(lk, line);
          }
          if (line.lastN !== null && rec.N - line.lastN > 2) line.segments.push([]);
          line.segments[line.segments.length - 1].push({ x: x, y: y, N: rec.N, E: l.E, omega: rec.omega, mult: l.mult, kept: l.kept, rank: r });
          line.lastN = rec.N;
        }
      }
    }
    return { lines: Array.from(lines.values()), warnings: warnings };
  };

  // Numerical parameters of a run: [param] and [extra] of the param file (values starting with '!' are model
  // expressions and are skipped), and Lambda, z.
  FV.runParams = function (run) {
    const out = {};
    const sec = run.param || {};
    for (const s of Object.keys(sec).filter((s) => s === "param" || s === "extra"))
      for (const [k, v] of Object.entries(sec[s])) {
        if (s === "param" && k in out) continue; // [extra] takes precedence
        const x = Number(v);
        if (String(v).trim() !== "" && Number.isFinite(x) && /^[A-Za-z_]\w*$/.test(k)) out[k] = x;
      }
    if (run.meta) for (const k of ["Lambda", "z"]) if (Number.isFinite(Number(run.meta[k]))) out[k] = Number(run.meta[k]);
    return out;
  };
  // Parameters whose values differ between runs, in the order of the param file of the first run.
  FV.variedParams = function (runs) {
    const ps = runs.map(FV.runParams);
    const keys = [];
    for (const p of ps) for (const k of Object.keys(p)) if (!keys.includes(k)) keys.push(k);
    return keys.filter((k) => ps.some((p) => p[k] !== ps[0][k]));
  };
  // Parameters of the numerical method (truncation, output), not of the model or the discretization.
  FV.TECHNICAL_PARAMS = new Set(["Nmax", "Ninit", "Nlen", "keep", "keepmin", "keepenergy", "safeguard", "safeguardmax",
    "dumpflow", "dumpannotated", "dumpenergies", "mMAX", "tri", "preccpp", "diagratio", "betabar", "T",
    "broaden_max", "broaden_min", "broaden_ratio", "alpha", "gamma", "width_td", "width_custom", "prec_td", "prec_custom"]);
  // Label of a run among others from the varied parameters, e.g. "U=0.01, Gamma=0.001": the model and discretization
  // parameters, or the technical ones if only those differ; the path if none differ.
  FV.runLabel = function (run, varied) {
    const p = FV.runParams(run);
    const v = (varied || []).filter((k) => p[k] !== undefined);
    const phys = v.filter((k) => !FV.TECHNICAL_PARAMS.has(k));
    const parts = (phys.length ? phys : v).map((k) => k + "=" + +p[k].toPrecision(6));
    return parts.length ? parts.join(", ") : run.path || run.name;
  };

  // Default categorical palette (matplotlib tab10), chosen for familiarity in publications.
  FV.PALETTE = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"];
  FV.MARKERS = ["o", "s", "^", "D", "v", "x", "+", "<", ">", "p"];
  // Dash patterns (pt) of compared runs; the active run is drawn solid.
  FV.DASHES = ["4,2", "1.2,1.6", "6,2,1.5,2", "2.5,1.2", "8,2.5", "1.2,1.2,1.2,3.5"];

  // Mapping from sectors to colour/marker classes. Returns {colorOf(sector), markerOf(sector), legend: [...]}.
  FV.styleClasses = function (run, view, colorOverrides) {
    colorOverrides = colorOverrides || {};
    const by = view.colorBy === null ? (run.qn[0] ? run.qn[0].name : "none") : view.colorBy;
    const classesFor = (what) => {
      if (what === "none") return null;
      if (what === "sector") return run.sectors.map((s) => ({ id: s.key, label: s.label, tex: s.tex, sort: s.I }));
      if (what === "parity") return [{ id: "even", label: "N even", tex: "N\\ \\mathrm{even}" }, { id: "odd", label: "N odd", tex: "N\\ \\mathrm{odd}" }];
      const i = run.qn.findIndex((q) => q.name === what);
      if (i < 0) return null;
      const q = run.qn[i];
      const vals = Array.from(new Set(run.sectors.map((s) => s.I[i]))).sort((a, b) => q.value(a) - q.value(b));
      return vals.map((v) => ({ id: String(v), value: v, label: q.sym + "=" + q.label(v), tex: q.tex + "=" + q.label(v) }));
    };
    const classOf = (what, sector, parity) => {
      if (what === "none") return null;
      if (what === "sector") return sector.key;
      if (what === "parity") return parity ? "odd" : "even";
      const i = run.qn.findIndex((q) => q.name === what);
      return i < 0 ? null : String(sector.I[i]);
    };
    const cclasses = classesFor(by) || [];
    const colors = {};
    cclasses.forEach((c, k) => { colors[c.id] = colorOverrides[by + ":" + c.id] || FV.PALETTE[k % FV.PALETTE.length]; });
    const mclasses = classesFor(view.markerBy) || [];
    const markers = {};
    mclasses.forEach((c, k) => { markers[c.id] = FV.MARKERS[k % FV.MARKERS.length]; });
    return {
      colorBy: by,
      colorClasses: cclasses.map((c) => Object.assign({ color: colors[c.id] }, c)),
      markerClasses: mclasses.map((c) => Object.assign({ marker: markers[c.id] }, c)),
      colorOf: (sector, parity) => { const c = classOf(by, sector, parity); return c === null ? "#000000" : colors[c] || "#000000"; },
      markerOf: (sector, parity) => { const c = classOf(view.markerBy, sector, parity); return c === null ? "o" : markers[c] || "o"; },
      colorClassOf: (sector, parity) => classOf(by, sector, parity),
    };
  };
})(FV);
