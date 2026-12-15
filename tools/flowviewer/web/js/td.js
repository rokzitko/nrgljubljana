// Thermodynamics: td tables, z-averaging and reference subtraction (as tools/tdavg), z groups, panel expressions.
"use strict";
var FV = (typeof FV !== "undefined") ? FV : (typeof require !== "undefined" ? require("./model.js") : {});
if (typeof module !== "undefined") module.exports = FV;

(function (FV) {
  // Table blocks: a new block starts at a comment line following data (as in tdavg input, e.g. `cat z*/td`).
  // Returns {columns: [names] or null, blocks: [[[T, v1, ...], ...], ...]}.
  FV.parseTableBlocks = function (text) {
    let columns = null, cur = null;
    const blocks = [];
    for (const raw of text.split(/\r?\n/)) {
      const line = raw.trim();
      if (!line) continue;
      if (line[0] === "#") {
        const c = line.slice(1).trim().split(/\s+/);
        if (c[0] !== "" && !columns) columns = c;
        if (cur && cur.length) { blocks.push(cur); cur = null; }
        continue;
      }
      (cur = cur || []).push(line.split(/\s+/).map(Number));
    }
    if (cur && cur.length) blocks.push(cur);
    return { columns: columns, blocks: blocks };
  };

  // Identifier of a td column in panel expressions: "<Sz^2>" -> Sz2, "<Q>" -> Q, "T" -> T.
  FV.tdIdent = (name) => name.replace(/[^A-Za-z0-9_]/g, "");

  // Linear interpolation in T with constant extrapolation at the ends (tdavg's LinInt).
  function interpolator(Ts, ys) {
    const idx = Ts.map((_, i) => i).sort((a, b) => Ts[a] - Ts[b] || a - b);
    const x = idx.map((i) => Ts[i]), y = idx.map((i) => ys[i]);
    const n = x.length;
    return (t) => {
      if (t <= x[0]) return y[0];
      if (t >= x[n - 1]) return y[n - 1];
      let lo = 0, hi = n - 1;
      while (hi - lo > 1) { const m = (lo + hi) >> 1; if (x[m] <= t) lo = m; else hi = m; }
      return y[lo] + ((y[hi] - y[lo]) / (x[hi] - x[lo])) * (t - x[lo]);
    };
  }
  FV.tdInterpolator = interpolator;

  // Average over blocks on the union of their temperatures, subtracting the reference block by block. This is the
  // algorithm of tools/tdavg (mesh merged with relative tolerance 1e-6, keeping the first temperature of each run of
  // close values; linear interpolation in T; constant extrapolation). Blocks are arrays of rows [T, v1, ...].
  FV.tdAverage = function (blocks, refBlocks) {
    if (!blocks.length) throw new Error("no data to average");
    if (refBlocks && refBlocks.length !== blocks.length) throw new Error("reference data sets do not match the input");
    const ncol = blocks[0][0].length - 1;
    for (const b of blocks.concat(refBlocks || [])) if (b.some((r) => r.length - 1 !== ncol)) throw new Error("unequal number of columns");
    const all = blocks.flatMap((b) => b.map((r) => r[0])).sort((a, b) => a - b);
    const mesh = [];
    for (const t of all) if (!mesh.length || !(Math.abs((mesh[mesh.length - 1] - t) / mesh[mesh.length - 1]) < 1e-6)) mesh.push(t);
    const mk = (b) => Array.from({ length: ncol }, (_, k) => interpolator(b.map((r) => r[0]), b.map((r) => r[k + 1])));
    const f = blocks.map(mk), fr = refBlocks ? refBlocks.map(mk) : null;
    const Nz = blocks.length;
    return mesh.map((T) => {
      const row = [T];
      for (let k = 0; k < ncol; k++) {
        let s = 0;
        for (let i = 0; i < Nz; i++) {
          s += f[i][k](T) / Nz;
          if (fr) s -= fr[i][k](T) / Nz;
        }
        row.push(s);
      }
      return row;
    });
  };

  // z groups: runs whose parameters differ only in z (and output options). Key from the parsed param sections.
  FV.zOf = (sections) => Number(((sections && sections.param) || {}).z || 1);
  FV.zGroupKey = function (sections) {
    if (!sections) return null;
    const out = {};
    for (const sec of Object.keys(sections).sort()) {
      const kv = {};
      for (const k of Object.keys(sections[sec]).sort()) {
        if (sec === "param" && (k === "z" || /^dump/.test(k))) continue;
        kv[k] = sections[sec][k];
      }
      out[sec] = kv;
    }
    return JSON.stringify(out);
  };
  // Entries [{path, param (sections)}] -> members of the z group of `path`, sorted by z (distinct z values only).
  FV.zGroup = function (entries, path) {
    const me = entries.find((e) => e.path === path);
    if (!me || !me.param) return [];
    const key = FV.zGroupKey(me.param);
    const seen = new Set();
    return entries.filter((e) => e.param && FV.zGroupKey(e.param) === key)
      .sort((a, b) => FV.zOf(a.param) - FV.zOf(b.param) || (a.path === path ? -1 : 1))
      .filter((e) => { const z = FV.zOf(e.param); if (seen.has(z)) return false; seen.add(z); return true; });
  };

  // Continuous iteration number N(T) from the records of a run: linear in log T, linearly extrapolated.
  FV.nOfT = function (run) {
    const r = run.records.filter((q) => q.T > 0).slice().sort((a, b) => a.T - b.T);
    if (r.length < 2) return null;
    const lx = r.map((q) => Math.log(q.T)), n = r.map((q) => q.N);
    return (T) => {
      const l = Math.log(T);
      let i = 0;
      if (l <= lx[0]) i = 0;
      else if (l >= lx[lx.length - 1]) i = lx.length - 2;
      else { let lo = 0, hi = lx.length - 1; while (hi - lo > 1) { const m = (lo + hi) >> 1; if (lx[m] <= l) lo = m; else hi = m; } i = lo; }
      return n[i] + ((n[i + 1] - n[i]) / (lx[i + 1] - lx[i])) * (l - lx[i]);
    };
  };

  // Panel expressions over the columns (identifiers from FV.tdIdent), T, ln2, pi.
  FV.compileTdExpr = function (expr, columns) {
    const ids = Array.from(new Set(columns.map(FV.tdIdent).filter((s) => /^[A-Za-z_]/.test(s))));
    // eslint-disable-next-line no-new-func
    const f = new Function(...ids, "ln2", "pi", "return (" + expr + ");");
    const pos = ids.map((id) => columns.findIndex((c) => FV.tdIdent(c) === id));
    return (row) => f(...pos.map((p) => row[p]), Math.LN2, Math.PI);
  };

  // Default labels of common expressions; imp: impurity contribution (reference subtracted).
  FV.tdLabel = function (expr, imp) {
    const s = imp ? "_{\\mathrm{imp}}" : "";
    const e = expr.replace(/\s+/g, "");
    const known = {
      Sz2: "T\\chi" + s + "/(g\\mu_B)^2", S: "S" + s + "/k_B", "S/ln2": "S" + s + "/k_B\\ln 2", C: "C" + s + "/k_B",
      Q: "\\langle Q\\rangle" + s, Q2: "\\langle Q^2\\rangle" + s, E: "\\langle E\\rangle" + s, F: "F" + s,
    };
    return "$" + (known[e] || "\\mathrm{" + e.replace(/[{}\\$]/g, "") + "}") + "$";
  };
  // Thermodynamics settings of the view. source: "run" (td of the shown run), "zavg" (average over the runs in zruns,
  // paths relative to the served directory), or "file" (output of tdavg, td-avg.dat with td-avg.json, in `file`).
  // refruns: reference calculation(s) subtracted z by z (one per z run; one for source "run"); panels: null for
  // defaults, else [{expr, label, log, min, max, ticks, hlines}].
  FV.defaultTd = function () {
    return { show: false, source: "run", zruns: [], refruns: [], file: null, panels: null, ratio: 0.5, showZ: false };
  };

  // Members: [{z, columns, rows, path}], one per twist parameter z; refMembers likewise or null. Pairs the reference
  // with the input by z (as tdavg pairs blocks by order), averages, and returns the curves for the panels.
  FV.prepareTd = function (members, refMembers) {
    if (!members.length) throw new Error("no thermodynamics data");
    const warnings = [];
    const columns = members[0].columns;
    const zs = members.map((m) => m.z);
    const fmt = (a) => a.map((z) => +(+z).toPrecision(6)).join(", ");
    if (members.some((m) => JSON.stringify(m.columns) !== JSON.stringify(columns))) warnings.push("td columns differ between the z runs.");
    if (refMembers) {
      const zr = refMembers.map((m) => m.z);
      if (zr.length !== zs.length || zs.some((z, i) => Math.abs(z - zr[i]) > 1e-9))
        throw new Error("reference z values (" + fmt(zr) + ") do not match the input (" + fmt(zs) + ")");
      if (refMembers.some((m) => m.columns && columns && JSON.stringify(m.columns) !== JSON.stringify(columns)))
        warnings.push("td columns of the reference differ from the input.");
      members.forEach((m, i) => {
        const T = m.rows.map((r) => r[0]), Tr = refMembers[i].rows.map((r) => r[0]);
        if (Math.min(...Tr) > Math.min(...T) * (1 + 1e-6) || Math.max(...Tr) < Math.max(...T) * (1 - 1e-6))
          warnings.push("The reference does not cover the temperatures of the input at z=" + +(+m.z).toPrecision(6) +
            "; it is extrapolated by its end values (as in tdavg).");
      });
    }
    const rows = FV.tdAverage(members.map((m) => m.rows), refMembers ? refMembers.map((m) => m.rows) : null);
    const individual = members.map((m, i) => ({ z: m.z, rows: FV.tdAverage([m.rows], refMembers ? [refMembers[i].rows] : null) }));
    return { columns: columns, rows: rows, imp: !!refMembers, Nz: members.length, z: zs, individual: individual, warnings: warnings,
             members: members, refMembers: refMembers };
  };

  // Output of tdavg (text of td-avg.dat) with its provenance record (parsed td-avg.json).
  FV.tdFromAverage = function (text, record) {
    const t = FV.parseTable(text);
    const columns = t.columns || (record && record.input && record.input.columns) || null;
    return { columns: columns, rows: t.rows, imp: !!(record && record.reference), Nz: record ? record.input.blocks.length : null,
             z: null, individual: [], warnings: columns ? [] : ["td-avg.dat has no column names (run tdavg with -c)."] };
  };

  const joinPath = (dir, f) => (!dir || dir === "." ? f : dir + "/" + f);
  const paramKey = (sec) => { const p = (sec && sec.param) || {}; return [p.Lambda || "2", p.discretization || "Z", p.bandrescale || "1", p.betabar || "1"].join("|"); };

  // Suggested sources for a run: {zruns, refruns (for zruns), ref (for the run alone)}. Its z group (td entries whose param differs only in z) and a matching reference
  // group (model=CLEAN with the same Lambda, discretization, bandrescale, betabar and all z values of the input),
  // preferring the reference closest to the run in the directory tree. entries: [{path, kind, param (sections)}].
  FV.suggestTd = function (run, entries) {
    const tdE = entries.filter((e) => e.kind === "td" && e.param);
    const self = tdE.find((e) => e.path === run.path);
    const group = self ? FV.zGroup(tdE, run.path) : [];
    const zs = (group.length ? group : [{ param: run.param }]).map((e) => FV.zOf(e.param));
    const groups = new Map();
    for (const e of tdE) {
      if (((e.param.param || {}).model || "").toUpperCase() !== "CLEAN" || paramKey(e.param) !== paramKey(run.param)) continue;
      const k = FV.zGroupKey(e.param);
      if (!groups.has(k)) groups.set(k, []);
      groups.get(k).push(e);
    }
    const common = (a, b) => { const x = a.split("/"), y = b.split("/"); let i = 0; while (i < x.length && i < y.length && x[i] === y[i]) i++; return i; };
    const pickRef = (zl) => {
      let best = null, bestScore = -1;
      for (const g of groups.values()) {
        const pick = zl.map((z) => g.find((e) => Math.abs(FV.zOf(e.param) - z) < 1e-9));
        if (pick.some((e) => !e)) continue;
        const score = Math.max(...pick.map((e) => common(e.path, run.path || ".")));
        if (score > bestScore) { bestScore = score; best = pick; }
      }
      return best ? best.map((e) => e.path) : [];
    };
    const own = pickRef([FV.zOf(run.param)]);
    return { zruns: group.length > 1 ? group.map((e) => e.path) : [], refruns: group.length > 1 ? pickRef(zs) : own, ref: own[0] || null };
  };

  // Load the thermodynamics selected in set (FV.defaultTd) for a run. read(path) -> Promise<{text, size, sha256}>,
  // paths relative to the served directory. Returns {td, files: [{name, size, sha256}], warnings}.
  FV.loadTd = async function (run, set, read) {
    const files = [];
    const get = async (path) => {
      const r = await read(path);
      files.push({ name: path, size: r.size, sha256: r.sha256 || null });
      return r.text;
    };
    const member = async (dir, zFallback) => {
      let param = null;
      try { param = FV.parseParam(await get(joinPath(dir, "param"))); } catch (e) { /* z from the fallback */ }
      const t = FV.parseTableBlocks(await get(joinPath(dir, "td")));
      if (t.blocks.length !== 1) throw new Error(joinPath(dir, "td") + ": expected one block, found " + t.blocks.length);
      return { z: param ? FV.zOf(param) : zFallback, columns: t.columns, rows: t.blocks[0], path: dir };
    };
    const sortZ = (a) => a.slice().sort((x, y) => x.z - y.z);
    if (set.source === "file") {
      if (!set.file) throw new Error("no tdavg output selected");
      const text = await get(joinPath(set.file, "td-avg.dat"));
      let rec = null;
      try { rec = JSON.parse(await get(joinPath(set.file, "td-avg.json"))); } catch (e) { /* no provenance record */ }
      const td = FV.tdFromAverage(text, rec);
      const dat = files.find((f) => f.name === joinPath(set.file, "td-avg.dat"));
      if (!rec) td.warnings.push("No td-avg.json: the averaged data has no provenance record.");
      else if (rec.output && rec.output.sha256 && dat.sha256 && rec.output.sha256 !== dat.sha256)
        td.warnings.push("td-avg.dat differs from the file recorded in td-avg.json.");
      td.record = rec;
      files.sort((a, b) => (a.name < b.name ? -1 : a.name > b.name ? 1 : 0));
      return { td: td, files: files };
    }
    let members;
    if (set.source === "zavg" && set.zruns && set.zruns.length) members = sortZ(await Promise.all(set.zruns.map((d) => member(d, 1))));
    else members = [await member(run.path || ".", run.meta.z || 1)];
    let refs = null;
    const refDirs = set.refruns || [];
    if (refDirs.length) refs = sortZ(await Promise.all(refDirs.map((d) => member(d, 1))));
    files.sort((a, b) => (a.name < b.name ? -1 : a.name > b.name ? 1 : 0));
    return { td: FV.prepareTd(members, refs), files: files };
  };

  // Values of a panel expression f(row): {avg: [[T, v]], individual: [{z, rows: [[T, v]]}], warnings}. With the
  // separate z runs (and references) available, f is evaluated on each of them before averaging and subtraction,
  // so that nonlinear expressions such as Sz2 - Sz*Sz give the impurity contribution of that quantity. For averaged
  // input (tdavg output) f acts on the averaged columns, which is equivalent only for affine f.
  FV.tdEvaluate = function (td, f) {
    const val = (r) => { try { return Number(f(r)); } catch (e) { return NaN; } };
    const derive = (rows) => rows.map((r) => [r[0], val(r)]);
    if (td.members) {
      const refs = td.refMembers;
      return {
        avg: FV.tdAverage(td.members.map((m) => derive(m.rows)), refs ? refs.map((m) => derive(m.rows)) : null),
        individual: td.members.map((m, i) => ({ z: m.z, rows: FV.tdAverage([derive(m.rows)], refs ? [derive(refs[i].rows)] : null) })),
        warnings: [],
      };
    }
    const warnings = [];
    if ((td.Nz > 1 || td.imp) && td.rows.length && !FV.isAffine(f, td.rows[0].length)) warnings.push(
      "The expression is not linear in the columns; on averaged or subtracted data (tdavg output) it is not the average or impurity contribution of the expression. Use the z runs instead.");
    return { avg: derive(td.rows), individual: (td.individual || []).map((c) => ({ z: c.z, rows: derive(c.rows) })), warnings: warnings };
  };

  // Numerical test whether f is affine in the row entries other than T: f(a)+f(b) = f(a+b-c)+f(c) for random rows.
  FV.isAffine = function (f, n) {
    let seed = 12345;
    const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647) * 2 - 0.5;
    for (let k = 0; k < 4; k++) {
      const row = () => [0.37].concat(Array.from({ length: n - 1 }, rnd));
      const a = row(), b = row(), c = row(), d = a.map((x, i) => (i ? x + b[i] - c[i] : x));
      const l = f(a) + f(b), r = f(d) + f(c);
      if (!(Math.abs(l - r) <= 1e-9 * (1 + Math.abs(l) + Math.abs(r)))) return false;
    }
    return true;
  };

  FV.defaultTdPanels = function (columns) {
    const ids = (columns || []).map(FV.tdIdent);
    const p = [];
    if (ids.includes("Sz2")) p.push({ expr: "Sz2", label: null, log: false, min: null, max: null });
    if (ids.includes("S")) p.push({ expr: "S/ln2", label: null, log: false, min: null, max: null });
    if (!p.length && ids.length > 1) p.push({ expr: ids[1], label: null, log: false, min: null, max: null });
    return p;
  };
})(FV);
