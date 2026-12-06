// Browser user interface of the RG flow viewer.
"use strict";
(function () {
  const $ = (id) => document.getElementById(id);
  FV.VIEWER_VERSION = "1.0";
  const app = { runs: [], active: -1, state: FV.defaultState(), server: false, hits: [], fig: null, liveTimer: null,
                localFiles: {}, tdEntries: null, td: null, tdKey: null, tdFiles: [], tdError: null };
  window.FVapp = app; // for debugging from the console

  // ---------------------------------------------------------------------------------------------------------------
  // Input

  const WANTED = ["flow.json", "flow.jsonl", "annotated.dat", "param", "data", "td"];
  const TD_WANTED = ["td-avg.dat", "td-avg.json"];

  async function sha256(buf) {
    if (!window.crypto || !crypto.subtle) return null;
    const h = await crypto.subtle.digest("SHA-256", buf);
    return Array.from(new Uint8Array(h)).map((b) => b.toString(16).padStart(2, "0")).join("");
  }

  // files: {basename: {text: async () => string, buffer: async () => ArrayBuffer, size}}
  async function runFromSources(name, path, files) {
    const texts = {}, prov = [];
    for (const f of WANTED) {
      if (!files[f]) continue;
      const buf = await files[f].buffer();
      prov.push({ name: f, size: buf.byteLength, sha256: await sha256(buf) });
      // only the header of 'data' is needed
      texts[f] = new TextDecoder().decode(f === "data" ? buf.slice(0, 16384) : buf);
    }
    let run;
    if (texts["flow.json"] && texts["flow.jsonl"] !== undefined) run = FV.runFromFlow(name, JSON.parse(texts["flow.json"]), texts["flow.jsonl"]);
    else if (texts["annotated.dat"]) run = FV.runFromAnnotated(name, texts["annotated.dat"], texts.param, texts.data);
    else throw new Error(name + ": neither flow.json/flow.jsonl nor annotated.dat found");
    run.path = path;
    run.files = prov;
    run.td = texts.td ? FV.parseTable(texts.td) : null;
    return run;
  }

  const fileSource = (file) => ({ size: file.size, buffer: () => file.arrayBuffer() });

  async function addRuns(runs, select) {
    for (const r of runs) {
      const k = app.runs.findIndex((q) => q.path === r.path && q.name === r.name);
      if (k >= 0) app.runs[k] = r; else app.runs.push(r);
    }
    refreshRunSelect();
    if (select !== undefined) await activate(app.runs.findIndex((q) => q === select));
    else if (runs.length) await activate(app.runs.indexOf(runs[0]));
  }

  async function loadFileList(fileList) {
    const groups = {};
    for (const f of fileList) {
      const rel = f.webkitRelativePath || f.name;
      const dir = rel.indexOf("/") >= 0 ? rel.slice(0, rel.lastIndexOf("/")) : "(files)";
      const base = rel.slice(rel.lastIndexOf("/") + 1);
      if (!WANTED.includes(base) && !TD_WANTED.includes(base)) continue;
      app.localFiles[(dir === "(files)" ? "" : dir + "/") + base] = f;
      app.tdEntries = null;
      if (!WANTED.includes(base)) continue;
      (groups[dir] = groups[dir] || {})[base] = fileSource(f);
    }
    const runs = [];
    for (const [dir, files] of Object.entries(groups).sort()) {
      if (!files["flow.json"] && !files["annotated.dat"]) continue;
      try { runs.push(await runFromSources(dir.slice(dir.lastIndexOf("/") + 1), dir, files)); } catch (e) { status(e.message, true); }
    }
    if (!runs.length) status("No flow.json or annotated.dat among the selected files.", true);
    await addRuns(runs);
  }

  // Server mode (nrgflow): runs below the served directory.
  async function serverFetch(url, opts) {
    const r = await fetch(url, opts);
    if (!r.ok) throw new Error(url + ": " + r.status + " " + (await r.text()));
    return r;
  }
  async function loadServerRun(path) {
    const info = app.serverRuns.find((r) => r.path === path);
    const files = {};
    for (const f of info.files)
      files[f] = { buffer: async () => (await serverFetch("api/file?path=" + encodeURIComponent((path === "." ? "" : path + "/") + f))).arrayBuffer() };
    return runFromSources(path === "." ? info.name : path, path, files);
  }
  async function initServer() {
    if (location.protocol === "file:") return; // opened without the nrgflow server
    try {
      const r = await fetch("api/runs");
      if (!r.ok) return;
      app.serverRuns = await r.json();
      app.server = true;
    } catch (e) { return; }
    $("liveBox").hidden = false;
    refreshRunSelect();
    const want = new URLSearchParams(location.search).get("run");
    const first = app.serverRuns.find((r) => r.path === want) || app.serverRuns[0];
    if (first) await selectServerRun(first.path);
    else status("No calculation directories (flow.json or annotated.dat) found below the served directory.", true);
  }
  async function selectServerRun(path) {
    try {
      const run = await loadServerRun(path);
      await addRuns([run], run);
    } catch (e) { status(e.message, true); }
  }

  function refreshRunSelect() {
    const sel = $("runSelect");
    sel.innerHTML = "";
    const seen = new Set();
    app.runs.forEach((r, i) => {
      const o = document.createElement("option");
      o.value = "L" + i;
      o.textContent = r.path || r.name;
      seen.add(r.path);
      sel.appendChild(o);
    });
    if (app.server)
      for (const r of app.serverRuns) {
        if (seen.has(r.path)) continue;
        const o = document.createElement("option");
        o.value = "S" + r.path;
        o.textContent = r.path + (r.has_flow ? "" : " (annotated.dat)");
        sel.appendChild(o);
      }
    if (app.active >= 0) sel.value = "L" + app.active;
    sel.hidden = sel.options.length === 0;
  }

  async function activate(i) {
    app.active = i;
    refreshRunSelect();
    const run = app.runs[i];
    // drop settings that refer to sectors or quantum numbers of another run
    const v = app.state.view;
    v.y.ref = null;
    v.hidden = [];
    v.y.refMode = null;
    v.y.refValue = null;
    const names = new Set(run.qn.map((q) => q.name).concat(["sector", "parity", "none"]));
    if (!names.has(v.colorBy)) v.colorBy = null;
    if (!names.has(v.markerBy)) v.markerBy = null;
    Object.assign(v.td, { zruns: [], refruns: [], file: null });
    if (v.td.show) await suggestTd(true);
    stateToControls();
    redraw();
    const h = run.header;
    const m = run.meta;
    $("runInfo").innerHTML = "<b>" + FV.esc(run.path || run.name) + "</b><br>" +
      FV.esc(run.symtype || "?") + ", " + FV.esc(run.qn.map((q) => q.name).join(" ")) + "; Λ=" + m.Lambda + ", z=" + m.z +
      ", " + FV.esc(m.discretization) + "; N=" + run.records[0].N + "…" + run.records[run.records.length - 1].N +
      " (" + run.records.length + " records)<br>source: " + (run.source === "flow" ? "flow.jsonl" + (h.version ? " (nrg " + FV.esc(h.version) + ")" : "") : "annotated.dat (legacy)");
    $("warnings").innerHTML = run.warnings.map((w) => "<div>⚠ " + FV.esc(w) + "</div>").join("");
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Controls <-> state

  function effRun() { return app.active >= 0 ? FV.effectiveRun(app.runs[app.active], app.state.view) : null; }

  function fillSelect(sel, opts, value) {
    sel.innerHTML = "";
    for (const [v, t, dis] of opts) {
      const o = document.createElement("option");
      o.value = v;
      o.textContent = t;
      if (dis) o.disabled = true;
      sel.appendChild(o);
    }
    sel.value = value;
  }
  const numOrNull = (s) => (s === "" || s === null || s === undefined || !Number.isFinite(Number(s)) ? null : Number(s));
  const valOrEmpty = (v) => (v === null || v === undefined ? "" : v);

  function stateToControls() {
    const S = app.state, v = S.view, st = S.style, F = S.figure;
    const raw = app.runs[app.active];
    const run = effRun();
    const rv = run ? FV.resolveView(run, v) : v;
    document.querySelectorAll("input[name=parity]").forEach((r) => { r.checked = r.value === v.parity; });
    $("maxPerSector").value = v.maxPerSector;
    $("Emax").value = valOrEmpty(v.Emax);
    $("filter").value = v.filter;
    $("relcharge").checked = raw ? FV.effectiveRun(raw, v) !== raw : !!v.relcharge;
    fillSelect($("xq"), Object.entries(FV.XQUANTITIES).map(([k, q]) => [k, q.name]), v.x.quantity);
    $("xmin").value = valOrEmpty(v.x.min);
    $("xmax").value = valOrEmpty(v.x.max);
    fillSelect($("yscaling"), Object.entries(FV.YSCALINGS).map(([k, q]) => [k, q.name, k === "total" && raw && !raw.hasE0]), v.y.scaling);
    showRef(rv);
    $("ymin").value = valOrEmpty(v.y.min);
    $("ymax").value = valOrEmpty(v.y.max);
    $("ylog").checked = !!v.y.log;
    if (run) {
      fillSelect($("yref"), [["", "(choose)"]].concat(run.sectors.map((s) => [s.key, s.label])), v.y.ref || "");
      const qopts = run.qn.map((q) => [q.name, q.sym]);
      fillSelect($("colorBy"), qopts.concat([["sector", "sector"], ["parity", "parity of N"], ["none", "none"]]), rv.colorBy);
      fillSelect($("markerBy"), [["none", "none"]].concat(qopts), rv.markerBy);
      const gap = FV.gapOf(run);
      $("yrefvalue").value = valOrEmpty(v.y.refValue);
      $("yrefvalue").placeholder = gap !== null ? "Δ = " + +gap.toPrecision(6) : "energy";
      sectorList(run);
    }
    $("mode").value = v.mode;
    $("lw").value = st.lw;
    $("ms").value = st.ms;
    $("legendLoc").value = st.legend.show ? st.legend.loc : "none";
    $("legendNcol").value = st.legend.ncol;
    $("rightLabels").checked = st.rightLabels;
    for (const k of ["width_cm", "height_cm", "font_family", "font_size", "xlabel", "ylabel", "title", "xticks", "yticks"]) $(k).value = valOrEmpty(F[k]);
    tdToControls();
    anToControls();
    cmpControls();
    swToControls();
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Thermodynamics

  function tdToControls() {
    const t = app.state.view.td;
    $("tdShow").checked = t.show;
    $("tdBox").hidden = !t.show;
    $("tdRatio").value = t.ratio;
    $("tdSource").value = t.source;
    $("tdZruns").value = t.zruns.join(" ");
    $("tdRefruns").value = t.refruns.join(" ");
    $("tdShowZ").checked = t.showZ;
    $("tdZrunsRow").style.display = t.source === "zavg" ? "" : "none";
    $("tdRefRow").style.display = t.source === "file" ? "none" : "";
    $("tdFileRow").style.display = t.source === "file" ? "" : "none";
    const avgs = (app.tdEntries || []).filter((e) => e.kind === "tdavg").map((e) => e.path);
    fillSelect($("tdFile"), [["", avgs.length ? "(choose)" : "(none found)"]].concat(avgs.map((p) => [p, p])), t.file || "");
    $("tdDirs").innerHTML = (app.tdEntries || []).filter((e) => e.kind === "td").map((e) => '<option value="' + FV.esc(e.path) + '">').join("");
    tdPanelControls();
  }

  // One block of controls per panel: expression, label, log, range, ticks, reference lines.
  function tdPanelControls() {
    const t = app.state.view.td;
    const cols = app.td && app.td.columns ? app.td.columns : null;
    panelEditor($("tdPanels"), t, FV.defaultTdPanels(cols || ["T", "<Sz^2>", "S"]), "expression, e.g. Sz2", tdPanelControls);
    $("tdInfo").textContent = cols ? "columns: " + cols.slice(1).map(FV.tdIdent).join(" ") + "; also T, ln2, pi" : "";
  }

  // Editor of a list of panels (owner.panels, null for the defaults): expression, log scale, range, label, ticks,
  // reference lines; × removes a panel.
  function panelEditor(box, owner, defaults, hint, rebuild) {
    box.innerHTML = "";
    const panels = owner.panels || defaults;
    panels.forEach((ps, i) => {
      const d = document.createElement("div");
      d.className = "tdpanel";
      d.innerHTML = '<div class="row"><input class="expr" data-k="expr" placeholder="' + FV.esc(hint) + '"> <label><input type="checkbox" data-k="log"> log</label> <button class="small" data-del>×</button></div>' +
        '<div class="row"><input type="number" data-k="min" step="any" placeholder="min"> <input type="number" data-k="max" step="any" placeholder="max"> <input data-k="label" placeholder="y label (automatic)"></div>' +
        '<div class="row"><input data-k="ticks" placeholder="ticks (automatic)"> <input data-k="hlines" placeholder="lines at y, e.g. 0.25"></div>';
      for (const el of d.querySelectorAll("[data-k]")) {
        const k = el.dataset.k;
        if (el.type === "checkbox") el.checked = !!ps[k]; else el.value = valOrEmpty(ps[k]);
        el.addEventListener("change", () => {
          const list = JSON.parse(JSON.stringify(owner.panels || panels));
          list[i][k] = el.type === "checkbox" ? el.checked : el.type === "number" ? numOrNull(el.value) : el.value || null;
          owner.panels = list;
          redraw();
        });
      }
      d.querySelector("[data-del]").addEventListener("click", () => {
        const list = JSON.parse(JSON.stringify(owner.panels || panels));
        list.splice(i, 1);
        owner.panels = list;
        rebuild();
        redraw();
      });
      box.appendChild(d);
    });
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Comparison of runs

  // Run objects of view.compare.runs (null where not loaded yet).
  function comparedRuns() { return app.state.view.compare.runs.map((p) => app.runs.find((r) => r.path === p) || null); }
  // Load the compared runs offered by the server; redraw when any was loaded.
  async function ensureCompare() {
    let loaded = false;
    for (const p of app.state.view.compare.runs) {
      if (app.runs.find((r) => r.path === p) || !app.server || !app.serverRuns.find((r) => r.path === p)) continue;
      try { app.runs.push(await loadServerRun(p)); loaded = true; } catch (e) { status(e.message, true); }
    }
    if (loaded) { refreshRunSelect(); redraw(); }
  }
  function cmpControls() {
    const box = $("cmpList"), c = app.state.view.compare;
    const active = app.runs[app.active];
    box.innerHTML = "";
    const paths = [];
    for (const r of app.runs) if (r.path && !paths.includes(r.path)) paths.push(r.path);
    if (app.server) for (const r of app.serverRuns) if (!paths.includes(r.path)) paths.push(r.path);
    const others = comparedRuns().filter(Boolean);
    const varied = active ? FV.variedParams([active].concat(others)) : [];
    for (const p of paths.sort()) {
      if (active && p === active.path) continue;
      const d = document.createElement("div");
      d.className = "row";
      const on = c.runs.includes(p);
      const r = app.runs.find((q) => q.path === p);
      d.innerHTML = '<label title="' + FV.esc(p) + '"><input type="checkbox"' + (on ? " checked" : "") + "> " + FV.esc(p) + "</label>" +
        (on ? ' <input placeholder="' + FV.esc(r ? FV.runLabel(r, varied) : "label") + '">' : "");
      d.querySelector("input[type=checkbox]").addEventListener("change", async (ev) => {
        c.runs = ev.target.checked ? c.runs.concat([p]) : c.runs.filter((q) => q !== p);
        if (!ev.target.checked) delete c.labels[p];
        await ensureCompare();
        cmpControls();
        redraw();
      });
      const lab = d.querySelector("input:not([type])");
      if (lab) {
        lab.value = c.labels[p] || "";
        lab.addEventListener("change", () => { if (lab.value) c.labels[p] = lab.value; else delete c.labels[p]; redraw(); });
      }
      box.appendChild(d);
    }
    if (!box.children.length) box.innerHTML = '<span class="hint">No other runs loaded.</span>';
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Parameter sweep

  function allRunPaths() {
    const paths = [];
    for (const r of app.runs) if (r.path && !paths.includes(r.path)) paths.push(r.path);
    if (app.server) for (const r of app.serverRuns) if (!paths.includes(r.path)) paths.push(r.path);
    return paths.sort();
  }
  function sweepRuns() { return app.state.view.sweep.runs.map((p) => app.runs.find((r) => r.path === p) || null); }
  async function ensureSweep() {
    let loaded = 0;
    const want = app.state.view.sweep.runs.filter((p) => !app.runs.find((r) => r.path === p) && app.server && app.serverRuns.find((r) => r.path === p));
    for (const p of want) {
      status("Loading sweep runs: " + (++loaded) + "/" + want.length);
      try { app.runs.push(await loadServerRun(p)); } catch (e) { status(e.message, true); }
    }
    if (loaded) { refreshRunSelect(); redraw(); }
  }
  function swToControls() {
    const w = app.state.view.sweep;
    $("swShow").checked = w.show;
    $("swBox").hidden = !w.show;
    $("swPattern").value = w.pattern || "";
    $("swCount").textContent = w.pattern ? w.runs.length + " runs" : "";
    $("swX").value = w.x || "";
    const rs = sweepRuns().filter(Boolean);
    const varied = FV.variedParams(rs);
    $("swX").placeholder = varied.length ? "p." + (varied.find((k) => !FV.TECHNICAL_PARAMS.has(k)) || varied[0]) : "e.g. p.U";
    $("swXlog").checked = !!w.xlog;
    $("swXmin").value = valOrEmpty(w.xmin);
    $("swXmax").value = valOrEmpty(w.xmax);
    $("swXlabel").value = w.xlabel || "";
    $("swN").value = valOrEmpty(w.N);
    panelEditor($("swPanels"), w, FV.defaultSweepPanels(), "expression, e.g. TK or levels", swToControls);
  }
  function swControlsToState() {
    const w = app.state.view.sweep;
    w.show = $("swShow").checked;
    const pat = $("swPattern").value.trim();
    if (pat !== w.pattern || !w.runs.length) w.runs = pat ? allRunPaths().filter((p) => FV.globMatch(pat, p)) : [];
    w.pattern = pat;
    w.x = $("swX").value.trim();
    w.xlog = $("swXlog").checked;
    w.xmin = numOrNull($("swXmin").value);
    w.xmax = numOrNull($("swXmax").value);
    w.xlabel = $("swXlabel").value || null;
    w.N = numOrNull($("swN").value);
  }
  function sweepCSV() {
    if (!app.sweep) return;
    const t = app.sweep.table;
    const q = (v) => (v === null || v === undefined ? "" : typeof v === "number" ? String(v) : '"' + String(v).replace(/"/g, '""') + '"');
    const lines = ["# x = " + app.sweep.x].concat([t.columns.map(q).join(",")], t.rows.map((r) => r.map(q).join(",")));
    download(base() + "-sweep.csv", lines.join("\n") + "\n", "text/csv");
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Analysis: Fermi-liquid fit and fixed points

  function anToControls() {
    const a = app.state.view.an;
    const run = app.runs[app.active];
    $("anQp").checked = a.qp;
    $("anFp").checked = a.fp;
    $("anBox").hidden = !a.qp;
    $("anParity").value = String(a.parity);
    $("anNmin").value = valOrEmpty(a.Nmin);
    $("anNmax").value = valOrEmpty(a.Nmax);
    $("anRatio").value = a.ratio;
    $("anEcut").value = a.Ecut;
    panelEditor($("anPanels"), a, FV.defaultQpPanels(run ? FV.analysisKind(run) : "su2"), "expression, e.g. delta", anToControls);
    $("anVars").textContent = "variables: " + Object.keys(FV.QP_VARS).join(" ");
  }
  function anControlsToState() {
    const a = app.state.view.an;
    a.qp = $("anQp").checked;
    a.fp = $("anFp").checked;
    a.parity = $("anParity").value === "auto" ? "auto" : Number($("anParity").value);
    a.Nmin = numOrNull($("anNmin").value);
    a.Nmax = numOrNull($("anNmax").value);
    a.ratio = numOrNull($("anRatio").value) || 0.5;
    a.Ecut = numOrNull($("anEcut").value) || 2.5;
  }

  // Text summary of the analysis results of the drawn figure.
  function anResults(analysis) {
    const box = $("anResults");
    const lines = [];
    const fmt = (x) => (Math.abs(x) >= 1e-3 && Math.abs(x) < 1e4 ? x.toPrecision(5) : x.toExponential(4));
    const S = analysis && analysis.summary;
    if (S) {
      if (S.window) {
        lines.push("Fermi-liquid fit, " + (S.parity ? "odd" : "even") + " N, plateau N = " + S.window[0] + "…" + S.window[1] + ":");
        for (const [k, v] of Object.entries(S.values)) {
          if (/^E/.test(k)) continue;
          lines.push("  " + k.padEnd(9) + fmt(v.value) + (v.spread ? "  ±" + v.spread.toExponential(1) : ""));
        }
      } else lines.push("Fermi-liquid fit: no plateau.");
    }
    const F = analysis && analysis.fixed_points;
    if (F) {
      lines.push("Fixed points (N range, rms deviation in units of ω_N):");
      if (!F.length) lines.push("  none identified");
      for (const s of F) lines.push("  " + ((s.approximate ? "~" : "") + FV.texPlain(s.text)).padEnd(22) + (s.Nmin + "…" + s.Nmax).padEnd(9) + " " + s.cost.toFixed(3));
    }
    box.textContent = lines.join("\n");
    box.hidden = !lines.length;
  }

  function tdControlsToState() {
    const t = app.state.view.td;
    const words = (s) => s.split(/\s+/).filter(Boolean);
    t.show = $("tdShow").checked;
    t.ratio = numOrNull($("tdRatio").value) || 0.5;
    t.source = $("tdSource").value;
    t.zruns = words($("tdZruns").value);
    t.refruns = words($("tdRefruns").value);
    t.file = $("tdFile").value || null;
    t.showZ = $("tdShowZ").checked;
  }

  // td sources: from the server (/api/td), or among the loaded files; with parsed param for the suggestions.
  async function tdEntries() {
    if (app.tdEntries) return app.tdEntries;
    let list = [];
    if (app.server) {
      list = await (await serverFetch("api/td")).json();
      await Promise.all(list.filter((e) => e.kind === "td" && e.files.includes("param")).map(async (e) => {
        try { e.param = FV.parseParam((await readFile((e.path === "." ? "" : e.path + "/") + "param")).text); } catch (err) { e.param = null; }
      }));
    } else {
      const dirs = {};
      for (const p of Object.keys(app.localFiles)) {
        const i = p.lastIndexOf("/");
        (dirs[i < 0 ? "." : p.slice(0, i)] = dirs[i < 0 ? "." : p.slice(0, i)] || []).push(p.slice(i + 1));
      }
      for (const [d, names] of Object.entries(dirs).sort()) {
        if (names.includes("td")) list.push({ path: d, kind: "td", param: names.includes("param") ? FV.parseParam(await app.localFiles[(d === "." ? "" : d + "/") + "param"].text()) : null });
        if (names.includes("td-avg.dat")) list.push({ path: d, kind: "tdavg" });
      }
    }
    return (app.tdEntries = list);
  }

  async function readFile(path) {
    let buf;
    if (app.server) buf = await (await serverFetch("api/file?path=" + encodeURIComponent(path))).arrayBuffer();
    else if (app.localFiles[path]) buf = await app.localFiles[path].arrayBuffer();
    else throw new Error(path + " is not loaded (open the directory that contains it)");
    return { text: new TextDecoder().decode(buf), size: buf.byteLength, sha256: await sha256(buf) };
  }

  // switchSource: use the z-average when the run belongs to a z group (when the panels are first shown)
  async function suggestTd(switchSource) {
    const run = app.runs[app.active];
    if (!run) return;
    try {
      const t = app.state.view.td;
      const sug = FV.suggestTd(run, await tdEntries());
      if (switchSource && sug.zruns.length > 1 && t.source === "run") t.source = "zavg";
      t.zruns = sug.zruns;
      t.refruns = t.source === "zavg" ? sug.refruns : sug.ref ? [sug.ref] : [];
      const avg = app.tdEntries.find((e) => e.kind === "tdavg" && (run.path || ".").startsWith(e.path === "." ? "" : e.path));
      if (!t.file && avg) t.file = avg.path;
    } catch (e) { status(e.message, true); }
  }

  // Load the selected thermodynamics (cached by the selection), then redraw.
  function tdSelectionKey() {
    const run = app.runs[app.active], t = app.state.view.td;
    return JSON.stringify([run && run.path, run && run.files && run.files.map((f) => f.sha256), t.source, t.zruns, t.refruns, t.file]);
  }
  async function ensureTd() {
    const key = tdSelectionKey();
    if (key === app.tdKey) return;
    app.tdKey = key;
    app.td = null;
    app.tdFiles = [];
    app.tdError = null;
    try {
      await tdEntries();
      const r = await FV.loadTd(app.runs[app.active], app.state.view.td, readFile);
      if (key !== app.tdKey) return; // superseded
      app.td = r.td;
      app.tdFiles = r.files;
    } catch (e) {
      if (key === app.tdKey) app.tdError = e.message;
    }
    tdToControls();
    redraw();
  }

  function controlsToState() {
    const S = app.state, v = S.view, st = S.style, F = S.figure;
    v.parity = document.querySelector("input[name=parity]:checked").value;
    v.maxPerSector = Math.max(0, Math.round(Number($("maxPerSector").value) || 0));
    v.Emax = numOrNull($("Emax").value);
    v.filter = $("filter").value;
    v.x.quantity = $("xq").value;
    v.x.min = numOrNull($("xmin").value);
    v.x.max = numOrNull($("xmax").value);
    v.y.scaling = $("yscaling").value;
    v.y.ref = $("yref").value || null;
    v.y.refMode = $("yrefmode").value;
    v.y.refValue = numOrNull($("yrefvalue").value);
    v.y.min = numOrNull($("ymin").value);
    v.y.max = numOrNull($("ymax").value);
    v.y.log = $("ylog").checked;
    v.colorBy = $("colorBy").value || null;
    v.markerBy = $("markerBy").value || "none";
    v.mode = $("mode").value;
    st.lw = Number($("lw").value);
    st.ms = Number($("ms").value);
    const loc = $("legendLoc").value;
    st.legend.show = loc !== "none";
    if (loc !== "none") st.legend.loc = loc;
    st.legend.ncol = Math.max(1, Number($("legendNcol").value) || 1);
    st.rightLabels = $("rightLabels").checked;
    for (const k of ["height_cm", "font_size"]) F[k] = Number($(k).value);
    F.width_cm = Number($("width_cm").value) > 0 ? Number($("width_cm").value) : null; // empty: fill the window
    for (const k of ["xlabel", "ylabel", "xticks", "yticks"]) F[k] = $(k).value || null;
    F.font_family = $("font_family").value;
    F.title = $("title").value;
    const run = effRun();
    showRef(run ? FV.resolveView(run, v) : v);
  }

  // Reference-energy controls: shown for the E_ref scalings; sector list or energy field by mode.
  function showRef(rv) {
    const on = rv.y.scaling === "refratio" || rv.y.scaling === "refshift";
    $("refRow").style.display = on ? "" : "none";
    $("yrefmode").value = rv.y.refMode || "sector";
    $("yref").style.display = $("yrefmode").value === "sector" ? "" : "none";
    $("yrefvalue").style.display = $("yrefmode").value === "value" ? "" : "none";
  }

  function sectorList(run) {
    const hidden = new Set(app.state.view.hidden);
    const box = $("sectorList");
    box.innerHTML = "";
    for (const s of run.sectors) {
      const l = document.createElement("label");
      const c = document.createElement("input");
      c.type = "checkbox";
      c.checked = !hidden.has(s.key);
      c.dataset.key = s.key;
      c.addEventListener("change", () => {
        const h = new Set(app.state.view.hidden);
        if (c.checked) h.delete(s.key); else h.add(s.key);
        app.state.view.hidden = Array.from(h);
        redraw();
      });
      l.appendChild(c);
      l.appendChild(document.createTextNode(" " + s.label + (s.mult ? " [" + s.mult + "]" : "")));
      l.title = "stored: (" + s.I.join(" ") + "), " + s.count + " levels";
      box.appendChild(l);
    }
  }

  function colorList(classes) {
    const box = $("colorList");
    box.innerHTML = "";
    if (classes.colorBy === "sector" && classes.colorClasses.length > 20) return;
    for (const c of classes.colorClasses) {
      const l = document.createElement("label");
      const inp = document.createElement("input");
      inp.type = "color";
      inp.value = c.color;
      inp.addEventListener("input", () => {
        app.state.style.colors[classes.colorBy + ":" + c.id] = inp.value;
        redraw(true);
      });
      l.appendChild(inp);
      l.appendChild(document.createTextNode(c.label));
      box.appendChild(l);
    }
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Drawing

  function status(msg, isError) {
    $("status").textContent = msg || "";
    $("status").style.color = isError ? "#b00" : "#666";
  }

  function redraw(keepColorList) {
    if (app.active < 0) return;
    if (app.state.view.sweep.show) return redrawSweep();
    app.sweep = null;
    const tdShow = app.state.view.td.show;
    if (tdShow && tdSelectionKey() !== app.tdKey) { ensureTd(); }
    let built;
    const others = comparedRuns();
    if (others.some((r) => !r)) ensureCompare();
    try { built = FV.buildFigure(app.runs[app.active], buildState(), tdShow ? app.td : null, others); } catch (e) { status(e.message, true); return; }
    if (tdShow && app.tdError) built.warnings.unshift("Thermodynamics: " + app.tdError);
    app.fig = built.fig;
    if (!keepColorList) colorList(built.classes);
    anResults(built.analysis);
    app.analysis = built.analysis;
    // fit the plot area, times the magnification from the slider (the exported size is set in the Figure section)
    showFigure();
    const nlines = app.fig.panels[0].series.length;
    status(nlines + " line segments. Hover for details; drag horizontally to zoom, double-click to reset the axes." +
      (built.warnings.length ? " " + built.warnings.join(" ") : ""));
  }

  function redrawSweep() {
    const runs = sweepRuns();
    if (runs.some((r) => !r)) ensureSweep();
    let built;
    try { built = FV.buildSweepFigure(runs, buildState()); } catch (e) { status(e.message, true); return; }
    app.fig = built.fig;
    app.sweep = { x: built.x, table: built.table };
    app.analysis = null;
    $("anResults").hidden = true;
    showFigure();
    status("Sweep over " + runs.filter(Boolean).length + " runs, x = " + built.x + ". Hover for details; drag horizontally to zoom, double-click to reset." +
      (built.warnings.length ? " " + built.warnings.join(" ") : ""));
  }
  // The state the figure is built from: an automatic width (width_cm null) fills the plot area at the scale at which
  // the height fits, so that the figure on screen uses the whole width of the window, but is at least one column
  // (FV.DEFAULT_WIDTH_CM; a narrower window then shows the figure scaled to its width). Exports use the same width.
  function buildState() {
    const F = app.state.figure;
    if (F.width_cm > 0) return app.state;
    const area = $("plotArea");
    const aw = area.clientWidth - 40, ah = area.clientHeight - 70;
    let w = FV.DEFAULT_WIDTH_CM;
    if (aw > 0 && ah > 0) w = Math.min(60, Math.max(FV.DEFAULT_WIDTH_CM, F.height_cm * aw / ah));
    return Object.assign({}, app.state, { figure: Object.assign({}, F, { width_cm: +w.toFixed(2) }) });
  }
  function showFigure() {
    const out = FV.renderSVG(app.fig, { hits: true });
    app.hits = out.hits;
    $("plot").innerHTML = out.svg;
    const svg = $("plot").firstChild;
    const area = $("plotArea");
    const fit = Math.min((area.clientWidth - 40) / app.fig.width_pt, (area.clientHeight - 70) / app.fig.height_pt);
    const k = Math.max(0.5, fit) * (Number($("zoom").value) || 1);
    svg.style.width = (app.fig.width_pt * k).toFixed(0) + "px";
    svg.style.height = (app.fig.height_pt * k).toFixed(0) + "px";
  }

  function toPt(ev) {
    const svg = $("plot").firstChild;
    const r = svg.getBoundingClientRect();
    return [((ev.clientX - r.left) / r.width) * app.fig.width_pt, ((ev.clientY - r.top) / r.height) * app.fig.height_pt, r];
  }

  function nearest(px, py) {
    let best = null, bd = 36; // within 6 pt
    for (const h of app.hits) {
      const d = (h.px - px) ** 2 + (h.py - py) ** 2;
      if (d < bd) { bd = d; best = h; }
    }
    return best;
  }

  let drag = null;
  function setupPlotEvents() {
    const plot = $("plot"), tip = $("tooltip");
    plot.addEventListener("mousemove", (ev) => {
      if (!app.fig || !plot.firstChild) return;
      const [px, py] = toPt(ev);
      if (drag) {
        drag.x1 = px;
        drawDragRect();
        return;
      }
      const h = nearest(px, py);
      if (!h) { tip.hidden = true; return; }
      const i = h.info;
      if (i.text) tip.textContent = i.text;
      else tip.textContent = (i.run ? i.run + "\n" : "") + i.sector + "\nN = " + i.N + "   E/ω_N = " + i.E.toPrecision(7) + "\ny = " + i.y.toPrecision(7) +
        "   rank " + i.rank + (i.mult ? "   multiplicity " + i.mult : "") + (i.kept === null || i.kept === undefined ? "" : i.kept ? "   kept" : "   discarded");
      const area = $("plotArea").getBoundingClientRect();
      tip.style.left = ev.clientX - area.left + $("plotArea").scrollLeft + 14 + "px";
      tip.style.top = ev.clientY - area.top + $("plotArea").scrollTop + 10 + "px";
      tip.hidden = false;
    });
    plot.addEventListener("mouseleave", () => { tip.hidden = true; });
    plot.addEventListener("mousedown", (ev) => {
      if (!app.fig) return;
      const [px] = toPt(ev);
      drag = { x0: px, x1: px };
      ev.preventDefault();
    });
    window.addEventListener("mouseup", () => {
      if (!drag) return;
      const d = drag;
      drag = null;
      const rect = plot.querySelector("#dragrect");
      if (rect) rect.remove();
      if (Math.abs(d.x1 - d.x0) < 4) return;
      const R = FV.layout(app.fig)[0];
      const ax = app.fig.xaxis;
      const inv = (px) => {
        const f = (px - R.x0) / R.w;
        return ax.log ? Math.pow(10, Math.log10(ax.min) + f * (Math.log10(ax.max) - Math.log10(ax.min))) : ax.min + f * (ax.max - ax.min);
      };
      let a = inv(Math.min(d.x0, d.x1)), b = inv(Math.max(d.x0, d.x1));
      if (app.state.view.sweep.show) {
        Object.assign(app.state.view.sweep, { xmin: +Math.min(a, b).toPrecision(6), xmax: +Math.max(a, b).toPrecision(6) });
        stateToControls();
        redraw();
        return;
      }
      if (app.state.view.x.quantity === "N") { a = Math.floor(a); b = Math.ceil(b); }
      app.state.view.x.min = +Math.min(a, b).toPrecision(6);
      app.state.view.x.max = +Math.max(a, b).toPrecision(6);
      stateToControls();
      redraw();
    });
    plot.addEventListener("dblclick", () => {
      Object.assign(app.state.view.sweep, { xmin: null, xmax: null });
      Object.assign(app.state.view.x, { min: null, max: null });
      Object.assign(app.state.view.y, { min: null, max: null });
      stateToControls();
      redraw();
    });
  }
  function drawDragRect() {
    const svg = $("plot").firstChild;
    let r = svg.querySelector("#dragrect");
    if (!r) {
      r = document.createElementNS("http://www.w3.org/2000/svg", "rect");
      r.id = "dragrect";
      r.setAttribute("fill", "rgba(31,119,180,0.12)");
      svg.appendChild(r);
    }
    const R = FV.layout(app.fig)[0];
    r.setAttribute("x", Math.min(drag.x0, drag.x1));
    r.setAttribute("width", Math.abs(drag.x1 - drag.x0));
    r.setAttribute("y", R.y0);
    r.setAttribute("height", R.h);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Export

  function download(name, data, type) {
    const blob = data instanceof Blob ? data : new Blob([data], { type: type });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = name;
    document.body.appendChild(a);
    a.click();
    setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
  }
  const base = () => ($("exportBase").value || "figure").replace(/[^A-Za-z0-9_.-]/g, "_");

  function figureDocument() {
    const run = app.runs[app.active];
    return {
      format: "nrgljubljana-flowviewer-figure",
      format_version: 1,
      created: new Date().toISOString(),
      viewer: { version: FV.VIEWER_VERSION },
      run: { name: run.name, path: run.path || null, source: run.source, symtype: run.symtype, files: run.files,
             nrg_version: run.header ? run.header.version : null, meta: run.meta,
             td_files: app.state.view.td.show ? app.tdFiles : [],
             compared: comparedRuns().filter(Boolean).map((r) => ({ path: r.path, name: r.name, files: r.files, nrg_version: r.header ? r.header.version : null })),
             sweep: app.state.view.sweep.show ? sweepRuns().filter(Boolean).map((r) => ({ path: r.path, name: r.name, files: r.files })) : [] },
      state: JSON.parse(JSON.stringify(app.state)),
      analysis: app.sweep ? { sweep: app.sweep } : FV.analysisRecord(app.analysis),
      figure: FV.exportFigure(app.fig),
    };
  }

  function cleanSVG() { return '<?xml version="1.0" encoding="UTF-8"?>\n' + FV.renderSVG(app.fig, {}).svg; }

  async function exportPNG() {
    const svg = cleanSVG();
    const img = new Image();
    const url = URL.createObjectURL(new Blob([svg], { type: "image/svg+xml" }));
    await new Promise((res, rej) => { img.onload = res; img.onerror = rej; img.src = url; });
    const dpi = 300, k = dpi / 72;
    const c = document.createElement("canvas");
    c.width = Math.round(app.fig.width_pt * k);
    c.height = Math.round(app.fig.height_pt * k);
    const ctx = c.getContext("2d");
    ctx.fillStyle = "#fff";
    ctx.fillRect(0, 0, c.width, c.height);
    ctx.drawImage(img, 0, 0, c.width, c.height);
    URL.revokeObjectURL(url);
    c.toBlob((b) => download(base() + ".png", b), "image/png");
  }

  async function flowfigureSource() {
    const inline = document.getElementById("flowfigure-src");
    if (inline) return inline.textContent;
    const r = await fetch("flowfigure.py");
    if (!r.ok) throw new Error("flowfigure.py is not available");
    return r.text();
  }

  async function exportPY() {
    try {
      const src = await flowfigureSource();
      download(base() + ".json", JSON.stringify(figureDocument(), null, 1), "application/json");
      download(base() + ".py", src, "text/x-python");
      status("Saved " + base() + ".json and " + base() + ".py. Render with: python3 " + base() + ".py  (writes " + base() + ".pdf)");
    } catch (e) {
      status("figure.py needs the nrgflow server or the standalone page made by 'nrgflow --export-html' (" + e.message + ")", true);
    }
  }

  async function exportPDF() {
    if (!app.server) { status("PDF export uses matplotlib through the nrgflow server. Use figure.py, or SVG.", true); return; }
    try {
      const r = await serverFetch("api/render?format=pdf", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(figureDocument()) });
      download(base() + ".pdf", await r.blob());
    } catch (e) { status(e.message, true); }
  }

  async function loadState(file) {
    const doc = JSON.parse(await file.text());
    const st = doc.state || doc;
    // figure.json, or a settings file with view/style/figure only (examples/*/figure-settings.json)
    if (st.format ? st.format !== FV.STATE_FORMAT : !(st.view || st.style || st.figure)) { status("Not a flowviewer settings file.", true); return; }
    st.view = st.view || {}; st.style = st.style || {}; st.figure = st.figure || {};
    const msgs = [];
    // load the run the figure was made from, if available
    if (doc.run && app.server && doc.run.path && app.serverRuns.find((r) => r.path === doc.run.path)) {
      const cur = app.runs[app.active];
      if (!cur || cur.path !== doc.run.path) await selectServerRun(doc.run.path);
    }
    const run = app.runs[app.active];
    if (doc.run && typeof doc.run === "object" && run) {
      for (const f of doc.run.files || []) {
        const g = (run.files || []).find((q) => q.name === f.name);
        if (!g) msgs.push(f.name + " not loaded");
        else if (f.sha256 && g.sha256 && f.sha256 !== g.sha256) msgs.push(f.name + " differs from the file used for the figure");
      }
    }
    const def = FV.defaultState();
    app.state = { format: FV.STATE_FORMAT, format_version: st.format_version || FV.STATE_VERSION,
                  view: Object.assign(def.view, st.view), style: Object.assign(def.style, st.style), figure: Object.assign(def.figure, st.figure) };
    app.state.view.x = Object.assign(FV.defaultView().x, st.view.x);
    app.state.view.y = Object.assign(FV.defaultView().y, st.view.y);
    app.state.view.td = Object.assign(FV.defaultTd(), st.view.td || {});
    app.state.view.an = Object.assign(FV.defaultAnalysis(), st.view.an || {});
    app.state.view.compare = Object.assign({ runs: [], labels: {} }, st.view.compare || {});
    app.state.view.sweep = Object.assign(FV.defaultSweep(), st.view.sweep || {});
    const t = app.state.view.td;
    // thermodynamics without explicit sources (or auto_ref, as in the example settings): the suggested ones
    if (t.show && t.source !== "file" && (t.auto_ref || !t.zruns.length && !t.refruns.length)) await suggestTd(false);
    delete t.auto_ref;
    const sw = app.state.view.sweep;
    if (sw.show && sw.pattern && !sw.runs.length) sw.runs = allRunPaths().filter((p) => FV.globMatch(sw.pattern, p));
    await ensureCompare();
    await ensureSweep();
    for (const c of (doc.run && doc.run.compared) || []) {
      const r = app.runs.find((q) => q.path === c.path);
      if (!r) { msgs.push("compared run " + c.path + " not loaded"); continue; }
      for (const f of c.files || []) {
        const g = (r.files || []).find((q) => q.name === f.name);
        if (!g || (f.sha256 && g.sha256 && f.sha256 !== g.sha256)) msgs.push(c.path + "/" + f.name + " differs from the file used for the figure");
      }
    }
    stateToControls();
    redraw();
    if (app.state.view.td.show && doc.run && doc.run.td_files) {
      await ensureTd();
      for (const f of doc.run.td_files) {
        const g = app.tdFiles.find((q) => q.name === f.name);
        if (!g) msgs.push(f.name + " not loaded");
        else if (f.sha256 && g.sha256 && f.sha256 !== g.sha256) msgs.push(f.name + " differs from the file used for the figure");
      }
    }
    const recorded = doc.run && typeof doc.run === "object";
    status(msgs.length ? "Settings loaded. Warning: " + msgs.join("; ") + "." :
      recorded ? "Settings loaded; input files match the recorded SHA-256 hashes." : "Settings loaded (the file records no input files).", msgs.length > 0);
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Live reload (server mode)

  // Every 2 s: reload the displayed runs whose flow.jsonl changed (size or modification time): the active run, the
  // compared runs and the runs of the sweep; refresh the list of runs, so that runs of a sweep started later appear
  // (and join the sweep when they match its pattern).
  async function liveTick() {
    if (!app.server || app.liveBusy) return;
    app.liveBusy = true;
    try {
      const active = app.runs[app.active];
      const paths = new Set(app.state.view.sweep.show ? app.state.view.sweep.runs : [active && active.path].concat(app.state.view.compare.runs));
      let changed = false;
      for (const path of paths) {
        const run = app.runs.find((r) => r.path === path);
        if (!run || run.source !== "flow") continue;
        const st = await (await serverFetch("api/stat?path=" + encodeURIComponent((path === "." ? "" : path + "/") + "flow.jsonl"))).json();
        const f = run.files.find((q) => q.name === "flow.jsonl");
        if (f && st.size === f.size && st.mtime === run.liveMtime) continue;
        if (f && st.size === f.size && run.liveMtime === undefined) { run.liveMtime = st.mtime; continue; }
        const fresh = await loadServerRun(path);
        fresh.liveMtime = st.mtime;
        app.runs[app.runs.indexOf(run)] = fresh;
        changed = true;
      }
      const before = app.serverRuns.length;
      app.serverRuns = await (await serverFetch("api/runs")).json();
      const w = app.state.view.sweep;
      if (w.pattern) {
        const all = allRunPaths().filter((p) => FV.globMatch(w.pattern, p));
        if (all.length !== w.runs.length) { w.runs = all; await ensureSweep(); swToControls(); changed = true; }
      }
      if (app.serverRuns.length !== before) { refreshRunSelect(); cmpControls(); }
      if (changed) { redraw(true); app.liveUpdated = new Date().toLocaleTimeString(); }
      const cur = app.runs[app.active];
      const last = cur && cur.records.length ? cur.records[cur.records.length - 1] : null;
      $("liveInfo").textContent = last ? "N=" + last.N + (cur.header && cur.header.Nmax ? "/" + cur.header.Nmax : "") + (last.last ? " (finished)" : "") +
        (app.liveUpdated ? ", updated " + app.liveUpdated : "") : "";
    } catch (e) { status(e.message, true); } finally { app.liveBusy = false; }
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Wiring

  function init() {
    stateToControls();
    document.querySelectorAll("aside input, aside select").forEach((el) => {
      if (el.closest("#sectorList") || el.closest("#colorList") || el.closest("#tdPanels") || el.closest("#anPanels") || el.closest("#cmpList") || el.closest("#swPanels") || el.id === "zoom") return;
      if (el.closest("#swSection")) {
        el.addEventListener("change", async () => {
          const w = app.state.view.sweep, was = w.show, F = app.state.figure;
          swControlsToState();
          if (w.show && !was) { // room for the panels
            const n = (w.panels || FV.defaultSweepPanels()).length;
            app.swHeight = { before: F.height_cm, after: Math.max(F.height_cm, 4 * n) };
            F.height_cm = app.swHeight.after;
          } else if (!w.show && was && app.swHeight && F.height_cm === app.swHeight.after) F.height_cm = app.swHeight.before;
          stateToControls();
          swToControls();
          await ensureSweep();
          swToControls();
          redraw();
        });
        return;
      }
      if (el.closest("#anSection")) {
        el.addEventListener("change", () => {
          const a = app.state.view.an, was = a.qp;
          anControlsToState();
          const F = app.state.figure;
          if (a.qp && !was) { // room for the panels
            const n = (a.panels || FV.defaultQpPanels(FV.analysisKind(app.runs[app.active]) || "su2")).length;
            app.anHeight = { before: F.height_cm, after: +(F.height_cm * (1 + 0.8 * n * (a.ratio || 0.5))).toFixed(1) };
            F.height_cm = app.anHeight.after;
          } else if (!a.qp && was && app.anHeight && F.height_cm === app.anHeight.after) F.height_cm = app.anHeight.before;
          stateToControls();
          redraw();
        });
        return;
      }
      if (el.closest("#tdShow") || el.closest("#tdBox") || el.id === "tdRatio") {
        el.addEventListener("change", async () => {
          const t = app.state.view.td;
          const was = { show: t.show, source: t.source };
          tdControlsToState();
          // make room for the panels: taller figure when they are switched on, the previous height when switched off
          const F = app.state.figure;
          if (t.show && !was.show) {
            const n = (t.panels || FV.defaultTdPanels(["T", "<Sz^2>", "S"])).length;
            app.tdHeight = { before: F.height_cm, after: Math.max(F.height_cm, +(F.height_cm * (1 + 0.8 * n * (t.ratio || 0.5))).toFixed(1)) };
            F.height_cm = app.tdHeight.after;
          } else if (!t.show && was.show && app.tdHeight && F.height_cm === app.tdHeight.after) F.height_cm = app.tdHeight.before;
          stateToControls();
          if (t.show && t.source !== was.source) Object.assign(t, { zruns: [], refruns: [] });
          if (t.show && (!was.show || t.source !== was.source) && !t.zruns.length && !t.refruns.length) await suggestTd(!was.show);
          tdToControls();
          redraw();
        });
        return;
      }
      el.addEventListener("change", () => {
        if (el.id === "relcharge") {
          app.state.view.relcharge = el.checked;
          app.state.view.hidden = [];
          app.state.view.y.ref = null;
          stateToControls();
          redraw();
          return;
        }
        controlsToState();
        redraw();
      });
    });
    $("zoom").addEventListener("input", () => redraw(true));
    $("tdSuggest").addEventListener("click", async () => {
      Object.assign(app.state.view.td, { zruns: [], refruns: [], file: null });
      app.tdEntries = null;
      await suggestTd(false);
      tdToControls();
      redraw();
    });
    $("swAdd").addEventListener("click", () => {
      const w = app.state.view.sweep;
      w.panels = (w.panels || FV.defaultSweepPanels()).concat([{ expr: "levels", label: null, log: false, min: null, max: null }]);
      swToControls();
      redraw();
    });
    $("swCSV").addEventListener("click", sweepCSV);
    $("anAdd").addEventListener("click", () => {
      const a = app.state.view.an;
      a.panels = (a.panels || FV.defaultQpPanels(FV.analysisKind(app.runs[app.active]) || "su2")).concat([{ expr: "R", label: null, log: false, min: null, max: null }]);
      anToControls();
      redraw();
    });
    $("tdAdd").addEventListener("click", () => {
      const t = app.state.view.td;
      t.panels = (t.panels || FV.defaultTdPanels(app.td ? app.td.columns : null)).concat([{ expr: "C", label: null, log: false, min: null, max: null }]);
      tdPanelControls();
      redraw();
    });
    $("secAll").addEventListener("click", () => { app.state.view.hidden = []; stateToControls(); redraw(); });
    $("secNone").addEventListener("click", () => { const r = effRun(); if (r) app.state.view.hidden = r.sectors.map((s) => s.key); stateToControls(); redraw(); });
    $("fileInput").addEventListener("change", (e) => loadFileList(e.target.files));
    $("dirInput").addEventListener("change", (e) => loadFileList(e.target.files));
    $("stateInput").addEventListener("change", (e) => { if (e.target.files[0]) loadState(e.target.files[0]); e.target.value = ""; });
    $("runSelect").addEventListener("change", (e) => {
      const v = e.target.value;
      if (v[0] === "L") activate(Number(v.slice(1)));
      else selectServerRun(v.slice(1));
    });
    $("live").addEventListener("change", (e) => {
      clearInterval(app.liveTimer);
      $("liveInfo").textContent = "";
      if (e.target.checked) { app.liveTimer = setInterval(liveTick, 2000); liveTick(); }
    });
    $("exportSVG").addEventListener("click", () => app.fig && download(base() + ".svg", cleanSVG(), "image/svg+xml"));
    $("exportPNG").addEventListener("click", () => app.fig && exportPNG());
    $("exportJSON").addEventListener("click", () => app.fig && download(base() + ".json", JSON.stringify(figureDocument(), null, 1), "application/json"));
    $("exportPY").addEventListener("click", () => app.fig && exportPY());
    $("exportPDF").addEventListener("click", () => app.fig && exportPDF());
    document.body.addEventListener("dragover", (e) => { e.preventDefault(); document.body.classList.add("dragover"); });
    document.body.addEventListener("dragleave", () => document.body.classList.remove("dragover"));
    document.body.addEventListener("drop", (e) => {
      e.preventDefault();
      document.body.classList.remove("dragover");
      const fl = Array.from(e.dataTransfer.files);
      if (fl.length === 1 && /\.json$/.test(fl[0].name) && fl[0].name !== "flow.json") loadState(fl[0]);
      else loadFileList(fl);
    });
    setupPlotEvents();
    window.addEventListener("resize", () => redraw(true));
    initServer();
  }
  init();
})();
