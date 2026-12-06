// Build figure.json for a run directory without a browser: node headless.js DIR OUT.json [state.json [ROOT]]
// Paths in the state (thermodynamics sources in view.td, compared runs in view.compare, sweep runs and pattern in
// view.sweep) are relative to ROOT
// (default: the parent of DIR), as the paths below the directory served by nrgflow. With view.td.show and no sources
// given, the suggested ones are used.
"use strict";
const fs = require("fs"), path = require("path"), crypto = require("crypto");
const FV = require("../web/js/figure.js");
const [dir, out, statefile, rootArg] = process.argv.slice(2);
const root = path.resolve(rootArg || path.dirname(path.resolve(dir)));
function loadRun(d) {
  const rd = (f) => (fs.existsSync(path.join(d, f)) ? fs.readFileSync(path.join(d, f), "utf8") : null);
  const r = rd("flow.json") ? FV.runFromFlow(path.basename(d), JSON.parse(rd("flow.json")), rd("flow.jsonl"))
                            : FV.runFromAnnotated(path.basename(d), rd("annotated.dat"), rd("param"), rd("data"));
  r.path = path.relative(root, path.resolve(d)) || ".";
  return r;
}
const run = loadRun(dir);
const state = FV.defaultState();
if (statefile) {
  const s = JSON.parse(fs.readFileSync(statefile, "utf8"));
  for (const k of ["view", "style", "figure"]) Object.assign(state[k], s[k] || {});
  state.view.x = Object.assign(FV.defaultView().x, (s.view || {}).x || {});
  state.view.y = Object.assign(FV.defaultView().y, (s.view || {}).y || {});
  state.view.td = Object.assign(FV.defaultTd(), (s.view || {}).td || {});
  state.view.an = Object.assign(FV.defaultAnalysis(), (s.view || {}).an || {});
  state.view.compare = Object.assign({ runs: [], labels: {} }, (s.view || {}).compare || {});
  state.view.sweep = Object.assign(FV.defaultSweep(), (s.view || {}).sweep || {});
}

const read = async (p) => {
  const buf = fs.readFileSync(path.join(root, p));
  return { text: buf.toString("utf8"), size: buf.length, sha256: crypto.createHash("sha256").update(buf).digest("hex") };
};

// td sources below root (as /api/td of nrgflow)
function scanTd() {
  const res = [];
  const walk = (d, depth) => {
    const names = fs.readdirSync(d);
    const rel = path.relative(root, d) || ".";
    if (names.includes("td")) res.push({ path: rel, kind: "td", param: names.includes("param") ? FV.parseParam(fs.readFileSync(path.join(d, "param"), "utf8")) : null });
    if (names.includes("td-avg.json")) res.push({ path: rel, kind: "tdavg" });
    if (depth < 4) for (const n of names.sort()) if (!n.startsWith(".") && fs.statSync(path.join(d, n)).isDirectory()) walk(path.join(d, n), depth + 1);
  };
  walk(root, 0);
  return res;
}

// run directories below root (as /api/runs of nrgflow)
function scanRuns() {
  const res = [];
  const walk = (d, depth) => {
    const names = fs.readdirSync(d);
    if (names.includes("flow.json") || names.includes("annotated.dat")) res.push(path.relative(root, d) || ".");
    if (depth < 4) for (const n of names.sort()) if (!n.startsWith(".") && fs.statSync(path.join(d, n)).isDirectory()) walk(path.join(d, n), depth + 1);
  };
  walk(root, 0);
  return res;
}

(async () => {
  const sw = state.view.sweep;
  if (sw.show) {
    if (sw.pattern && !sw.runs.length) sw.runs = scanRuns().filter((p) => FV.globMatch(sw.pattern, p));
    const b = FV.buildSweepFigure(sw.runs.map((p) => loadRun(path.join(root, p))), state);
    fs.writeFileSync(out, JSON.stringify({ state: state, analysis: { sweep: { x: b.x, table: b.table } }, figure: FV.exportFigure(b.fig) }));
    for (const w of b.warnings) console.error("warning:", w);
    return;
  }
  const set = state.view.td;
  let td = null, tdFiles = [];
  if (set.show) {
    if (set.source === "zavg" && !set.zruns.length || set.source !== "file" && set.auto_ref) {
      const sug = FV.suggestTd(run, scanTd());
      if (set.source === "zavg" && !set.zruns.length) set.zruns = sug.zruns;
      if (set.auto_ref) set.refruns = set.source === "zavg" ? sug.refruns : sug.ref ? [sug.ref] : [];
      delete set.auto_ref;
    }
    const r = await FV.loadTd(run, set, read);
    td = r.td;
    tdFiles = r.files;
  }
  const others = ((state.view.compare || {}).runs || []).map((p) => loadRun(path.join(root, p)));
  const { fig, warnings, analysis } = FV.buildFigure(run, state, td, others);
  fs.writeFileSync(out, JSON.stringify({ state: state, td_files: tdFiles, analysis: FV.analysisRecord(analysis), figure: FV.exportFigure(fig) }));
  for (const w of run.warnings.concat(warnings)) console.error("warning:", w);
})().catch((e) => { console.error(e.message); process.exit(1); });
