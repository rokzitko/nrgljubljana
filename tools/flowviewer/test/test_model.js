// Tests of the flowviewer model (parsers, run assembly, scalings, figure description). Run: node test_model.js
"use strict";
const assert = require("node:assert/strict");
const fs = require("fs"), path = require("path");
const FV = require("../web/js/figure.js");

const fx = (c, f) => fs.readFileSync(path.join(__dirname, "fixtures", c, f), "utf8");
let failures = 0;
function test(name, fn) {
  try { fn(); console.log("ok   " + name); } catch (e) { failures++; console.log("FAIL " + name + "\n" + e.stack); }
}
const close = (a, b, tol, msg) => assert.ok(Math.abs(a - b) <= tol, (msg || "") + ` ${a} vs ${b}`);

const flowRun = () => FV.runFromFlow("qs", JSON.parse(fx("qs_siam", "flow.json")), fx("qs_siam", "flow.jsonl"));
const annRun = () => FV.runFromAnnotated("qs", fx("qs_siam", "annotated.dat"), fx("qs_siam", "param"), fx("qs_siam", "data"));

test("param and data header parsing", () => {
  const p = FV.parseParam("[extra]\nB=0.1\n# comment\n[param]\nsymtype=QS\nLambda = 2.0\n");
  assert.equal(p.extra.B, "0.1");
  assert.equal(p.param.Lambda, "2.0");
  const d = FV.parseDataHeader(fx("qs_siam", "data"));
  assert.equal(d.symtype, "QS");
  assert.equal(d.channels, 1);
});

test("annotated.dat blocks: trailing newline, grouped entries", () => {
  const b = FV.parseAnnotated("0 (0 1) [1]\n0.5 (-1 2) (1 2) [4]\n\n0 (0 2) [2]\n\n");
  assert.equal(b.length, 2);
  assert.deepEqual(b[0][1].sectors, [[-1, 2], [1, 2]]);
  assert.equal(b[0][1].deg, 4);
  const u = FV.parseAnnotated("0 0 1\n0.5 -1 2\n\n");
  assert.equal(u.length, 1);
  assert.deepEqual(u[0][1].sectors, [[-1, 2]]);
});

test("flow.jsonl: incomplete last line of a running calculation is ignored", () => {
  const t = fx("qs_siam", "flow.jsonl");
  const lines = t.trim().split("\n");
  const partial = lines.slice(0, 2).join("\n") + "\n" + lines[2].slice(0, 20);
  assert.equal(FV.parseFlowRecords(partial).length, 2);
});

test("flow and legacy annotated.dat agree (N, omega, sectors, multiplicities, energies)", () => {
  const a = flowRun(), b = annRun();
  assert.equal(a.records.length, b.records.length);
  a.records.forEach((ra, k) => {
    const rb = b.records[k];
    assert.equal(ra.N, rb.N);
    close(ra.omega, rb.omega, 1e-14 * ra.omega, "omega");
    assert.equal(ra.levels.length, rb.levels.length);
    ra.levels.forEach((l, i) => {
      close(l.E, rb.levels[i].E, 5e-7, "E");
      assert.equal(l.key, rb.levels[i].key);
      assert.equal(l.mult, rb.levels[i].mult);
    });
  });
  assert.equal(a.records[0].N, 0); // calc0 record, "Before NRG iteration (N=0)"
});

test("SCALE(N) matches the solver for Z and Y discretizations", () => {
  const a = flowRun();
  const h = a.header;
  for (const r of a.records) close(FV.scaleN(r.N, { Lambda: h.Lambda, z: h.z, discretization: "Z", substeps: false, channels: 1, bandrescale: 1 }), r.omega, 1e-14);
  const s = JSON.parse(fx("sp2k_3ch", "flow.json"));
  const rec = FV.parseFlowRecords(fx("sp2k_3ch", "flow.jsonl"));
  for (const r of rec) close(FV.scaleN(r.N, { Lambda: s.Lambda, z: s.z, discretization: s.discretization, substeps: false, channels: 3, bandrescale: 1 }), r.omega, 1e-14);
});

test("quantum-number semantics: QS labels and multiplicity", () => {
  const a = flowRun();
  const s = a.sectorMap.get("-1 2");
  assert.equal(s.label, "Q=-1, S=1/2");
  assert.equal(s.vars.S, 0.5);
  assert.equal(s.vars.SS, 2);
  assert.equal(FV.legacyMultiplicity(a.qn, [0, 3], "QS"), 3);
  assert.equal(FV.legacyMultiplicity(FV.describeQN(["Q", "SS", "T"]), [0, 2, 1], "QST"), 6);
});

test("SP2K: spin label and Dynkin labels from flow.json", () => {
  const r = FV.runFromFlow("sp2k", JSON.parse(fx("sp2k_3ch", "flow.json")), fx("sp2k_3ch", "flow.jsonl"));
  assert.deepEqual(r.qn.map((q) => q.name), ["SS", "a1", "a2", "a3"]);
  assert.equal(r.sectorMap.get("1 1 0 0").label, "S=0, a1=1, a2=0, a3=0");
  assert.deepEqual(FV.symtypeQN("SP2KSZ", 2), ["SSZ", "a1", "a2"]);
  assert.deepEqual(FV.symtypeQN("SP2K", 2), ["a1", "a2"]);
  assert.deepEqual(FV.symtypeQN("SP2KX4", 2), ["R4", "a1", "a2"]);
});

test("filter expression, hidden sectors, per-sector limit, parity", () => {
  const a = flowRun();
  const v = FV.defaultView();
  v.parity = "both";
  v.maxPerSector = 1;
  v.Emax = null;
  v.filter = "Q==0 && S==0";
  let s = FV.computeSeries(a, v);
  assert.ok(s.lines.length > 0 && s.lines.every((l) => l.sector === "0 1" && l.rank === 0));
  v.filter = "";
  v.hidden = ["0 1"];
  s = FV.computeSeries(a, v);
  assert.ok(s.lines.every((l) => l.sector !== "0 1"));
  v.hidden = [];
  v.parity = "odd";
  s = FV.computeSeries(a, v);
  assert.ok(s.lines.every((l) => l.segments.every((g) => g.every((p) => p.N % 2 === 1))));
  assert.throws(() => FV.computeSeries(a, Object.assign(FV.defaultView(), { filter: "Q===" })));
});

test("y scalings", () => {
  const a = flowRun();
  const rec = a.records[2];
  const ctx = { E1: 0.5, Eref: 0.25 };
  assert.equal(FV.yValue("omega", 1.0, rec, ctx), 1.0);
  close(FV.yValue("abs", 1.0, rec, ctx), rec.omega, 1e-15);
  close(FV.yValue("total", 1.0, rec, ctx), rec.omega + rec.E0, 1e-15);
  assert.equal(FV.yValue("first", 1.0, rec, ctx), 2.0);
  assert.equal(FV.yValue("refratio", 1.0, rec, ctx), 4.0);
  assert.equal(FV.yValue("refshift", 1.0, rec, ctx), 0.75);
  // E/E_1: the lowest excitation of every record maps to 1
  const v = Object.assign(FV.defaultView(), { parity: "both", Emax: null, maxPerSector: 0 });
  v.y.scaling = "first";
  const s = FV.computeSeries(a, v);
  for (const rec2 of a.records) {
    const ys = s.lines.flatMap((l) => l.segments.flat()).filter((p) => p.N === rec2.N).map((p) => p.y).filter((y) => y > 1e-9);
    close(Math.min(...ys), 1, 1e-12);
  }
});

test("defaults: colour by first, markers by second quantum number, lines with markers", () => {
  const a = flowRun();
  const rv = FV.resolveView(a, FV.defaultView());
  assert.equal(rv.colorBy, "Q");
  assert.equal(rv.markerBy, "SS");
  assert.equal(rv.y.refMode, "sector"); // no superconducting gap
  const { fig } = FV.buildFigure(a, FV.defaultState());
  const ser = fig.panels[0].series;
  assert.ok(ser.every((s) => s.lw > 0 && s.ms > 0 && s.marker));
  assert.ok(new Set(ser.map((s) => s.marker)).size > 1);
  assert.ok(fig.panels[0].legend.entries.some((e) => e.lw === 0 && e.marker)); // marker legend entries
  const sl = FV.resolveView({ qn: FV.describeQN(["Q"]), meta: {}, param: {} }, FV.defaultView());
  assert.equal(sl.markerBy, "none");
});

test("fixed reference energy; superconducting gap as default", () => {
  const a = flowRun();
  assert.equal(FV.gapOf(a), null);
  const sc = { qn: a.qn, meta: { bandrescale: 2 }, param: { param: { bcsgap: "0.001" } } };
  assert.equal(FV.gapOf(sc), 0.002); // bcsgap times bandrescale
  assert.equal(FV.gapOf({ meta: {}, param: { param: { bcsgap1: "!0.05" } } }), 0.05);
  assert.equal(FV.gapOf({ meta: { bandrescale: 1 }, param: { param: { bcsgap: "!0.05*Exp[I Pi/2]" } }, header: { chain: { delta: [[[0, 0.05], [0, 0.05]]] } } }), 0.05);
  const rv = FV.resolveView(sc, FV.defaultView());
  assert.equal(rv.y.refMode, "value");
  assert.equal(rv.y.refValue, 0.002);
  assert.equal(rv.y.refTex, "\\Delta");
  // E/E_ref with a fixed value is the absolute energy divided by E_ref
  const v = Object.assign(FV.defaultView(), { parity: "both", Emax: null, maxPerSector: 0 });
  v.y = Object.assign(v.y, { scaling: "refratio", refMode: "value", refValue: 0.1 });
  const pts = FV.computeSeries(a, v).lines.flatMap((l) => l.segments.flat());
  assert.ok(pts.length > 0);
  for (const p of pts) close(p.y, (p.E * p.omega) / 0.1, 1e-12);
  v.y.scaling = "refshift";
  for (const p of FV.computeSeries(a, v).lines.flatMap((l) => l.segments.flat())) close(p.y, p.E - 0.1 / p.omega, 1e-12);
  const st = FV.defaultState();
  st.view.y.scaling = "refratio";
  st.view.y.refMode = "value";
  st.view.y.refValue = 0.1;
  assert.equal(FV.buildFigure(a, st).fig.panels[0].yaxis.label, "$E/E_{\\mathrm{ref}}$");
});

test("thermodynamics: blocks, averaging and reference subtraction as tdavg", () => {
  const t = FV.parseTableBlocks("# T <Sz^2> S\n1 0.1 2\n0.5 0.2 1\n# T <Sz^2> S\n0.8 0.3 4\n0.4 0.5 0\n");
  assert.deepEqual(t.columns, ["T", "<Sz^2>", "S"]);
  assert.equal(t.blocks.length, 2);
  assert.deepEqual(t.columns.map(FV.tdIdent), ["T", "Sz2", "S"]);
  // mesh: union of the temperatures; linear interpolation; constant extrapolation beyond each block
  const avg = FV.tdAverage(t.blocks);
  assert.deepEqual(avg.map((r) => r[0]), [0.4, 0.5, 0.8, 1]);
  close(avg[0][1], (0.2 + 0.5) / 2, 1e-15); // block 1 extrapolated at T=0.4
  close(avg[1][1], (0.2 + (0.3 + (0.5 - 0.3) * (0.5 - 0.8) / (0.4 - 0.8))) / 2, 1e-15);
  close(avg[3][1], (0.1 + 0.3) / 2, 1e-15); // block 2 extrapolated at T=1
  // temperatures within the relative tolerance 1e-6 merge into the first one
  assert.equal(FV.tdAverage([[[1, 0], [2, 1]], [[1 + 1e-8, 0], [2, 1]]]).length, 2);
  // reference subtracted block by block
  const sub = FV.tdAverage(t.blocks, t.blocks);
  for (const r of sub) for (const v of r.slice(1)) close(v, 0, 1e-15);
  assert.throws(() => FV.tdAverage(t.blocks, [t.blocks[0]]), /reference/);
  // members paired by z; mismatched z sets are an error
  const mem = (z, rows) => ({ z: z, columns: t.columns, rows: rows });
  const td = FV.prepareTd([mem(0.5, t.blocks[1]), mem(1, t.blocks[0])].sort((a, b) => a.z - b.z), [mem(0.5, t.blocks[1]), mem(1, t.blocks[0])]);
  assert.equal(td.imp, true);
  assert.equal(td.individual.length, 2);
  assert.throws(() => FV.prepareTd([mem(0.5, t.blocks[1])], [mem(1, t.blocks[0])]), /z values/);
  const w = FV.prepareTd([mem(1, t.blocks[0])], [mem(1, [[0.7, 0, 0], [0.9, 0, 0]])]).warnings;
  assert.ok(w.some((x) => /does not cover/.test(x)));
  // panel expressions over the column identifiers
  const f = FV.compileTdExpr("S/ln2 + Sz2", t.columns);
  close(f([1, 0.25, Math.LN2]), 1.25, 1e-15);
  assert.equal(FV.tdLabel("S/ln2", true), "$S_{\\mathrm{imp}}/k_B\\ln 2$");
});

test("thermodynamics: nonlinear expressions evaluated per z run before averaging and subtraction", () => {
  const cols = ["T", "<Sz^2>", "<Sz>"];
  const m = (z, rows) => ({ z: z, columns: cols, rows: rows });
  // two z runs and their references on the same temperatures
  const A = [m(0.5, [[1, 0.5, 0.4], [2, 0.6, 0.2]]), m(1, [[1, 0.7, 0.6], [2, 0.8, 0.1]])];
  const R = [m(0.5, [[1, 0.3, 0.1], [2, 0.2, 0.05]]), m(1, [[1, 0.25, 0.2], [2, 0.3, 0.0]])];
  const td = FV.prepareTd(A, R);
  const chi = FV.compileTdExpr("Sz2 - Sz*Sz", cols);
  const ev = FV.tdEvaluate(td, chi);
  const want = [0, 1].map((k) => (A.reduce((s, a, i) => s + chi(a.rows[k]) - chi(R[i].rows[k]), 0) / 2));
  ev.avg.forEach((r, k) => close(r[1], want[k], 1e-15));
  close(ev.individual[1].rows[0][1], chi(A[1].rows[0]) - chi(R[1].rows[0]), 1e-15);
  // evaluating on the subtracted average would differ
  assert.ok(Math.abs(chi(td.rows[0]) - want[0]) > 1e-3);
  // linear expressions agree with the column average
  close(FV.tdEvaluate(td, FV.compileTdExpr("2*Sz2", cols)).avg[0][1], 2 * td.rows[0][1], 1e-15);
  // averaged input (tdavg output): evaluated on the columns, with a warning for nonlinear expressions
  const file = FV.tdFromAverage("# T <Sz^2> <Sz>\n1 0.2 0.1\n", { input: { blocks: [{}, {}] }, reference: {} });
  assert.equal(FV.tdEvaluate(file, FV.compileTdExpr("Sz2/2", cols)).warnings.length, 0);
  const w = FV.tdEvaluate(file, chi);
  assert.equal(w.warnings.length, 1);
  close(w.avg[0][1], 0.2 - 0.01, 1e-15);
  assert.ok(FV.isAffine(FV.compileTdExpr("S/ln2 + 3", ["T", "S"]), 2));
  assert.ok(!FV.isAffine(FV.compileTdExpr("S*S", ["T", "S"]), 2));
});

test("thermodynamics: z groups and suggested reference", () => {
  const P = (extra) => FV.parseParam("[param]\nsymtype=QS\nmodel=SIAM\nLambda=2\nU=0.01\n" + extra);
  const R = (extra) => FV.parseParam("[param]\nsymtype=QS\nmodel=CLEAN\nLambda=2\n" + extra);
  const entries = [
    { path: "a/z0.5", kind: "td", param: P("z=0.5\ndumpflow=10") }, { path: "a/z1", kind: "td", param: P("z=1") },
    { path: "b/z1", kind: "td", param: P("z=1\nU=0.02") }, { path: "a/ref/z0.5", kind: "td", param: R("z=0.5") },
    { path: "a/ref/z1", kind: "td", param: R("z=1") }, { path: "c/ref", kind: "td", param: R("z=1\nLambda=3") },
    { path: "a", kind: "tdavg" },
  ];
  assert.deepEqual(FV.zGroup(entries.filter((e) => e.param), "a/z1").map((e) => e.path), ["a/z0.5", "a/z1"]);
  const sug = FV.suggestTd({ path: "a/z1", param: P("z=1") }, entries);
  assert.deepEqual(sug.zruns, ["a/z0.5", "a/z1"]);
  assert.deepEqual(sug.refruns, ["a/ref/z0.5", "a/ref/z1"]);
  assert.equal(sug.ref, "a/ref/z1");
  assert.deepEqual(FV.suggestTd({ path: "b/z1", param: P("z=1\nU=0.02") }, entries).zruns, []);
});

test("thermodynamics panels: shared x axis, N(T), aligned labels", () => {
  const a = flowRun();
  const nOfT = FV.nOfT(a);
  for (const r of a.records.filter((q) => q.T > 0).slice(0, 5)) close(nOfT(r.T), r.N, 1e-9);
  const rows = a.records.filter((q) => q.T > 0).map((q) => [q.T, 0.25 * q.N / 50, 0.7]);
  const td = { columns: ["T", "<Sz^2>", "S"], rows: rows, imp: true, Nz: 1, z: [1], individual: [], warnings: [] };
  const st = FV.defaultState();
  st.view.td.show = true;
  let { fig } = FV.buildFigure(a, st, td);
  assert.equal(fig.panels.length, 3);
  assert.equal(fig.panels[1].yaxis.label, "$T\\chi_{\\mathrm{imp}}/(g\\mu_B)^2$");
  assert.ok(fig.panels.every((p) => p.yaxis.labelpad === fig.panels[0].yaxis.labelpad));
  const s = fig.panels[1].series[0];
  for (let i = 0; i < 5; i++) close(s.x[i], a.records.filter((q) => q.T > 0)[i].N, 1e-9);
  st.view.x.quantity = "T";
  st.view.td.panels = [{ expr: "S/ln2", hlines: "1", log: false }];
  ({ fig } = FV.buildFigure(a, st, td));
  assert.equal(fig.panels.length, 2);
  close(fig.panels[1].series[0].x[0], rows[0][0], 0);
  close(fig.panels[1].series[0].y[0], 0.7 / Math.LN2, 1e-15);
  assert.deepEqual(fig.panels[1].hlines.map((h) => h.y), [1]);
  const lay = FV.layout(fig);
  close(lay[1].h, 0.5 * lay[0].h, 1e-9);
  // without data the flow figure is unchanged, with a note
  const r = FV.buildFigure(a, st, null);
  assert.equal(r.fig.panels.length, 1);
  assert.ok(r.warnings.some((x) => /No thermodynamics/.test(x)));
});

// Dense symmetric eigenproblem (cyclic Jacobi), reference for the chain routines.
function jacobi(A) {
  const n = A.length, a = A.map((r) => r.slice()), V = A.map((_, i) => A.map((__, j) => (i === j ? 1 : 0)));
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += a[p][q] * a[p][q];
    if (off < 1e-30) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      if (Math.abs(a[p][q]) < 1e-300) continue;
      const th = (a[q][q] - a[p][p]) / (2 * a[p][q]);
      const t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
      for (let k = 0; k < n; k++) { const x = a[p][k], y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
      for (let k = 0; k < n; k++) { const x = V[k][p], y = V[k][q]; V[k][p] = c * x - s * y; V[k][q] = s * x + c * y; }
    }
  }
  return { e: a.map((r, i) => r[i]), V: V };
}
const tridiag = (ch, from, M) => {
  const n = M - from + 1;
  return Array.from({ length: n }, (_, i) => Array.from({ length: n }, (__, j) =>
    i === j ? ch.zeta[from + i] : Math.abs(i - j) === 1 ? ch.xi[from + Math.min(i, j)] : 0));
};

test("analysis: Wilson-chain Green's function, eigenvalues, boundary phase shifts", () => {
  const ch = { xi: [0.6, 0.35, 0.21, 0.12, 0.07, 0.04], zeta: [0.05, -0.02, 0.01, 0.0, 0.003, -0.001, 0.0005] };
  const M = 5;
  const { e, V } = jacobi(tridiag(ch, 0, M));
  for (const w of [0.013, -0.2, 0.9, 3e-4]) {
    const ref = e.reduce((s, ek, k) => s + (V[0][k] * V[0][k]) / (w - ek), 0);
    const dref = -e.reduce((s, ek, k) => s + (V[0][k] * V[0][k]) / ((w - ek) * (w - ek)), 0);
    const g = FV.chainG(ch, M, w);
    close(g.g, ref, 1e-12 * Math.abs(ref));
    close(g.dg, dref, 1e-10 * Math.abs(dref));
  }
  const P = FV.chainPoles(ch, M, 10);
  assert.deepEqual(P.poles.length, M + 1);
  e.slice().sort((a, b) => a - b).forEach((x, k) => close(P.poles[k], x, 1e-13));
  // delta = 0: the chain; delta = pi/2 (g00 = 0): the chain without site 0
  const lv0 = FV.chainLevels(ch, M, 10, NaN, Infinity, P);
  assert.equal(lv0.length, M + 1);
  const e1 = jacobi(tridiag(ch, 1, M)).e.sort((a, b) => a - b);
  const lv = FV.chainLevels(ch, M, 10, 0, Infinity, P);
  assert.equal(lv.length, M);
  e1.forEach((x, k) => close(lv[k], x, 1e-12));
  // general delta: g00(w) = -pi rho0 cot(delta) at every level, one level per interval between the poles
  const c = -Math.PI * 0.5 / Math.tan(0.3 * Math.PI);
  const lc = FV.chainLevels(ch, M, 10, c, Infinity, P);
  assert.equal(lc.length, M + 1);
  for (const x of lc) close(FV.chainG(ch, M, x).g, c, 1e-9 * Math.abs(c));
  // resonant level coupled to site 0: levels are the eigenvalues of the enlarged chain
  const eps = 0.02, V2 = 0.09;
  const big = { xi: [Math.sqrt(V2)].concat(ch.xi), zeta: [eps].concat(ch.zeta) };
  const eb = jacobi(tridiag(big, 0, M + 1)).e.sort((a, b) => a - b);
  const lr = FV.chainLevels(ch, M, 10, eps, V2, P);
  assert.equal(lr.length, M + 2);
  eb.forEach((x, k) => close(lr[k], x, 1e-12));
});

test("analysis: fixed-point multiplets from single-particle levels", () => {
  // single level at -1 (filled) and +1 (empty), spinful: excitations of one particle or one hole
  const sp = FV.fixedPointSpectrum("su2", [-1, 1], [-1, 1], [{ dq: 0, SS: 1 }], 2.0);
  const key = (l) => l.E + ":" + l.I.join(",");
  const got = sp.map(key).sort();
  // E=0 singlet; E=1: Q=+1 doublet, Q=-1 doublet; E=2: Q=+2 singlet, Q=-2 singlet, Q=0 (p-h) singlet + triplet
  const want = ["0:0,1", "1:1,2", "1:-1,2", "2:2,1", "2:-2,1", "2:0,1", "2:0,3"].sort();
  assert.deepEqual(got, want);
  // coupling a free spin 1/2: the doublets become singlets and triplets
  const lm = FV.fixedPointSpectrum("su2", [-1, 1], [-1, 1], [{ dq: 0, SS: 2 }], 1.0).map(key).sort();
  assert.deepEqual(lm, ["0:0,2", "1:1,1", "1:1,3", "1:-1,1", "1:-1,3"].sort());
  // spinless and S_z variants
  assert.deepEqual(FV.fixedPointSpectrum("spinless", [-1, 0.5], null, [{ dq: 0 }], 2).map(key).sort(), ["0:0", "0.5:1", "1:-1", "1.5:0"].sort());
  assert.equal(FV.fixedPointSpectrum("sz", [-1, 1], [-1, 1], [{ dq: 0, s: 0 }], 1).length, 5);
  // distance: identical spectra 0, shifted charges matched by the offset
  close(FV.spectrumDistance(sp, sp, 2.5, 0), 0, 0);
  const shifted = sp.map((l) => ({ E: l.E, I: [l.I[0] + 1, l.I[1]] }));
  close(FV.spectrumDistance(shifted, sp, 2.5, 1), 0, 0);
  assert.ok(FV.spectrumDistance(shifted, sp, 2.5, 0) > 0.5);
  assert.equal(FV.ratioPattern({ levels: [0, 0.1, 0.4, 0.5, 0.8].map((E) => ({ E: E })) }), "2CK");
  assert.equal(FV.ratioPattern({ levels: [0, 0.1, 0.3, 0.5, 0.8].map((E) => ({ E: E })) }), null);
});

test("analysis: quasiparticle fit and panels on a QS SIAM run", () => {
  const a = flowRun();
  const qp = FV.qpFit(a);
  const rows = qp.rows.filter((r) => r.valid);
  assert.ok(rows.length > 0, "valid records");
  for (const r of rows) {
    assert.ok(r.Delta > 0 && Number.isFinite(r.eps) && r.delta > 0 && r.delta < 1);
    close(r.delta, 0.5 - Math.atan2(r.eps, r.Delta) / Math.PI, 1e-12);
    close(r.n, 2 * r.delta, 1e-15);
  }
  // annotated.dat runs have no chain: no fit, a warning
  const b = annRun();
  assert.equal(FV.qpFit(b).rows.length, 0);
  assert.ok(FV.qpFit(b).warnings.length);
  const st = FV.defaultState();
  st.view.an.qp = true;
  st.view.an.panels = [{ expr: "delta" }, { expr: "Delta", log: true, hlines: "0.001" }];
  const { fig, analysis } = FV.buildFigure(a, st, null);
  assert.equal(fig.panels.length, 3);
  assert.equal(fig.panels[1].yaxis.label, "$\\delta/\\pi$");
  assert.equal(fig.panels[2].yaxis.label, "$\\tilde\\Delta$");
  assert.ok(fig.panels[2].hlines.some((h) => h.y === 0.001));
  assert.ok(analysis.summary);
  const rec = FV.analysisRecord(analysis);
  assert.ok(rec.fermi_liquid && rec.fermi_liquid.values.Delta);
  // TeX accent: combining tilde
  assert.equal(FV.texPlain("$\\tilde\\Delta$"), "Δ\u0303");
});

// A copy of the fixture run with other parameter values (same spectra).
function variant(path, params) {
  const r = flowRun();
  r.path = path;
  for (const [k, v] of Object.entries(params)) r.param[k in r.param.extra ? "extra" : "param"][k] = v;
  return r;
}

test("run parameters, varied parameters, labels, glob patterns", () => {
  const a = variant("s/U1", { U: "1.0", keep: "100" }), b = variant("s/U2", { U: "2.0", keep: "200" });
  assert.equal(FV.runParams(a).U, 1);
  assert.equal(FV.runParams(a).Lambda, 2);
  assert.equal(FV.runParams(a).symtype, undefined); // not a number
  assert.deepEqual(FV.variedParams([a, b]), ["U", "keep"]);
  assert.equal(FV.runLabel(b, ["U", "keep"]), "U=2"); // model parameters first
  assert.equal(FV.runLabel(b, ["keep"]), "keep=200");
  assert.equal(FV.runLabel(b, []), "s/U2");
  assert.ok(FV.globMatch("s/*", "s/U1"));
  assert.ok(!FV.globMatch("s/*", "s/U1/z1"));
  assert.ok(FV.globMatch("s/**", "s/U1/z1"));
  assert.ok(FV.globMatch("s/U?", "s/U2"));
  assert.ok(!FV.globMatch("s.U?", "sxU2")); // dots are literal
});

test("comparison of runs: dashed lines with open markers, legend entries, symmetry check", () => {
  const a = variant("s/U1", { U: "1.0" }), b = variant("s/U2", { U: "2.0" });
  const st = FV.defaultState();
  st.view.compare = { runs: ["s/U2", "missing"], labels: {} };
  const { fig, warnings } = FV.buildFigure(a, st, null, [b, null]);
  const ser = fig.panels[0].series;
  const cmp = ser.filter((s) => s.dash);
  assert.ok(cmp.length > 0 && cmp.length === ser.length / 2);
  assert.ok(cmp.every((s) => s.dash === FV.DASHES[0] && s.filled === false));
  const runEntries = fig.panels[0].legend.entries.filter((e) => /^U=/.test(e.label));
  assert.deepEqual(runEntries.map((e) => [e.label, e.dash]), [["U=1", null], ["U=2", FV.DASHES[0]]]);
  assert.ok(warnings.some((w) => /missing is not loaded/.test(w)));
  st.view.compare.labels = { "s/U2": "strong" };
  assert.ok(FV.buildFigure(a, st, null, [b, null]).fig.panels[0].legend.entries.some((e) => e.label === "strong"));
  const c = variant("s/other", {});
  c.symtype = "QSZ";
  st.view.compare = { runs: ["s/other"], labels: {} };
  const r = FV.buildFigure(a, st, null, [c]);
  assert.ok(r.warnings.some((w) => /symmetry QSZ/.test(w)));
  assert.equal(r.fig.panels[0].series.filter((s) => s.dash).length, 0);
  // the SVG carries the dash pattern of the series and of its legend entry
  st.view.compare = { runs: ["s/U2"], labels: {} };
  const svg = FV.renderSVG(FV.buildFigure(a, st, null, [b]).fig, {}).svg;
  assert.ok(svg.split('stroke-dasharray="4,2"').length > 2);
});

test("parameter sweep: x from the varied parameter, plateau values, levels at N, table", () => {
  const runs = [variant("s/U3", { U: "3" }), variant("s/U1", { U: "1" }), variant("s/U2", { U: "2" })];
  const st = FV.defaultState();
  st.view.sweep = Object.assign(FV.defaultSweep(), { show: true, runs: ["s/U3", "s/U1", "s/U2", "s/none"],
    panels: [{ expr: "delta" }, { expr: "2*delta + p.U" }, { expr: "levels" }] });
  const b = FV.buildSweepFigure(runs.concat([null]), st);
  assert.equal(b.x, "p.U");
  assert.ok(b.warnings.some((w) => /1 run\(s\) not loaded/.test(w)));
  assert.deepEqual(b.table.rows.map((r) => r[0]), ["s/U1", "s/U2", "s/U3"]); // sorted by x
  assert.deepEqual(b.table.rows.map((r) => r[1]), [1, 2, 3]);
  assert.equal(b.fig.panels.length, 3);
  assert.equal(b.fig.xaxis.label, "$U$");
  const S = FV.qpSummary(runs[0]);
  const d = S.values.delta ? S.values.delta.value : null;
  b.table.rows.forEach((r, i) => {
    assert.equal(r[2], d);
    if (d !== null) close(r[3], 2 * d + (i + 1), 1e-12);
  });
  // levels: one line per (sector, rank) across the runs, at the last common iteration of the parity
  const lv = b.fig.panels[2];
  const N = Math.max(...runs[0].records.filter((r) => r.parity === 0).map((r) => r.N));
  assert.ok(lv.yaxis.label.includes("N=" + N));
  assert.ok(lv.series.length > 0 && lv.series.every((s) => s.x.length === 3));
  assert.ok(b.table.columns.some((c) => /^E\[/.test(c)));
  // explicit x expression and log axis
  st.view.sweep.x = "p.U/(pi*p.Gamma)";
  st.view.sweep.xlog = true;
  const c = FV.buildSweepFigure(runs, st);
  close(c.table.rows[0][1], 1 / (Math.PI * 0.1), 1e-12);
  assert.equal(c.fig.xaxis.log, true);
  assert.equal(FV.sweepLabel("p.delta"), "$\\mathrm{delta}$");
  assert.equal(FV.sweepLabel("p.Gamma"), "$\\Gamma$");
  assert.equal(FV.sweepLabel("TK"), "$T_K$");
});

test("legend outside right: the right margin makes room for it", () => {
  const st = FV.defaultState();
  assert.equal(st.style.legend.loc, "outside right");
  st.style.legend.loc = "upper right";
  const a = FV.buildFigure(flowRun(), st, null).fig;
  st.style.legend.loc = "outside right";
  const b = FV.buildFigure(flowRun(), st, null).fig;
  const lg = b.panels[0].legend;
  close(b.margins.right - a.margins.right, FV.legendSize(lg, b.font.size).W + 8, 0.01); // margins rounded to 0.01 pt
});

test("charges relative to the ground state", () => {
  const a = flowRun();
  const r = FV.relativeChargeRun(a);
  for (const rec of r.records) {
    const g = rec.levels.reduce((x, l) => (l.E < x.E ? l : x));
    assert.equal(g.I[0], 0);
  }
  assert.equal(r.qn[0].sym, "dQ");
  assert.equal(FV.effectiveRun(a, FV.defaultView()), a); // QS: off by default
});

test("ticks and TeX subset", () => {
  assert.deepEqual(FV.niceTicks(0, 3, 5), [0, 1, 2, 3]);
  assert.deepEqual(FV.niceTicks(0, 2, 5), [0, 0.5, 1, 1.5, 2]);
  assert.deepEqual(FV.logTicks(1e-6, 1), [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]);
  assert.deepEqual(FV.minorLogTicks(2e-5, 5e-5), [2e-5, 3e-5, 4e-5, 5e-5]);
  assert.equal(FV.tickLabel(1e-3, true), "$10^{-3}$");
  // less than a decade: 1, 2, 5 multiples, labelled with their mantissa
  assert.deepEqual(FV.logTicks(4, 30), [5, 10, 20]);
  assert.equal(FV.tickLabel(2e-3, true), "$2\\times10^{-3}$");
  assert.equal(FV.texPlain("$E/\\omega_N$"), "E/ωN");
  const runs = FV.texRuns("$T_{\\mathrm{K}}$ x");
  assert.deepEqual(runs.map((q) => [q.text, q.shift]), [["T", 0], ["K", -1], [" x", 0]]);
});

test("figure description: sizes, axes, legend, export without hover data", () => {
  const a = flowRun();
  const st = FV.defaultState();
  const { fig } = FV.buildFigure(a, st);
  close(fig.width_pt, 8.6 * 72 / 2.54, 0.01);
  assert.equal(fig.xaxis.label, "$N$");
  assert.equal(fig.panels[0].yaxis.label, "$E/\\omega_N$");
  assert.ok(fig.panels[0].legend.entries.length > 0);
  assert.ok(fig.panels[0].series.every((s) => s.x.length === s.y.length));
  const ex = FV.exportFigure(fig);
  assert.ok(ex.panels[0].series.every((s) => s.info === undefined));
  const svg = FV.renderSVG(fig, {}).svg;
  assert.ok(svg.startsWith("<svg") && svg.endsWith("</svg>"));
  // temperature axis runs from high to low T
  st.view.x.quantity = "T";
  const f2 = FV.buildFigure(a, st).fig;
  assert.ok(f2.xaxis.log && f2.xaxis.min > f2.xaxis.max);
});

test("y labels with superscripts or accents fit in the left margin", () => {
  const fs = 9;
  assert.ok(FV.textAscent("$\\tilde U/\\pi\\tilde\\Delta$", fs) > FV.textAscent("$E/\\omega_N$", fs));
  assert.ok(FV.textAscent("$T_K^{(0)}$", fs) > FV.textAscent("$T_K$", fs));
  const st = FV.defaultState();
  st.figure.ylabel = "$\\tilde E^{2}$";
  const { fig } = FV.buildFigure(flowRun(), st);
  const p = fig.panels[0];
  assert.ok(fig.margins.left >= p.yaxis.labelpad + FV.textAscent(p.yaxis.label, fs), JSON.stringify(fig.margins));
});

test("entanglement flow (entanglement_flow > 0): labelled, no level analysis, figure builds", () => {
  const h = JSON.parse(fx("qs_siam", "flow.json"));
  Object.assign(h, { quantity: "entanglement", n0: 6, chain: {} });
  const recs = '{"N": 1, "ndx": 0, "last": false, "omega": 0.72, "T": 0.72, "E0": null, "xi0": 0.97, "nlevels": 2, "nkept": 2, ' +
    '"nkept_states": 3, "Ecut": null, "Edisc": null, "levels": [[0,[0,2],2,1],[2.185,[1,1],1,1]]}\n';
  const run = FV.runFromFlow("ent", h, recs);
  assert.ok(run.entanglement);
  assert.equal(run.hasE0, false);
  assert.ok(run.warnings.some((w) => /Entanglement spectrum/.test(w)));
  assert.equal(FV.analysisKind(run), null);
  assert.equal(FV.qpFit(run).rows.length, 0);
  const { fig } = FV.buildFigure(run, FV.defaultState());
  assert.ok(fig.panels.length >= 1);
});

if (failures) { console.log(failures + " test(s) failed"); process.exit(1); }
console.log("all tests passed");
