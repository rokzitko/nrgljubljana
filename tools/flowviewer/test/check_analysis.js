// Checks of the flow analysis (web/js/analysis.js) on small NRG calculations with known limits:
//  - U = 0 (spinless and spinful): the quasiparticle fit recovers the bare eps_d and Gamma, and U~ = 0;
//  - particle-hole symmetric SIAM: delta = pi/2 and eps~ = 0 exactly, U~ from E_pp and E_hh agree, R close to 2,
//    fixed points FO -> LM -> SC in this order;
//  - asymmetric SIAM: Friedel sum rule 2 delta/pi = <n_d> at the lowest temperature.
// node check_analysis.js NRGINIT NRG WORKDIR
"use strict";
const assert = require("node:assert/strict");
const fs = require("fs"), path = require("path"), { execFileSync } = require("child_process");
const FV = require("../web/js/figure.js");
const [nrginit, nrg, work] = process.argv.slice(2).map((p) => path.resolve(p));

function calc(name, param) {
  const dir = path.join(work, name);
  fs.rmSync(dir, { recursive: true, force: true });
  fs.mkdirSync(dir, { recursive: true });
  fs.writeFileSync(path.join(dir, "param"), param);
  execFileSync(nrginit, [], { cwd: dir, stdio: "ignore" });
  execFileSync(nrg, [], { cwd: dir, stdio: "ignore" });
  const rd = (f) => fs.readFileSync(path.join(dir, f), "utf8");
  return { run: FV.runFromFlow(name, JSON.parse(rd("flow.json")), rd("flow.jsonl")), dir: dir, rd: rd };
}
const common = "Lambda=2.5\ndiscretization=Z\nz=1\nkeep=1500\nkeepenergy=9\ndumpflow=200\n";
const rel = (a, b) => Math.abs(a - b) / Math.abs(b);
let checks = 0;
// Records free of truncation errors: up to the first one with discarded states (its levels are computed in an
// untruncated basis). Later records carry truncation errors of the NRG itself (they decrease with keep).
const exactN = (run) => { const t = run.records.find((r) => r.Edisc !== null && r.Edisc !== undefined); return t ? t.N : Infinity; };
const ok = (cond, msg) => { assert.ok(cond, msg); checks++; };

// U = 0, spinless resonant level: eps_d = delta, Gamma
{
  const { run } = calc("rl", "[extra]\nU=0\nGamma=0.002\ndelta=0.003\n[param]\nsymtype=SL\nmodel=SIAM\nNmax=30\n" + common.replace("keepenergy=9", "keepenergy=100").replace("keep=1500", "keep=1000"));
  const rows = FV.qpFit(run).rows.filter((r) => r.valid);
  const Nx = exactN(run);
  ok(rows.length >= 25 && rows.filter((r) => r.N <= Nx).length >= 6, "resonant level: valid records " + rows.length + ", exact up to N=" + Nx);
  for (const r of rows) {
    const tol = r.N <= Nx ? 1e-9 : 1e-2;
    ok(r.consistent, "resonant level: consistent fit at N=" + r.N);
    ok(rel(r.eps, 0.003) < tol, "resonant level: eps~ " + r.eps + " at N=" + r.N);
    ok(rel(r.Delta, 0.002) < tol, "resonant level: Delta~ " + r.Delta + " at N=" + r.N);
    ok(Math.abs(r.delta - (0.5 - Math.atan(1.5) / Math.PI)) < tol, "resonant level: delta at N=" + r.N);
  }
  const seg = FV.identifyFixedPoints(run).segments;
  const last = seg[seg.length - 1];
  ok(last.label === "FL" && Math.abs(last.delta[0] - (0.5 - Math.atan(1.5) / Math.PI)) < 0.01, "resonant level: final FL " + JSON.stringify(last));
}

// U = 0 with spin (QS): eps_d = delta - U/2, Gamma, U~ = 0
{
  const { run } = calc("u0", "[extra]\nU=0\nGamma=0.002\ndelta=-0.001\n[param]\nsymtype=QS\nmodel=SIAM\nNmax=25\n" + common.replace("keepenergy=9", "keepenergy=100").replace("keep=1500", "keep=2000"));
  const rows = FV.qpFit(run).rows.filter((r) => r.valid && Number.isFinite(r.U));
  const Nx = exactN(run);
  ok(rows.filter((r) => r.N <= Nx).length >= 4, "U=0: exact records up to N=" + Nx);
  for (const r of rows) {
    const tol = r.N <= Nx ? 1e-9 : 1e-2;
    ok(rel(r.eps, -0.001) < tol, "U=0: eps~ " + r.eps + " at N=" + r.N);
    ok(rel(r.Delta, 0.002) < tol, "U=0: Delta~ " + r.Delta + " at N=" + r.N);
    // U~ = (E_pp - 2 E_p) omega_N / |psi_d|^4: the energy difference vanishes to the precision of flow.jsonl;
    // the division by the small weight |psi_d|^4 amplifies that error in U~ itself
    if (r.N <= Nx) ok(Math.abs(r.Epp - 2 * r.Ep) < 1e-10, "U=0: E_pp - 2 E_p = " + (r.Epp - 2 * r.Ep) + " at N=" + r.N);
    else ok(Math.abs(r.u) < 1e-2 && Math.abs(r.R - 1) < 1e-2, "U=0: u, R at N=" + r.N);
    ok(Math.abs(r.z - 1) < tol, "U=0: z at N=" + r.N);
  }
}

// particle-hole symmetric SIAM, U/(pi Gamma) = 3.2
{
  const { run } = calc("ph", "[extra]\nU=0.01\nGamma=0.001\ndelta=0\n[param]\nsymtype=QS\nmodel=SIAM\nNmax=50\n" + common);
  const S = FV.qpSummary(run);
  const v = S.values;
  ok(Math.abs(v.delta.value - 0.5) < 1e-9 && Math.abs(v.eps.value) < 1e-9 * v.Delta.value, "p-h: delta/pi " + v.delta.value + ", eps~ " + v.eps.value);
  ok(v.Delta.value > 0 && v.Delta.value < 0.001, "p-h: Delta~ " + v.Delta.value);
  ok(rel(v.Uh.value, v.U.value) < 1e-3, "p-h: U~ from E_pp and E_hh " + v.U.value + " " + v.Uh.value);
  ok(v.R.value > 1.9 && v.R.value < 2.0, "p-h: Wilson ratio " + v.R.value);
  // T_K = w / (4 chi_imp), chi_imp = rho~ (1 + U~ rho~)/2, rho~ = 1/(pi Delta~) at particle-hole symmetry
  for (const r of S.qp.rows.filter((q) => q.valid && Number.isFinite(q.TK)))
    ok(rel(r.TK, (FV.WILSON_W * Math.PI * r.Delta) / (2 * r.R)) < 1e-12, "p-h: T_K formula at N=" + r.N);
  // FO at high temperature, SC (FL with delta = pi/2) at low temperature; at U/(pi Gamma) = 3.2 the local-moment
  // regime is short and not stationary, but LM is the closest candidate over several records in between
  const fp = FV.identifyFixedPoints(run);
  const seg = fp.segments;
  ok(seg.length >= 2 && seg[0].label === "FO" && seg[seg.length - 1].label === "FL", "p-h: fixed points " + JSON.stringify(seg.map((x) => x.label)));
  const fl = seg[seg.length - 1];
  ok(Math.abs(fl.delta[0] - 0.5) < 1e-3 && fl.cost < 0.05, "p-h: strong coupling " + JSON.stringify(fl));
  const lm = fp.rows.filter((r) => r.N > seg[0].Nmax && r.N < fl.Nmin && r.best && r.best.id === "LM").map((r) => r.N);
  ok(lm.length >= 6 && lm.every((N, i) => i === 0 || N - lm[i - 1] <= 2), "p-h: LM closest in between: " + JSON.stringify(lm));
}

// asymmetric SIAM: Friedel sum rule
{
  const { run, rd } = calc("asym", "[extra]\nU=0.01\nGamma=0.001\ndelta=0.003\n[param]\nsymtype=QS\nmodel=SIAM\nNmax=50\nops=n_d\n" + common);
  const S = FV.qpSummary(run);
  const custom = FV.parseTable(rd("custom"));
  const k = custom.columns.indexOf("n_d");
  ok(k > 0, "custom has n_d");
  const lowT = custom.rows.reduce((a, b) => (b[0] < a[0] ? b : a));
  ok(Math.abs(S.values.n.value - lowT[k]) < 3e-3, "Friedel: 2 delta/pi = " + S.values.n.value + ", <n_d> = " + lowT[k]);
  ok(rel(S.values.Uh.value, S.values.U.value) < 1e-2, "asym: U~ from E_pp and E_hh " + S.values.U.value + " " + S.values.Uh.value);
  const seg = FV.identifyFixedPoints(run).segments;
  const last = seg[seg.length - 1];
  ok(last.label === "FL" && Math.abs(last.delta[0] - S.values.delta.value) < 0.01, "asym: final FL " + JSON.stringify(last) + " vs delta " + S.values.delta.value);
}
console.log("analysis checks passed (" + checks + ")");
