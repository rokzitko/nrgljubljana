// Cross-check of the in-viewer z-averaging with tools/tdavg, and of the tdavg provenance record (tdavg -j).
// node check_tdavg.js TDAVG INPUTDIR WORKDIR  (INPUTDIR holds td.dat and td-ref.dat, several z blocks each)
"use strict";
const assert = require("node:assert/strict");
const fs = require("fs"), path = require("path"), crypto = require("crypto"), { execFileSync } = require("child_process");
const FV = require("../web/js/figure.js");
const [tdavg, input, work] = process.argv.slice(2).map((p) => path.resolve(p));
fs.mkdirSync(work, { recursive: true });
for (const f of ["td.dat", "td-ref.dat"]) fs.copyFileSync(path.join(input, f), path.join(work, f));
for (const f of ["td-avg.dat", "td-avg.json"]) fs.rmSync(path.join(work, f), { force: true });
execFileSync(tdavg, ["-c", "-j"], { cwd: work, stdio: "ignore" });
const rd = (f) => fs.readFileSync(path.join(work, f));
const sha = (f) => crypto.createHash("sha256").update(rd(f)).digest("hex");

// provenance record
const rec = JSON.parse(rd("td-avg.json"));
assert.equal(rec.format, "nrgljubljana-tdavg");
assert.equal(rec.format_version, 1);
for (const k of ["input", "reference", "output"]) assert.equal(rec[k].sha256, sha(rec[k].file), k + " hash");
const inp = FV.parseTableBlocks(rd("td.dat").toString()), ref = FV.parseTableBlocks(rd("td-ref.dat").toString());
assert.deepEqual(rec.input.columns, inp.columns);
assert.equal(rec.input.blocks.length, inp.blocks.length);
rec.input.blocks.forEach((b, i) => {
  assert.equal(b.rows, inp.blocks[i].length);
  assert.equal(b.Tmin, Math.min(...inp.blocks[i].map((r) => r[0])));
});
assert.equal(rec.input.size, rd("td.dat").length);

// the viewer's average equals the tdavg output (printed with 16 significant digits)
const mine = FV.tdAverage(inp.blocks, ref.blocks);
const out = FV.tdFromAverage(rd("td-avg.dat").toString(), rec);
assert.equal(out.imp, true);
assert.equal(out.Nz, inp.blocks.length);
assert.deepEqual(out.columns, inp.columns);
assert.equal(out.rows.length, mine.length);
assert.equal(rec.output.rows, mine.length);
let worst = 0;
for (let i = 0; i < mine.length; i++)
  for (let k = 0; k < mine[i].length; k++) {
    const scale = Math.max(1e-300, ...mine.map((r) => Math.abs(r[k]))); // column scale
    worst = Math.max(worst, Math.abs(mine[i][k] - out.rows[i][k]) / scale);
  }
assert.ok(worst < 1e-13, "max deviation relative to the column scale " + worst);

// loading a tdavg output checks td-avg.dat against the record
(async () => {
  const read = async (p) => { const b = fs.readFileSync(path.join(work, p)); return { text: b.toString(), size: b.length, sha256: crypto.createHash("sha256").update(b).digest("hex") }; };
  const set = Object.assign(FV.defaultTd(), { show: true, source: "file", file: "." });
  let r = await FV.loadTd({ path: ".", meta: {} }, set, read);
  assert.deepEqual(r.td.warnings, []);
  assert.deepEqual(r.files.map((f) => f.name), ["td-avg.dat", "td-avg.json"]);
  fs.appendFileSync(path.join(work, "td-avg.dat"), "\n");
  r = await FV.loadTd({ path: ".", meta: {} }, set, read);
  assert.ok(r.td.warnings.some((w) => /differs/.test(w)));
  console.log("tdavg cross-check passed: " + mine.length + " rows, " + inp.blocks.length + " z blocks, max relative deviation " + worst.toExponential(1));
})().catch((e) => { console.error(e); process.exit(1); });
