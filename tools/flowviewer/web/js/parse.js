// Parsers for NRG Ljubljana output files: flow.json/flow.jsonl, annotated.dat, param, data (header), td.
"use strict";
var FV = (typeof FV !== "undefined") ? FV : (typeof require !== "undefined" ? require("./qn.js") : {});
if (typeof module !== "undefined") module.exports = FV;

(function (FV) {
  // Parameter file: INI-like, "[section]" headers and "key=value" lines. Lines starting with '#' or ';' are comments.
  FV.parseParam = function (text) {
    const sections = {};
    let cur = "param";
    for (const raw of text.split(/\r?\n/)) {
      const line = raw.trim();
      if (!line || line[0] === "#" || line[0] === ";") continue;
      const m = line.match(/^\[(.*)\]$/);
      if (m) { cur = m[1].trim(); continue; }
      const k = line.indexOf("=");
      if (k < 0) continue;
      (sections[cur] = sections[cur] || {})[line.slice(0, k).trim()] = line.slice(k + 1).trim();
    }
    return sections;
  };

  // Header of the 'data' file written by the initializers.
  FV.parseDataHeader = function (text) {
    const lines = text.split(/\r?\n/, 40);
    const out = {};
    for (let i = 0; i < lines.length; i++) {
      const l = lines[i];
      let m = l.match(/^#\s*symtype\s+(\S+)/);
      if (m) out.symtype = m[1];
      if (/^#\s*Number of channels/.test(l) && i + 1 < lines.length) {
        const f = lines[i + 1].trim().split(/\s+/).map(Number);
        out.channels = f[0]; out.Ninit_sites = f[1]; out.subspaces = f[2];
      }
      m = l.match(/^#\s*SCALE\s+(\S+)/);
      if (m) out.scale0 = Number(m[1]);
    }
    return out;
  };

  // flow.jsonl: one JSON object per line. A trailing incomplete line (file being written) is ignored.
  FV.parseFlowRecords = function (text) {
    const recs = [];
    const lines = text.split("\n");
    for (let i = 0; i < lines.length; i++) {
      const l = lines[i].trim();
      if (!l) continue;
      try { recs.push(JSON.parse(l)); } catch (e) { if (i < lines.length - 1) throw new Error("flow.jsonl line " + (i + 1) + ": " + e.message); }
    }
    return recs;
  };

  // annotated.dat: blocks separated by empty lines. Grouped lines (dumpgroups=true) "E (q q) (q q) [deg]", ungrouped
  // lines "E q q". Returns [[{E, sectors: [[q...], ...], deg}]]; ungrouped entries have deg=null.
  FV.parseAnnotated = function (text) {
    const blocks = [];
    let cur = [];
    const lines = text.split(/\r?\n/);
    if (lines.length && lines[lines.length - 1] === "") lines.pop(); // the final newline does not start a new line
    for (const raw of lines) {
      const line = raw.trim();
      if (!line) {
        blocks.push(cur); // an empty line ends a block (an empty block marks a shell without states)
        cur = [];
        continue;
      }
      if (line.indexOf("(") >= 0) {
        const E = Number(line.slice(0, line.indexOf(" ")));
        const sectors = [];
        const re = /\(([^)]*)\)/g;
        let m;
        while ((m = re.exec(line))) sectors.push(m[1].trim().split(/\s+/).map(Number));
        const d = line.match(/\[(\d+)\]\s*$/);
        cur.push({ E: E, sectors: sectors, deg: d ? Number(d[1]) : null });
      } else {
        const f = line.split(/\s+/).map(Number);
        cur.push({ E: f[0], sectors: [f.slice(1)], deg: null });
      }
    }
    if (cur.length) blocks.push(cur);
    return blocks;
  };

  // td-like tables: header line "# col1 col2 ..." followed by numeric rows.
  FV.parseTable = function (text) {
    let columns = null;
    const rows = [];
    for (const raw of text.split(/\r?\n/)) {
      const line = raw.trim();
      if (!line) continue;
      if (line[0] === "#") {
        const c = line.slice(1).trim().split(/\s+/);
        if (c.length && c[0] !== "") columns = c;
        continue;
      }
      rows.push(line.split(/\s+/).map(Number));
    }
    return { columns: columns || (rows.length ? rows[0].map((_, i) => "col" + (i + 1)) : []), rows: rows };
  };
})(FV);
