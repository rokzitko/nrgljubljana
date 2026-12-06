// Figure description and SVG rendering. A figure is a fully resolved, unit-explicit description (sizes in points,
// data coordinates, tick positions, TeX-style labels). The same description is rendered by the browser (SVG) and by
// python/flowfigure.py (matplotlib), so that both outputs agree.
"use strict";
var FV = (typeof FV !== "undefined") ? FV : (typeof require !== "undefined" ? require("./analysis.js") : {});
if (typeof module !== "undefined") module.exports = FV;

(function (FV) {
  // ---------------------------------------------------------------------------------------------------------------
  // Ticks

  FV.niceTicks = function (min, max, target) {
    target = target || 5;
    if (!(max > min)) return [min];
    const span = max - min;
    const raw = span / target;
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const steps = [1, 2, 2.5, 5, 10];
    let step = mag * 10;
    for (const s of steps) if (s * mag >= raw) { step = s * mag; break; }
    const ticks = [];
    const eps = step * 1e-9;
    for (let t = Math.ceil((min - eps) / step) * step; t <= max + eps; t += step) ticks.push(Math.abs(t) < eps ? 0 : +t.toPrecision(12));
    return ticks;
  };
  // Parse each decimal tick directly: Math.pow(10, k) can round differently across JS engines.
  const logTick = (m, k) => Number(`${m}e${k}`);
  FV.logTicks = function (min, max) {
    const a = Math.ceil(Math.log10(min) - 1e-9), b = Math.floor(Math.log10(max) + 1e-9);
    const t = [];
    let step = 1;
    while ((b - a) / step > 7) step++;
    for (let k = a; k <= b; k++) if ((k - a) % step === 0) t.push(logTick(1, k));
    if (t.length >= 2) return t;
    // less than a decade: label 1, 2, 5 (or all) multiples of the powers of ten
    for (const ms of [[1, 2, 5], [1, 2, 3, 4, 5, 6, 7, 8, 9]]) {
      const u = [];
      for (let k = Math.floor(Math.log10(min)); k <= Math.ceil(Math.log10(max)); k++)
        for (const m of ms) {
          const v = logTick(m, k);
          if (v >= min * (1 - 1e-9) && v <= max * (1 + 1e-9)) u.push(v);
        }
      if (u.length >= 2) return u;
    }
    return FV.niceTicks(min, max, 3).filter((v) => v > 0);
  };
  FV.tickLabel = function (v, log) {
    if (log) {
      const k = Math.floor(Math.log10(v) + 1e-9), m = +(v / Math.pow(10, k)).toPrecision(6);
      return m === 1 ? "$10^{" + k + "}$" : "$" + m + "\\times10^{" + k + "}$";
    }
    if (v === 0) return "0";
    const s = +v.toPrecision(6);
    return Math.abs(s) >= 1e5 || Math.abs(s) < 1e-3 ? s.toExponential() : String(s);
  };
  // Ticks or positions entered as text ("0 0.5 1" or "0, 0.5, 1"); null when empty or not all numbers.
  FV.parseTickList = function (s) {
    if (s === null || s === undefined || String(s).trim() === "") return null;
    const v = String(s).split(/[\s,]+/).filter(Boolean).map(Number);
    return v.every(Number.isFinite) ? v : null;
  };
  // Padding of an automatic range: 5% of the span, which is at least 1e-3 of the magnitude, so that rounding noise
  // in a constant quantity (e.g. delta = pi/2 at particle-hole symmetry) is not magnified.
  FV.autoPad = function (y0, y1) {
    const span = Math.max(y1 - y0, 1e-3 * Math.max(Math.abs(y0), Math.abs(y1)));
    return 0.05 * (span || 1) + (y1 - y0 < span ? (span - (y1 - y0)) / 2 : 0);
  };
  FV.minorLogTicks = function (min, max) {
    const out = [];
    for (let k = Math.floor(Math.log10(min)); k <= Math.ceil(Math.log10(max)); k++)
      for (let m = 2; m <= 9; m++) {
        const v = logTick(m, k);
        if (v >= min && v <= max) out.push(v);
      }
    return out;
  };

  // ---------------------------------------------------------------------------------------------------------------
  // Minimal TeX subset -> SVG <tspan>s. Supports $...$, _x, _{..}, ^x, ^{..}, \mathrm{..}, \tilde, \hat, \bar (as
  // combining characters), \, \ and Greek letters.

  const GREEK = { alpha: "α", beta: "β", gamma: "γ", delta: "δ", epsilon: "ε", varepsilon: "ε", zeta: "ζ", eta: "η", theta: "θ",
    kappa: "κ", lambda: "λ", mu: "μ", nu: "ν", xi: "ξ", pi: "π", rho: "ρ", sigma: "σ", tau: "τ", phi: "φ", chi: "χ", psi: "ψ",
    omega: "ω", Gamma: "Γ", Delta: "Δ", Theta: "Θ", Lambda: "Λ", Xi: "Ξ", Pi: "Π", Sigma: "Σ", Phi: "Φ", Psi: "Ψ", Omega: "Ω",
    infty: "∞", cdot: "·", times: "×", pm: "±", le: "≤", ge: "≥", langle: "⟨", rangle: "⟩", uparrow: "↑", downarrow: "↓", to: "→" };

  function esc(s) { return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;"); }
  FV.esc = esc;

  // Tokenize math into [{text, italic, shift}] with shift 0 (baseline), -1 (sub), +1 (sup).
  function mathRuns(src, shift, out) {
    let i = 0;
    const readGroup = () => {
      if (src[i] === "{") {
        let depth = 1, j = i + 1;
        while (j < src.length && depth) { if (src[j] === "{") depth++; else if (src[j] === "}") depth--; j++; }
        const g = src.slice(i + 1, j - 1);
        i = j;
        return g;
      }
      if (src[i] === "\\") {
        let j = i + 1;
        while (j < src.length && /[A-Za-z]/.test(src[j])) j++;
        if (j === i + 1) j++;
        const g = src.slice(i, j);
        i = j;
        return g;
      }
      return src[i++] || "";
    };
    while (i < src.length) {
      const c = src[i];
      if (c === "_" || c === "^") {
        i++;
        mathRuns(readGroup(), c === "_" ? -1 : 1, out);
      } else if (c === "\\") {
        let j = i + 1;
        while (j < src.length && /[A-Za-z]/.test(src[j])) j++;
        const name = src.slice(i + 1, j);
        if (!name) { // \, \  \; etc.
          const ch = src[j];
          i = j + 1;
          out.push({ text: ch === "," ? " " : ch === ";" ? " " : ch === "{" || ch === "}" ? ch : " ", italic: false, shift: shift });
          continue;
        }
        i = j;
        const ACCENT = { tilde: "\u0303", hat: "\u0302", bar: "\u0304" };
        if (name === "mathrm" || name === "text" || name === "rm") out.push({ text: readGroup(), italic: false, shift: shift });
        else if (ACCENT[name]) {
          const sub = mathRuns(readGroup(), shift, []);
          if (sub.length) sub[sub.length - 1].text += ACCENT[name];
          out.push(...sub);
        }
        else if (GREEK[name]) out.push({ text: GREEK[name], italic: false, shift: shift });
        else out.push({ text: name, italic: false, shift: shift });
      } else if (c === "{" || c === "}") {
        i++;
      } else {
        out.push({ text: c, italic: /[A-Za-z]/.test(c), shift: shift });
        i++;
      }
    }
    return out;
  }

  FV.texRuns = function (s) {
    const runs = [];
    const parts = String(s).split("$");
    parts.forEach((p, k) => {
      if (k % 2 === 0) { if (p) runs.push({ text: p, italic: false, shift: 0 }); }
      else mathRuns(p, 0, runs);
    });
    // merge neighbours with equal style
    const merged = [];
    for (const r of runs) {
      const last = merged[merged.length - 1];
      if (last && last.italic === r.italic && last.shift === r.shift) last.text += r.text;
      else merged.push(Object.assign({}, r));
    }
    return merged;
  };
  FV.texPlain = (s) => FV.texRuns(s).map((r) => r.text).join("");

  function texSVG(s, fontSize) {
    let cur = 0, out = "";
    for (const r of FV.texRuns(s)) {
      const target = r.shift * 0.35 * fontSize;
      const dy = -(target - cur);
      cur = target;
      const fs = r.shift ? ' font-size="' + (0.72 * fontSize).toFixed(2) + '"' : "";
      out += "<tspan" + (dy ? ' dy="' + dy.toFixed(2) + '"' : "") + fs + (r.italic ? ' font-style="italic"' : "") + ">" + esc(r.text) + "</tspan>";
    }
    if (cur) out += '<tspan dy="' + cur.toFixed(2) + '">​</tspan>';
    return out;
  }
  FV.texSVG = texSVG;
  // Rough extent (pt) of a label above its baseline: capitals, raised by superscripts, plus room for accents. A y-axis
  // label is rotated, so this is how far it reaches to the left of its baseline.
  FV.textAscent = (s, fontSize) => Math.max(0.75 * fontSize, ...FV.texRuns(s).map((r) =>
    (r.shift > 0 ? 0.35 * fontSize + 0.72 * 0.75 * fontSize : r.shift < 0 ? 0.72 * 0.75 * fontSize - 0.35 * fontSize : 0.75 * fontSize) +
    (/[\u0300-\u036f]/.test(r.text) ? 0.45 * fontSize : 0)));
  // Rough width estimate (pt) of a label, for layout of legends and margins.
  FV.textWidth = (s, fontSize) => FV.texRuns(s).reduce((w, r) => w + r.text.replace(/[\u0300-\u036f]/g, "").length * (r.shift ? 0.72 : 1) * 0.55 * fontSize, 0);

  // ---------------------------------------------------------------------------------------------------------------
  // Markers

  function markerPath(m, x, y, s) { // s: marker size (pt), matplotlib-like
    const r = s / 2;
    switch (m) {
      case "s": return { tag: "rect", attrs: { x: x - r * 0.9, y: y - r * 0.9, width: 1.8 * r, height: 1.8 * r } };
      case "^": return { tag: "path", attrs: { d: `M${x},${y - r}L${x + r},${y + r * 0.8}L${x - r},${y + r * 0.8}Z` } };
      case "v": return { tag: "path", attrs: { d: `M${x},${y + r}L${x + r},${y - r * 0.8}L${x - r},${y - r * 0.8}Z` } };
      case "<": return { tag: "path", attrs: { d: `M${x - r},${y}L${x + r * 0.8},${y - r}L${x + r * 0.8},${y + r}Z` } };
      case ">": return { tag: "path", attrs: { d: `M${x + r},${y}L${x - r * 0.8},${y - r}L${x - r * 0.8},${y + r}Z` } };
      case "D": return { tag: "path", attrs: { d: `M${x},${y - r}L${x + r * 0.75},${y}L${x},${y + r}L${x - r * 0.75},${y}Z` } };
      case "x": return { tag: "path", stroke: true, attrs: { d: `M${x - r},${y - r}L${x + r},${y + r}M${x - r},${y + r}L${x + r},${y - r}` } };
      case "+": return { tag: "path", stroke: true, attrs: { d: `M${x - r},${y}L${x + r},${y}M${x},${y - r}L${x},${y + r}` } };
      case "p": {
        let d = "";
        for (let k = 0; k < 5; k++) {
          const a = -Math.PI / 2 + (2 * Math.PI * k) / 5;
          d += (k ? "L" : "M") + (x + r * Math.cos(a)).toFixed(2) + "," + (y + r * Math.sin(a)).toFixed(2);
        }
        return { tag: "path", attrs: { d: d + "Z" } };
      }
      default: return { tag: "circle", attrs: { cx: x, cy: y, r: r } };
    }
  }
  function markerSVG(m, x, y, s, color, filled) {
    const p = markerPath(m, x, y, s);
    const a = Object.entries(p.attrs).map(([k, v]) => k + '="' + (typeof v === "number" ? v.toFixed(2) : v) + '"').join(" ");
    const fill = p.stroke || !filled ? "none" : color;
    return "<" + p.tag + " " + a + ' fill="' + fill + '" stroke="' + color + '" stroke-width="0.6"/>';
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Layout

  // Panel rectangles in pt (SVG coordinates, y downwards): [{x0, y0, w, h}]
  FV.layout = function (fig) {
    const m = fig.margins;
    const W = fig.width_pt - m.left - m.right;
    const H = fig.height_pt - m.top - m.bottom - fig.gap_pt * (fig.panels.length - 1);
    const tot = fig.panels.reduce((s, p) => s + (p.ratio || 1), 0);
    let y = m.top;
    return fig.panels.map((p) => {
      const h = (H * (p.ratio || 1)) / tot;
      const r = { x0: m.left, y0: y, w: W, h: h };
      y += h + fig.gap_pt;
      return r;
    });
  };

  function mapper(ax, a, b) { // data -> pt along one axis, a..b the pt range
    if (ax.log) {
      const l0 = Math.log10(ax.min), l1 = Math.log10(ax.max);
      return (v) => a + ((Math.log10(v) - l0) / (l1 - l0)) * (b - a);
    }
    return (v) => a + ((v - ax.min) / (ax.max - ax.min)) * (b - a);
  }
  FV.mapper = mapper;

  // Render the figure to an SVG string. Returns {svg, hits: [{px, py, panel, info}]} with point positions in pt.
  FV.renderSVG = function (fig, opts) {
    opts = opts || {};
    const fs = fig.font.size;
    const rects = FV.layout(fig);
    const hits = [];
    let s = '<svg xmlns="http://www.w3.org/2000/svg" version="1.1" width="' + fig.width_pt + 'pt" height="' + fig.height_pt +
      'pt" viewBox="0 0 ' + fig.width_pt + " " + fig.height_pt + '" font-family="' + esc(fig.font.family) + '" font-size="' + fs + '">';
    s += '<rect x="0" y="0" width="' + fig.width_pt + '" height="' + fig.height_pt + '" fill="#ffffff"/>';
    fig.panels.forEach((p, k) => {
      const R = rects[k];
      const X = mapper(fig.xaxis, R.x0, R.x0 + R.w);
      const Y = mapper(p.yaxis, R.y0 + R.h, R.y0);
      const clip = "clip" + k + (opts.idSuffix || "");
      s += '<defs><clipPath id="' + clip + '"><rect x="' + R.x0 + '" y="' + R.y0 + '" width="' + R.w + '" height="' + R.h + '"/></clipPath></defs>';
      // reference lines (e.g. y=0)
      s += '<g clip-path="url(#' + clip + ')">';
      for (const hl of p.hlines || [])
        s += '<line x1="' + R.x0 + '" x2="' + (R.x0 + R.w) + '" y1="' + Y(hl.y).toFixed(2) + '" y2="' + Y(hl.y).toFixed(2) + '" stroke="' + hl.color + '" stroke-width="' + hl.lw + '" stroke-dasharray="' + (hl.dash || "") + '"/>';
      for (const vl of fig.vlines || [])
        s += '<line y1="' + R.y0 + '" y2="' + (R.y0 + R.h) + '" x1="' + X(vl.x).toFixed(2) + '" x2="' + X(vl.x).toFixed(2) + '" stroke="' + vl.color + '" stroke-width="' + vl.lw + '" stroke-dasharray="' + (vl.dash || "") + '"/>';
      for (const ser of p.series) {
        const pts = [];
        for (let i = 0; i < ser.x.length; i++) {
          const x = ser.x[i], y = ser.y[i];
          if (!Number.isFinite(x) || !Number.isFinite(y) || (fig.xaxis.log && x <= 0) || (p.yaxis.log && y <= 0)) continue;
          pts.push([X(x), Y(y), i]);
        }
        if (ser.lw > 0 && pts.length > 1)
          s += '<polyline fill="none" stroke="' + ser.color + '" stroke-width="' + ser.lw + '" stroke-linejoin="round" stroke-linecap="round"' +
            (ser.dash ? ' stroke-dasharray="' + ser.dash + '"' : "") + ' points="' + pts.map((q) => q[0].toFixed(2) + "," + q[1].toFixed(2)).join(" ") + '"/>';
        if (ser.marker && ser.ms > 0) for (const q of pts) s += markerSVG(ser.marker, q[0], q[1], ser.ms, ser.color, ser.filled !== false);
        if (opts.hits && ser.info) for (const q of pts) hits.push({ px: q[0], py: q[1], panel: k, info: ser.info[q[2]], series: ser });
      }
      s += "</g>";
      // frame and ticks
      s += '<rect x="' + R.x0 + '" y="' + R.y0 + '" width="' + R.w + '" height="' + R.h + '" fill="none" stroke="#000" stroke-width="0.6"/>';
      const tl = 3.0, tlm = 1.6;
      const xt = fig.xaxis.ticks.filter((t) => t >= Math.min(fig.xaxis.min, fig.xaxis.max) && t <= Math.max(fig.xaxis.min, fig.xaxis.max));
      for (const t of xt) {
        const x = X(t).toFixed(2);
        s += '<line x1="' + x + '" x2="' + x + '" y1="' + (R.y0 + R.h) + '" y2="' + (R.y0 + R.h - tl) + '" stroke="#000" stroke-width="0.6"/>';
        s += '<line x1="' + x + '" x2="' + x + '" y1="' + R.y0 + '" y2="' + (R.y0 + tl) + '" stroke="#000" stroke-width="0.6"/>';
      }
      for (const t of fig.xaxis.minor || []) {
        const x = X(t).toFixed(2);
        s += '<line x1="' + x + '" x2="' + x + '" y1="' + (R.y0 + R.h) + '" y2="' + (R.y0 + R.h - tlm) + '" stroke="#000" stroke-width="0.5"/>';
      }
      if (k === fig.panels.length - 1) {
        xt.forEach((t, i) => {
          s += '<text x="' + X(t).toFixed(2) + '" y="' + (R.y0 + R.h + tl + fs).toFixed(2) + '" text-anchor="middle">' + texSVG(fig.xaxis.ticklabels[fig.xaxis.ticks.indexOf(t)], fs) + "</text>";
        });
        s += '<text x="' + (R.x0 + R.w / 2).toFixed(2) + '" y="' + (R.y0 + R.h + tl + 2.2 * fs + 2).toFixed(2) + '" text-anchor="middle">' + texSVG(fig.xaxis.label, fs) + "</text>";
      }
      const yt = p.yaxis.ticks.filter((t) => t >= Math.min(p.yaxis.min, p.yaxis.max) && t <= Math.max(p.yaxis.min, p.yaxis.max));
      for (const t of yt) {
        const y = Y(t).toFixed(2);
        s += '<line y1="' + y + '" y2="' + y + '" x1="' + R.x0 + '" x2="' + (R.x0 + tl) + '" stroke="#000" stroke-width="0.6"/>';
        s += '<line y1="' + y + '" y2="' + y + '" x1="' + (R.x0 + R.w) + '" x2="' + (R.x0 + R.w - tl) + '" stroke="#000" stroke-width="0.6"/>';
        s += '<text x="' + (R.x0 - tl - 1).toFixed(2) + '" y="' + (Y(t) + 0.35 * fs).toFixed(2) + '" text-anchor="end">' + texSVG(p.yaxis.ticklabels[p.yaxis.ticks.indexOf(t)], fs) + "</text>";
      }
      for (const t of p.yaxis.minor || []) {
        const y = Y(t).toFixed(2);
        s += '<line y1="' + y + '" y2="' + y + '" x1="' + R.x0 + '" x2="' + (R.x0 + tlm) + '" stroke="#000" stroke-width="0.5"/>';
      }
      const ylx = R.x0 - (p.yaxis.labelpad || 30);
      s += '<text transform="translate(' + ylx.toFixed(2) + "," + (R.y0 + R.h / 2).toFixed(2) + ') rotate(-90)" text-anchor="middle">' + texSVG(p.yaxis.label, fs) + "</text>";
      // text annotations (axes-fraction or data coordinates)
      for (const t of p.texts || []) {
        // coords: "data" (x, y in data), "ydata" (x in axes fraction, y in data), "xdata" (x in data, y in axes
        // fraction), "axes" (both in axes fraction)
        const tx = t.coords === "data" || t.coords === "xdata" ? X(t.x) : R.x0 + t.x * R.w;
        const ty = t.coords === "data" || t.coords === "ydata" ? Y(t.y) : R.y0 + (1 - t.y) * R.h;
        const fsz = t.size || fs;
        s += '<text x="' + tx.toFixed(2) + '" y="' + (ty + 0.35 * fsz).toFixed(2) + '" font-size="' + fsz + '" fill="' + (t.color || "#000") + '" text-anchor="' + ({ left: "start", right: "end", center: "middle" }[t.ha || "left"]) + '"' +
          (t.halo ? ' stroke="#ffffff" stroke-width="2.5" stroke-linejoin="round" paint-order="stroke"' : "") + ">" + texSVG(t.text, fsz) + "</text>";
      }
      // legend
      if (p.legend && p.legend.entries.length && p.legend.loc !== "none") s += legendSVG(p.legend, R, fs);
    });
    s += "</svg>";
    return { svg: s, hits: hits, rects: rects };
  };

  // Size (pt) of a legend box: {W, H, rows, colw, rowh}.
  FV.legendSize = function (lg, fs) {
    const lfs = lg.fontsize || fs;
    const rowh = lfs * 1.25, handle = 14, pad = 3;
    const ncol = lg.ncol || 1;
    const rows = Math.ceil(lg.entries.length / ncol);
    const colw = Math.max(...lg.entries.map((e) => FV.textWidth(e.label, lfs))) + handle + 4;
    return { W: ncol * colw + 2 * pad, H: rows * rowh + 2 * pad, rows: rows, colw: colw, rowh: rowh };
  };
  // Space (pt) right of the axes taken by legends placed "outside right".
  FV.outsideLegendWidth = function (panels, fs) {
    let w = 0;
    for (const p of panels) if (p.legend && p.legend.loc === "outside right" && p.legend.entries.length) w = Math.max(w, FV.legendSize(p.legend, fs).W + 8);
    return w;
  };

  function legendSVG(lg, R, fs) {
    const lfs = lg.fontsize || fs;
    const handle = 14, pad = 3;
    const { W, H, rows, colw, rowh } = FV.legendSize(lg, fs);
    const loc = lg.loc || "upper right";
    const x0 = loc.indexOf("left") >= 0 ? R.x0 + 4 : loc === "outside right" ? R.x0 + R.w + 4 : R.x0 + R.w - W - 4;
    const y0 = loc.indexOf("lower") >= 0 ? R.y0 + R.h - H - 4 : R.y0 + 4;
    let s = '<g font-size="' + lfs + '"><rect x="' + x0.toFixed(2) + '" y="' + y0.toFixed(2) + '" width="' + W.toFixed(2) + '" height="' + H.toFixed(2) +
      '" fill="#ffffff" fill-opacity="0.85" stroke="#cccccc" stroke-width="0.5"/>';
    lg.entries.forEach((e, i) => {
      const c = Math.floor(i / rows), r = i % rows;
      const x = x0 + pad + c * colw, y = y0 + pad + (r + 0.5) * rowh;
      if (e.lw > 0) s += '<line x1="' + x + '" x2="' + (x + handle) + '" y1="' + y.toFixed(2) + '" y2="' + y.toFixed(2) + '" stroke="' + e.color + '" stroke-width="' + Math.max(e.lw, 1) + '"' + (e.dash ? ' stroke-dasharray="' + e.dash + '"' : "") + "/>";
      if (e.marker) s += markerSVG(e.marker, x + handle / 2, y, e.ms || 4, e.color, e.filled !== false);
      s += '<text x="' + (x + handle + 3).toFixed(2) + '" y="' + (y + 0.35 * lfs).toFixed(2) + '">' + texSVG(e.label, lfs) + "</text>";
    });
    return s + "</g>";
  }
})(FV);
