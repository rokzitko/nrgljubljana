// Analysis of NRG flows (needs flow.json for the Wilson-chain coefficients):
//  - Fermi-liquid quasiparticle fit: renormalized parameters eps~, Delta~, U~ (Hewson, Oguri, Meyer, Eur. Phys. J. B
//    40, 177 (2004)), phase shift, Wilson ratio, Kondo temperature;
//  - identification of fixed points by comparison of the low-lying spectrum with free-chain spectra with a boundary
//    phase shift, combined with decoupled impurity multiplets, and detection of stationary non-Fermi-liquid spectra.
// Energies of the chain are in units of bandrescale, as the chain tables of flow.json.
"use strict";
var FV = (typeof FV !== "undefined") ? FV : (typeof require !== "undefined" ? require("./td.js") : {});
if (typeof module !== "undefined") module.exports = FV;

(function (FV) {
  const RHO0 = 0.5; // density of states of the flat band at the Fermi level, in units of 1/bandrescale
  FV.WILSON_W = 0.4128; // Wilson number: chi_imp(0) = (g mu_B)^2 w / (4 T_K)
  // Records whose quasiparticle fit has a larger condition number are drawn with open symbols: relative errors of the
  // level energies (NRG truncation, typically 1e-9 to 1e-7) are amplified by this factor.
  FV.QP_COND_MAX = 1e4;

  // ---------------------------------------------------------------------------------------------------------------
  // Wilson chain: first-site Green's function, eigenvalues, single-particle levels

  // Chain table t (index in the chain tables: channel, then spin block) as real arrays, or null.
  FV.chainOf = function (run, t) {
    const c = run.header && run.header.chain;
    if (!c || !c.xi || !c.xi[t || 0]) return null;
    const re = (v) => (Array.isArray(v) ? (Math.abs(v[1]) > 1e-14 * (Math.abs(v[0]) + 1e-300) ? NaN : v[0]) : Number(v));
    const xi = c.xi[t || 0].map(re);
    const zeta = c.zeta && c.zeta[t || 0] ? c.zeta[t || 0].map(re) : xi.map(() => 0);
    if (xi.some(Number.isNaN) || zeta.some(Number.isNaN)) return null;
    return { xi: xi, zeta: zeta };
  };

  // g00(w) of the chain sites 0..M (continued fraction) and its derivative.
  FV.chainG = function (ch, M, w) {
    let a = w - ch.zeta[M], da = 1;
    for (let n = M - 1; n >= 0; n--) {
      const t = ch.xi[n] * ch.xi[n];
      const na = w - ch.zeta[n] - t / a;
      da = 1 + (t * da) / (a * a);
      a = na;
    }
    return { g: 1 / a, dg: -da / (a * a) };
  };

  // Number of eigenvalues of the chain 0..M below x (Sturm sequence).
  function sturm(ch, M, x) {
    let q = ch.zeta[0] - x, c = q < 0 ? 1 : 0;
    for (let n = 1; n <= M; n++) {
      q = ch.zeta[n] - x - (ch.xi[n - 1] * ch.xi[n - 1]) / (q === 0 ? 1e-300 : q);
      if (q < 0) c++;
    }
    return c;
  }
  function bisect(f, lo, hi, increasing) { // root of a monotonic f in (lo, hi)
    for (let i = 0; i < 300; i++) {
      const m = 0.5 * (lo + hi);
      if (m <= lo || m >= hi || hi - lo <= 1e-15 * Math.max(Math.abs(lo), Math.abs(hi))) return m;
      if ((f(m) < 0) === increasing) lo = m; else hi = m;
    }
    return 0.5 * (lo + hi);
  }
  // Eigenvalues of the chain 0..M in [-W, W] and the nearest one outside on each side, ascending;
  // {poles, below: true if the lowest eigenvalue is included, above: likewise for the highest}.
  FV.chainPoles = function (ch, M, W) {
    let B = 0;
    for (let n = 0; n <= M; n++) B = Math.max(B, Math.abs(ch.zeta[n]) + 2 * (n < M ? Math.abs(ch.xi[n]) : 0) + 2 * (n > 0 ? Math.abs(ch.xi[n - 1]) : 0));
    B = B * 1.01 + 1e-300;
    const k0 = Math.max(0, sturm(ch, M, -W) - 1), k1 = Math.min(M, sturm(ch, M, W));
    const poles = [];
    for (let k = k0; k <= k1; k++) poles.push(bisect((x) => sturm(ch, M, x) - (k + 0.5), -B, B, true));
    return { poles: poles, below: k0 === 0, above: k1 === M, bound: B };
  };

  // Single-particle levels with |w| <= W of the chain 0..M with a boundary condition at site 0: the roots of
  // F(w) = w - eps - V2 g00(w) (resonant level eps coupled with V2 = V^2), or for V2 = Infinity of g00(w) = c with
  // c = -eps/V2 (boundary phase shift: c = -pi rho0 cot(delta)). Returns the levels, ascending.
  FV.chainLevels = function (ch, M, W, eps, V2, P) {
    P = P || FV.chainPoles(ch, M, W);
    const p = P.poles, out = [];
    const inf = !Number.isFinite(V2);
    if (inf && !Number.isFinite(eps)) return p.filter((x) => Math.abs(x) <= W); // delta = 0: the chain itself
    const c = inf ? eps : 0; // for V2 = Infinity eps carries c
    const f = inf ? (w) => FV.chainG(ch, M, w).g - c : (w) => w - eps - V2 * FV.chainG(ch, M, w).g;
    const incr = !inf; // F increases between poles, g decreases
    for (let k = 0; k + 1 < p.length; k++) {
      if (p[k + 1] < -W || p[k] > W) continue;
      out.push(bisect(f, p[k], p[k + 1], incr));
    }
    // outer intervals
    const big = P.bound + (inf ? 0 : Math.abs(eps) + Math.abs(V2) * 10) + W;
    if (P.below && p[0] > -W) {
      // |g00(w)| <= 1/dist(w, poles): a root of g00 = c lies within 1/|c| of the outermost pole
      if (!inf) out.unshift(bisect(f, -big * 4, p[0], true));
      else if (c < 0) out.unshift(bisect(f, p[0] - 2 / Math.abs(c), p[0], false));
    }
    if (P.above && p[p.length - 1] < W) {
      if (!inf) out.push(bisect(f, p[p.length - 1], big * 4, true));
      else if (c > 0) out.push(bisect(f, p[p.length - 1], p[p.length - 1] + 2 / Math.abs(c), false));
    }
    return out.filter((x) => Math.abs(x) <= W);
  };

  // ---------------------------------------------------------------------------------------------------------------
  // Quantum numbers

  // Supported symmetry types: sector of a level for the comparisons and the single-particle excitations.
  // key(I) -> [Q, spin], spin as SS = 2S+1 (QS), SSZ = 2Sz (QSZ), or absent (SL).
  const KIND = { QS: "su2", QSZ: "sz", SL: "spinless" };
  // Entanglement spectra (quantity "entanglement" in flow.json) are not many-particle energies: no level analysis.
  FV.analysisKind = (run) => (run.entanglement ? null : KIND[run.symtype] || null);

  function lowest(rec, test) {
    let e = Infinity;
    for (const l of rec.levels) if (l.E < e && test(l.I)) e = l.E;
    return e;
  }
  function groundLevel(rec) {
    let g = null;
    for (const l of rec.levels) if (!g || l.E < g.E) g = l;
    return g;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Fermi-liquid quasiparticle fit

  // Renormalized parameters for every record: [{N, parity, valid, Ep, Eh, Epp, Ehh, eps, Delta, U, Uh, ...}].
  // E* in units of omega_N; eps, Delta, U in the units of the model parameters (bandrescale applied).
  FV.qpFit = function (run) {
    if (run._qp) return run._qp;
    const kind = FV.analysisKind(run);
    const warnings = [];
    const res = { rows: [], warnings: warnings, kind: kind };
    run._qp = res;
    if (!kind) { warnings.push("The Fermi-liquid analysis supports QS, QSZ and SL runs."); return res; }
    if (run.source !== "flow") { warnings.push("The Fermi-liquid analysis needs flow.json (Wilson-chain coefficients)."); return res; }
    const ntab = run.header.chain.xi.length;
    const chUp = FV.chainOf(run, 0), chDn = FV.chainOf(run, ntab > 1 && kind === "sz" ? 1 : 0);
    if (!chUp || !chDn) { warnings.push("Complex or missing Wilson-chain coefficients: no Fermi-liquid analysis."); return res; }
    if ((run.meta.channels || 1) !== 1) { warnings.push("The Fermi-liquid analysis supports one channel."); return res; }
    const band = ((run.param && run.param.param) || {}).band;
    if (band && band !== "flat") warnings.push("Delta~ assumes the flat band, rho0 = 1/(2 bandrescale); band=" + band + ".");
    const br = run.meta.bandrescale || 1;
    const P = (run.param && run.param.param) || {}, X = (run.param && run.param.extra) || {};
    const Gamma = Number(X.Gamma !== undefined ? X.Gamma : P.Gamma);
    for (const rec of run.records) {
      const N = rec.N, row = { N: N, parity: ((N % 2) + 2) % 2, valid: false };
      res.rows.push(row);
      if (N < 1 || N >= chUp.zeta.length) continue;
      const g = groundLevel(rec);
      if (!g) continue;
      const Q0 = g.I[0];
      const s = (l) => l.I[1];
      // ground state must be a nondegenerate singlet of the spin and of the charge
      if (kind === "su2" && s(g) !== 1) continue;
      if (kind === "sz" && s(g) !== 0) continue;
      const deg = rec.levels.filter((l) => l.E < 1e-9 && l !== g);
      if (deg.length) continue;
      const wb = rec.omega / br; // omega_N in units of bandrescale
      const sec = (dq, sp) => lowest(rec, (I) => I[0] === Q0 + dq && (sp === undefined || I[1] === sp));
      let spins;
      if (kind === "su2") spins = [{ Ep: sec(1, 2), Eh: sec(-1, 2), ch: chUp }];
      else if (kind === "sz") spins = [{ Ep: sec(1, 1), Eh: sec(-1, -1), ch: chUp }, { Ep: sec(1, -1), Eh: sec(-1, 1), ch: chDn }];
      else spins = [{ Ep: sec(1), Eh: sec(-1), ch: chUp }];
      const fits = [];
      let ok = true;
      for (const sp of spins) {
        if (!Number.isFinite(sp.Ep) || !Number.isFinite(sp.Eh)) { ok = false; break; }
        const ep = sp.Ep * wb, eh = sp.Eh * wb;
        const gp = FV.chainG(sp.ch, N, ep), gh = FV.chainG(sp.ch, N, -eh);
        const V2 = (ep + eh) / (gp.g - gh.g);
        const eps = ep - V2 * gp.g;
        if (!(V2 > 0)) { ok = false; break; }
        // consistency: E_p and -E_h must be the lowest particle and hole levels of the quasiparticle model
        const lv = FV.chainLevels(sp.ch, N, 1.5 * Math.max(ep, eh), eps, V2);
        const lp = lv.filter((x) => x > 0), lh = lv.filter((x) => x < 0);
        const consistent = lp.length && lh.length && Math.abs(lp[0] - ep) <= 1e-6 * ep && Math.abs(lh[lh.length - 1] + eh) <= 1e-6 * eh;
        const zp = 1 / (1 - V2 * gp.dg), zh = 1 / (1 - V2 * gh.dg); // weights of the impurity level in the p and h states
        // condition number: |d ln V2/d ln E_p| + |d ln V2/d ln E_h|. It grows as Delta~/omega_N deep in the Fermi-liquid
        // regime, where E_p and E_h approach their fixed-point values and the fit amplifies the errors of the energies.
        const den = gp.g - gh.g;
        const cond = Math.abs(ep * (1 / (ep + eh) - gp.dg / den)) + Math.abs(eh * (1 / (ep + eh) - gh.dg / den));
        fits.push({ Ep: sp.Ep, Eh: sp.Eh, eps: eps * br, V2: V2, Delta: Math.PI * RHO0 * V2 * br, zp: zp, zh: zh, consistent: !!consistent, cond: cond,
                    delta: Math.PI / 2 - Math.atan2(eps, Math.PI * RHO0 * V2) });
      }
      if (!ok) continue;
      Object.assign(row, { valid: true, consistent: fits.every((f) => f.consistent), Ep: fits[0].Ep, Eh: fits[0].Eh,
                           cond: Math.max(...fits.map((f) => f.cond)) });
      row.illcond = row.cond > FV.QP_COND_MAX;
      if (kind === "sz") {
        const [u, d] = fits;
        Object.assign(row, { eps_up: u.eps, eps_dn: d.eps, Delta_up: u.Delta, Delta_dn: d.Delta, delta_up: u.delta / Math.PI, delta_dn: d.delta / Math.PI,
                             eps: (u.eps + d.eps) / 2, Delta: (u.Delta + d.Delta) / 2, delta: (u.delta + d.delta) / (2 * Math.PI),
                             m: (u.delta - d.delta) / (2 * Math.PI), n: (u.delta + d.delta) / Math.PI });
        const Epp = sec(2, 0), Ehh = sec(-2, 0);
        if (Number.isFinite(Epp)) row.U = (((Epp - u.Ep - d.Ep) * wb) / (u.zp * d.zp)) * br;
        if (Number.isFinite(Ehh)) row.Uh = (((Ehh - u.Eh - d.Eh) * wb) / (u.zh * d.zh)) * br;
        row.Epp = Epp;
      } else {
        const f = fits[0];
        Object.assign(row, { eps: f.eps, Delta: f.Delta, delta: f.delta / Math.PI, V2: f.V2 * br });
        row.rho = f.Delta / (Math.PI * (f.eps * f.eps + f.Delta * f.Delta)); // quasiparticle DOS per spin at the Fermi level
        row.n = (kind === "su2" ? 2 : 1) * row.delta; // Friedel sum rule
        if (kind === "su2") {
          const Epp = sec(2, 1), Ehh = sec(-2, 1);
          if (Number.isFinite(Epp)) row.U = (((Epp - 2 * f.Ep) * wb) / (f.zp * f.zp)) * br;
          if (Number.isFinite(Ehh)) row.Uh = (((Ehh - 2 * f.Eh) * wb) / (f.zh * f.zh)) * br;
          row.Epp = Epp;
          if (Number.isFinite(row.U)) {
            row.u = row.U / (Math.PI * f.Delta);
            row.R = 1 + row.U * row.rho; // Wilson ratio
            row.chi = (row.rho * (1 + row.U * row.rho)) / 2; // chi_imp(0)/(g mu_B)^2 with k_B = 1
            row.TK = FV.WILSON_W / (4 * row.chi); // Wilson's Kondo temperature
          }
        }
        if (Number.isFinite(Gamma) && Gamma > 0) row.z = f.Delta / Gamma;
      }
    }
    return res;
  };

  // Analysis settings of the view. qp: panels of the quasiparticle fit (panels: null for defaults); parity: "auto",
  // 0 (even) or 1 (odd) records for the fit; Nmin, Nmax: range for the plateau (null: automatic); fp: label the fixed
  // points on the flow panel.
  FV.defaultAnalysis = function () {
    return { qp: false, panels: null, parity: "auto", Nmin: null, Nmax: null, ratio: 0.5, fp: false, Ecut: 2.5 };
  };
  FV.defaultQpPanels = function (kind) {
    const p = (expr, log) => ({ expr: expr, label: null, log: !!log, min: null, max: null });
    if (kind === "sz") return [p("delta_up"), p("delta_dn"), p("Delta", true)];
    if (kind === "spinless") return [p("delta"), p("Delta", true)];
    return [p("delta"), p("Delta", true), p("u")];
  };

  // Variables of the quasiparticle fit available in panel expressions, with TeX labels.
  FV.QP_VARS = {
    delta: { tex: "\\delta/\\pi", name: "phase shift / pi" },
    eps: { tex: "\\tilde\\epsilon_d", name: "renormalized level" },
    Delta: { tex: "\\tilde\\Delta", name: "renormalized hybridization" },
    U: { tex: "\\tilde U", name: "renormalized interaction (from E_pp)" },
    Uh: { tex: "\\tilde U_h", name: "renormalized interaction (from E_hh)" },
    u: { tex: "\\tilde U/\\pi\\tilde\\Delta", name: "U~/(pi Delta~)" },
    R: { tex: "R", name: "Wilson ratio 1 + U~ rho~(0)" },
    z: { tex: "z=\\tilde\\Delta/\\Gamma", name: "quasiparticle weight" },
    n: { tex: "n_{\\mathrm{Friedel}}", name: "occupancy from the Friedel sum rule" },
    TK: { tex: "T_K", name: "Kondo temperature (Wilson)" },
    chi: { tex: "\\chi_{\\mathrm{imp}}/(g\\mu_B)^2", name: "impurity susceptibility at T=0" },
    rho: { tex: "\\tilde\\rho(0)", name: "quasiparticle density of states per spin" },
    Ep: { tex: "E_p/\\omega_N", name: "lowest particle excitation" },
    cond: { tex: "\\kappa", name: "condition number of the fit" },
    Eh: { tex: "E_h/\\omega_N", name: "lowest hole excitation" },
    m: { tex: "(\\delta_\\uparrow-\\delta_\\downarrow)/2\\pi", name: "magnetization (QSZ)" },
    delta_up: { tex: "\\delta_\\uparrow/\\pi", name: "phase shift spin up / pi (QSZ)" },
    delta_dn: { tex: "\\delta_\\downarrow/\\pi", name: "phase shift spin down / pi (QSZ)" },
    eps_up: { tex: "\\tilde\\epsilon_{d\\uparrow}", name: "(QSZ)" },
    eps_dn: { tex: "\\tilde\\epsilon_{d\\downarrow}", name: "(QSZ)" },
    Delta_up: { tex: "\\tilde\\Delta_\\uparrow", name: "(QSZ)" },
    Delta_dn: { tex: "\\tilde\\Delta_\\downarrow", name: "(QSZ)" },
  };
  FV.compileQpExpr = function (expr) {
    const ids = Object.keys(FV.QP_VARS);
    // eslint-disable-next-line no-new-func
    const f = new Function(...ids, "pi", "return (" + expr + ");");
    return (row) => f(...ids.map((k) => (row[k] === undefined ? NaN : row[k])), Math.PI);
  };
  FV.qpLabel = function (expr) {
    const e = expr.replace(/\s+/g, "");
    return "$" + (FV.QP_VARS[e] ? FV.QP_VARS[e].tex : "\\mathrm{" + e.replace(/[{}\\$]/g, "") + "}") + "$";
  };

  // Plateau of a series [{N, v}] (one parity): the window of `len` consecutive points with the smallest relative
  // spread, restricted to N in [Nmin, Nmax]; ties go to the larger N. {value, spread, Nmin, Nmax} or null.
  FV.plateau = function (pts, opts) {
    opts = opts || {};
    const len = opts.len || 5;
    const p = pts.filter((q) => Number.isFinite(q.v) && (opts.Nmin === null || opts.Nmin === undefined || q.N >= opts.Nmin) &&
                                (opts.Nmax === null || opts.Nmax === undefined || q.N <= opts.Nmax));
    if (!p.length) return null;
    const L = Math.min(len, p.length);
    let best = null;
    for (let i = 0; i + L <= p.length; i++) {
      const w = p.slice(i, i + L).map((q) => q.v);
      const mean = w.reduce((s, x) => s + x, 0) / L;
      const spread = (Math.max(...w) - Math.min(...w)) / (Math.abs(mean) || 1e-300);
      if (!best || spread <= best.spread) best = { value: mean, spread: spread, Nmin: p[i].N, Nmax: p[i + L - 1].N, values: w };
    }
    return best;
  };

  // Parity of the Fermi-liquid fit: the one with more valid records in the second half of the run.
  FV.qpParity = function (qp) {
    const rows = qp.rows;
    const half = rows.slice(Math.floor(rows.length / 2));
    const cnt = [0, 1].map((par) => half.filter((r) => r.parity === par && r.valid && r.consistent).length);
    return cnt[1] > cnt[0] ? 1 : 0;
  };

  // Summary of the renormalized parameters: plateau values of the main quantities for the given parity.
  FV.qpSummary = function (run, opts) {
    opts = opts || {};
    const qp = FV.qpFit(run);
    if (!qp.rows.some((r) => r.valid)) return { qp: qp, values: {}, parity: null };
    const parity = opts.parity === 0 || opts.parity === 1 ? opts.parity : FV.qpParity(qp);
    const rows = qp.rows.filter((r) => r.parity === parity && r.valid && r.consistent);
    // the window is fixed by Delta (the most robust quantity); the other quantities are averaged over it
    const pd = FV.plateau(rows.map((r) => ({ N: r.N, v: r.Delta })), opts);
    const values = {};
    if (pd) {
      const win = rows.filter((r) => r.N >= pd.Nmin && r.N <= pd.Nmax);
      for (const k of Object.keys(FV.QP_VARS)) {
        const v = win.map((r) => r[k]).filter(Number.isFinite);
        if (v.length !== win.length || !v.length) continue;
        const mean = v.reduce((s, x) => s + x, 0) / v.length;
        values[k] = { value: mean, spread: Math.max(...v) - Math.min(...v) };
      }
    }
    return { qp: qp, parity: parity, window: pd ? [pd.Nmin, pd.Nmax] : null, values: values };
  };

  // ---------------------------------------------------------------------------------------------------------------
  // Fixed-point spectra

  // Many-particle excitations (E <= Emax, units of omega_N) from single-particle levels e (units of omega_N; the
  // ground state fills the levels e < 0): [{E, q}] with q the charge relative to the ground state.
  function excitations(levels, Emax) {
    const items = levels.map((e) => (e >= -1e-9 ? { E: Math.max(e, 0), q: 1 } : { E: -e, q: -1 })).filter((x) => x.E <= Emax).sort((a, b) => a.E - b.E);
    const out = [];
    (function rec(i, E, q) {
      out.push({ E: E, q: q });
      for (let j = i; j < items.length; j++) {
        if (E + items[j].E > Emax + 1e-9) break;
        rec(j + 1, E + items[j].E, q + items[j].q);
      }
    })(0, 0, 0);
    return out;
  }

  // Spectrum of a fixed point: bath levels (per spin) and a decoupled impurity multiplet. Returns [{E, I}] with I the
  // stored quantum numbers relative to the ground state: [Q, SS] multiplets (su2), [Q, SSZ] states (sz), [Q] (spinless).
  FV.fixedPointSpectrum = function (kind, levUp, levDn, imp, Emax) {
    const out = [];
    if (kind === "spinless") {
      for (const x of excitations(levUp, Emax)) for (const m of imp) out.push({ E: x.E, I: [x.q + m.dq] });
      return out;
    }
    const up = excitations(levUp, Emax), dn = excitations(levDn, Emax);
    const states = [];
    for (const a of up) for (const b of dn) if (a.E + b.E <= Emax + 1e-9) states.push({ E: a.E + b.E, Q: a.q + b.q, s: a.q - b.q });
    if (kind === "sz") {
      for (const x of states) for (const m of imp) out.push({ E: x.E, I: [x.Q + m.dq, x.s + m.s] });
      return out;
    }
    // su2: multiplets from the S_z counting, by charge and energy (within 1e-7)
    states.sort((a, b) => a.Q - b.Q || a.E - b.E);
    for (let i = 0; i < states.length;) {
      let j = i;
      while (j < states.length && states[j].Q === states[i].Q && states[j].E - states[i].E < 1e-7) j++;
      const cnt = new Map();
      for (let k = i; k < j; k++) cnt.set(states[k].s, (cnt.get(states[k].s) || 0) + 1);
      for (const [s2, n] of cnt) {
        if (s2 < 0) continue;
        const mult = n - (cnt.get(s2 + 2) || 0);
        for (let k = 0; k < mult; k++)
          for (const m of imp) // couple bath spin s2/2 with impurity spin (m.SS-1)/2
            for (let S2 = Math.abs(s2 - (m.SS - 1)); S2 <= s2 + m.SS - 1; S2 += 2) out.push({ E: states[i].E, I: [states[i].Q + m.dq, S2 + 1] });
      }
      i = j;
    }
    return out;
  };

  // Impurity multiplets of the candidate fixed points (dq: charge, SS = 2S+1 or s = 2Sz).
  FV.FP_CANDIDATES = {
    su2: [
      { id: "FL", name: "Fermi liquid", imp: [{ dq: 0, SS: 1 }] },
      { id: "LM", name: "local moment S=1/2", imp: [{ dq: 0, SS: 2 }] },
      { id: "LM1", name: "local moment S=1", imp: [{ dq: 0, SS: 3 }] },
      { id: "FO", name: "free orbital", imp: [{ dq: 0, SS: 2 }, { dq: 1, SS: 1 }, { dq: -1, SS: 1 }] },
      { id: "VF+", name: "valence fluctuation (empty/singly occupied)", imp: [{ dq: 0, SS: 2 }, { dq: -1, SS: 1 }] },
      { id: "VF-", name: "valence fluctuation (singly/doubly occupied)", imp: [{ dq: 0, SS: 2 }, { dq: 1, SS: 1 }] },
    ],
    sz: [
      { id: "FL", name: "Fermi liquid", imp: [{ dq: 0, s: 0 }] },
      { id: "LM", name: "local moment S=1/2", imp: [{ dq: 0, s: 1 }, { dq: 0, s: -1 }] },
      { id: "FO", name: "free orbital", imp: [{ dq: 0, s: 1 }, { dq: 0, s: -1 }, { dq: 1, s: 0 }, { dq: -1, s: 0 }] },
    ],
    spinless: [
      { id: "FL", name: "Fermi liquid", imp: [{ dq: 0 }] },
      { id: "FO", name: "free level", imp: [{ dq: 0 }, { dq: 1 }] },
    ],
  };

  // Distance between two spectra ([{E, I}], E in units of omega_N): the k-th levels of each sector are paired,
  // energies above Ecut (and missing partners) count as Ecut; rms over the pairs with a level below Ecut.
  // shift: added to the quantum numbers of b (number: to the charge; array: elementwise).
  FV.spectrumDistance = function (a, b, Ecut, shift) {
    const sh = Array.isArray(shift) ? shift : [shift || 0];
    const group = (s, add) => {
      const m = new Map();
      for (const l of s) {
        if (l.E > Ecut + 1e-9) continue;
        const I = l.I.slice();
        if (add) for (let i = 0; i < sh.length; i++) I[i] += sh[i];
        const k = I.join(",");
        if (!m.has(k)) m.set(k, []);
        m.get(k).push(l.E);
      }
      for (const v of m.values()) v.sort((x, y) => x - y);
      return m;
    };
    const A = group(a, false), B = group(b, true);
    let s = 0, n = 0;
    for (const k of new Set([...A.keys(), ...B.keys()])) {
      const x = A.get(k) || [], y = B.get(k) || [];
      for (let i = 0; i < Math.max(x.length, y.length); i++) {
        const u = Math.min(i < x.length ? x[i] : Ecut, Ecut), v = Math.min(i < y.length ? y[i] : Ecut, Ecut);
        if (u >= Ecut && v >= Ecut) continue;
        s += (u - v) * (u - v);
        n++;
      }
    }
    return n ? Math.sqrt(s / n) : Infinity;
  };

  const recSpectrum = (rec) => rec.levels.map((l) => ({ E: l.E, I: l.I }));

  // Best match of the record's spectrum with one candidate, minimizing over the bath phase shift(s) and the charge
  // offset. levelsFor(deltaUp, deltaDn) -> {up, dn} single-particle levels in units of omega_N.
  function fitCandidate(kind, cand, nrg, G, levelsFor, Ecut, spinDep) {
    let bestShift = null;
    const cost = (du, dd) => {
      const lv = levelsFor(du, dd);
      const fp = FV.fixedPointSpectrum(kind, lv.up, lv.dn, cand.imp, Ecut + 0.5);
      // offsets of the quantum numbers (electrons bound at the impurity; the phase shifts are defined mod pi): those
      // that map a ground-state sector of the fixed point onto that of the NRG spectrum; the smallest spin offset wins
      // ties
      const emin = Math.min(...fp.map((l) => l.E));
      const shifts = [];
      for (const l of fp) if (l.E < emin + 1e-6) {
        const sh = kind === "sz" ? [G.I[0] - l.I[0], G.I[1] - l.I[1]] : [G.I[0] - l.I[0]];
        if (!shifts.some((x) => x.join() === sh.join())) shifts.push(sh);
      }
      shifts.sort((x, y) => Math.abs(x[1] || 0) - Math.abs(y[1] || 0));
      let best = Infinity;
      for (const sh of shifts) {
        const c = FV.spectrumDistance(nrg, fp, Ecut, sh);
        if (c < best - 1e-12) { best = c; bestShift = sh[1] || 0; }
      }
      return best;
    };
    const grid = 24;
    let best = { cost: Infinity };
    if (!spinDep) {
      for (let i = 0; i < grid; i++) {
        const d = (Math.PI * i) / grid, c = cost(d, d);
        if (c < best.cost) best = { cost: c, du: d, dd: d };
      }
      // golden-section refinement
      let lo = best.du - Math.PI / grid, hi = best.du + Math.PI / grid;
      const g = (Math.sqrt(5) - 1) / 2;
      let x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo), f1 = cost(x1, x1), f2 = cost(x2, x2);
      for (let it = 0; it < 18; it++) {
        if (f1 < f2) { hi = x2; x2 = x1; f2 = f1; x1 = hi - g * (hi - lo); f1 = cost(x1, x1); }
        else { lo = x1; x1 = x2; f1 = f2; x2 = lo + g * (hi - lo); f2 = cost(x2, x2); }
      }
      const xm = f1 < f2 ? x1 : x2, fm = Math.min(f1, f2);
      if (fm < best.cost) best = { cost: fm, du: xm, dd: xm };
    } else {
      const g2 = 12;
      for (let i = 0; i < g2; i++) for (let j = 0; j < g2; j++) {
        const c = cost((Math.PI * i) / g2, (Math.PI * j) / g2);
        if (c < best.cost) best = { cost: c, du: (Math.PI * i) / g2, dd: (Math.PI * j) / g2 };
      }
      let step = Math.PI / g2 / 2;
      for (let it = 0; it < 14; it++, step /= 2)
        for (const [a, b] of [[step, 0], [-step, 0], [0, step], [0, -step]]) {
          const c = cost(best.du + a, best.dd + b);
          if (c < best.cost) best = { cost: c, du: best.du + a, dd: best.dd + b };
        }
    }
    const norm = (d) => ((d % Math.PI) + Math.PI) % Math.PI;
    cost(best.du, best.dd); // sets bestShift
    return { id: cand.id, name: cand.name, cost: best.cost, delta_up: norm(best.du) / Math.PI, delta_dn: norm(best.dd) / Math.PI,
             spinShift: bestShift || 0 };
  }

  // Identification of the fixed point of every record (cached on the run). opts: Ecut (2.5): levels compared, in
  // units of omega_N; tol (0.05): rms deviation for a match; loose (0.25): rms deviation for an approximate match of
  // a stationary spectrum (marginal flows, e.g. the local-moment regime of the Kondo model) that is also at least
  // twice closer than the next candidate; stattol (0.05): rms change from N-2 for a stationary spectrum. A stationary
  // spectrum (rms change below nflstat, 0.02) farther than nfl (0.35) from every candidate is reported as NFL.
  // Returns {rows: [{N, parity, label, best, candidates, stationary}], segments, warnings}.
  FV.identifyFixedPoints = function (run, opts) {
    opts = Object.assign({ Ecut: 2.5, tol: 0.05, loose: 0.25, stattol: 0.05, nfl: 0.35, nflstat: 0.02 }, opts || {});
    const key = JSON.stringify(opts);
    if (run._fp && run._fp.key === key) return run._fp.res;
    const kind = FV.analysisKind(run);
    const warnings = [];
    const rows = [];
    const ntab = run.header && run.header.chain ? run.header.chain.xi.length : 0;
    const chUp = kind && run.source === "flow" ? FV.chainOf(run, 0) : null;
    const chDn = chUp ? FV.chainOf(run, ntab > 1 && kind === "sz" ? 1 : 0) : null;
    const fl = !!(chUp && chDn && (run.meta.channels || 1) === 1);
    if (!fl) warnings.push(!kind ? "Fermi-liquid candidates are available for QS, QSZ and SL; only stationary spectra are detected." :
      run.source !== "flow" ? "Fixed-point candidates need flow.json (Wilson chain); only stationary spectra are detected." :
      "Fermi-liquid candidates need one channel with real chain coefficients; only stationary spectra are detected.");
    const spinDep = kind === "sz" && (ntab > 1 || Number(((run.param && run.param.extra) || {}).B || 0) !== 0 || /MAGFIELD/i.test(((run.param && run.param.param) || {}).variant || ""));
    const br = run.meta.bandrescale || 1;
    const recs = run.records;
    for (let i = 0; i < recs.length; i++) {
      const rec = recs[i];
      const N = rec.N;
      const maxE = Math.max(...rec.levels.map((l) => l.E));
      const Ecut = Math.min(opts.Ecut, maxE * 0.999);
      const nrg = recSpectrum(rec).filter((l) => l.E <= Ecut + 0.5);
      const row = { N: N, parity: ((N % 2) + 2) % 2, label: null, best: null, candidates: [] };
      rows.push(row);
      // stationarity: comparison with the record two iterations earlier (same parity)
      const prev = recs.find((r) => r.N === N - 2);
      if (prev) {
        const relc = (r) => { const g = groundLevel(r); return recSpectrum(r).map((l) => ({ E: l.E, I: [l.I[0] - (kind ? g.I[0] : 0)].concat(l.I.slice(1)) })); };
        row.stationary = FV.spectrumDistance(kind ? relc(rec) : recSpectrum(rec), kind ? relc(prev) : recSpectrum(prev), Ecut, 0);
      }
      if (fl && N >= 1 && N < chUp.zeta.length) {
        const wb = rec.omega / br, W = (Ecut + 1) * wb;
        const Pu = FV.chainPoles(chUp, N, W), Pd = chDn === chUp ? Pu : FV.chainPoles(chDn, N, W);
        const cacheUp = new Map(), cacheDn = new Map();
        const cached = (m, ch, P, d) => { const k = d.toFixed(13); if (!m.has(k)) m.set(k, lev(ch, P, d)); return m.get(k); };
        const lev = (ch, P, d) => {
          const s = Math.sin(d), c = Math.cos(d);
          const raw = Math.abs(s) < 1e-12 ? FV.chainLevels(ch, N, W, NaN, Infinity, P) : FV.chainLevels(ch, N, W, -Math.PI * RHO0 * (c / s), Infinity, P);
          return raw.map((x) => x / wb);
        };
        const levelsFor = (du, dd) => ({ up: cached(cacheUp, chUp, Pu, du), dn: chDn === chUp ? cached(cacheUp, chUp, Pu, dd) : cached(cacheDn, chDn, Pd, dd) });
        const G = groundLevel(rec);
        for (const cand of FV.FP_CANDIDATES[kind]) row.candidates.push(fitCandidate(kind, cand, nrg, G, levelsFor, Ecut, spinDep));
        row.candidates.sort((a, b) => a.cost - b.cost);
        row.best = row.candidates[0];
      }
      const stationary = row.stationary !== undefined && row.stationary < opts.stattol;
      const second = row.candidates[1] ? row.candidates[1].cost : Infinity;
      if (row.best && row.best.cost < opts.tol) row.label = row.best.id;
      else if (row.best && stationary && row.best.cost < opts.loose && second > 2 * row.best.cost) { row.label = row.best.id; row.approximate = true; }
      else if (stationary) {
        if (FV.ratioPattern(rec) === "2CK") row.label = "2CK";
        else if (!row.best) row.label = "FP"; // stationary, no candidates for this symmetry type
        else if (row.best.cost > opts.nfl && row.stationary < opts.nflstat) row.label = "NFL";
      }
    }
    const res = { rows: rows, segments: FV.fpSegments(rows), warnings: warnings, opts: opts };
    run._fp = { key: key, res: res };
    return res;
  };

  // Two-channel Kondo fixed point: distinct excitation energies in the ratios 1 : 4 : 5 : 8 (CFT: 1/8, 1/2, 5/8, 1).
  FV.ratioPattern = function (rec) {
    const e = [];
    for (const l of rec.levels.map((x) => x.E).filter((x) => x > 1e-6).sort((a, b) => a - b))
      if (!e.length || l > e[e.length - 1] * 1.02) e.push(l);
    if (e.length < 4) return null;
    const r = e.slice(1, 4).map((x) => x / e[0]);
    return Math.abs(r[0] - 4) < 0.15 && Math.abs(r[1] - 5) < 0.2 && Math.abs(r[2] - 8) < 0.3 ? "2CK" : null;
  };

  // Display label of a fixed point (TeX), with the phase shift for the Fermi-liquid candidates.
  FV.fpText = function (row) {
    if (!row.label) return null;
    if (!row.best || row.label === "NFL" || row.label === "2CK" || row.label === "FP") return row.label;
    const b = row.best;
    const frac = (d) => {
      for (const [v, t] of [[0, "0"], [0.25, "\\pi/4"], [-0.25, "-\\pi/4"], [0.5, "\\pi/2"], [0.75, "3\\pi/4"]]) if (Math.abs(d - v) < 0.015) return t;
      return (d < 0 ? "-" : "") + Math.abs(d).toFixed(2) + "\\pi";
    };
    const id = { LM1: "LM", "VF+": "VF", "VF-": "VF" }[row.label] || row.label;
    const sym = (d) => (d > 0.5 + 1e-9 ? d - 1 : d); // phase shift in (-pi/2, pi/2]
    // spin-dependent phase shifts in [0, pi) (as the quasiparticle fit), otherwise in (-pi/2, pi/2]
    const sp = Math.abs(sym(b.delta_up) - sym(b.delta_dn)) > 0.015;
    const du = sp ? b.delta_up : sym(b.delta_up), dd = sp ? b.delta_dn : sym(b.delta_dn);
    const d = sp ? "\\delta_\\uparrow=" + frac(du) + ",\\delta_\\downarrow=" + frac(dd) : "\\delta=" + frac(du);
    // the phase shift of the bath is shown for Fermi liquids, and otherwise when it is clearly finite
    const trivial = row.label !== "FL" && Math.max(Math.abs(du), Math.abs(dd)) < 0.1;
    return id + (row.label === "LM1" ? " $S=1$" : "") + (trivial ? "" : " $" + d + "$");
  };

  // Runs of consecutive records (either parity, by N) of the same fixed point; Fermi liquids with phase shifts differing
  // by more than 0.05 pi are separate. Runs of fewer than three records are not reported. The label and the phase
  // shift are those of the record of the run that matches best.
  FV.fpSegments = function (rows) {
    const s = [];
    const dist = (a, b) => { const d = Math.abs(a - b) % 1; return Math.min(d, 1 - d); };
    let cur = null;
    for (const r of rows.slice().sort((a, b) => a.N - b.N)) {
      const same = cur && r.label && cur.label === r.label &&
        (r.label !== "FL" || (dist(r.best.delta_up, cur.rows[0].best.delta_up) < 0.05 && dist(r.best.delta_dn, cur.rows[0].best.delta_dn) < 0.05));
      if (same) { cur.Nmax = r.N; cur.rows.push(r); continue; }
      cur = r.label ? { label: r.label, Nmin: r.N, Nmax: r.N, rows: [r] } : null;
      if (cur) s.push(cur);
    }
    const scored = (r) => r.best && FV.FP_IDS.has(r.label);
    return s.filter((x) => x.rows.length >= 3).map((x) => {
      const ref = x.rows.reduce((a, b) => (scored(b) && (!scored(a) || b.best.cost < a.best.cost) ? b : a));
      return {
        label: x.label, text: FV.fpText(ref), Nmin: x.Nmin, Nmax: x.Nmax,
        approximate: 2 * x.rows.filter((r) => r.approximate).length > x.rows.length, // mostly approximate matches
        cost: Math.max(...x.rows.map((r) => (scored(r) ? r.best.cost : r.stationary || 0))),
        delta: scored(ref) ? [ref.best.delta_up, ref.best.delta_dn] : null,
      };
    });
  };
  FV.FP_IDS = new Set(["FL", "LM", "LM1", "FO", "VF+", "VF-"]);
})(FV);
