// Quantum-number semantics for the NRG Ljubljana symmetry types.
// Stored quantum numbers (as in annotated.dat and flow.jsonl) are mapped to physical labels here.
// Classic script: defines the global FV namespace (also loadable in Node via require).
"use strict";
var FV = (typeof FV !== "undefined") ? FV : {};
if (typeof module !== "undefined") module.exports = FV;

(function (FV) {
  // Quantum numbers of each symmetry type, in storage order. Used for legacy annotated.dat input without flow.json.
  // Keep in sync with initInvar() in c++/symmetry/sym-*-impl.hpp.
  FV.SYMTYPE_QN = {
    QS: ["Q", "SS"], QSZ: ["Q", "SSZ"], ISO: ["II", "SS"], ISO2: ["II", "SS"], ISOSZ: ["II", "SSZ"],
    // SP2KSU2/SP2KSZ: spin label followed by the k Dynkin labels a1..ak of the Sp(2k) bath irrep (see FV.symtypeQN)
    SPSU2: ["SS"], SPU1: ["SSZ"], DBLQSZ: ["Q1", "Q2", "SSZ"], DBLSU2: ["II1", "II2"], DBLISOSZ: ["II1", "II2", "SSZ"],
    ISOLR: ["II", "SS", "P"], ISO2LR: ["II", "SS", "P"], ISOSZLR: ["II", "SSZ", "P"], NONE: ["x"], P: ["P"], PP: ["Pa", "Pb"],
    SL: ["Q"], SL3: ["Q1", "Q2", "Q3"], SPSU2LR: ["SS", "P"], SPU1LR: ["SSZ", "P"], SU2: ["II"], QSLR: ["Q", "SS", "P"],
    QST: ["Q", "SS", "T"], QSTZ: ["Q", "SS", "TZ"], QSZTZ: ["Q", "SSZ", "TZ"], QSZLR: ["Q", "SSZ", "P"], QJ: ["Q", "JJ"],
    U1: ["Q"], QSZ4: ["Q", "SSZ"], SPZ4: ["SSZ"],
  };
  FV.MOD4_SSZ = { QSZ4: true, SPZ4: true };
  FV.symtypeQN = function (symtype, channels) {
    if (/^SP2K(SU2|SZ|[XYZ]4)?$/.test(symtype)) {
      const names = symtype === "SP2K" ? [] : [symtype === "SP2KSU2" ? "SS" : symtype === "SP2KSZ" ? "SSZ" : "R4"];
      for (let a = 1; a <= (channels || 1); a++) names.push("a" + a);
      return names;
    }
    return FV.SYMTYPE_QN[symtype] || null;
  };

  function frac(twice) { // value given as 2x -> "x" with halves
    if (twice % 2 === 0) return String(twice / 2);
    return (twice < 0 ? "-" : "") + Math.abs(twice) + "/2";
  }
  FV.frac = frac;

  // Semantics by stored name: physical symbol, conversion of the stored integer to a physical value (number) and to a
  // label (string), and whether the label is an SU(2) multiplet dimension (2j+1) entering the multiplicity.
  // mod4 SSZ is handled separately.
  const SU2 = (sym, tex) => ({ sym: sym, tex: tex, value: (v) => (v - 1) / 2, label: (v) => frac(v - 1), su2: true });
  const SEM = {
    Q: { sym: "Q", tex: "Q", value: (v) => v, label: (v) => String(v) },
    Q1: { sym: "Q1", tex: "Q_1", value: (v) => v, label: (v) => String(v) },
    Q2: { sym: "Q2", tex: "Q_2", value: (v) => v, label: (v) => String(v) },
    Q3: { sym: "Q3", tex: "Q_3", value: (v) => v, label: (v) => String(v) },
    SS: SU2("S", "S"), II: SU2("I", "I"), II1: SU2("I1", "I_1"), II2: SU2("I2", "I_2"), JJ: SU2("J", "J"),
    SSZ: { sym: "Sz", tex: "S_z", value: (v) => v / 2, label: (v) => frac(v) },
    T: { sym: "T", tex: "T", value: (v) => v, label: (v) => String(v), mult: (v) => 2 * v + 1 },
    TZ: { sym: "Tz", tex: "T_z", value: (v) => v, label: (v) => String(v) },
    P: { sym: "P", tex: "P", value: (v) => v, label: (v) => (v > 0 ? "+" : "-") },
    Pa: { sym: "Pa", tex: "P_a", value: (v) => v, label: (v) => (v > 0 ? "+" : "-") },
    Pb: { sym: "Pb", tex: "P_b", value: (v) => v, label: (v) => (v > 0 ? "+" : "-") },
    x: { sym: "x", tex: "x", value: (v) => v, label: (v) => String(v) },
  };
  const SSZ4 = { sym: "2Sz mod 4", tex: "2S_z\\,\\mathrm{mod}\\,4", value: (v) => v, label: (v) => String(v), var: "SSZ4" };

  // Description of the quantum numbers of a run: [{name, type, sym, tex, var, value(), label(), su2, mult()}]
  FV.describeQN = function (names, types, symtype) {
    return names.map((name, i) => {
      let sem = SEM[name];
      if (name === "SSZ" && ((types && types[i] === "mod4") || FV.MOD4_SSZ[symtype])) sem = SSZ4;
      if (!sem && /^a\d+$/.test(name)) sem = { sym: name, tex: "a_{" + name.slice(1) + "}", value: (v) => v, label: (v) => String(v) };
      if (!sem) sem = { sym: name, tex: name, value: (v) => v, label: (v) => String(v) };
      const varname = sem.var || sem.sym.replace(/[^A-Za-z0-9_]/g, "");
      return Object.assign({ name: name, type: types ? types[i] : "additive", var: varname }, sem);
    });
  };

  // Multiplicity (number of states) of a sector from its stored quantum numbers. Returns null if unknown.
  FV.legacyMultiplicity = function (qn, I, symtype) {
    if (symtype && symtype.startsWith("SP2K")) return null; // requires the symplectic dimensions
    if (symtype === "QSZTZ") return 1;
    let m = 1;
    qn.forEach((q, i) => {
      if (q.su2) m *= I[i];
      else if (q.mult) m *= q.mult(I[i]);
    });
    return m;
  };

  // Physical label of a sector, e.g. "Q=1, S=1/2"
  FV.sectorLabel = function (qn, I) {
    return qn.map((q, i) => q.sym + "=" + q.label(I[i])).join(", ");
  };
  FV.sectorTex = function (qn, I) {
    return qn.map((q, i) => q.tex + "=" + q.label(I[i])).join(",\\ ");
  };
  FV.sectorKey = function (I) { return I.join(" "); };
  // Variables available in filter expressions: physical values by symbol (S, Q, Sz, ...) and raw stored values by name
  FV.sectorVars = function (qn, I) {
    const v = {};
    qn.forEach((q, i) => {
      v[q.var] = q.value(I[i]);
      v[q.name] = I[i];
    });
    return v;
  };
})(FV);
