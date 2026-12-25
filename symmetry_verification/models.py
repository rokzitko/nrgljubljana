"""Model specifications and inputs for the native initializers."""

TEMPERATURE = 0.17
MATS = 8
BINS = 128
LOG_MIN, LOG_MAX = -8, 1

# Deliberately separate from the C++ registry: a new entry needs an explicit
# physical model, quantum numbers and ED comparison before it can earn credit.
# Each tuple gives channels, sites per channel (including site 0), and labels.
MODELS = {
    "QS":       (1, 4, "Q SS"),
    "QSZ":      (1, 4, "Q SSZ"),
    "ISO":      (2, 3, "II SS"),
    "ISO2":     (2, 3, "II SS"),
    "ISOSZ":    (1, 4, "II SSZ"),
    "SP2KSU2":  (2, 2, "SS a1 a2"),
    "SP2KSZ":   (2, 2, "SSZ a1 a2"),
    "SP2KGSU2": (2, 2, "SS a0_1 a1_1"),
    "SP2KGSZ":  (2, 2, "SSZ a0_1 a1_1"),
    "SP2K":     (2, 2, "a1 a2"),
    "SP2KZ4":   (2, 2, "R4 a1 a2"),
    "SP2KX4":   (2, 2, "R4 a1 a2"),
    "SP2KY4":   (2, 2, "R4 a1 a2"),
    "SPSU2":    (1, 4, "SS"),
    "SPU1":     (1, 4, "SSZ"),
    "DBLQSZ":   (2, 3, "Q1 Q2 SSZ"),
    "DBLSU2":   (2, 3, "II1 II2"),
    "DBLISOSZ": (2, 3, "II1 II2 SSZ"),
    "ISOLR":    (2, 3, "II SS P"),
    "ISO2LR":   (2, 3, "II SS P"),
    "ISOSZLR":  (2, 3, "II SSZ P"),
    "NONE":     (1, 4, "x"),
    "P":        (1, 4, "P"),
    "PP":       (2, 2, "Pa Pb"),
    "SL":       (2, 4, "Q"),
    "SL3":      (3, 3, "Q1 Q2 Q3"),
    "SPSU2LR":  (2, 2, "SS P"),
    "SPU1LR":   (2, 2, "SSZ P"),
    "SU2":      (1, 4, "II"),
    "QSLR":     (2, 3, "Q SS P"),
    "QST":      (3, 2, "Q SS T"),
    "QSTZ":     (3, 2, "Q SS TZ"),
    "QSZTZ":    (3, 2, "Q SSZ TZ"),
    "QSZLR":    (2, 3, "Q SSZ P"),
    "QJ":       (3, 2, "Q JJ"),
    "U1":       (1, 4, "Q"),
    "QSZ4":     (2, 2, "Q SSZ"),
    "SPZ4":     (2, 2, "SSZ"),
}


# Exchange constants (Jz, Jperp) and local terms of the Kondo Hamiltonians, in the energy units of the bandwidth.
# These couplings multiply the site-zero spins. The input files contain J/A_Lambda, see bath_correction() in exact.py.
KONDO = {
    "K":   dict(jz=(0.24, 0.24), jperp=(0.24, 0.24)),
    "Ka":  dict(jz=(0.24, 0.24), jperp=(0.18, 0.18), D=0.05, D4=0.013, B=0.07),
    "Kg":  dict(jz=(0.24, 0.15), jperp=(0.24, 0.15)),
    "Kga": dict(jz=(0.24, 0.15), jperp=(0.24, 0.15), D=0.05, D4=0.013, B=0.07),
    "Kr":  dict(jz=(0.24, 0.24), jperp=(0.18, 0.18), D=0.05, D4=0.013, E=0.04),
}


def impurity_spins(name):
    return (0.5, 1, 1.5, 2, 2.5, 3) if name.startswith("SP2K") else (None,)


class Case:
    def __init__(self, name, complex_data, spin=1):
        self.name = name
        self.complex_data = complex_data
        self.spin = spin
        self.channels, self.sites, labels = MODELS[name]
        self.labels = tuple(labels.split())

    @property
    def lam(self):
        return 2.4 if self.complex_data else 3.

    @property
    def spinless(self):
        return self.name in ("SL", "SL3")

    @property
    def kondo(self):
        return self.name.startswith("SP2K")

    @property
    def mirror(self):
        return self.name.endswith("LR")

    @property
    def tensor(self):
        return self.name in ("SP2KSU2", "SP2KGSU2")

    @property
    def grouped(self):
        return self.name.startswith("SP2KG")

    @property
    def axis(self):
        """Axis of the conserved pi rotation."""
        return self.name[4].lower() if self.name in ("SP2KX4", "SP2KY4", "SP2KZ4") else None

    @property
    def fdm(self):
        # Forward finite-temperature (FT) spectra replace FDM for the other symplectic types.
        return not self.kondo or self.name == "SP2KSZ"

    @property
    def probe(self):
        if self.kondo:
            return "S_imp" if self.tensor else f"S{self.axis or 'z'}_imp"
        return "probe"

    @property
    def coupling(self):
        """Parameters of the Kondo Hamiltonian. The field follows the rotation axis."""
        term, = self.terms
        values = dict.fromkeys(("D", "D4", "E", "Bx", "By", "B"), 0.) | KONDO[term]
        if self.spin == 1:
            values["D4"] = 0.
        if term == "Kr":
            fields = {"x": ("Bx",), "y": ("By",), "z": ("B",), None: ("Bx", "B")}[self.axis]
            values.update(dict.fromkeys(fields, 0.07))
            if self.name == "SP2K" and self.complex_data:
                values["By"] = -0.03
        return values

    @property
    def terms(self):
        """Short keys used both for the report and to specify the model."""
        if self.kondo:
            return ({"SP2KSU2": "K", "SP2KSZ": "Ka", "SP2KGSU2": "Kg", "SP2KGSZ": "Kga"}.get(self.name, "Kr"),)
        if self.spinless:
            return ("V", "h") if self.name == "SL" else ("V",)
        if self.channels == 3:
            return {"QST": ("C",), "QSTZ": ("C", "L"), "QSZTZ": ("C", "L", "B"),
                    "QJ": ("C", "LS")}[self.name]
        terms = ["U"]
        if not any(label.startswith("II") for label in self.labels):
            terms.append("e")
        if self.channels == 2:
            terms.append("J")
        if self.name in ("ISO", "ISOLR", "ISOSZLR"):
            terms.append("I")
        if self.name in ("ISO2", "ISO2LR", "QSLR", "QSZLR", "SPSU2LR", "SPU1LR"):
            terms.append("h")
        if "SS" not in self.labels:
            terms.append("B")
            if "SSZ" not in self.labels:
                terms.append("X")
        if self.name in ("QSZ4", "SPZ4"):
            terms.append("F")
        if self.name in ("SPSU2", "SPU1", "SPSU2LR", "SPU1LR", "SPZ4", "NONE", "P", "PP"):
            terms.append("D")
        return tuple(terms)


def local_model(case):
    """Wolfram Language input to nrginit++; no solver tables or saved seeds."""
    lines = [f"def{case.channels}ch[0];"]
    if case.name in ("QSTZ", "QSZTZ"):
        lines.append(case.name.lower() + "ImpurityCharges = {};")
    indices = [1, 0, -1] if "C" in case.terms else range(case.channels)
    orbitals = [f"f[{i}]" for i in indices]
    h = ["H0"]
    if case.spinless:
        probe = " + ".join(f"number[{f}]" for f in orbitals)
        for i, f in enumerate(orbitals):
            h.append(f"{[0.07, -0.11, 0.16][i]} number[{f}]")
            h.extend(f"0.23 chargecharge[{g}, {f}]" for g in orbitals[:i])
    elif "C" in case.terms:
        lines.extend([
            "qzero = number[f[1]] + number[f[0]] + number[f[-1]] - 3;",
            "tz = number[f[1]] - number[f[-1]];",
            "tp = Sqrt[2] Sum[nc[f[CR, m, s], f[AN, m-1, s]], {m, 0, 1}, {s, {UP, DO}}];",
            "sz = Sum[spinz[f[m]], {m, -1, 1}];",
            "sp = Sum[spinplus[f[m]], {m, -1, 1}];",
            "casimir[zop_, plus_] := pow[zop, 2] + zop + nc[conj[plus], plus];",
        ])
        probe = "pow[qzero, 2]"
        h.extend(["0.12 probe", "0.07 qzero", "0.024 casimir[tz, tp]", "-0.035 casimir[sz, sp]"])
        if "L" in case.terms:
            h.append("0.09 (number[f[1]] - number[f[-1]])")
        if "LS" in case.terms:
            # ED uses l.s in the uncoupled p-orbital basis instead.
            h.append("0.15 Sum[nc[fj[CR, 1/2, m], fj[AN, 1/2, m]], {m, -1/2, 1/2}]")
    else:
        probe = " + ".join(f"isozsq[{f}]" for f in orbitals)
        h.append("0.19 probe")
        if "e" in case.terms:
            h.extend(f"0.07 (number[{f}] - 1)" for f in orbitals)
        if "J" in case.terms:
            h.append("0.17 spinspin[f[0], f[1]]")
        if "I" in case.terms:
            h.append("0.075 isoiso[f[0], f[1]]")
        if "X" in case.terms:
            h.append("0.08 spinx[f[0]]")
            if case.complex_data:
                h.append("0.06 spiny[f[0]]")
        if "F" in case.terms:
            h.append("0.09 (nc[spinplus[f[0]],spinplus[f[1]]] + nc[spinminus[f[0]],spinminus[f[1]]])")
        if "D" in case.terms:
            h.extend(f"0.04 (outofdiag20[{f}] + outofdiag02[{f}])" for f in orbitals)
    if "B" in case.terms:
        h.append("0.13 spinz[f[0]]" if not case.mirror else "0.13 (spinz[f[0]] + spinz[f[1]])")
    if "h" in case.terms:
        h.append("0.11 hop[f[0], f[1]]")
    lines.extend([f"probe = {probe};", "H = " + " + ".join(h) + ";"])
    return "\n".join(lines) + "\n"


def kondo_input(case, correction):
    values = case.coupling
    lines = ["[extra]", f"channels={case.channels}", f"spin={case.spin}"]
    if case.grouped:
        lines += ["groups=1 1", "exchange=" + " ".join(repr(j / correction) for j in values["jz"])]
    else:
        lines += [f"jz={values['jz'][0] / correction!r}", f"jperp={values['jperp'][0] / correction!r}"]
    names = {"D": "anisotropy"}
    return lines + [f"{names.get(key, key)}={values[key]}" for key in ("D", "D4", "E", "Bx", "By", "B") if values[key]]


def write_input(case, directory, correction):
    """The exchange in [extra] is the physical one: the initializer multiplies it by the discretization correction."""
    param = [
        "[param]", f"symtype={case.name}", f"Lambda={case.lam}", "z=1", "discretization=Y",
        "Ninit=0", f"Nmax={case.sites - 1}", "calc0=true", "keep=10000", "dumpflow=10000",
        "dumpannotated=10000", "dumpgroups=false", "dumpscaled=false", "dumpabs=true", "dumpprecision=17",
        "fixeps=0", "betabar=1.3", "width_td=26", "prec_td=16", "width_custom=26", "prec_custom=16",
        f"ops={case.probe}", f"T={TEMPERATURE}", f"mats={MATS}", "prec_xy=17", "reim=true",
        "savebins=true", "broaden=false", "discard_trim=0", "discard_immediately=0",
        f"bins={BINS}", f"emin=1e{LOG_MIN}", f"emax=1e{LOG_MAX}",
    ]
    param.extend(["options=COMPLEX", "diag=zheevd"] if case.complex_data else ["diag=dsyevd"])
    param.append(f"{'spect' if case.tensor else 'specs'}={case.probe}-{case.probe}")
    if case.fdm:
        param.extend(["fdm=true", "fdmmats=true", "checkrho=true", "fdm_cutoff=0"])
        if not case.kondo:
            param.extend(["fdmexpv=true", "fdmexpvn=0"])
    else:
        param.extend(["finite=true", "finitemats=true"])
    if case.tensor:
        param.extend(["h5raw=true", "h5all=true", "h5ops=true"])
    if case.kondo:
        param.extend(kondo_input(case, correction))
    else:
        param.append("model=model.m")
        if "D" in case.terms:
            param.append("bcsgap=!0.11+0.07I" if case.complex_data else "bcsgap=0.11")
        (directory / "model.m").write_text(local_model(case))
        (directory / "modeloperators.m").write_text('mtSingletOp["probe", probe];\n')
    (directory / "param").write_text("\n".join(param) + "\n")
