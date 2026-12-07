#!/usr/bin/env python3
"""nrginit++ templates for the supported symmetry types and models against direct generation.

Usage: check_templates.py NRGINIT INSTANTIATE NRG WORKDIR

For each case, a template (options=GENERATE_TEMPLATE) is instantiated with the same [extra] values
as a direct nrginit++ run. Both data files are run with nrg; the thermodynamics (td) and the
expectation values (customfdm) must agree to 1e-12. The data files themselves may differ by
rotations within degenerate levels, so they are not compared. Cases:
- the built-in SIAM with each variant (omitted, EPS, MAGFIELD, MAGFIELDEPS) where the symmetry allows it;
- the pairing symmetries with a bath gap bcsgap;
- the built-in KONDO, TWOKONDO, SIDE and CLEAN models;
- the projected Kondo variant of the SIAM (a singly occupied orbital);
- local models: one orbital, two orbitals, and one orbital with a phonon mode (options=Nph=3);
- local models with a basis projector BASISRULE: one orbital, two orbitals (nc of two projectors),
  and with a phonon mode.
- several channels: the built-in two- and three-channel Kondo models (ONE, 3CH1), SL3 with per-channel
  Gamma1..Gamma3, local two-channel models with per-channel bath gaps bcsgap1, bcsgap2, the mirror
  (LR) symmetries with one coupling for both channels, the channel and orbital symmetries (DBL*, PP,
  QST, QSTZ, QSZTZ, QJ) with bath-only or local models; mirror-related terms with separate couplings
  are refused, as are unequal gaps with mirror symmetry and several channels without a flat band.
- complex models (options=COMPLEX): a two-orbital ring threaded by a flux (QS, QSZ, U1), the
  built-in SIAM, a phase-rotated hybridization in one and two channels (QS, SPSU2) with the
  imaginary observable Iy_d; a non-Hermitian H is refused, as is model=ONE with variant=SDS.
A term that breaks the symmetry is allowed only with a zero coefficient; the template then fixes
the parameter at zero, and instantiate refuses another value. Unsupported symmetry types are
refused when the template is generated. Needs NumPy (exit 77 without it).
"""

import os
import shutil
import subprocess
import sys

try:
    import numpy as np
except ImportError:
    print("numpy not available: skipped")
    sys.exit(77)

BASE = """[param]
symtype={symtype}
model={model}
variant={variant}
Ninit=0
band=flat
bandrescale=1.0
discretization=Z
Lambda=3
z=1.0
Nmax={nmax}
tri=old
keep={keep}
keepenergy=-1
keepmin=0
T=1e-3
fdmexpv=true
fdmexpvn=0
prec_custom=15
prec_td=15
{more}
[extra]
U=0.3
eps=-0.12
delta={delta}
Gamma=0.05
B={B}
t=0.03
omega=0.1
g=0.05
Jkondo=0.2
Jkondo1=0.2
Jkondo2=0.15
Jdd=0.05
spin=1/2
spin1=1/2
spin2=1
{extra}"""
LOCAL = "def1ch[1];\nH = delta number[d[]] + U/2 pow[number[d[]]-1, 2] + Hc + H0;\n"
LOCAL2 = ("def1ch[2];\nH = delta (number[d[]] + number[a[]]) + U/2 (pow[number[d[]]-1, 2] + pow[number[a[]]-1, 2])"
          " + t hop[d[], a[]] + Hc + H0;\n")
HOLSTEIN = ("def1ch[1];\nnph = ToExpression @ optionvalue[\"Nph\"];\nMAKEPHONON = 1;\n"
            "H = delta number[d[]] + U/2 pow[number[d[]]-1, 2] + omega phononnumber[nph]"
            " + g nc[number[d[]]-1, phononplus[nph] + phononminus[nph]] + Hc + H0;\n")
PROJ = "def1ch[1];\nBASISRULE = \"projector1[d[]]\";\nH = Hc + H0;\n"
PROJ2 = "def1ch[2];\nBASISRULE = nc[projector1[d[]], projector1[a[]]];\nH = Jdd spinspin[d[], a[]] + Hc + H0;\n"
# Several channels.
EXTRA_CHANNELS = "Jkondo3=0.1\neps1=-0.1\neps2=-0.05\neps3=0.02\nGamma1=0.04\nGamma2=0.06\nGamma3=0.03\nV=0.1\n"
LOCAL_2CH = "def2ch[1];\nH = delta number[d[]] + U/2 pow[number[d[]]-1, 2] + Hc + H0;\n"
KONDO_LR = "def2ch[1];\nnnop[d[]] = -1;\nprojectedKondo[Jkondo (spinspin[f[0], d[]] + spinspin[f[1], d[]])];\nH = H0 + H1 + Hc;\n"
BATH_3CH = "def3ch[0];\nH0 = H0 /. {f[t_, 0, s_] :> f[t, -1, s], f[t_, 1, s_] :> f[t, 0, s], f[t_, 2, s_] :> f[t, +1, s]};\nH = H0;\n"
ORBITAL_3CH = ("def3ch[1];\n{name}ImpurityCharges = {{d[] -> 0}};\nH0 = H0 /. f[ca_, ch_, sp_] :> f[ca, 1 - ch, sp];\n"
               "H = Expand[eps number[d[]] + V hop[f[0], d[]] + H0];\n")
# Complex models: a ring through d and a with a flux phi, and the phase-rotated hybridization of test/complex.
EXTRA_COMPLEX = "phi=0.7\nGamma1=0.04\nGamma2=0.06\n"
RING = ("def1ch[2];\nH = delta (number[d[]] + number[a[]]) + U/2 (pow[number[d[]]-1, 2] + pow[number[a[]]-1, 2])"
        " + genhop[t Exp[I phi], d[], a[]] + gammaPolCh[1] hop[f[0], a[]] + Hc + H0;\n")
PHASE = "def1ch[1];\nHc = gammaPolch1 hopphi[f[0], d[], phi/2];\nH = H0 + H1 + Hc;\n"
PHASE_2CH = "def2ch[1];\nHc = gammaPolch1 hopphi[f[0], d[], phi/2] + gammaPolch2 hopphi[f[1], d[], -phi/2];\nH = H0 + H1 + Hc;\n"
NONHERMITIAN = "def1ch[1];\nH = delta number[d[]] + I t number[d[]] + U/2 pow[number[d[]]-1, 2] + Hc + H0;\n"
COMPLEX = [  # (name, symtype, model, [param] lines, model file, delta, Nmax)
    ("ring", "QS", "model.m", "", RING, None, 5),
    ("ring", "QSZ", "model.m", "", RING, None, 5),
    ("ring", "U1", "model.m", "", RING, None, 5),
    ("SIAM", "QS", "SIAM", "", None, None, 5),
    ("phase", "QS", "model.m", "ops=q_d q_d^2\n", PHASE, None, 5),
    ("phase", "SPSU2", "model.m", "bcsgap1=0.01\nops=q_d q_d^2 Ix_d Iy_d\n", PHASE, 0, 5),
    ("phase two channels", "SPSU2", "model.m", "bcsgap1=0.01\nbcsgap2=0.02\nops=q_d Ix_d Iy_d\n", PHASE_2CH, 0, 4),
]
MULTICHANNEL = [  # (symtype, model, variant, [param] lines, model file, delta, Nmax, keep)
    ("QS", "ONE", "KONDO", "", None, None, 4, 300),
    ("QSZ", "ONE", "KONDO", "", None, None, 4, 300),
    ("QS", "3CH1", "KONDO", "", None, None, 3, 300),
    ("SL3", "SL3", "", "", None, None, 4, 300),
    ("QS", "model.m", "", "", LOCAL_2CH, None, 4, 300),
    ("SPSU2", "model.m", "", "bcsgap1=0.01\nbcsgap2=0.02\n", LOCAL_2CH, None, 4, 300),
    ("NONE", "model.m", "", "bcsgap1=0.01\nbcsgap2=0.02\n", LOCAL_2CH, None, 4, 300),
    ("QSLR", "model.m", "", "", KONDO_LR, None, 4, 300),
    ("QSZLR", "model.m", "", "", KONDO_LR, None, 4, 300),
    ("ISOLR", "model.m", "", "", KONDO_LR, 0, 4, 300),
    ("ISOSZLR", "model.m", "", "", KONDO_LR, 0, 4, 300),
    ("SPSU2LR", "model.m", "", "bcsgap=0.01\n", LOCAL_2CH, None, 4, 300),
    ("SPU1LR", "model.m", "", "bcsgap=0.01\n", LOCAL_2CH, None, 4, 300),
    ("ISO2LR", "ZERO", "", "", None, 0, 2, 300),
    ("PP", "ZERO", "", "bcsgap=0.01\n", None, 0, 2, 300),
    # Untruncated: with truncation the bath-only DBLQSZ calculation depends on rounding (cuts degenerate levels).
    ("DBLQSZ", "ZERO", "", "", None, 0, 2, 100000),
    ("DBLSU2", "ZERO", "", "", None, 0, 2, 300),
    ("DBLISOSZ", "ZERO", "", "", None, 0, 2, 300),
    ("QST", "model.m", "", "", BATH_3CH, 0, 2, 300),
    ("QJ", "model.m", "", "", BATH_3CH, 0, 2, 300),
    ("QSTZ", "model.m", "", "", ORBITAL_3CH.format(name="qstz"), 0, 2, 300),
    ("QSZTZ", "model.m", "", "", ORBITAL_3CH.format(name="qsztz"), 0, 2, 300),
]
PROJH = ("def1ch[1];\nBASISRULE = \"projector1[d[]]\";\nnph = ToExpression @ optionvalue[\"Nph\"];\nMAKEPHONON = 1;\n"
         "H = omega phononnumber[nph] + g nc[spinz[d[]], phononplus[nph] + phononminus[nph]] + Hc + H0;\n")
MODELS = {  # name: (model, [param] options, model file)
    "KONDO": ("KONDO", "", None), "TWOKONDO": ("TWOKONDO", "", None), "SIDE": ("SIDE", "", None),
    "CLEAN": ("CLEAN", "", None), "local": ("model.m", "", LOCAL), "local2": ("model.m", "", LOCAL2),
    "Holstein": ("model.m", "Nph=3", HOLSTEIN), "projected": ("model.m", "", PROJ), "projected2": ("model.m", "", PROJ2),
    "projected-phonon": ("model.m", "Nph=3", PROJH),
}
SPIN_SU2 = {"QS", "SPSU2", "ISO", "ISO2", "SL"}
ISOSPIN = {"ISO", "ISOSZ", "ISO2", "SU2"}
PAIRING = {"SPSU2", "SPU1", "NONE", "P", "SPZ4"}
SIAM_VARIANTS = {
    "QS": ("", "EPS"), "SPSU2": ("", "EPS"), "SL": ("",), "ISO": ("",), "ISO2": ("",), "SU2": ("",), "ISOSZ": ("", "MAGFIELD"),
    **{s: ("", "EPS", "MAGFIELD", "MAGFIELDEPS") for s in ("QSZ", "U1", "NONE", "P", "QSZ4", "SPZ4", "SPU1")},
}
OTHER_MODELS = {
    "QS": ("KONDO", "SIDE", "CLEAN", "local", "local2", "Holstein", "projected", "projected2"),
    "SPSU2": ("KONDO", "SIDE", "CLEAN", "local", "local2", "Holstein", "projected", "projected2"),
    "SL": ("SIDE", "CLEAN", "local", "local2", "Holstein", "projected", "projected-phonon"),
    **{s: ("SIDE", "CLEAN", "local") for s in ISOSPIN},
    **{s: tuple(MODELS) for s in ("QSZ", "U1", "SPU1", "NONE")},
    **{s: ("KONDO", "TWOKONDO", "local2", "Holstein", "projected2") for s in ("P", "QSZ4", "SPZ4")},
}


def main():
    nrginit, instantiate, nrg, work = (os.path.abspath(a) for a in sys.argv[1:5])
    shutil.rmtree(work, ignore_errors=True)
    failures = []

    def check(cond, msg):
        print(("ok   " if cond else "FAIL ") + msg)
        if not cond:
            failures.append(msg)

    def run(cmd, cwd):
        return subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

    def prepare(label, symtype, model="SIAM", variant="", options="", model_file=None, delta=None, B=None, more_param="",
                nmax=5, keep=300, extra=""):
        d = os.path.join(work, label.replace(" ", "-"))
        delta = (0 if symtype in ISOSPIN else 0.04) if delta is None else delta
        B = (0 if symtype in SPIN_SU2 else 0.01) if B is None else B
        gap = "bcsgap=0.01\n" if symtype in PAIRING and "bcsgap" not in more_param else ""
        for sub in ("bundle", "direct", "inst"):
            os.makedirs(os.path.join(d, sub))
            words = (["GENERATE_TEMPLATE"] if sub == "bundle" else []) + ([options] if options else [])
            more = gap + more_param + (f"options={' '.join(words)}\n" if words else "")
            with open(os.path.join(d, sub, "param"), "w") as f:
                f.write(BASE.format(symtype=symtype, model=model, variant=variant, more=more, delta=delta, B=B, nmax=nmax,
                                    keep=keep, extra=extra))
            if model_file:
                with open(os.path.join(d, sub, "model.m"), "w") as f:
                    f.write(model_file)
        return d

    def compare(label, d):
        steps = [([nrginit], "bundle"), ([nrginit], "direct"), ([instantiate, "--template-dir", "../bundle"], "inst"),
                 ([nrg], "direct"), ([nrg], "inst")]
        for cmd, sub in steps:
            result = run(cmd, os.path.join(d, sub))
            if result.returncode != 0:
                check(False, f"{label}: {os.path.basename(cmd[0])} in {sub}: {result.stdout.strip().splitlines()[-1:]}")
                return
        dev = 0.0
        for name in ("td", "customfdm"):
            a = np.loadtxt(os.path.join(d, "direct", name), comments="#")
            b = np.loadtxt(os.path.join(d, "inst", name), comments="#")
            dev = max(dev, float(np.max(np.abs(a - b) / (1 + np.abs(a)))))
        check(dev < 1e-12, f"{label}: template = direct (max relative deviation {dev:.1e})")

    for symtype, variants in SIAM_VARIANTS.items():
        for variant in variants:
            label = f"{symtype} SIAM {variant or '(no variant)'}"
            compare(label, prepare(label, symtype, variant=variant))
    for symtype in SIAM_VARIANTS:
        label = f"{symtype} SIAM KONDO (projected)"
        compare(label, prepare(label, symtype, variant="KONDO"))
    for symtype, names in OTHER_MODELS.items():
        for name in names:
            model, options, model_file = MODELS[name]
            label = f"{symtype} {name}"
            compare(label, prepare(label, symtype, model, options=options, model_file=model_file))

    for symtype, model, variant, more_param, model_file, delta, nmax, keep in MULTICHANNEL:
        label = f"{symtype} {model} {variant} several channels".replace("  ", " ")
        compare(label, prepare(label, symtype, model, variant, model_file=model_file, delta=delta, B=0, more_param=more_param,
                               nmax=nmax, keep=keep, extra=EXTRA_CHANNELS))
    for name, symtype, model, more_param, model_file, delta, nmax in COMPLEX:
        label = f"{symtype} {name} complex"
        compare(label, prepare(label, symtype, model, options="COMPLEX", model_file=model_file, delta=delta, B=0.01 if symtype in
                               ("QSZ", "U1") else 0, more_param=more_param, nmax=nmax, extra=EXTRA_COMPLEX))
    d = prepare("QS non-Hermitian", "QS", "model.m", options="COMPLEX", model_file=NONHERMITIAN, B=0, extra=EXTRA_COMPLEX)
    result = run([nrginit], os.path.join(d, "bundle"))
    check(result.returncode != 0 and "not Hermitian" in result.stdout, "complex template of a non-Hermitian H: refused")
    d = prepare("SPSU2 ONE SDS", "SPSU2", "ONE", "SDS", B=0, nmax=4, extra=EXTRA_COMPLEX)
    result = run([nrginit], os.path.join(d, "bundle"))
    check(result.returncode != 0 and "variant=SDS" in result.stdout, "SPSU2 ONE SDS (reversed second gap): template refused")
    # Mirror symmetry: the terms of two separate couplings each break it, so the template is refused (direct generation
    # needs Jkondo1 = Jkondo2); unequal gaps are refused by instantiate, as in direct generation.
    d = prepare("ISOLR ONE KONDO", "ISOLR", "ONE", "KONDO", delta=0, B=0, nmax=4, extra=EXTRA_CHANNELS)
    result = run([nrginit], os.path.join(d, "bundle"))
    check(result.returncode != 0 and "mirror parity" in result.stdout, "ISOLR ONE KONDO (Jkondo1, Jkondo2): template refused")
    d = prepare("SPSU2LR unequal gaps", "SPSU2LR", "model.m", model_file=LOCAL_2CH, B=0, more_param="bcsgap1=0.01\nbcsgap2=0.02\n",
                nmax=4, extra=EXTRA_CHANNELS)
    result = [run([nrginit], os.path.join(d, "bundle")), run([instantiate, "--template-dir", "../bundle"], os.path.join(d, "inst"))]
    check(result[0].returncode == 0 and result[1].returncode != 0 and "equal pairing" in result[1].stdout,
          "SPSU2LR: instantiate refuses unequal gaps")
    d = prepare("QS ONE KONDO manual", "QS", "ONE", "KONDO", B=0, nmax=4, extra=EXTRA_CHANNELS)
    with open(os.path.join(d, "bundle", "param")) as f:
        text = f.read()
    with open(os.path.join(d, "bundle", "param"), "w") as f:
        f.write(text.replace("band=flat\n", "band=manual\n").replace("tri=old\n", "tri=manual\n"))
    result = run([nrginit], os.path.join(d, "bundle"))
    check(result.returncode != 0 and "band=flat" in result.stdout, "QS ONE KONDO with band=manual: template refused")
    # A symmetry-breaking term with a nonzero coefficient is refused; with a zero coefficient the template fixes it.
    d = prepare("QS KONDO field", "QS", "KONDO", B=0.01)
    result = run([nrginit], os.path.join(d, "bundle"))
    check(result.returncode != 0 and "coefficient B" in result.stdout, "QS KONDO with B != 0: template refused")
    d = prepare("ISO local delta", "ISO", "model.m", model_file=LOCAL)
    result = run([nrginit], os.path.join(d, "bundle"))
    check(result.returncode == 0 and "# fixed delta" in open(os.path.join(d, "bundle", "data.in")).read(),
          "ISO local model: template fixes delta=0")
    with open(os.path.join(d, "inst", "param")) as f:
        text = f.read()
    with open(os.path.join(d, "inst", "param"), "w") as f:
        f.write(text.replace("delta=0\n", "delta=0.1\n"))
    result = run([instantiate, "--template-dir", "../bundle"], os.path.join(d, "inst"))
    check(result.returncode != 0 and "fixes delta=0" in result.stdout, "ISO local model: instantiate refuses delta != 0")
    # A parameter of the template that [extra] does not give is an error, not zero.
    d = prepare("QSZ SIDE missing", "QSZ", "SIDE")
    with open(os.path.join(d, "inst", "param")) as f:
        text = f.read()
    with open(os.path.join(d, "inst", "param"), "w") as f:
        f.write(text.replace("t=0.03\n", ""))
    result = [run([nrginit], os.path.join(d, "bundle")), run([instantiate, "--template-dir", "../bundle"], os.path.join(d, "inst"))]
    check(result[0].returncode == 0 and result[1].returncode != 0 and "Unknown variable: t" in result[1].stdout,
          "QSZ SIDE: instantiate refuses a missing parameter")
    d = prepare("SP2KSU2 refused", "SP2KSU2")
    result = run([nrginit], os.path.join(d, "bundle"))
    check(result.returncode != 0 and not os.path.exists(os.path.join(d, "bundle", "data.in")), "SP2KSU2: template refused")
    print("templates:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
