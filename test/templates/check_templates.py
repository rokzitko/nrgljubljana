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
Nmax=5
tri=old
keep=300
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
"""
LOCAL = "def1ch[1];\nH = delta number[d[]] + U/2 pow[number[d[]]-1, 2] + Hc + H0;\n"
LOCAL2 = ("def1ch[2];\nH = delta (number[d[]] + number[a[]]) + U/2 (pow[number[d[]]-1, 2] + pow[number[a[]]-1, 2])"
          " + t hop[d[], a[]] + Hc + H0;\n")
HOLSTEIN = ("def1ch[1];\nnph = ToExpression @ optionvalue[\"Nph\"];\nMAKEPHONON = 1;\n"
            "H = delta number[d[]] + U/2 pow[number[d[]]-1, 2] + omega phononnumber[nph]"
            " + g nc[number[d[]]-1, phononplus[nph] + phononminus[nph]] + Hc + H0;\n")
PROJ = "def1ch[1];\nBASISRULE = \"projector1[d[]]\";\nH = Hc + H0;\n"
PROJ2 = "def1ch[2];\nBASISRULE = nc[projector1[d[]], projector1[a[]]];\nH = Jdd spinspin[d[], a[]] + Hc + H0;\n"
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

    def prepare(label, symtype, model="SIAM", variant="", options="", model_file=None, delta=None, B=None):
        d = os.path.join(work, label.replace(" ", "-"))
        delta = (0 if symtype in ISOSPIN else 0.04) if delta is None else delta
        B = (0 if symtype in SPIN_SU2 else 0.01) if B is None else B
        gap = "bcsgap=0.01\n" if symtype in PAIRING else ""
        for sub in ("bundle", "direct", "inst"):
            os.makedirs(os.path.join(d, sub))
            words = (["GENERATE_TEMPLATE"] if sub == "bundle" else []) + ([options] if options else [])
            more = gap + (f"options={' '.join(words)}\n" if words else "")
            with open(os.path.join(d, sub, "param"), "w") as f:
                f.write(BASE.format(symtype=symtype, model=model, variant=variant, more=more, delta=delta, B=B))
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
    d = prepare("DBLQSZ refused", "DBLQSZ")
    result = run([nrginit], os.path.join(d, "bundle"))
    check(result.returncode != 0 and not os.path.exists(os.path.join(d, "bundle", "data.in")), "DBLQSZ: template refused")
    print("templates:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
