#!/usr/bin/env python3
"""Templates of the built-in SIAM for all supported symmetry types against direct generation.

Usage: check_templates.py NRGINIT INSTANTIATE NRG WORKDIR

For each supported combination of symmetry type and variant, a template (options=GENERATE_TEMPLATE)
is instantiated with the same [extra] values as a direct nrginit++ run. Both data files are run with
nrg; the thermodynamics (td) and the expectation values (customfdm) must agree to 1e-12. The data
files themselves may differ by rotations within degenerate levels, so they are not compared.
Unsupported combinations must be refused when the template is generated.
Needs NumPy (exit 77 without it).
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
model=SIAM
variant={variant}
Ninit=0
band=flat
bandrescale=1.0
discretization=Z
Lambda=3
z=1.0
Nmax=6
tri=old
keep=200
keepenergy=-1
keepmin=0
T=1e-3
ops=n_d n_d_ud
fdmexpv=true
fdmexpvn=0
prec_custom=15
prec_td=15
"""
EXTRA = "\n[extra]\nU=0.3\neps=-0.12\ndelta=0\nGamma=0.05\nB=0.01\n"
SUPPORTED = {
    "QS": ("", "EPS"), "QSZ": ("", "EPS", "MAGFIELD", "MAGFIELDEPS"), "U1": ("", "EPS", "MAGFIELD", "MAGFIELDEPS"),
    "NONE": ("", "EPS", "MAGFIELD", "MAGFIELDEPS"), "P": ("", "EPS", "MAGFIELD", "MAGFIELDEPS"),
    "QSZ4": ("", "EPS", "MAGFIELD", "MAGFIELDEPS"), "SPZ4": ("", "EPS", "MAGFIELD", "MAGFIELDEPS"),
    "SPU1": ("", "EPS", "MAGFIELD", "MAGFIELDEPS"), "SL": ("",), "ISO": ("",), "ISOSZ": ("", "MAGFIELD"), "ISO2": ("",), "SU2": ("",),
}
REFUSED = [("QS", "MAGFIELDEPS"), ("ISO", "EPS"), ("ISOSZ", "MAGFIELDEPS"), ("SU2", "MAGFIELD"), ("DBLQSZ", "")]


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

    def prepare(symtype, variant):
        d = os.path.join(work, f"{symtype}-{variant or 'none'}")
        for sub in ("bundle", "direct", "inst"):
            os.makedirs(os.path.join(d, sub))
            with open(os.path.join(d, sub, "param"), "w") as f:
                f.write(BASE.format(symtype=symtype, variant=variant) + ("options=GENERATE_TEMPLATE\n" if sub == "bundle" else "") + EXTRA)
        return d

    for symtype, variants in SUPPORTED.items():
        for variant in variants:
            label = f"{symtype} {variant or '(no variant)'}"
            d = prepare(symtype, variant)
            steps = [([nrginit], "bundle"), ([nrginit], "direct"), ([instantiate, "--template-dir", "../bundle"], "inst"),
                     ([nrg], "direct"), ([nrg], "inst")]
            failed = next((f"{os.path.basename(cmd[0])} in {sub}: {r.stdout.strip().splitlines()[-1:]}"
                           for cmd, sub in steps if (r := run(cmd, os.path.join(d, sub))).returncode != 0), None)
            if failed:
                check(False, f"{label}: {failed}")
                continue
            dev = 0.0
            for name in ("td", "customfdm"):
                a = np.loadtxt(os.path.join(d, "direct", name), comments="#")
                b = np.loadtxt(os.path.join(d, "inst", name), comments="#")
                dev = max(dev, float(np.max(np.abs(a - b) / (1 + np.abs(a)))))
            check(dev < 1e-12, f"{label}: template = direct (max relative deviation {dev:.1e})")
    for symtype, variant in REFUSED:
        d = prepare(symtype, variant)
        result = run([nrginit], os.path.join(d, "bundle"))
        check(result.returncode != 0 and not os.path.exists(os.path.join(d, "bundle", "data.in")),
              f"{symtype} {variant or '(no variant)'}: template refused")
    print("templates:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
