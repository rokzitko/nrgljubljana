#!/usr/bin/env python3
"""QSZ templates of the built-in SIAM, with and without a local field.

Usage: check_qsz_template.py NRGINIT INSTANTIATE COMPARE WORKDIR

COMPARE is test/mycomp-ignoresigns.pl. For symtype=QSZ and variant=EPS or MAGFIELDEPS, a template
(options=GENERATE_TEMPLATE) instantiated with given [extra] values must give the same data as
direct generation by nrginit++ with the same values, also when the template is reused with
different U, eps and B. With QS, whose basis has spin SU(2) symmetry, a template refuses B != 0,
and with B = 0 it fixes the field at zero (instantiate then refuses B != 0). Templates are refused
for symmetry types that the template path does not support (test/templates/check_templates.py
covers the other supported types and models).
"""

import os
import shutil
import subprocess
import sys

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
Nmax=8
tri=old
keep=200
keepenergy=-1
keepmin=0
ops=n_d n_d_ud
T=1e-3
"""
EXTRA = "\n[extra]\nU={U}\neps={eps}\nGamma=0.05\nB={B}\n"


def main():
    nrginit, instantiate, compare, work = (os.path.abspath(a) for a in sys.argv[1:5])
    shutil.rmtree(work, ignore_errors=True)
    failures = []

    def check(cond, msg):
        print(("ok   " if cond else "FAIL ") + msg)
        if not cond:
            failures.append(msg)

    def run(cmd, cwd):
        return subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

    def write(path, text):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as f:
            f.write(text)

    def template(name, symtype, variant, values):
        root = os.path.join(work, name)
        write(os.path.join(root, "bundle", "param"), BASE.format(symtype=symtype, variant=variant) + "options=GENERATE_TEMPLATE\n"
              + EXTRA.format(**values))
        return root, run([nrginit], os.path.join(root, "bundle"))

    for variant in ("EPS", "MAGFIELDEPS"):
        root, result = template(f"QSZ-{variant}", "QSZ", variant, dict(U=0.3, eps=-0.12, B=0.01))
        check(result.returncode == 0, f"QSZ {variant}: template generated")
        cases = [dict(U=0.3, eps=-0.12, B=0.01), dict(U=0.7, eps=0.05, B=0.0)]
        if variant == "MAGFIELDEPS":
            cases.append(dict(U=0.7, eps=0.05, B=-0.03))
        for k, values in enumerate(cases):
            param = BASE.format(symtype="QSZ", variant=variant) + EXTRA.format(**values)
            for sub in ("direct", "inst"):
                write(os.path.join(root, f"{sub}{k}", "param"), param)
            direct = run([nrginit], os.path.join(root, f"direct{k}"))
            inst = run([instantiate, "--template-dir", "../bundle"], os.path.join(root, f"inst{k}"))
            same = direct.returncode == 0 and inst.returncode == 0 and \
                run([compare, os.path.join(root, f"direct{k}", "data"), os.path.join(root, f"inst{k}", "data")], root).returncode == 0
            check(same, f"QSZ {variant} {values}: instantiated data = direct data")

    _, result = template("QS-MAGFIELDEPS-B", "QS", "MAGFIELDEPS", dict(U=0.3, eps=-0.12, B=0.01))
    check(result.returncode != 0 and "coefficient B" in result.stdout, "QS template with a field is refused")
    root, result = template("QS-MAGFIELDEPS", "QS", "MAGFIELDEPS", dict(U=0.3, eps=-0.12, B=0.0))
    check(result.returncode == 0 and "# fixed B" in open(os.path.join(root, "bundle", "data.in")).read(),
          "QS template with B=0 fixes the field")
    write(os.path.join(root, "inst", "param"), BASE.format(symtype="QS", variant="MAGFIELDEPS") + EXTRA.format(U=0.3, eps=-0.12, B=0.01))
    result = run([instantiate, "--template-dir", "../bundle"], os.path.join(root, "inst"))
    check(result.returncode != 0 and "fixes B=0" in result.stdout, "QS template refuses B != 0 when instantiated")
    _, result = template("SP2KSU2-EPS", "SP2KSU2", "EPS", dict(U=0.3, eps=-0.12, B=0.0))
    check(result.returncode != 0 and "symtype=QS, QSZ" in result.stdout, "SP2KSU2 template is refused")
    print("QSZ templates:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
