#!/usr/bin/env python3
"""Regression test for the dsyevd -> dsyev fallback (parameter diag_fallback).

Usage: check_fallback.py NRG WORKDIR

The data file (resonant level, U=0, QS, Lambda=1.69, z=0.4375, keep=2000) produces at
iteration 22 a 310x310 block for which Apple Accelerate's dsyevd fails to converge (INFO > 0).
Other LAPACK implementations may diagonalise it without trouble; the test then only checks that
the run succeeds. Checks:
  - with the default diag_fallback=true the run succeeds, and any convergence failure is followed
    by a retry with dsyev;
  - with diag_fallback=false the run either succeeds (no failure on this LAPACK) or stops with a
    message naming diag_fallback.
"""

import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def run(nrg, work, extra=""):
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    shutil.copy(os.path.join(HERE, "data"), work)
    param = open(os.path.join(HERE, "param")).read().replace("[param]\n", "[param]\n" + extra)
    open(os.path.join(work, "param"), "w").write(param)
    r = subprocess.run([nrg], cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return r.returncode, r.stdout


def main():
    nrg, work = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    failures = []

    def check(cond, msg):
        print(("ok   " if cond else "FAIL ") + msg)
        if not cond:
            failures.append(msg)

    rc, out = run(nrg, os.path.join(work, "default"))
    failed = "failed to converge" in out
    check(rc == 0, f"default run succeeds ({'dsyevd failed, recovered' if failed else 'no dsyevd failure on this LAPACK'})")
    if failed:
        check("Retrying with dsyev" in out, "the failure is followed by a retry with dsyev")
    rc, out = run(nrg, os.path.join(work, "nofallback"), "diag_fallback=false\n")
    if failed:
        check(rc != 0 and "diag_fallback=false" in out, "diag_fallback=false stops with a message naming the parameter")
    else:
        check(rc == 0, "diag_fallback=false run succeeds as well")
    print("diag fallback:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
