#!/usr/bin/env python3
"""Check a TDNRG calculation: exact identities and the long-time error.

Usage: check_run.py FINAL_DIR [FINAL_DIR ...]

Each FINAL_DIR is a tdnrg=final run directory (tdnrg_<op>.dat), whose tdnrg_initial run is read
from its param file. For every operator:

  trace     Tr rho^{i->f} summed over the shells; exactly 1 for any truncation.
  O(0)      against the full-density-matrix value of the initial run (customfdm of the initial
            run, needs fdmexpv=true there); equal for any truncation.
  O(inf)    the static part (t -> infinity limit) against the thermodynamic value of the final
            Hamiltonian at the same T (customfdm of the final run, needs fdmexpv=true). This
            difference is the known long-time error of TDNRG, not an identity: it is reported as
            100 (O(inf) - O_f)/O_f, Eq. (34) of Nghiem and Costi, PRB 89, 075118 (2014).

The first two must hold to rounding (default tolerance 1e-8); a violation means that the run
pair is inconsistent (different templates, chains or T) or that something is broken. The exit
status is 1 if an identity fails. For tdnrg_work, also check the work probabilities and G(0)=L(0)=1.
"""

import argparse
import glob
import math
import os
import sys


def read_param(path):
    values = {}
    for line in open(path):
        if "=" in line and not line.lstrip().startswith(("#", "[")):
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def read_customfdm(path):
    if not os.path.isfile(path):
        return None
    lines = [l for l in open(path) if l.strip()]
    return dict(zip(lines[1].lstrip("#").split(), map(float, lines[-1].split())))


def read_tdnrg(path):
    words = open(path).readline().replace(",", "").split()
    static, trace = float(words[words.index("part") + 1]), float(words[-1])
    for line in open(path):
        if not line.startswith("#"):
            t, value = map(float, line.split()[:2])
            assert t == 0.0, f"{path}: the first row must be t = 0"
            return static, trace, value
    raise ValueError(f"{path}: no data")


def check_work(directory, tol):
    with open(os.path.join(directory, "tdnrg_work.bin")) as f:
        weights = [tuple(map(float, line.split())) for line in f if not line.startswith("#")]
    with open(os.path.join(directory, "tdnrg_echo.dat")) as f:
        t, re, im, echo = map(float, next(line for line in f if not line.startswith("#")).split())
    total = math.fsum(p for _, p in weights)
    ok = (all(math.isfinite(w) and p >= 0 for w, p in weights) and abs(total - 1) <= tol
          and t == 0 and abs(complex(re, im) - 1) <= tol and abs(echo - 1) <= tol)
    print(f"{directory[-40:]:40s} work: sum p={total:.12g} G(0)={complex(re, im):.12g} L(0)={echo:.12g}" + ("" if ok else "  FAIL"))
    return ok


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dirs", nargs="+")
    p.add_argument("--tol", type=float, default=1e-8, help="tolerance of the exact identities")
    args = p.parse_args(argv)
    failed = False
    print(f"{'run':40s} {'op':8s} {'trace-1':>9s} {'O(0)':>14s} {'O(0)-O_i':>9s} {'O(inf)':>10s} {'O_f':>10s} {'dO[%]':>7s}")
    for d in args.dirs:
        param = read_param(os.path.join(d, "param"))
        initial = os.path.normpath(os.path.join(d, param.get("tdnrg_initial", "../i/ckpt"), ".."))
        fdm_i = read_customfdm(os.path.join(initial, "customfdm"))
        fdm_f = read_customfdm(os.path.join(d, "customfdm"))
        files = sorted(glob.glob(os.path.join(d, "tdnrg_*.dat")))
        files = [f for f in files if not f.endswith(("tdnrg_shells.dat",)) and not f.endswith("-avg.dat")]
        work = param.get("tdnrg_work", "").lower() in ("true", "1", "yes")
        if work:
            files = [f for f in files if os.path.basename(f) != "tdnrg_echo.dat"]
            failed |= not check_work(d, args.tol)
        if not files and not work:
            print(f"{d}: no tdnrg_<op>.dat")
            failed = True
        for path in files:
            op = os.path.basename(path)[6:-4]
            static, trace, O0 = read_tdnrg(path)
            row = f"{d[-40:]:40s} {op:8s} {trace - 1:9.1e} {O0:14.10f}"
            bad = abs(trace - 1) > args.tol
            if fdm_i and op in fdm_i:
                row += f" {O0 - fdm_i[op]:9.1e}"
                bad |= abs(O0 - fdm_i[op]) > args.tol
            else:
                row += f" {'-':>9s}"
            row += f" {static:10.6f}"
            if fdm_f and op in fdm_f:
                Of = fdm_f[op]
                row += f" {Of:10.6f} " + (f"{100 * (static - Of) / Of:+7.2f}" if Of != 0 else f"{'-':>7s}")
            else:
                row += f" {'-':>10s} {'-':>7s}"
            print(row + ("  FAIL" if bad else ""))
            failed |= bad
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
