#!/usr/bin/env python3
"""Regression test of tdavg -e (spread over the z blocks).

Usage: check_tdavg_errors.py TDAVG WORKDIR

Synthetic blocks f(T, z) = c(T) + a1(T) cos(2 pi z) + a2(T) cos(4 pi z) + a4(T) cos(8 pi z) on a common temperature
mesh (no interpolation error), with z = 1/Nz, ..., 1. For Nz=4 the average keeps c + a4 (harmonic 4), the split
|mean(z=1/4,3/4) - mean(z=1/2,1)|/2 equals |a2| (harmonic Nz/2=2), and the standard deviation follows from the
sample values. A reference file is subtracted block by block. Odd Nz is rejected.
"""
import json
import math
import os
import subprocess
import sys

TDAVG, WORK = (os.path.abspath(a) for a in sys.argv[1:3])
os.makedirs(WORK, exist_ok=True)
mesh = [10.0 ** (-k / 4) for k in range(12)]
c = lambda T: 1.0 + T
a1 = lambda T: 0.3 * T ** 0.25
a2 = lambda T: -0.05 * T ** 0.5
a4 = lambda T: 0.002 * T
f = lambda T, z: c(T) + a1(T) * math.cos(2 * math.pi * z) + a2(T) * math.cos(4 * math.pi * z) + a4(T) * math.cos(8 * math.pi * z)
r = lambda T, z: 0.1 * T * (1 + 0.5 * math.cos(2 * math.pi * z))  # reference, also z dependent


def write(name, fun, Nz):
    with open(os.path.join(WORK, name), "w") as F:
        for i in range(Nz):
            z = (i + 1) / Nz
            F.write("#               T                X                Y\n")
            for T in mesh:
                F.write(f"{T:.17g} {fun(T, z):.17g} {2 * fun(T, z):.17g}\n")


def run(*args, ok=True):
    p = subprocess.run([TDAVG, *args], cwd=WORK, capture_output=True, text=True)
    if (p.returncode == 0) != ok:
        sys.exit(f"tdavg {' '.join(args)}: exit code {p.returncode}\n{p.stdout}\n{p.stderr}")
    return p


def table(name):
    rows = [list(map(float, l.split())) for l in open(os.path.join(WORK, name)) if l.strip() and not l.startswith("#")]
    return {round(math.log10(row[0]), 6): row[1:] for row in rows}


def close(a, b, tol, what):
    if not abs(a - b) <= tol * max(1.0, abs(b)):
        sys.exit(f"FAIL {what}: {a!r} vs {b!r}")


Nz = 4
zs = [(i + 1) / Nz for i in range(Nz)]
write("td.dat", f, Nz)
write("td-ref.dat", r, Nz)
run("-e", "-j", "-c")
avg, sd, split = table("td-avg.dat"), table("td-avg-std.dat"), table("td-avg-split.dat")
for T in mesh:
    key = round(math.log10(T), 6)
    v = [f(T, z) - r(T, z) for z in zs]
    m = sum(v) / Nz
    close(m, c(T) + a4(T) - 0.1 * T, 1e-13, f"average at T={T}")
    s = math.sqrt(sum((x - m) ** 2 for x in v) / (Nz - 1))
    for col, fac in ((0, 1), (1, 2)):
        close(avg[key][col], fac * m, 1e-13, f"average col {col} at T={T}")
        close(sd[key][col], fac * s, 1e-13, f"std col {col} at T={T}")
        close(split[key][col], fac * abs(a2(T)), 1e-13, f"split col {col} at T={T}")
first = open(os.path.join(WORK, "td-avg-split.dat")).readline()
if not first.startswith("#"):
    sys.exit("FAIL: -c did not copy the column header to td-avg-split.dat")
meta = json.load(open(os.path.join(WORK, "td-avg.json")))
if meta["errors"]["split"]["file"] != "td-avg-split.dat" or meta["errors"]["std"]["file"] != "td-avg-std.dat":
    sys.exit(f"FAIL: provenance record {meta.get('errors')}")
# Without -e no spread files and no "errors" record
for fn in ("td-avg-std.dat", "td-avg-split.dat"):
    os.remove(os.path.join(WORK, fn))
run("-j")
if os.path.exists(os.path.join(WORK, "td-avg-split.dat")) or "errors" in json.load(open(os.path.join(WORK, "td-avg.json"))):
    sys.exit("FAIL: spread written without -e")
# Odd number of blocks is rejected
write("td.dat", f, 3)
write("td-ref.dat", r, 3)
p = run("-e", ok=False)
if "even number of blocks" not in p.stderr:
    sys.exit("FAIL: missing message for odd Nz:\n" + p.stderr)
print("tdavg -e: all checks passed")
