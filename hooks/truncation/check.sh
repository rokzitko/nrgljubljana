#!/bin/sh
set -eu
exec python3 - "$(dirname "$0")/ref" "${1:-out}" <<'PY'
import math, sys
from pathlib import Path
ref, out = map(Path, sys.argv[1:])
for name, energies in [("truncation.dat", {7,8,9}), ("clusters.dat", {2,3,4,5}), ("members.dat", {5})]:
    def rows(d):
        return [s.split() for s in (d/name).read_text().splitlines()]
    a,b = rows(ref),rows(out)
    if len(a) != len(b) or a[0] != b[0]:
        sys.exit(f"{name}: wrong header or row count")
    for i,(r,s) in enumerate(zip(a[1:],b[1:]),2):
        if len(r) != len(s):
            sys.exit(f"{name}:{i}: wrong column count")
        for j,(x,y) in enumerate(zip(r,s)):
            if j in energies and "NA" not in (x,y):
                ok = math.isclose(float(x),float(y),abs_tol=1e-9,rel_tol=1e-5)
            else:
                ok = x == y
            if not ok:
                sys.exit(f"{name}:{i}: expected {x}, found {y}")
print("Matched truncation decisions, cluster bounds and membership")
PY
