#!/bin/sh
set -eu
exec python3 - "$(dirname "$0")/ref/n_d.dat" "${1:-out}/n_d.dat" <<'PY'
import math, sys
from pathlib import Path
def read(p):
    return [s.split() for s in Path(p).read_text().splitlines()]
ref, out = map(read, sys.argv[1:])
if len(ref) != len(out) or ref[0] != out[0] or ref[2] != out[2]:
    sys.exit("Wrong ground-state sector or matrix dimensions")
for i in [1, *range(3,len(ref))]:
    k = 2 if i == 1 else 1
    a, b = ref[i], out[i]
    if len(a) != len(b) or a[:k] != b[:k]:
        sys.exit(f"Unexpected row {i+1}")
    for x,y in zip(map(float,a[k:]), map(float,b[k:])):
        if i >= 3:
            x,y = abs(x),abs(y)
        if not math.isclose(x,y,abs_tol=1e-9,rel_tol=1e-5):
            sys.exit(f"Row {i+1}: expected {x}, found {y}")
print("Matched sector, energies and absolute n_d matrix elements")
PY
