#!/bin/sh
set -eu
exec python3 - "$(dirname "$0")/ref" "${1:-out}" <<'PY'
import math, sys
from pathlib import Path
ref, out = map(Path, sys.argv[1:])
def files(d):
    return {p.name for pattern in ("even_*.dat", "odd_*.dat") for p in d.glob(pattern)}
names = files(ref)
if not names or files(out) != names:
    sys.exit(f"Sector file mismatch: {sorted(names ^ files(out))}")
for name in sorted(names):
    def levels(d):
        return [(int(n), float(e)) for n,e in (s.split() for s in (d/name).read_text().splitlines())]
    reference, result = levels(ref), levels(out)
    if not result or len(result) != len(reference):
        sys.exit(f"{name}: wrong number of levels")
    for (n,e),(m,f) in zip(reference, result):
        if n != m or not math.isclose(e, f, abs_tol=1e-9, rel_tol=1e-5):
            sys.exit(f"{name}: expected {n} {e}, found {m} {f}")
print(f"Matched {len(names)} sector files")
PY
