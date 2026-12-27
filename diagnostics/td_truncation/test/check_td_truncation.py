#!/usr/bin/env python3
"""Check the truncation-error estimate of the thermodynamics (td_truncation.dat).

    check_td_truncation.py NRG NRGINIT WORK_DIR

Runs nrginit++ and nrg for a small symmetric SIAM (U=0.2, Gamma=0.01, Lambda=2, Nmax=30) in WORK_DIR and checks:
  - one row per row of td at the same temperatures; zero estimates where the previous shell was not truncated;
    0 <= w < 1;
  - a stored reference value of max w (keepenergy=6);
  - that the estimated entropy and heat-capacity errors bound the actual errors from above, within a factor of 5, for
    keepenergy=5, 6, 7 (actual error: difference from a keepenergy=11 run), and decrease with keepenergy;
  - independence of the symmetry type (QS and QSZ);
  - no file without td_truncation, and zero estimates without truncation.
"""

import math
import shutil
import subprocess
import sys
from pathlib import Path

BASE = {
    "symtype": "QS",
    "model": "SIAM",
    "U": "0.2",
    "Gamma": "0.01",
    "delta": "0",
    "Lambda": "2.0",
    "Nmax": "30",
    "discretization": "Z",
    "z": "1.0",
    "keepenergy": "6",
    "keep": "20000",
    "prec_td": "16",
    "td_truncation": "true",
}

# max w of the base case; nrg 2026.12, macOS arm64 build.
REFERENCE_W = 9.212737e-03


def fail(msg):
    sys.exit("FAIL: " + msg)


def run(nrg, init, work, name, overrides):
    d = work / name
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    p = dict(BASE)
    p.update(overrides)
    lines = {k: f"{k}={v}\n" for k, v in p.items() if v is not None}
    (d / "param").write_text("[extra]\n" + "".join(lines.pop(k) for k in ("U", "Gamma", "delta")) + "\n[param]\n" + "".join(lines.values()))
    for exe in (init, nrg):
        r = subprocess.run([exe], cwd=d, capture_output=True, text=True)
        if r.returncode:
            fail(f"{name}: {exe} failed\n{r.stdout[-2000:]}{r.stderr[-2000:]}")
    (d / "nrg.log").write_text(r.stdout + r.stderr)
    return d, r.stdout


def table(path):
    return [[float(x) for x in l.split()] for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]


def check(name, d):
    est, td = table(d / "td_truncation.dat"), table(d / "td")
    if len(est) != len(td):
        fail(f"{name}: {len(est)} rows in td_truncation.dat, {len(td)} in td")
    for e, t in zip(est, td):
        N, ndx, T, truncated, w, dS, dC = e
        if not math.isclose(T, t[0], rel_tol=1e-9):
            fail(f"{name}: temperature {T} vs td {t[0]}")
        if not 0 <= w < 1:
            fail(f"{name}: w={w} at N={N}")
        if not truncated and (w, dS, dC) != (0, 0, 0):
            fail(f"{name}: nonzero estimate at N={N} without truncation")
    return est, td


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    nrg, init, work = str(Path(sys.argv[1]).resolve()), str(Path(sys.argv[2]).resolve()), Path(sys.argv[3]).resolve()
    work.mkdir(parents=True, exist_ok=True)

    d, log = run(nrg, init, work, "ref", {"keepenergy": "11", "td_truncation": None})
    if (d / "td_truncation.dat").exists():
        fail("td_truncation.dat written without td_truncation")
    ref = table(d / "td")
    iS, iC = len(ref[0]) - 1, len(ref[0]) - 3  # td columns: ... C F S

    est = {}
    for ek in ("5", "6", "7"):
        d, log = run(nrg, init, work, f"ek{ek}", {"keepenergy": ek})
        e, td = check(f"ek{ek}", d)
        if "td truncation estimate: max w=" not in log:
            fail(f"ek{ek}: no summary line on stdout")
        actS = max(abs(t[iS] - r[iS]) for t, r in zip(td, ref))
        actC = max(abs(t[iC] - r[iC]) for t, r in zip(td, ref))
        estS, estC = max(abs(x[5]) for x in e), max(abs(x[6]) for x in e)
        print(f"ek{ek}: |dS| actual {actS:.3e} estimate {estS:.3e}; |dC| actual {actC:.3e} estimate {estC:.3e}")
        if not (actS <= estS <= 5 * actS and actC <= estC <= 5 * actC):
            fail(f"ek{ek}: estimate does not bound the actual error within a factor of 5")
        est[ek] = (max(x[4] for x in e), estS, estC)
    if not (est["5"][1] > est["6"][1] > est["7"][1]):
        fail(f"estimate not decreasing with keepenergy: {est}")
    if not math.isclose(est["6"][0], REFERENCE_W, rel_tol=1e-5):
        fail(f"ek6: max w={est['6'][0]:.6e}, reference {REFERENCE_W:.6e}")
    print(f"ok bounds, monotonicity, reference max w={est['6'][0]:.6e}")

    d, _ = run(nrg, init, work, "qsz_ek6", {"symtype": "QSZ"})
    e_qsz, _ = check("qsz_ek6", d)
    e_qs = table(work / "ek6" / "td_truncation.dat")
    for a, b in zip(e_qs, e_qsz):
        for x, y in zip(a[4:], b[4:]):
            if not math.isclose(x, y, rel_tol=1e-6, abs_tol=1e-14):
                fail(f"QS vs QSZ at N={a[0]}: {a} vs {b}")
    print("ok QS and QSZ agree")

    d, log = run(nrg, init, work, "untruncated", {"Nmax": "5", "keep": "100000", "keepenergy": "-1"})
    e, _ = check("untruncated", d)
    if any(x[3] for x in e) or "max w=0.000e+00" not in log:
        fail("untruncated: truncation reported")
    print("ok zero without truncation")


if __name__ == "__main__":
    main()
