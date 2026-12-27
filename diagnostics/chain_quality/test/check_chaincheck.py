#!/usr/bin/env python3
"""Check chaincheck.py, the Wilson-chain reconstruction of the hybridization density.

    check_chaincheck.py NRGINIT ADAPT NRG WORK_DIR

  - the log-Gaussian kernel has unit weight, and the broadened flat band equals exp(-b^2/4)/2 away from the band edges;
  - flat-band Wilson chains ('z' block of data, Lambda=4, Nz=4) reproduce the flat band (deviation < 1e-4 for
    |omega| < 0.1, exit code 0);
  - a tabulated asymmetric bath with a resonance (band=asymode, adapt, tri=cpp): the star of data and the chain of
    flow.json reproduce Delta.dat (exit code 0); a 5% distortion of Delta.dat and a flat-band reference are
    detected (exit code 1).
"""

import math
import shutil
import subprocess
import sys
from pathlib import Path

try:
    import numpy as np
except ImportError:
    print("numpy is not available: skipped")
    sys.exit(77)

HERE = Path(__file__).resolve().parent
CHAINCHECK = HERE.parent / "chaincheck.py"
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))
import chaincheck  # noqa: E402


def fail(msg):
    sys.exit("FAIL: " + msg)


def sh(cmd, cwd, ok=True):
    r = subprocess.run([str(c) for c in cmd], cwd=cwd, capture_output=True, text=True)
    if ok and r.returncode:
        fail(f"{cmd} failed in {cwd}\n{r.stdout[-2000:]}{r.stderr[-2000:]}")
    return r


def check(work, args, expect):
    r = sh([sys.executable, CHAINCHECK, *args], work, ok=False)
    if r.returncode != expect:
        fail(f"chaincheck {' '.join(map(str, args))}: exit code {r.returncode}, expected {expect}\n{r.stdout}{r.stderr}")
    return r.stdout


def table(path):
    return np.loadtxt(path, comments="#")


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    init, adapt, nrg = (Path(a).resolve() for a in sys.argv[1:4])
    work = Path(sys.argv[4]).resolve()
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)

    # Kernel and continuous broadening
    b = 0.3
    w = np.geomspace(1e-12, 1e3, 20000)
    K = chaincheck.kernel(w, np.array([1e-3, -1e-3]), b)
    weight = np.trapezoid(K[:, 0], w) if hasattr(np, "trapezoid") else np.trapz(K[:, 0], w)
    if abs(weight - 1) > 1e-6 or np.any(K[:, 1] != 0):
        fail(f"kernel weight {weight}")
    x = np.array([-1e-3, 1e-6, 1e-2])
    flat = chaincheck.broaden_continuous(x, lambda e: np.where(np.abs(e) <= 1, 0.5, 0.0), b, -1, 1, 1e-12)
    if np.max(np.abs(flat / (0.5 * math.exp(-b * b / 4)) - 1)) > 1e-6:
        fail(f"broadened flat band {flat}")
    print("ok kernel")

    # Flat band, Wilson chains in data
    dirs = []
    for i in range(1, 5):
        d = work / f"flat{i}"
        d.mkdir()
        (d / "param").write_text("[extra]\nU=0.2\nGamma=0.01\ndelta=0\n\n[param]\nsymtype=QS\nmodel=SIAM\nLambda=4\nNmax=30\n"
                                 f"discretization=Z\nz={i / 4}\nkeep=100\n")
        sh([init], d)
        dirs.append(d)
    out = check(work, ["--flat", "--out", "flat.dat", *dirs], 0)
    t = table(work / "flat.dat")
    inner = np.abs(t[:, 0]) < 0.1
    if np.max(np.abs(t[inner, 3])) > 1e-4 or "(chain)" not in out:
        fail(f"flat band: interior deviation {np.max(np.abs(t[inner, 3]))}\n{out}")
    print(f"ok flat band, interior deviation {np.max(np.abs(t[inner, 3])):.2e}")

    # Tabulated bath: asymmetric background with a resonance at 0.02
    e = np.concatenate([-np.geomspace(1, 1e-8, 800), np.geomspace(1e-8, 1, 800)])
    g = 0.05 * (1 + 0.6 * e) + 0.05 * 0.005 ** 2 / ((e - 0.02) ** 2 + 0.005 ** 2)
    np.savetxt(work / "Delta.dat", np.c_[e, g])
    np.savetxt(work / "Delta_distorted.dat", np.c_[e, g * (1 + 0.05 * np.tanh(e / 1e-3))])
    param = ("[extra]\nU=0.2\nGamma=-999\ndelta=0\n\n[param]\nsymtype=QS\nmodel=SIAM\nband=asymode\ndos=Delta.dat\nsolpath=.\n"
             "discretization=Z\nLambda=2\nNmax=30\nkeep=100\nT=1e-8\ntri=cpp\ntridiag_method=lanczos\nmMAX=80\n"
             "dumpflow=10\n")
    (work / "param").write_text(param)
    sh([adapt, "P"], work)
    sh([adapt, "N"], work)
    dirs = []
    for i in range(1, 5):
        d = work / f"asym{i}"
        d.mkdir()
        (d / "param").write_text(param.replace("Lambda=2\n", f"Lambda=2\nz={i / 4}\n"))
        for f in ("Delta.dat", "FSOL.dat", "FSOLNEG.dat"):
            shutil.copy(work / f, d / f)
        sh([init], d)
        dirs.append(d)
    data = [d / "data" for d in dirs]
    out = check(work, ["--dos", "Delta.dat", "--tol", "0.01", "--out", "star.dat", *data], 0)
    if "(star)" not in out:
        fail("tri=cpp data not read as a star\n" + out)
    check(work, ["--dos", "Delta_distorted.dat", "--tol", "0.01", "--out", "distorted.dat", *data], 1)
    check(work, ["--flat", "--tol", "0.01", "--out", "wrongref.dat", *data], 1)
    print("ok tabulated bath (star), distortion and wrong reference detected")

    for d in dirs:
        sh([nrg], d)
    out = check(work, ["--dos", "Delta.dat", "--tol", "0.01", "--out", "chain.dat", *dirs], 0)
    if "(chain)" not in out:
        fail("flow.json not read as a chain\n" + out)
    print("ok tabulated bath (chain from flow.json)")


if __name__ == "__main__":
    main()
