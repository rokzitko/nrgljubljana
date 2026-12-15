#!/usr/bin/env python3
"""Check the Python driver tdnrg/quench.py.

Usage: check_quench_driver.py BINDIR WORKDIR

1. A QS SIAM level quench prepared directly by nrginit++ (default) and from a template
   (template=True) gives the same O(t), for two values of z, also after z-averaging, and the same echo.
2. A complex calculation (U1, options=COMPLEX) with the model in a local file (files=...): the
   trace of the projected density matrix is 1 and O(0) equals the initial thermal value.
3. A quench of the bath through different Wilson-chain tables for the two runs (band=manual,
   files_initial/files_final; onsite energies of the chain switched on): the same exact identities,
   and O(t) changes.
Needs NumPy (exit 77 without it).
"""

import os
import shutil
import sys

try:
    import numpy as np
except ImportError:
    print("numpy not available: skipped")
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tdnrg"))
from quench import QuenchSetup, averaged, read_customfdm, read_header, run_quench  # noqa: E402

BASE = dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0, discretization="Z",
            Lambda=3.0, Nmax=12, tri="old", keep=150, keepenergy=-1, keepmin=0, ops="n_d n_d_ud", T=1e-3)


def main():
    bindir, work = (os.path.abspath(a) for a in sys.argv[1:3])
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    failures = []

    def check(cond, msg):
        print(("ok   " if cond else "FAIL ") + msg)
        if not cond:
            failures.append(msg)

    def identities(finals, names):
        for d in finals:
            fdm = read_customfdm(os.path.join(d, "..", "i", "customfdm"))
            for name in names:
                static, trace = read_header(os.path.join(d, f"tdnrg_{name}.dat"))
                o0 = np.loadtxt(os.path.join(d, f"tdnrg_{name}.dat"))[0, 1]
                if abs(trace - 1) > 1e-10 or abs(o0 - fdm[name]) > 1e-10:
                    return False
        return True

    times = np.concatenate(([0.0], np.logspace(-1, 4, 26)))
    initial, final = dict(U=0.5, eps=-0.25, Gamma=0.05), dict(U=0.5, eps=0.1, Gamma=0.05)
    with_work = dict(BASE, tdnrg_work="true")
    direct = run_quench(os.path.join(work, "direct"), QuenchSetup(with_work, initial, final), bindir, Nz=2, jobs=2)
    template = run_quench(os.path.join(work, "template"), QuenchSetup(with_work, initial, final, template=True), bindir, Nz=2, jobs=2)
    for d, t in zip(direct, template):
        a, b = np.loadtxt(os.path.join(d, "tdnrg_n_d.dat")), np.loadtxt(os.path.join(t, "tdnrg_n_d.dat"))
        check(np.max(np.abs(a - b)) < 1e-10, f"direct = template preparation ({os.path.basename(os.path.dirname(d))}, "
                                             f"max dev {np.max(np.abs(a - b)):.1e})")
        a, b = np.loadtxt(os.path.join(d, "tdnrg_echo.dat")), np.loadtxt(os.path.join(t, "tdnrg_echo.dat"))
        check(np.max(np.abs(a - b)) < 1e-10, "Loschmidt amplitude and echo: direct = template preparation")
    dev = np.max(np.abs(averaged(direct, "n_d", times)[0] - averaged(template, "n_d", times)[0]))
    check(dev < 1e-10, f"z-averaged: direct = template ({dev:.1e})")

    model = os.path.join(work, "mysiam.m")
    shutil.copy(os.path.join(HERE, "..", "..", "nrginit++", "models", "siam.m"), model)
    param = dict(BASE, symtype="U1", model="mysiam.m", variant="MAGFIELDXYZ", options="COMPLEX", keep=300, ops="SXd SZd n_d")
    setup = QuenchSetup(param, dict(U=0.5, delta=0.0, Gamma=0.05, Bx=0.02, By=0, Bz=0),
                        dict(U=0.5, delta=0.0, Gamma=0.05, Bx=0, By=0.02, Bz=0.01), files={"mysiam.m": model})
    finals = run_quench(os.path.join(work, "complex"), setup, bindir, Nz=1)
    check(identities(finals, ("SXd", "SZd", "n_d")), "complex, local model file: exact identities")
    O, _ = averaged(finals, "SZd", times)
    check(np.ptp(O) > 1e-3, f"complex: S_z(t) changes by {np.ptp(O):.3f}")

    # Bath quench: onsite energies zeta_n (n >= 1; zeta_0 = 0 for templates) are switched on in the final run.
    hop = [0.5 * (1 + 1 / 3) * 3 ** (-n / 2) for n in range(BASE["Nmax"] + 1)]  # Wilson-like hoppings
    tables = {}
    for name, zeta in (("flat", [0.0] * len(hop)), ("shifted", [0.0] + [0.3 * h for h in hop[1:]])):
        tables[name] = {}
        for table, values in (("xi", hop), ("zeta", zeta), ("theta", [2.0])):
            path = os.path.join(work, f"{table}_{name}.dat")
            open(path, "w").write("".join(f"{v!r}\n" for v in values))
            tables[name][f"{table}.dat"] = path
    param = dict(BASE, band="manual", tri="manual")
    setup = QuenchSetup(param, initial, initial, files_initial=tables["flat"], files_final=tables["shifted"])
    finals = run_quench(os.path.join(work, "bath"), setup, bindir, Nz=1)
    check(identities(finals, ("n_d", "n_d_ud")), "bath quench through chain tables: exact identities")
    O, static = averaged(finals, "n_d", times)
    check(abs(static - O[0]) > 1e-3, f"bath quench: n_d relaxes from {O[0]:.4f} to {static:.4f}")

    print("quench driver:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
