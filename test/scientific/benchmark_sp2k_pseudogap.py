#!/usr/bin/env python3
"""Bath-subtracted thermodynamics of the spin-1/2 two-channel pseudogap Kondo model."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import time

import numpy as np

from validate_spin1_kondo import run_command
from validate_spin1_kondo_cross import read_native_seed


def calculate(args, case):
    r, j = case
    work = args.work_root / ("r"+np.format_float_positional(r, trim="-")) / (
        "bath" if j is None else "J"+np.format_float_positional(j, trim="-"))
    param = f"""[param]
symtype=SP2KSU2
band=powerlaw
exponent={r}
bandrescale=1
Lambda={args.lam}
z={args.z}
discretization=Z
tridiag_method=rkpw
mMAX={args.sites+12}
Nmax={args.sites-1}
calc0=true
betabar=1.25
keep=2000
keepenergy={args.cutoff}
diag=dsyev
fixeps=1e-10
dumpgroups=false
dumpannotated=20
dumpprecision=17
width_td=26
prec_td=17
[extra]
channels=2
spin=1/2
jz={0 if j is None else j}
"""
    reuse = args.resume and work.exists()
    if reuse and (work / "param").read_text() != param:
        raise ValueError(f"{work}: cannot resume with different inputs")
    if not args.analyze and not (reuse and (work / "DONE").is_file()):
        start = time.monotonic()
        work.mkdir(parents=True, exist_ok=reuse)
        (work / "param").write_text(param)
        command = [args.build / "tools/instantiate", "--sp2k-kondo"]
        run_command(command + (["--bath-only"] if j is None else []), work, "init.log")
        run_command([args.build / "c++/nrg"], work, "run.log")
        print(f"{work}: {time.monotonic()-start:.1f} s", flush=True)
    if (work / "param").read_text() != param or not (work / "DONE").is_file() or "WARNING:" in (work / "run.log").read_text():
        raise ValueError(f"{work}: check inputs, completion marker and solver warnings")
    path = work / "td"
    names, = [line.split()[1:] for line in path.read_text().splitlines() if line.split()[:2] == ["#", "T"]]
    td = np.loadtxt(path)
    if td.shape != (args.sites, len(names)) or not np.isfinite(td).all():
        raise ValueError(f"{path}: invalid thermodynamics")
    seed = read_native_seed(work / "data", "SP2KSU2", 2, args.sites)
    np.testing.assert_array_equal(seed.zeta, 0)
    np.testing.assert_array_equal(seed.xi[0], seed.xi[1])
    splitting = None
    if j is not None:
        blocks = (work / "annotated.dat").read_text().strip().split("\n\n")
        if len(blocks) != args.sites:
            raise ValueError(f"{work}: incomplete spectrum")
        levels = {}
        for line in blocks[-1].splitlines():
            e, *labels = line.split()
            levels.setdefault(tuple(map(int, labels)), float(e))
        # Lowest spin triplet and singlet in the fundamental Sp(4) sector.
        splitting = levels[3, 1, 0] - levels[1, 1, 0]
    return td[:, [names.index(field) for field in ("T", "S", "Tchi_z")]], seed.xi[0], splitting


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, type=Path)
    parser.add_argument("--work-root", required=True, type=Path)
    parser.add_argument("--exponents", type=float, nargs="+", required=True)
    parser.add_argument("--exchange", type=float, nargs="+", required=True)
    parser.add_argument("--lambda", dest="lam", type=float, default=4.)
    parser.add_argument("--z", type=float, default=1.)
    parser.add_argument("--cutoff", type=float, default=8.)
    parser.add_argument("--sites", type=int, default=128)
    parser.add_argument("--jobs", type=int, default=1)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--analyze", action="store_true")
    mode.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if args.sites < 16 or args.sites % 2:
        parser.error("--sites must be even and at least 16")
    args.build = args.build.resolve()
    for key in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    cases = [(r, j) for r in args.exponents for j in [None, *args.exchange]]
    with ThreadPoolExecutor(args.jobs) as pool:
        runs = dict(zip(cases, pool.map(lambda case: calculate(args, case), cases), strict=True))
    with (args.work_root / "shells.tsv").open("w") as shells, (args.work_root / "summary.tsv").open("w") as out:
        print("r\tJ\tN\tT\tS_imp\tTchi_imp", file=shells)
        print("r\tJ\tS_imp\tTchi_imp\tdrift_S\tdrift_Tchi\ttriplet_minus_singlet", file=out)
        for r in args.exponents:
            bath, bath_xi, _ = runs[r, None]
            for j in args.exchange:
                full, xi, splitting = runs[r, j]
                np.testing.assert_array_equal(xi, bath_xi)
                np.testing.assert_array_equal(full[:, 0], bath[:, 0])
                imp = full[:, 1:] - bath[:, 1:]
                for n, (s, chi) in enumerate(imp):
                    print(r, j, n, full[n, 0], s, chi, sep="\t", file=shells)
                mean = imp[-8:].mean(axis=0)
                print(r, j, *mean, *(mean - imp[-16:-8].mean(axis=0)), splitting, sep="\t", file=out)


if __name__ == "__main__":
    main()
