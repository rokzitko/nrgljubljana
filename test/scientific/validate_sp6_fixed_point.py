#!/usr/bin/env python3
"""Ground multiplets and residual entropy of the Sp(6) fundamental Kondo model."""

import argparse
import math
from pathlib import Path
import tempfile

from benchmark_sp2k_fundamental import parameters
from validate_spin1_kondo import compare, run_command, run_solver


SITES = 32
WINDOW = 8


def solve(args, root, *, bath):
    work = root / ("bath" if bath else "impurity")
    work.mkdir()
    (work/"param").write_text(parameters(k=3, last=SITES-1, lam=4., cutoff=8., bath=bath))
    command = [args.instantiate, "--sp2k-fundamental-kondo"]
    run_command(command + (["--bath-only"] if bath else []), work, "init.log")
    flow, td, _ = run_solver(args.nrg, work, SITES)
    return flow, td


def check_fixed_point(flow, full, bath):
    for sites, shell in enumerate(flow[-WINDOW:], start=SITES-WINDOW+1):
        # A single Sp singlet: SS = 2I+1 is the full ground degeneracy.
        expected = (3 if sites % 2 else 2, 0, 0, 0)
        if len(shell) < 2:
            raise AssertionError(f"{sites} bath sites: missing first excited multiplet")
        (e0, sector), (e1, _) = shell[:2]
        if sector != expected or not (abs(e0) <= 1e-10 and math.isfinite(e1) and e1 > 1e-10):
            raise AssertionError(f"{sites} bath sites: expected isolated ground sector {expected}, found {shell[:2]}")

    compare(full["T"], bath["T"], "impurity and bath temperature grids", atol=0)
    plateau = (full["S"][-WINDOW:] - bath["S"][-WINDOW:]).mean()
    target = math.log((1+math.sqrt(5))/2)
    # At keepenergy=8 the measured cutoff bias is -2.63e-4 in units of k_B.
    compare(plateau, target, "Sp(6) parity-averaged residual entropy", atol=5e-4)
    print(f"Sp(6), bath sites {SITES-WINDOW+1}–{SITES}: S_imp/k_B={plateau:.8f}, CFT={target:.8f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("instantiate", "nrg"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        flow, full = solve(args, Path(tmp), bath=False)
        _, bath = solve(args, Path(tmp), bath=True)
        check_fixed_point(flow, full, bath)
