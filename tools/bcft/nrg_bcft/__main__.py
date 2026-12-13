import argparse
import csv
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import tempfile

from .theory import operators, spectrum


def table(rows, stream, columns=()):
    writer = csv.DictWriter(stream, fieldnames=rows[0].keys() if rows else columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


def analyze(args):
    from .analysis import compare_grids, extrapolate, match_run, targets
    from .inputs import read_run

    if not 0 < args.tolerance < float("inf") or args.window < 4 or not 0 <= args.spin_tolerance < float("inf"):
        raise ValueError("Match tolerance must be positive, spin tolerance nonnegative and fit window >=4")
    limit = args.grade if args.max_gap is None else args.max_gap
    if not math.isfinite(limit) or not 0 <= limit < args.grade+1:
        raise ValueError("Require 0 <= max-gap < grade+1 for complete towers")
    sources = [args.path, *args.compare]
    runs = [read_run(p.resolve(), args.spectrum, args.spin, args.spin_tolerance) for p in sources]
    k, s = runs[0].k, runs[0].spin2
    if any((run.k, run.spin2) != (k, s) for run in runs):
        raise ValueError("Compared grids must have identical k and impurity spin")
    exact = {odd: spectrum(k, s, args.grade, odd=odd) for odd in (False, True)}
    by_sector = {odd: targets(states, limit) for odd, states in exact.items()}
    parity = {False: "even", True: "odd"}
    grounds = {parity[odd]: float(states[0].weight) for odd, states in exact.items()}
    data = dict(channels=k, spin=str(Fraction(s, 2)), grade=args.grade, limit=limit, tolerance=args.tolerance,
                spin_tolerance=args.spin_tolerance, window=args.window,
                towers={parity[odd]: [s.row() for s in states] for odd, states in exact.items()},
                operators=operators(k, s, args.grade), runs=[])
    for run in runs:
        matches, coverage = match_run(run, by_sector, limit, args.tolerance)
        fits = extrapolate(run, matches, coverage, args.window, grounds)
        data["runs"].append({"source": run.source, "lambda": run.lam, "cutoff": run.cutoff,
                             "coverage": coverage, "matches": matches, "fits": fits})
    data["comparisons"] = compare_grids(data["runs"])
    out = args.output
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError(f"{out}: choose a fresh analysis directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    empty_columns = {
        "fits": "source parity spin2 dynkin gap model first last gap_limit weight_limit exponent rms window_shift residual",
        "comparisons": "other parity spin2 dynkin gap model main_limit other_limit shift",
    }
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        staged = Path(tmp)/"analysis"
        staged.mkdir()
        for name in ("coverage", "matches", "fits", "comparisons", "operators"):
            rows = data[name] if name in data else [dict(source=r["source"], **v) for r in data["runs"] for v in r[name]]
            with (staged/f"{name}.tsv").open("w") as stream:
                table(rows, stream, empty_columns.get(name, "").split())
        (staged/"analysis.json").write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
        staged.rename(out)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="nrg-bcft", description="Metallic multichannel spin Kondo boundary spectra")
    sub = parser.add_subparsers(dest="command", required=True)
    for cmd in ("towers", "operators", "analyze"):
        p = sub.add_parser(cmd)
        p.add_argument("--grade", type=int, default=3, help="maximum total current grade (default: 3)")
        if cmd != "analyze":
            p.add_argument("--channels", type=int, required=True)
            p.add_argument("--spin", required=True, help="physical impurity spin, e.g. 3/2")
        if cmd == "towers":
            p.add_argument("--fusion", choices=("free", "single", "double"), default="single")
            p.add_argument("--parity", choices=("even", "odd", "both"), default="both", help="number of bath sites")
        elif cmd == "analyze":
            p.add_argument("path", type=Path)
            p.add_argument("--output", type=Path, required=True)
            p.add_argument("--compare", type=Path, nargs="+", default=[], metavar="RUN")
            p.add_argument("--spectrum", help="TSV name for case.json inputs (default: ljubljana.tsv)")
            p.add_argument("--spin", help="override input spin; use 0 for a bath-only strip")
            p.add_argument("--max-gap", type=float, help="dimensionless comparison ceiling (default: grade)")
            p.add_argument("--tolerance", type=float, default=.15, help="absolute matching gate in strip units")
            p.add_argument("--spin-tolerance", type=float, default=1e-8, help="energy tolerance for assembling Sz multiplets")
            p.add_argument("--window", type=int, default=8, help="final consecutive shells per parity for fits")
    p = sub.add_parser("report")
    p.add_argument("path", type=Path, help="saved analysis directory")
    p.add_argument("--format", default="pdf,svg,tex")
    args = parser.parse_args(argv)
    try:
        if args.command == "analyze":
            analyze(args)
        elif args.command == "report":
            from .report import render
            render(json.loads((args.path/"analysis.json").read_text()), args.path, args.format)
        else:
            j = 2*Fraction(args.spin)
            if j.denominator != 1:
                raise ValueError("Spin must be an integer or half-integer")
            if args.command == "operators":
                table(operators(args.channels, int(j), args.grade), sys.stdout)
            else:
                ends = {"free": 0, "single": 1, "double": 2}[args.fusion]
                parities = ("even", "odd") if args.parity == "both" else (args.parity,)
                table([dict(parity=p, **s.row()) for p in parities
                       for s in spectrum(args.channels, int(j), args.grade, odd=p == "odd", boundaries=ends)], sys.stdout)
    except (ValueError, KeyError, OSError, StopIteration, IndexError, ZeroDivisionError) as error:
        parser.exit(2, f"nrg-bcft: {error}\n")


if __name__ == "__main__":
    main()
