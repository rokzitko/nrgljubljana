"""Initialize a local AutoSym model and compare two complete shells with Fock-space ED."""

import argparse
from collections import defaultdict
from itertools import product
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

from prepare_siam import initialize
from validate_siam import require, run_nrg


SOURCE = Path(__file__).resolve().parents[2]
TOL = 1e-11
ZERO = 1e-10


def compare(name, actual, reference):
    a, b = np.asarray(actual), np.asarray(reference)
    require(a.size and a.shape == b.shape, f"{name}: shapes {a.shape} and {b.shape}")
    errors = np.abs(a - b)
    limits = TOL * np.maximum(1, np.abs(b))
    if not np.all(np.isfinite(errors) & (errors <= limits)):
        i = np.argmax(errors / limits)
        raise ValueError(f"{name}[{i}]: got {a.flat[i]}, expected {b.flat[i]}, error {errors.flat[i]:.4g}")
    return float(errors.max())


def check_chain(info, expected, backend, nmax=1):
    require(info["symtype"] == expected["symtype"] and
            [q["name"] for q in info["quantum_numbers"]] == expected["labels"], "wrong symmetry")
    require(info["channels"] == expected["channels"] and not info["substeps"] and
            info["Ninit"] == 0 and info["Nmax"] == nmax, "wrong channels or shell range")
    params = info["params"]
    selectors = ("old", "lanczos") if backend == "legacy" else ("rkpw", "rkpw")
    for key, value in zip(("tri", "tridiag_method"), selectors):
        require(params[key]["supplied"] and params[key]["value"] == value, f"expected {key}={value}")
    errors = [compare("T", float(params["T"]["value"]), expected["temperature"])]
    require(info["chain"].keys() == expected["chain"].keys(), "wrong Wilson tables")
    for name, rows in expected["chain"].items():
        actual = info["chain"][name]
        require(len(actual) == len(rows) == info["channels"], f"{name}: wrong channel count")
        for i, (row, ref) in enumerate(zip(actual, rows)):
            # A purely real pairing amplitude can also be serialized as a scalar.
            values = [complex(*v) if isinstance(v, list) else v for v in row]
            targets = [complex(*v) if isinstance(v, list) else v for v in ref]
            errors.append(compare(f"{name}/{i}", values, targets))
    return max(errors)


def check_shell(step, labels, record, block, shell):
    name = f"N={step}"
    require(record["N"] == step and record["nkept_states"] == shell["states"] and
            record["nkept"] == record["nlevels"] == len(record["levels"]) and record["Edisc"] is None,
            f"{name}: truncation or incomplete spectrum")
    errors = [compare(f"{name}/{key}", record[key], shell[field])
              for key, field in (("E0", "ground"), ("omega", "omega"), ("T", "omega"))]
    flow = defaultdict(list)
    for energy, sector, dimension, kept in record["levels"]:
        require(kept == 1 and len(sector) == len(labels), f"{name}: discarded or invalid sector {sector}")
        multiplicity = math.prod(q for q, label in zip(sector, labels) if label in ("II", "SS"))
        require(dimension == multiplicity > 0, f"{name}: wrong multiplicity for {sector}")
        flow[tuple(sector)].append(energy)

    # flow.jsonl rounds scaled levels to 12 digits. Use the 17-digit physical
    # gaps from annotated.dat for ED, matching multiplets without tie ordering.
    annotated = defaultdict(list)
    for line in block.splitlines():
        gap, *sector = line.split()
        annotated[tuple(map(int, sector))].append(float(gap))
    require(annotated.keys() == flow.keys(), f"{name}: flow and annotated sectors differ")
    expanded = defaultdict(list)
    for sector, gaps in annotated.items():
        compare(f"{name}/{sector}/flow", np.sort(flow[sector]), np.sort(gaps) / record["omega"])
        # SS and II store 2j+1. The reference uses doubled projections;
        # Abelian quantum numbers already have the solver's offset or modulus.
        axes = [range(1 - q, q, 2) if label in ("II", "SS") else (q,) for label, q in zip(labels, sector)]
        for projection in product(*axes):
            expanded[projection].extend(gaps)
    targets = {tuple(s["projection"]): s for s in shell["sectors"]}
    require(expanded.keys() == targets.keys() and len(targets) == len(shell["sectors"]) and
            sum(map(len, expanded.values())) == shell["states"], f"{name}: wrong projection space")
    for projection, ref in targets.items():
        gaps = np.sort(expanded[projection])
        errors.append(compare(f"{name}/{projection}/gaps", gaps, ref["gaps"]))
        errors.append(compare(f"{name}/{projection}/energies", gaps + record["E0"], ref["energies"]))
    return max(errors)


def check_table(path, references):
    header = [line[1:].split() for line in path.read_text().splitlines() if line.startswith("#")][-1]
    rows = np.loadtxt(path, ndmin=2)
    require(rows.shape == (len(references), len(header)) and len(header) == len(set(header)) and np.isfinite(rows).all(),
            f"{path.name}: malformed shell table")
    if path.name in ("custom", "customfdm"):
        require(set(header) == references[0].keys(), "wrong custom operators")
    return max(compare(f"{path.name}/{key}", rows[:, header.index(key)], [r[key] for r in references])
               for key in references[0])


def check_response(directory, response):
    prefix, pair = response["prefix"], response["pair"]
    bins = directory / f"{prefix}_FDM_dens_{pair}.bin"
    # reim=true: native (frequency, real weight, imaginary weight) triples.
    entries = np.frombuffer(bins.read_bytes(), dtype="=f8").reshape(-1, 3)
    require(entries.size and np.isfinite(entries).all(), f"{bins.name}: empty or nonfinite spectrum")
    energy, real, imag = entries.T
    weights = real + 1j * imag
    signed = [weights[mask].sum() for mask in (energy < -ZERO, np.abs(energy) <= ZERO, energy > ZERO)]
    rows = np.loadtxt(directory / f"{prefix}_FDMmats_dens_{pair}.dat", ndmin=2)
    ref = np.asarray(response["matsubara"])
    require(rows.shape == ref.shape == (4, 3), f"{pair}: expected four complex Matsubara rows")
    return max(compare(f"{pair}/weights", signed, [complex(*v) for v in response["weights"]]),
               compare(f"{pair}/omega", rows[:, 0], ref[:, 0]),
               compare(f"{pair}/G", rows[:, 1] + 1j * rows[:, 2], ref[:, 1] + 1j * ref[:, 2]))


def validate(directory, expected, backend):
    info = json.loads((directory / "flow.json").read_text())
    errors = [check_chain(info, expected, backend)]
    records = [json.loads(line) for line in (directory / "flow.jsonl").read_text().splitlines()]
    blocks = (directory / "annotated.dat").read_text().strip().split("\n\n")
    shells = expected["shells"]
    require(len(records) == len(blocks) == len(shells) == 2, "expected seed and first shell")
    for step, shell in enumerate(shells):
        errors.append(check_shell(step, expected["labels"], records[step], blocks[step], shell))
    errors.append(check_table(directory / "td", [s["thermal"] for s in shells]))
    if shells[0]["custom"]:
        errors.append(check_table(directory / "custom", [dict(T=s["omega"], **s["custom"]) for s in shells]))
    spectra = expected["spectra"]
    for tag, ext in (("FDM", "bin"), ("FDMmats", "dat")):
        files = {path.name for path in directory.glob(f"*_{tag}_dens_*.{ext}")}
        names = {f'{s["prefix"]}_{tag}_dens_{s["pair"]}.{ext}' for s in spectra}
        require(files == names and len(names) == len(spectra) > 0, f"{tag}: response mismatch {files ^ names}")
    errors.extend(check_response(directory, s) for s in spectra)
    return max(errors)


def check_complex_gap_rejection(directory, kernel):
    try:
        initialize(SOURCE, directory, kernel, None)
    except subprocess.CalledProcessError as error:
        log = (directory / "initialization.log").read_text()
        require(error.returncode == 1 and "rkpw superconducting-symmetry support requires" in log
                and "explicit finite constant bcsgap" in log and not (directory / "data").exists(),
                "unexpected initializer failure; see initialization.log")
        print("PASS: Mathematica RKPW rejected complex bath pairing before emitting data")
        return
    raise ValueError("Mathematica RKPW accepted complex pairing; enable the full ED comparison")


def stage_fixture(args, fixture):
    args.work_root.mkdir(parents=True, exist_ok=True)
    # The initializer also looks for model modules in the parent directory.
    directory = Path(tempfile.mkdtemp(dir=args.work_root.resolve(), prefix="autosym-")) / "run"
    directory.mkdir()
    print(f"{fixture.name}/{args.backend}: {directory}", flush=True)
    for module in ("model.m", "modeloperators.m", "customoperators.m"):
        shutil.copyfile(fixture / module, directory / module)
    subprocess.run([args.perl, SOURCE / "test/chain-backend.pl", "--backend", args.backend, "--mode", "initializer",
                    "--input", fixture / "param", "--output", directory / "param"], check=True)
    return directory


def run(args):
    fixture = args.fixture.resolve()
    expected = json.loads((fixture / "expected.json").read_text())
    directory = stage_fixture(args, fixture)
    if args.expect_complex_gap_rejection:
        require(args.kernel and args.backend == "rkpw" and
                any(complex(*v).imag for channel in expected["chain"]["delta"] for v in channel),
                "expected a Mathematica RKPW case with complex bath gaps")
        return check_complex_gap_rejection(directory, args.kernel)
    initialize(SOURCE, directory, args.kernel, args.initializer)
    run_nrg(args.nrg.resolve(), directory)
    error = validate(directory, expected, args.backend)
    print(f'PASS {expected["symtype"]}: {expected["shells"][1]["states"]} final states, '
          f'{len(expected["spectra"])} responses, max absolute ED error {error:.3g}')


def add_run_arguments(parser):
    parser.add_argument("--nrg", type=Path, required=True)
    parser.add_argument("--backend", choices=("legacy", "rkpw"), required=True)
    parser.add_argument("--perl", default="perl")
    parser.add_argument("--work-root", type=Path, required=True)
    frontend = parser.add_mutually_exclusive_group(required=True)
    frontend.add_argument("--kernel", type=Path)
    frontend.add_argument("--initializer", type=Path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_run_arguments(parser)
    parser.add_argument("--fixture", type=Path, required=True)
    parser.add_argument("--expect-complex-gap-rejection", action="store_true")
    args = parser.parse_args()
    try:
        run(args)
    except (OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError) as error:
        parser.exit(1, f"AutoSym validation failed: {error}\n")


if __name__ == "__main__":
    main()
