"""Verify every registered NRG symmetry against independent finite-chain ED."""

import argparse
import json
import os
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from dataclasses import dataclass
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np
from exact import FREQUENCIES, MESH, bath_correction, diagonalize, kondo_ed
from models import MODELS, TEMPERATURE, Case, impurity_spins, write_input
from observables import CTESTS
from report import write_report

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ENERGY_TOL = 1e-11
THERMAL_TOL = 1e-11
RESPONSE_TOL = 1e-11
FLOW_TOL = 5e-11  # 12 significant figures in flow.jsonl


def require(condition, message):
    if not condition:
        raise ValueError(message)


def registry():
    entries = {}
    for line in (ROOT / "c++/symmetries.def").read_text().splitlines():
        if not line.lstrip().startswith("NRG_SYMMETRY"):
            continue
        match = re.match(r"\s*NRG_SYMMETRY\s*\(\s*(\w+)\s*,\s*\w+\s*,\s*(\w+)\s*,", line)
        require(match, f"unparsed registry entry: {line}")
        name, group = match.groups()
        require(name not in entries, f"duplicate registry name: {name}")
        entries[name] = group
    require(entries, "empty symmetry registry")
    return entries


def spin_weights(dimension):
    require(dimension > 0, f"invalid SU(2) dimension {dimension}")
    return range(1 - dimension, dimension, 2)


def symplectic_weights(dynkin):
    """Channel charges of the components of one Sp(2k) irrep."""
    require(min(dynkin) >= 0, f"negative Dynkin label in {dynkin}")
    hi = kondo_ed.high_weight(tuple(dynkin))
    weights = []
    for q in product(range(-hi[0], hi[0] + 1), repeat=len(hi)):
        weights.extend([q] * kondo_ed.weight_count(hi, kondo_ed.dominant(q)))
    return weights


@cache
def expanded(name, labels, irrep):
    """Physical weights in one reduced level. Keep repeated weights."""
    if name.startswith("SP2K"):
        spin, dynkin = ((), irrep) if name == "SP2K" else (irrep[:1], irrep[1:])
        if name in ("SP2KSU2", "SP2KGSU2"):
            spin = spin_weights(*spin)
        elif name in ("SP2KSZ", "SP2KGSZ"):
            spin = [spin[0] - 1]
        # The grouped model has two groups of one channel each.
        factors = [symplectic_weights([a]) for a in dynkin] if name.startswith("SP2KG") else [symplectic_weights(dynkin)]
        charges = [sum(q, ()) for q in product(*factors)]
        return charges if name == "SP2K" else [(m, *q) for m in spin for q in charges]
    factors = []
    for label, value in zip(labels, irrep, strict=True):
        if label in ("SS", "II", "II1", "II2", "JJ"):
            factors.append(spin_weights(value))
        elif label == "T":
            factors.append(range(-value, value + 1))
        elif label == "SSZ":
            if name in ("QSZ4", "SPZ4"):
                require(0 <= value < 4, f"invalid Z4 label {value}")
                factors.append([(value - 1) % 4])
            else:
                factors.append([value - 1])
        else:
            factors.append([value])
    weights = list(product(*factors))
    if name == "ISO2LR":
        # Reflection anticommutes with I_- on opposite sublattices.
        return [(q, m, p * (-1)**((irrep[0] - 1 - q)//2)) for q, m, p in weights]
    return weights


def read_table(path, sites):
    header, = [line[1:].split() for line in path.read_text().splitlines()
               if line.startswith("#") and line[1:].split()[:1] == ["T"]]
    rows = np.loadtxt(path, ndmin=2)
    require(len(set(header)) == len(header) and rows.shape == (sites, len(header)),
            f"unexpected {path.name} table: {header}, shape {rows.shape}")
    require(np.isfinite(rows).all(), f"nonfinite {path.name}")
    return [dict(zip(header, row)) for row in rows]


def run_command(directory, command):
    log = directory / (command[0].name + ".log")
    with log.open("w") as out:
        result = subprocess.run(command, cwd=directory, stdout=out, stderr=subprocess.STDOUT, timeout=180, check=False)
    if result.returncode:
        tail = " ".join(log.read_text(errors="replace").splitlines()[-5:])
        raise RuntimeError(f"{command[0].name} exited {result.returncode}: {tail[-350:]}")


def run_solver(case, build, directory):
    directory.mkdir()
    write_input(case, directory, bath_correction(case))
    init = [build / "tools/instantiate", "--sp2k-kondo"] if case.kondo else [build / "nrginit++/nrginit++"]
    run_command(directory, init)
    run_command(directory, [build / "c++/nrg"])
    require((directory / "DONE").is_file(), "missing DONE")


@dataclass
class Result:
    name: str
    mode: str
    spin: float | None = None
    status: str = "FAIL"
    reason: str = ""
    states: int = 0
    sectors: int = 0
    energy: float = 0.
    thermal: float = 0.
    local: float = 0.
    mats: float = 0.
    bins: float = 0.
    flow: float = 0.
    td_fields: tuple[str, ...] = ()


def tensor_correlation(case, directory, n, temperature):
    """Extract sum_a (J_a/J_0) <Sz_imp sz_a> at site zero from the unpatched first moment of the solver's spin tensor."""
    import h5py

    def multiplicity(label):
        ss, *dynkin = map(int, label.split("_"))
        irreps = [(a,) for a in dynkin] if case.grouped else [tuple(dynkin)]
        return ss * int(np.prod([kondo_ed.dimension(irrep) for irrep in irreps]))

    with h5py.File(directory / "raw.h5", "r") as raw:
        shell = raw[str(n)]
        energy = {k: block["absenergy_zero"][()] for k, block in shell["eigen"].items()}
        boltzmann = {k: np.exp(-e / temperature) for k, e in energy.items()}
        z = sum(multiplicity(k) * w.sum() for k, w in boltzmann.items())
        total, first = 0., 0.
        for bra, group in shell["t/S_imp"].items():
            for ket, data in group.items():
                matrix = data["matrix"][()]
                if case.complex_data:
                    matrix = matrix + 1j * data["matrix-imag"][()]
                gap = energy[bra][:, None] - energy[ket]
                require(matrix.shape == gap.shape, f"N={n}: invalid S_imp block {bra}, {ket}")
                # Rank one, one Cartesian component, summed over physical spin and bath partners.
                weights = (multiplicity(bra) / 3) * np.abs(matrix)**2 * (boltzmann[ket] / z)
                total += weights.sum()
                first += np.sum(weights * gap)
    require(abs(total - case.spin*(case.spin+1)/3) <= THERMAL_TOL, f"N={n}: spin equal-time weight {total}")
    return -first / case.coupling["jz"][0]  # <[Sz_imp,[H,Sz_imp]]>/2 = -sum_a J_a <Sz_imp sz_a> by isotropy


def check_grid(label, rows, grid, values):
    require(rows.shape == (len(grid), 3) and np.isfinite(rows).all(), f"invalid {label} data")
    require(np.max(np.abs(rows[:, 0] - grid)) < 1e-13, f"incorrect {label} frequency grid")
    require(np.max(np.abs(values[grid > MESH[0]])) > 1e-6, f"no resolved finite-frequency {label} signal in ED")
    actual = rows[:, 1] + 1j * rows[:, 2]
    errors = np.abs(actual - values)
    i = errors.argmax()
    require(errors[i] <= RESPONSE_TOL,
            f"{label} at {grid[i]:.12g}: {actual[i]:.16g}, ED={values[i]:.16g}, error={errors[i]:.3g}")
    return errors[i]


def check_response(case, directory, shells, result):
    expected, = shells
    if case.fdm:
        td, = read_table(directory / "tdfdm", 1)
        require(td.keys() == expected.tdfdm.keys() and abs(td["T"] - TEMPERATURE) < 1e-14,
                "unexpected tdfdm fields or temperature")
        for key, value in expected.tdfdm.items():
            error = abs(td[key] - value)
            require(error <= THERMAL_TOL, f"tdfdm {key}={td[key]:.16g}, ED={value:.16g}")
            result.thermal = max(result.thermal, error)
        if not case.kondo:
            row, = read_table(directory / "customfdm", 1)
            require(row.keys() == {"T", case.probe} and abs(row["T"] - TEMPERATURE) < 1e-14,
                    "unexpected customfdm fields or temperature")
            error = abs(row[case.probe] - expected.local)
            require(error <= THERMAL_TOL, f"customfdm {case.probe}={row[case.probe]:.16g}, ED={expected.local:.16g}")
            result.local = max(result.local, error)

    prefix = ("spin" if case.tensor else "corr") + ("_FDM" if case.fdm else "_FT")
    suffix = f"_dens_{case.probe}-{case.probe}"
    mats = np.loadtxt(directory / f"{prefix}mats{suffix}.dat", ndmin=2)
    path = directory / f"{prefix}{suffix}.bin"
    require(path.stat().st_size == 2 * len(MESH) * 3 * 8, f"wrong size of {path.name}")
    bins = np.fromfile(path, dtype=np.float64).reshape(-1, 3)
    result.mats = check_grid("Matsubara", mats, FREQUENCIES, expected.mats)
    result.bins = check_grid("bins", bins, np.r_[MESH, -MESH], np.r_[expected.bins, -expected.bins])


def check_shell(case, n, record, annotated, td, custom, result):
    reference, scale, expected_td, probe, response = diagonalize(case, n + 1)
    dimension = sum(map(len, reference.values()))
    mult = int(2*case.spin + 1) if case.kondo else 1
    require(dimension == mult * (2 if case.spinless else 4)**(case.channels * (n + 1)),
            f"N={n}: incomplete ED space")
    levels = record["levels"]
    require(record["N"] == n and len(levels) == record["nlevels"] == record["nkept"]
            and record["nkept_states"] == dimension and record["Edisc"] is None,
            f"N={n}: missing levels or truncation (expected {dimension} states)")
    require(abs(record["omega"] - scale) < 1e-14 and abs(record["T"] - expected_td["T"]) < 1e-14,
            f"N={n}: incorrect shell scale or temperature")
    ground = min(v[0] for v in reference.values())
    require(abs(record["E0"] - ground) <= ENERGY_TOL,
            f"N={n}: E0={record['E0']}, ED={ground:.16g}")
    by_weight = defaultdict(list)
    for entry, line in zip(levels, annotated.splitlines(), strict=True):
        excitation, labels, mult, kept = entry
        energy, *qns = line.split()
        energy = float(energy)
        require(kept == 1 and labels == list(map(int, qns)) and len(labels) == len(case.labels),
                f"N={n}: inconsistent flow or discarded level: {line}")
        require(all(type(q) is int for q in labels) and type(mult) is int and mult > 0,
                f"N={n}: invalid multiplet: {entry}")
        delta = abs(energy - (record["E0"] + scale * excitation))
        require(delta <= FLOW_TOL, f"N={n}: inconsistent absolute and scaled energies: {entry} vs {line}")
        result.flow = max(result.flow, delta)
        weights = expanded(case.name, case.labels, tuple(labels))
        require(len(weights) == mult, f"N={n}: {labels} has multiplicity {mult}, expected {len(weights)}")
        for key in weights:
            by_weight[key].append(energy)

    require(reference.keys() == by_weight.keys(),
            f"N={n}: unmatched sector(s): {sorted(reference.keys() ^ by_weight.keys())[:5]}")
    for key, values in reference.items():
        observed = np.sort(by_weight[key])
        require(len(observed) == len(values),
                f"N={n}, sector {key}: {len(observed)} states, ED {len(values)}")
        errors = np.abs(observed - values)
        i = errors.argmax()
        require(errors[i] <= ENERGY_TOL,
                f"N={n}, sector {key}, level {i}: E={observed[i]:.16g}, ED={values[i]:.16g}")
        result.energy = max(result.energy, errors[i])
    require(td.keys() == expected_td.keys(), f"N={n}: unexpected td fields: {td.keys() ^ expected_td.keys()}")
    require(abs(td["T"] - expected_td["T"]) < 1e-14, f"N={n}: incorrect td temperature")
    for key, value in expected_td.items():
        error = abs(td[key] - value)
        require(error <= THERMAL_TOL, f"N={n}: {key}={td[key]:.16g}, ED={value:.16g}")
        result.thermal = max(result.thermal, error)
    if case.tensor:
        observed_mean = custom
    else:
        require(custom.keys() == {"T", case.probe} and abs(custom["T"] - expected_td["T"]) < 1e-14,
                f"N={n}: unexpected custom fields or temperature")
        observed_mean = custom[case.probe]
    error = abs(observed_mean - probe)
    require(error <= THERMAL_TOL, f"N={n}: local mean={observed_mean:.16g}, ED={probe:.16g}")
    result.local = max(result.local, error)
    result.sectors += len(reference)
    result.states += dimension
    return response


def compare(case, directory, result):
    meta = json.loads((directory / "flow.json").read_text())
    complex_seed = "# COMPLEX" in (directory / "data").read_text().splitlines()
    require(complex_seed == case.complex_data and
            meta["params"]["diag"]["value"] == ("zheevd" if case.complex_data else "dsyevd"),
            "wrong arithmetic or diagonalizer")
    require(meta["symtype"] == case.name and meta["channels"] == case.channels
            and meta["Ninit"] == 0 and meta["Nmax"] == case.sites - 1 and not meta["substeps"],
            "wrong symmetry or chain geometry")
    labels = tuple(q["name"] for q in meta["quantum_numbers"])
    require(labels == case.labels, f"labels {labels}, expected {case.labels}")
    td = read_table(directory / "td", case.sites)
    custom = ([tensor_correlation(case, directory, n, row["T"]) for n, row in enumerate(td)]
              if case.tensor else read_table(directory / "custom", case.sites))
    records = (directory / "flow.jsonl").read_text().splitlines()
    blocks = (directory / "annotated.dat").read_text().strip().split("\n\n")
    require(len(records) == len(blocks) == case.sites, "missing or extra iterations")
    shells = []
    for n in range(case.sites):
        response = check_shell(case, n, json.loads(records[n]), blocks[n], td[n], custom[n], result)
        if response is not None:
            shells.append(response)
    check_response(case, directory, shells, result)
    result.td_fields = tuple(td[0])


def verify(entries, build, root):
    results = []
    for name in entries:
        for mode, spin in product(("real", "complex"), impurity_spins(name)):
            result = Result(name, mode, spin)
            results.append(result)
            label = f"{name}-{mode}" + (f"-S{spin}" if spin is not None else "")
            if name not in MODELS:
                result.status, result.reason = "MISSING", "no independent model specified"
            else:
                try:
                    case = Case(name, mode == "complex", spin)
                    directory = root / label
                    run_solver(case, build, directory)
                    compare(case, directory, result)
                    result.status = "PASS"
                except (OSError, ImportError, ValueError, RuntimeError, LookupError, TypeError, ArithmeticError,
                        AssertionError, subprocess.SubprocessError) as exc:
                    # Preserve a failed case in the report and still test every other name.
                    result.reason = f"{type(exc).__name__}: {exc}"
            print(label, result.status, result.reason, flush=True)
    return results


def run_ctests(build):
    """Credit only tests that actually ran in this invocation, even in a partial build."""
    with tempfile.TemporaryDirectory(prefix="nrg-observables-") as tmp:
        xml = Path(tmp) / "results.xml"
        pattern = "^(" + "|".join(CTESTS) + ")$"
        try:
            run = subprocess.run(["ctest", "--test-dir", build, "-R", pattern, "--parallel", "2",
                                  "--output-on-failure", "--no-tests=error", "--output-junit", xml], check=False)
            cases = ET.parse(xml).findall("testcase")
            passed = {t.get("name") for t in cases if t.get("status") == "run"
                      and all(t.find(tag) is None for tag in ("failure", "error", "skipped"))}
            # specchit compiles out individual symmetry cases in reduced builds.
            cache = (build / "CMakeCache.txt").read_text().splitlines()
            if not all(f"{flag}:BOOL=ON" in cache for flag in ("SYM_MORE", "SYM_ALL")):
                passed.discard("specchit")
            if run.returncode and passed >= CTESTS.keys():
                raise ValueError(f"CTest exited {run.returncode} despite a passing XML report")
            return passed & CTESTS.keys()
        except (OSError, ET.ParseError, ValueError) as exc:
            print(f"Supplementary tests inconclusive: {exc}")
            return set()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=ROOT / "build", help="CMake build directory")
    parser.add_argument("--report", type=Path, default=HERE / "REPORT.md")
    parser.add_argument("--keep-runs", type=Path, help="retain calculations in a new directory")
    parser.add_argument("--with-ctest", action="store_true", help="also run independent observable and spectral checks")
    args = parser.parse_args()
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[variable] = "1"
    entries = registry()
    build = args.build.resolve()
    if args.keep_runs:
        args.keep_runs.mkdir(parents=True)
        results = verify(entries, build, args.keep_runs.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="nrg-symmetry-") as tmp:
            results = verify(entries, build, Path(tmp))
    supplementary = run_ctests(build) if args.with_ctest else None
    return write_report(args.report, entries, results, ENERGY_TOL, THERMAL_TOL, FLOW_TOL, RESPONSE_TOL, supplementary)


if __name__ == "__main__":
    raise SystemExit(main())
