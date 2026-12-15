"""Longer AutoSym Anderson chains: finite ED, truncated symmetry flows and the resonant level."""

import argparse
from collections import defaultdict
from configparser import ConfigParser
from itertools import product
import json
import re
import subprocess

import numpy as np

from ed_siam import flat_band_model, solve, wilson_hopping
from prepare_siam import initialize
from validate_autosym import SOURCE, add_run_arguments, check_chain, check_shell, check_table, compare, stage_fixture
from validate_siam import read_table, require, run_nrg


LABELS = {"QS": ["Q", "SS"], "QSZ": ["Q", "SSZ"], "ISO": ["II", "SS"]}
MATS = 8
SAFEGUARD = 1e-8


def calculate(args, case, symmetry, steps, lam, temperature, *, bandwidth=1, cutoff=-1, extra=None):
    directory = stage_fixture(args, SOURCE / "test/scientific/fixtures/autosym" / case)
    config = ConfigParser(interpolation=None)
    config.optionxform = str  # T and Lambda are case sensitive.
    config.read(directory / "param")
    settings = dict(Nmax=steps, Lambda=lam, T=temperature, keep=4096, keepenergy=cutoff,
                    fixeps=0, safeguard=SAFEGUARD, safeguardmax=2048, dumpflow=16384,
                    dumpannotated=4096 if cutoff < 0 else 0, mats=MATS, log="w",
                    fdmexpv="true", fdm_cutoff=0, checkrho="true")
    config["param"].update({key: str(value) for key, value in settings.items()})
    if extra:
        config["extra"].update(extra)
    with (directory / "param").open("w") as stream:
        config.write(stream, space_around_delimiters=False)
    initialize(SOURCE, directory, args.kernel, args.initializer)
    run_nrg(args.nrg.resolve(), directory)

    xi = [wilson_hopping(n, lam, bandwidth) for n in range(steps + 1)]
    expected = dict(symtype=symmetry, labels=LABELS[symmetry], temperature=temperature, channels=1,
                    chain={"xi": [xi], "zeta": [[0] * len(xi)]})
    check_chain(json.loads((directory / "flow.json").read_text()), expected, args.backend, nmax=steps)
    records = [json.loads(line) for line in (directory / "flow.jsonl").read_text().splitlines()]
    require(len(records) == steps + 1, "expected the seed and every Wilson shell")
    for n, record in enumerate(records):
        require(record["N"] == n and record["last"] == (n == steps), f"N={n}: wrong shell sequence")
        scale = bandwidth * (1 - 1 / lam) / np.log(lam) * lam ** ((1 - n) / 2)
        compare(f"N={n}/scale", [record["omega"], record["T"]], [scale, scale])
    return directory, records


def matsubara(directory, temperature, prefix="spec", pair="asA_d-asA_d"):
    path = directory / f"{prefix}_FDMmats_dens_{pair}.dat"
    rows = np.loadtxt(path, ndmin=2)
    require(rows.shape == (MATS, 3) and np.isfinite(rows).all(), f"invalid {path.name}")
    fermion = prefix == "spec"
    compare(path.name, rows[:, 0], np.pi * temperature * (2 * np.arange(MATS) + fermion))
    if fermion:
        bins = np.fromfile(directory / f"spec_FDM_dens_{pair}.bin", dtype="=f8").reshape(-1, 3)
        require(bins.size and np.isfinite(bins).all(), f"invalid spectrum for {pair}")
        compare(f"{pair}/anticommutator", bins[:, 1:].sum(axis=0), [1, 0])
    return rows[:, 1] + 1j * rows[:, 2]


def thermodynamics(directory, temperature):
    row = read_table(directory / "tdfdm", ["T", "E_fdm", "C_fdm", "F_fdm", "S_fdm"], 1)
    compare("tdfdm/T", row["T"], temperature)
    return np.array([row[key + "_fdm"] for key in ("E", "C", "F", "S")])


def ed_averages(solution, temperature):
    averages = solution.expectations(temperature)
    weights = np.exp(-(solution.energies - solution.energies.min()) / temperature)
    # Bits 0 and 1 are the impurity up and down orbitals.
    probabilities = (solution.vectors ** 2) @ (weights / weights.sum())
    spin = (probabilities[1::4].sum() - probabilities[2::4].sum()) / 2
    charge = 1 - averages["n_d"] + 2 * averages["n_d_ud"]
    return dict(T=temperature, asn_d=averages["n_d"], asSz_d=spin, asQsq_d=charge)


def chain_ed(args):
    steps, lam, bandwidth, temperature = 3, 2, 1.5, 0.1
    directory, records = calculate(args, "longitudinal", "QSZ", steps, lam, temperature, bandwidth=bandwidth)
    blocks = (directory / "annotated.dat").read_text().strip().split("\n\n")
    # (U/2)(n_d-1)^2 + x(n_d-1) has epsilon_d = x-U/2 and constant U/2-x.
    offset = 1.5 - 1 / 7
    custom, thermal, errors = [], [], []
    for n, (record, block) in enumerate(zip(records, blocks, strict=True)):
        model = flat_band_model(dict(epsilon_d=-offset, U=3, Gamma=0.2, B=0.25, D=bandwidth,
                                     Lambda=lam, z=1, bath_sites=n + 1))
        solution = solve(model)
        ground = solution.energies.min()
        sectors = [dict(projection=(up + down - (n + 2), up - down + 1),
                        energies=values + offset, gaps=values - ground)
                   for (up, down), values in solution.sector_energies.items()]
        scale = record["omega"]
        shell = dict(ground=ground + offset, omega=scale, states=4 ** (n + 2), sectors=sectors)
        errors.append(check_shell(n, LABELS["QSZ"], record, block, shell))
        custom.append(ed_averages(solution, scale))
        td = solution.thermodynamics(scale)
        thermal.append(dict(T=scale, S=td["S"], C=td["C"]))
    errors.append(check_table(directory / "custom", custom))
    errors.append(check_table(directory / "td", thermal))
    errors.append(check_table(directory / "customfdm", [ed_averages(solution, temperature)]))
    td = solution.thermodynamics(temperature)
    errors.append(compare("tdfdm", thermodynamics(directory, temperature),
                          [td["E"] + offset, td["C"], td["F"] + offset, td["S"]]))
    omega = np.pi * temperature * (2 * np.arange(MATS) + 1)
    for spin, ref in zip("ud", solution.greens(temperature, 1j * omega)):
        actual = matsubara(directory, temperature, pair=f"asA_d-asA_d-{spin}")
        errors.append(compare(f"G_{spin}", actual, ref))
    print(f"PASS: {steps + 1} untruncated prefixes, max absolute ED error {max(errors):.3g}")


def truncated_flow(records, symmetry, cutoff):
    """Resolve all multiplets into (Q, 2Sz) and count the complete discarded basis."""
    steps, states = len(records) - 1, 16
    projected, discarded = defaultdict(list), []
    for n, record in enumerate(records):
        levels = record["levels"]
        require(0 < len(levels) == record["nlevels"] < 4096, f"N={n}: incomplete flow or binding keep cap")
        energies = np.array([row[0] for row in levels])
        require(energies[0] == 0 and np.isfinite(energies).all() and np.all(np.diff(energies) >= 0),
                f"N={n}: invalid excitation energies")
        # keepenergy retains the first level above the cutoff and its near-degenerate partners.
        keep = len(levels)
        if 0 < n < steps:
            keep = min(keep, np.searchsorted(energies, cutoff, side="right") + 1)
            while keep < len(levels) and energies[keep] - energies[keep - 1] <= SAFEGUARD:
                keep += 1
        require(record["nkept"] == keep and record["Ecut"] == energies[keep - 1] and
                record["Edisc"] == (energies[keep] if keep < len(levels) else None), f"N={n}: wrong cutoff")
        total, retained = 0, 0
        for i, (energy, sector, dim, kept) in enumerate(levels):
            axes = [range(1 - q, q, 2) if label in ("II", "SS") else (q - (label == "SSZ"),)
                    for q, label in zip(sector, LABELS[symmetry], strict=True)]
            require(dim == len(axes[0]) * len(axes[1]) > 0 and kept == (i < keep),
                    f"N={n}/{sector}: wrong multiplicity or retention")
            for charge, spin in product(*axes):
                projected[n, charge, spin, kept].append(energy)
            total += dim
            retained += dim * kept
            if not kept or n == steps:
                discarded.append((n, record["E0"] + energy * record["omega"], dim * 4 ** (steps - n)))
        require(total == states and retained == record["nkept_states"], f"N={n}: incorrect state counts")
        states = 4 * retained
    require(sum(d for _, _, d in discarded) == 4 ** (steps + 2), "incomplete discarded basis")
    return projected, discarded


def check_fdm(directory, discarded, steps, temperature):
    # Trace the approximate NRG spectrum directly, including the free environment.
    shell, energy, dimension = np.asarray(discarded).T
    weights = dimension * np.exp(-(energy - energy.min()) / temperature)
    free = energy.min() - temperature * np.log(weights.sum())
    weights /= weights.sum()
    mean = weights @ energy
    heat = weights @ (((energy - mean) / temperature) ** 2)
    actual = thermodynamics(directory, temperature)
    compare("discarded-state E,C,F,S", actual, [mean, heat, free, (mean - free) / temperature])
    totals = np.bincount(shell.astype(int), weights=weights, minlength=steps + 1)[1:]
    require(np.count_nonzero(totals > 0.01) >= 3, "too few thermally active discarded shells")
    # The seed is not a density-matrix iteration; w[0] belongs to the first extension.
    logged = re.findall(r"^w\[(\d+)\]=(\S+)$", (directory / "log").read_text(), re.M)
    require([int(i) for i, _ in logged] == list(range(steps)), "missing or repeated FDM weights")
    compare("FDM shell weights", [float(w) for _, w in logged], totals)
    return actual


def chain_symmetry(args):
    steps, lam, temperature, cutoff = 14, 3, 0.07, 5
    cases = [("symmetric", "QS"), ("symmetric_qsz", "QSZ")]
    if args.iso:
        cases.append(("symmetric_iso", "ISO"))
    errors = []
    for case, symmetry in cases:
        directory, records = calculate(args, case, symmetry, steps, lam, temperature, cutoff=cutoff)
        flow, discarded = truncated_flow(records, symmetry, cutoff)
        results = {"E0": [r["E0"] for r in records], "tdfdm": check_fdm(directory, discarded, steps, temperature)}
        columns = ["T", "asQsq_d"]
        if symmetry == "QSZ":
            columns.append("asSz_d")
        if symmetry != "ISO":
            columns.append("asn_d")
        custom = read_table(directory / "customfdm", columns, 2)
        compare("customfdm/T", custom["T"], temperature)
        results["charge variance"] = custom["asQsq_d"]
        results["charge variance correlator"] = matsubara(directory, temperature, "corr", "asQsq_d-asQsq_d")
        if symmetry != "ISO":
            compare("particle-hole symmetry", custom["asn_d"], 1)
            results["spin correlator"] = matsubara(directory, temperature, "spin" if symmetry == "QS" else "corr",
                                                   "asSz_d-asSz_d")
        if symmetry == "QSZ":
            compare("spin symmetry", custom["asSz_d"], 0)
            results["G"] = matsubara(directory, temperature, pair="asA_d-asA_d-u")
            compare("G_down", matsubara(directory, temperature, pair="asA_d-asA_d-d"), results["G"])
        else:
            results["G"] = matsubara(directory, temperature)
        compare("Re G at particle-hole symmetry", results["G"].real, np.zeros(MATS))
        if symmetry == "QS":
            reference, observables = flow, results
            continue
        require(flow.keys() == reference.keys(), f"{symmetry}: different retained or discarded sectors")
        for key, values in flow.items():
            errors.append(compare(f"{symmetry}/{key}", values, reference[key]))
        for key, values in results.items():
            errors.append(compare(f"{symmetry}/{key}", values, observables[key]))
    print(f"PASS: {steps} extensions in {', '.join(sym for _, sym in cases)}, max difference {max(errors):.3g}")


def resonant_run(args, lam, cutoff):
    steps, temperature, v = 16, 0.04, 0.27
    directory, records = calculate(args, "symmetric", "QS", steps, lam, temperature, cutoff=cutoff,
                                   extra={"asu": "0.", "asv": str(v)})
    _, discarded = truncated_flow(records, "QS", cutoff)
    actual = check_fdm(directory, discarded, steps, temperature)
    green = matsubara(directory, temperature)

    # The spin-degenerate one-body problem remains exactly soluble at any chain length.
    bonds = [v] + [wilson_hopping(n, lam) for n in range(steps)]
    h = np.diag(bonds, 1) + np.diag(bonds, -1)
    energy, vectors = np.linalg.eigh(h)
    f = 1 / (1 + np.exp(energy / temperature))
    mean = 2 * (energy @ f)
    heat = 2 * ((energy / temperature) ** 2 @ (f * (1 - f)))
    free = -2 * temperature * np.logaddexp(0, -energy / temperature).sum()
    td_error = np.abs(actual - [mean, heat, free, (mean - free) / temperature])
    ground = [2 * np.minimum(0, np.linalg.eigvalsh(h[:n + 2, :n + 2])).sum() for n in range(steps + 1)]
    bias = np.array([r["E0"] for r in records]) - ground
    omega = np.pi * temperature * (2 * np.arange(MATS) + 1)
    exact = (vectors[0] ** 2 / (1j * omega[:, None] - energy)).sum(axis=1)
    # Check that the finite tail is negligible on this grid by doubling the
    # number of Wilson bonds and evaluating the resolvent as a continued fraction.
    bath = 1 / (1j * omega)
    for n in reversed(range(2 * steps)):
        bath = 1 / (1j * omega - wilson_hopping(n, lam) ** 2 * bath)
    compare("finite chain vs doubled chain", exact, 1 / (1j * omega - v ** 2 * bath))
    continuum = 1 / (1j * (omega + v ** 2 * np.arctan(1 / omega)))  # flat band, D=1
    error = np.max(np.abs(green - exact))
    continuum_error = np.max(np.abs(green - continuum))
    print(f"Lambda={lam}, cutoff={cutoff}: max E0 bias {bias.max():.3g}, "
          f"max G errors (NRG-chain, chain-band, NRG-band) {error:.3g}, "
          f"{max(abs(exact - continuum)):.3g}, {continuum_error:.3g}")
    # Absolute error budgets for these finite cutoffs, distinct from roundoff checks above.
    limits = [0.003, 0.04, 0.006, 0.10] if cutoff == 3 else [5e-5, 0.005, 0.0007, 0.02]
    require(np.all(td_error < limits), f"|d(E,C,F,S)| = {td_error}, limits {limits}")
    require(bias.min() >= -1e-11 and bias.max() < (1e-3 if cutoff == 3 else 1e-7), "wrong variational energy")
    require(error < (0.1 if cutoff == 3 else 0.006), "resonant-level Green function outside error budget")
    return error, continuum_error


def chain_resonant(args):
    loose, _ = resonant_run(args, 3, 3)
    tight, fine = resonant_run(args, 3, 10)
    _, coarse = resonant_run(args, 4, 10)
    require(tight < loose / 10, "raising the energy cutoff did not resolve the finite-chain Green function")
    require(fine < 0.025 and fine < 0.75 * coarse, "no improvement towards the flat-band Green function")
    print("PASS: resonant-level truncation and discretization checks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    add_run_arguments(parser)
    cases = {"chain_ed": chain_ed, "chain_symmetry": chain_symmetry, "chain_resonant": chain_resonant}
    parser.add_argument("--case", required=True, choices=cases)
    parser.add_argument("--iso", action="store_true", help="include ISO in the symmetry comparison")
    args = parser.parse_args()
    try:
        cases[args.case](args)
    except (OSError, ValueError, KeyError, IndexError, subprocess.SubprocessError) as error:
        parser.exit(1, f"AutoSym chain validation failed: {error}\n")
