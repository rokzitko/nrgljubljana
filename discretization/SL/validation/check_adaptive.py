#!/usr/bin/env python3
"""Verify matrix derivatives and their use in adaptive spectra."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import shlex
import tempfile

import numpy as np

from check_chain import invoke
from check_spectra import check_phase, pair, read_dataset, weight_check
from run import MODELS, observable_pairs, raw_spectrum
from seed import read_chain


def slopes(work):
    result = {}
    for line in (work / "dhdz-states.dat").read_text().splitlines()[1:]:
        shell, sector, state, value = shlex.split(line)
        values = result.setdefault((int(shell), sector), [])
        assert int(state) == len(values), line
        values.append(float(value))
    return {key: np.array(values) for key, values in result.items()}


def fock_energies(chain, eps, shell):
    n = len(eps)
    if shell == 0:
        bath = chain.blocks["E", 0]
        coupling = chain.coupling
    else:
        hopping = chain.blocks["T", 0]
        bath = np.block([[chain.blocks["E", 0], hopping.conj().T], [hopping, chain.blocks["E", 1]]])
        coupling = np.column_stack((chain.coupling, np.zeros((n, n))))
    levels = np.linalg.eigvalsh(np.block([[np.diag(eps), coupling], [coupling.conj().T, bath]]))
    return {str(charge - shell * n): np.sort([sum(occupied) for occupied in combinations(levels, charge)])
            for charge in range(len(levels) + 1)}


def check_slopes(work, eps):
    snapshots = [read_chain(folder / "chain.dat") for folder in (work, work / "dz-1", work / "dz-2")]
    z = [float(chain.header["z"]) for chain in snapshots]
    offsets = np.array(z) - z[0]
    weights = np.linalg.solve(np.array([np.ones(3), offsets, offsets ** 2]), [0, 1, 0])
    actual = slopes(work)
    for shell in (0, 1):
        spectra = [fock_energies(chain, eps, shell) for chain in snapshots]
        for sector in spectra[0]:
            expected = weights @ np.array([spectrum[sector] for spectrum in spectra])
            np.testing.assert_allclose(actual[shell, sector], expected, atol=3e-6, rtol=3e-5,
                                       err_msg=f"{work} shell {shell}, charge {sector}")
    return actual


def check_examples(args, root):
    phase_runs = {}
    settings_override = dict(NZ="2", LAMBDA="3", T="0.001", ALPHA="0.3")
    for model in MODELS:
        directory = root / model
        fixed = invoke(args, directory, model, **settings_override)
        if fixed.returncode:
            raise AssertionError(fixed.stdout)
        adaptive = invoke(args, directory, model, ("--adaptive",), preset="refined", **settings_override)
        if adaptive.returncode or "Adaptive broadening | dz=" not in adaptive.stdout:
            raise AssertionError(adaptive.stdout)

        run = directory / "refined"
        settings = json.loads((run / "settings.json").read_text())
        spectra = {}
        for twist in ("1", "2"):
            check_slopes(run / twist, settings["eps"])
        for i, j in observable_pairs(len(settings["eps"])):
            weight_check(run, settings, i, j)
            for twist in ("1", "2"):
                ordinary = directory / "quick" / twist / raw_spectrum(i, j)
                h5 = run / twist / raw_spectrum(i, j, True)
                fixed_bins = np.fromfile(ordinary).reshape(-1, 3)
                adaptive_bins = read_dataset(h5, "/bins").reshape(-1, 3)
                np.testing.assert_array_equal(adaptive_bins[:, 0], fixed_bins[:, 0], err_msg=str(h5))
                # Roundoff in transition energies can redistribute weight between adjacent bins.
                np.testing.assert_allclose(adaptive_bins[:, 1:], fixed_bins[:, 1:], rtol=1e-9, atol=2e-12,
                                           equal_nan=False, err_msg=str(h5))
            freq, _ = pair(directory, settings, "exact", i, j)
            for suffix in ("quick", "refined", "refined_adaptive"):
                other, _ = pair(directory, settings, suffix, i, j)
                np.testing.assert_array_equal(other, freq)
            assert np.count_nonzero(freq == 0) == 1
            spectra[i, j] = pair(directory, settings, "refined_adaptive", i, j)
        phase_runs[model] = settings, spectra, None
        print(f"{model}: state slopes, adaptive weights and shared plots passed", flush=True)

    check_phase(phase_runs["two-orbital"], phase_runs["constant-phase"])
    directory = root / "two-orbital"
    first = slopes(directory / "refined" / "2")
    result = invoke(args, directory, "two-orbital", ("--adaptive",), preset="refined",
                    ADAPTIVE_DZ="0.00005", **settings_override)
    if result.returncode:
        raise AssertionError(result.stdout)
    second = check_slopes(directory / "refined" / "2", json.loads(
        (directory / "refined" / "settings.json").read_text())["eps"])
    for key in first:
        np.testing.assert_allclose(second[key], first[key], atol=3e-6, rtol=3e-5)
    result = invoke(args, directory, "two-orbital", preset="refined", **settings_override)
    if result.returncode:
        raise AssertionError(result.stdout)
    assert not list(directory.glob("*_refined_adaptive.dat"))
    assert list(directory.glob("refined-previous-*/*_refined_adaptive.dat"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="sl-matrix-adaptive-") as directory:
        check_examples(args, Path(directory))


if __name__ == "__main__":
    main()
