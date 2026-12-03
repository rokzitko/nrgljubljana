#!/usr/bin/env python3
"""Compare completed spinless runs with their continuum and phase references."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from run import observable_pairs, raw_spectrum


def read_xy(path):
    xy = np.loadtxt(path, ndmin=2)
    if xy.shape[1] != 2 or not np.isfinite(xy).all() or not (np.diff(xy[:, 0]) > 0).all():
        raise AssertionError(f"Invalid Grace data in {path}")
    return xy.T


def pair(directory, settings, preset, i, j):
    base = f"{settings['model']}_A{i}{j}"
    re = "_re" if settings["complex"] and i != j else ""
    freq, value = read_xy(directory / f"{base}{re}_{preset}.dat")
    if re:
        other_freq, imag = read_xy(directory / f"{base}_im_{preset}.dat")
        np.testing.assert_array_equal(freq, other_freq)
        value = value + 1j * imag
    return freq, value


def read_dataset(path, dataset):
    with tempfile.TemporaryDirectory() as work:
        binary = Path(work) / "dataset"
        subprocess.run(["h5dump", "-d", dataset, "-b", "NATIVE", "-o", str(binary), str(path)],
                       check=True, stdout=subprocess.DEVNULL)
        return np.fromfile(binary, dtype=np.float64)


def weight_check(run, settings, i, j):
    adaptive = settings.get("adaptive", False)
    for twist in range(1, settings["Nz"] + 1):
        path = run / str(twist) / raw_spectrum(i, j, adaptive)
        bins = (read_dataset(path, "/bins") if adaptive else np.fromfile(path, dtype=np.float64)).reshape(-1, 3)
        if not len(bins) or not np.isfinite(bins).all():
            raise AssertionError(f"Invalid raw spectral bins in {path}")
        weight = bins[:, 1].sum() + 1j * bins[:, 2].sum()
        np.testing.assert_allclose(weight, float(i == j), atol=0.005, rtol=0, err_msg=str(path))
        if adaptive:
            joint = read_dataset(path, "/sensitivity/bins").reshape(-1, 4)
            elastic = read_dataset(path, "/sensitivity/elastic")
            np.testing.assert_allclose(joint[:, 2:].sum(axis=0) + elastic, bins[:, 1:].sum(axis=0),
                                       atol=2e-12, rtol=2e-12, err_msg=str(path))


def half_maximum(freq, values):
    center = values.argmax()
    half = values[center] / 2
    left = np.flatnonzero(values[:center] < half)[-1]
    right = center + np.flatnonzero(values[center:] < half)[0]
    lower = np.interp(half, values[left:left + 2], freq[left:left + 2])
    upper = np.interp(half, values[right - 1:right + 1][::-1], freq[right - 1:right + 1][::-1])
    return freq[center], lower, upper


def extra_peak_depth(values):
    """Depth of the largest dip with higher values on both sides."""
    left = np.maximum.accumulate(values)
    right = np.maximum.accumulate(values[::-1])[::-1]
    return np.max(np.minimum(left, right) - values)


def squared_norm(freq, values):
    weight = np.abs(values) ** 2
    return np.dot(np.diff(freq), (weight[:-1] + weight[1:]) / 2)


def check_run(directory, preset, adaptive=False, report_only=False):
    run = directory / preset
    settings = json.loads((run / "settings.json").read_text())
    band = settings["bandrescale"]
    if adaptive and not settings.get("adaptive", False):
        raise ValueError(f"{run} has no adaptive results")
    suffix = f"{preset}_adaptive" if adaptive else preset
    spectra = {}
    errors = []
    for i, j in observable_pairs(len(settings["eps"])):
        weight_check(run, settings, i, j)
        freq, nrg = pair(directory, settings, suffix, i, j)
        other_freq, exact = pair(directory, settings, "exact", i, j)
        np.testing.assert_array_equal(freq, other_freq)
        if np.count_nonzero(freq == 0) != 1:
            raise AssertionError(f"{directory} {preset}: expected one frequency at zero in the plotting mesh")
        peak_window = np.abs(freq) <= min(0.12, 0.95 * band)
        mask = peak_window & (np.abs(freq) >= 5e-4)
        windows = (mask & (freq < 0), mask & (freq > 0))
        residual = sum(squared_norm(freq[side], nrg[side] - exact[side]) for side in windows)
        reference = sum(squared_norm(freq[side], exact[side]) for side in windows)
        error = np.sqrt(residual / reference)
        if not (adaptive or report_only) and not error < 0.25:
            raise AssertionError(f"{directory} {preset} A{i}{j}: relative L2 error {error:.4g} exceeds 0.25")
        errors.append(error)
        spectra[i, j] = freq, nrg
        area = np.dot(np.diff(freq), (nrg[1:] + nrg[:-1]) / 2)
        print(f"{settings['model']} {suffix} A{i}{j}: relative L2 error {error:.4f}, plotted area {area:.5g}")
        if i == j:
            low = np.abs(freq) <= 5 * settings["T"]
            low_error = np.max(np.abs(nrg[low] - exact[low])) / np.max(exact[low])
            if not (adaptive or report_only) and not low_error < 0.15:
                raise AssertionError(f"{directory} {preset} A{i}{j}: low-frequency error {low_error:.4g} exceeds 0.15")
            pos, lower, upper = half_maximum(freq[peak_window], nrg[peak_window])
            pos_exact, exact_lower, exact_upper = half_maximum(freq[peak_window], exact[peak_window])
            width, width_exact = upper - lower, exact_upper - exact_lower
            print(f"  peak {pos:.5g}, FWHM {width:.5g} (exact peak {pos_exact:.5g}, FWHM {width_exact:.5g})")
            resonance = (freq >= exact_lower) & (freq <= exact_upper)
            dip = extra_peak_depth(nrg[resonance]) / np.max(exact[resonance])
            print(f"  largest secondary dip in the exact half-maximum interval {dip:.3%} of the exact peak height")
            center = np.searchsorted(freq, 0)
            print(f"  A(0) {nrg[center]:.5g} (exact {exact[center]:.5g})")
            print(f"  maximum deviation within five temperatures of zero {low_error:.3%} of the reference maximum")
    return settings, spectra, max(errors)


def check_phase(real, rotated):
    real_settings, real_spectra, _ = real
    phase_settings, phase_spectra, _ = rotated
    for key in ("eps", "bandrescale", "Gamma", "Lambda", "Nz", "Nmax", "keep", "alpha", "T"):
        if real_settings[key] != phase_settings[key]:
            raise AssertionError(f"Phase comparison requires matching {key}")
    for (i, j), (freq, value) in real_spectra.items():
        other_freq, other = phase_spectra[i, j]
        np.testing.assert_array_equal(freq, other_freq)
        phase = np.exp(1j * phase_settings["phase"]) if i != j else 1
        error = np.linalg.norm(other - phase * value) / np.linalg.norm(value)
        if not error < 0.02:
            raise AssertionError(f"Phase covariance A{i}{j}: relative L2 error {error:.4g} exceeds 0.02")
        print(f"Phase covariance A{i}{j}: relative L2 error {error:.4g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", type=Path, nargs="+")
    parser.add_argument("--preset", choices=("quick", "refined"), default="quick")
    parser.add_argument("--adaptive", action="store_true", help="compare fixed and adaptive curves")
    parser.add_argument("--report-only", action="store_true", help="report continuum errors without applying accuracy thresholds")
    args = parser.parse_args()
    runs = {}
    adaptive_runs = {}
    for directory in args.directories:
        checked = check_run(directory, args.preset, report_only=args.report_only)
        runs[checked[0]["model"]] = checked
        if args.adaptive:
            adaptive_runs[checked[0]["model"]] = check_run(directory, args.preset, adaptive=True)
        if args.preset == "refined" and (directory / "quick" / "settings.json").is_file():
            _, _, quick_error = check_run(directory, "quick", report_only=True)
            if not args.report_only and checked[2] >= quick_error:
                raise AssertionError(f"{directory}: refined maximum error did not decrease")
            print(f"{directory.name}: maximum error {quick_error:.4f} quick, {checked[2]:.4f} refined")
    if {"two-orbital", "constant-phase"} <= runs.keys():
        check_phase(runs["two-orbital"], runs["constant-phase"])
        if args.adaptive:
            check_phase(adaptive_runs["two-orbital"], adaptive_runs["constant-phase"])


if __name__ == "__main__":
    main()
