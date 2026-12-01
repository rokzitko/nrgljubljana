#!/usr/bin/env python3
"""Check the exact finite-star mapping and untruncated SL spectral weights."""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))

from model import GAUSSIAN_FACTOR, coefficients, write_gamma
from run import MODELS, observable_pairs
from seed import read_chain


def invoke(args, directory, model, options=(), preset="quick", **override):
    env = dict(os.environ, WORK=str(directory), NZ="1", NMAX="1", KEEP="1024", T="0.01", ALPHA="0.15")
    env.update(override)
    command = [sys.executable, "-B", str(HERE / "run.py"), model, preset, *options]
    if args.build_dir:
        command.extend(("--build-dir", str(args.build_dir)))
    result = subprocess.run(command, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
    if not result.stdout:
        raise AssertionError(f"No progress or diagnostic output for {directory}")
    return result


def normalized_kernel(freq, peaks, alpha, crossover):
    """Apply the peak-frequency hybrid kernel to exact one-body poles."""
    freq, peaks = freq[:, None], peaks[None, :]
    gaussian = np.exp(-((freq - peaks) / crossover) ** 2) / (crossover * np.sqrt(np.pi))
    log_part = np.zeros_like(gaussian)
    same_sign = freq * peaks > 0
    ratios = np.divide(freq, peaks, out=np.ones_like(gaussian), where=same_sign)
    np.divide(np.exp(-(np.log(ratios) / alpha - alpha / 4) ** 2), alpha * np.abs(freq) * np.sqrt(np.pi),
              where=same_sign, out=log_part)
    weight = np.zeros_like(peaks)
    nonzero = peaks != 0
    weight[nonzero] = np.exp(-(np.minimum(np.log(np.abs(peaks[nonzero]) / crossover), 0) / alpha) ** 2)
    return log_part * weight + gaussian * (1 - weight)


def convolve_gaussian(freq, density, sigma):
    """Approximate the final Gaussian pass by quadrature on the output mesh."""
    cells = (freq[2:] - freq[:-2]) / 2
    weighted_density = cells[:, None] * density[1:-1]
    interior = 1 + np.flatnonzero(np.abs(freq[1:-1]) < 100 * sigma)
    result = density.copy()
    for start in range(0, len(interior), 256):
        indices = interior[start:start + 256]
        distance = (freq[indices, None] - freq[None, 1:-1]) / sigma
        gaussian = np.exp(-0.5 * distance ** 2) / (sigma * np.sqrt(2 * np.pi))
        result[indices] = gaussian @ weighted_density
    return result


def check_short_chain(directory, model, eps):
    work = directory / "quick" / "1"
    chain = read_chain(work / "chain.dat")
    n = len(eps)
    hopping = chain.blocks["T", 0]
    bath = np.block([[chain.blocks["E", 0], hopping.conj().T], [hopping, chain.blocks["E", 1]]])
    star = np.loadtxt(work / "star.dat", usecols=(3, *range(4, 4 + n * (2 if chain.complex else 1))))
    energy = float(chain.header["bandrescale"]) * star[:, 0]
    v = star[:, 1::2] + 1j * star[:, 2::2] if chain.complex else star[:, 1:]
    coupling_file = chain.blocks["V", 0]
    for order in range(4):
        expected = v.T @ ((energy ** order)[:, None] * v.conj())
        actual = coupling_file @ np.linalg.matrix_power(bath, order)[:n, :n] @ coupling_file.conj().T
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10 * np.max(np.abs(v.T @ v.conj())))

    impurity_to_bath = np.column_stack((chain.coupling, np.zeros_like(chain.coupling)))
    full = np.block([[np.diag(eps), impurity_to_bath], [impurity_to_bath.conj().T, bath]])
    poles, orbitals = np.linalg.eigh(full)
    freq = np.loadtxt(directory / "quick" / "mesh.dat")[:, 0]
    if np.count_nonzero(freq == 0) != 1:
        raise AssertionError("Expected one frequency at zero")
    temperature = 0.01
    primary = normalized_kernel(freq, poles, 0.15, temperature)
    kernel = convolve_gaussian(freq, primary, GAUSSIAN_FACTOR * temperature)
    for i, j in observable_pairs(n):
        projected = kernel @ (orbitals[i - 1] * orbitals[j - 1].conj())
        parts = (("_re", np.real), ("_im", np.imag)) if chain.complex and i != j else (("", np.real),)
        for tag, component in parts:
            path = directory / f"{model}_A{i}{j}{tag}_quick.dat"
            x, value = np.loadtxt(path).T
            np.testing.assert_array_equal(x, freq)
            exact = component(projected)
            np.testing.assert_allclose(value, exact, rtol=0, atol=3e-4 * np.max(np.abs(exact)) + 1e-10, err_msg=str(path))
    print(f"{model}: star moments and broadened complex pole weights agree", flush=True)


def check_shared_directory(args, directory):
    model = "two-orbital"
    quick = directory / "quick"
    settings_file = quick / "settings.json"
    # Model metadata from before the zero-frequency plot mesh was introduced.
    for path in (directory / "model.json", settings_file):
        settings = json.loads(path.read_text())
        settings["mesh"] = "previous-mesh"
        path.write_text(json.dumps(settings))
    for path in directory.glob("*_quick.dat"):
        xy = np.loadtxt(path)
        np.savetxt(path, xy[xy[:, 0] != 0])
    for path in directory.glob("*_exact.dat"):
        path.unlink()
    original_log = (quick / "1" / "nrg.log").read_bytes()

    result = invoke(args, directory, model, preset="refined", T="0.008")
    if result.returncode or "Refreshing quick plots from saved spectral bins" not in result.stdout:
        raise AssertionError(result.stdout)
    if (quick / "1" / "nrg.log").read_bytes() != original_log:
        raise AssertionError("Refreshing the quick plots changed the solver log")
    if not list(quick.glob("previous-plots-*/two-orbital_A11_quick.dat")):
        raise AssertionError("Refreshing the quick plots did not preserve the previous curves")
    for i, j in observable_pairs(2):
        prefix = f"{model}_A{i}{j}"
        grid = np.loadtxt(directory / f"{prefix}_exact.dat")[:, 0]
        np.testing.assert_array_equal(grid, np.loadtxt(directory / f"{prefix}_quick.dat")[:, 0])
        np.testing.assert_array_equal(grid, np.loadtxt(directory / f"{prefix}_refined.dat")[:, 0])
        if np.count_nonzero(grid == 0) != 1:
            raise AssertionError("Expected one frequency at zero on the shared plotting mesh")
    print("Both presets and restored exact curves share a directory and mesh", flush=True)

    result = invoke(args, directory, model, preset="refined", LAMBDA="2.2")
    if result.returncode or not list(directory.glob("refined-previous-*/run/1/DONE")):
        raise AssertionError(result.stdout)
    refined = json.loads((directory / "refined" / "settings.json").read_text())
    if refined["Lambda"] != 2.2:
        raise AssertionError("The repeated refined run did not publish its new settings")
    print("A repeated preset preserves its previous results", flush=True)


def checks(args, root):
    for model in MODELS:
        directory = root / model
        result = invoke(args, directory, model)
        if result.returncode or "Twist 1/1 (z=1) starting" not in result.stdout or "Completed 1/1" not in result.stdout:
            raise AssertionError(result.stdout)
        eps = json.loads((directory / "quick" / "settings.json").read_text())["eps"]
        check_short_chain(directory, model, eps)

    check_shared_directory(args, root / "two-orbital")

    original = root / "original-gamma"
    original.mkdir()
    coeffs = coefficients("two-orbital", 0.005, 0)
    coeffs[:, 0, 1] /= 0.4
    coeffs[:, 1, 0] /= 0.4
    write_gamma(original, coeffs, 1)
    directory = root / "indefinite"
    result = invoke(args, directory, "two-orbital", ("--gamma-dir", str(original)))
    log = next(directory.glob(".quick-*/mixchain.log"))
    if result.returncode == 0 or str(log) not in result.stdout or "Gamma is not positive semidefinite" not in log.read_text():
        raise AssertionError(result.stdout)
    print("The original indefinite Gamma is rejected", flush=True)

    directory = root / "failed-twist"
    result = invoke(args, directory, "two-orbital", NRG=shutil.which("false"))
    log = next(directory.glob(".quick-*/1/nrg.log"))
    if (result.returncode == 0 or "Twist 1/1 failed" not in result.stdout or str(log) not in result.stdout
            or not (directory / "two-orbital_A11_exact.dat").is_file()):
        raise AssertionError(result.stdout)
    print("Failed twists identify the log and leave the exact reference available", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path)
    parser.add_argument("--work-root", type=Path)
    args = parser.parse_args()
    if args.work_root:
        args.work_root = args.work_root.resolve()
        args.work_root.mkdir(parents=True, exist_ok=True)
        root = Path(tempfile.mkdtemp(prefix="sl-", dir=args.work_root))
        print(f"Validation files in {root}", flush=True)
        checks(args, root)
    else:
        with tempfile.TemporaryDirectory(prefix="sl-validation-") as directory:
            checks(args, Path(directory))


if __name__ == "__main__":
    main()
