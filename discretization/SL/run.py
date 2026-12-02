#!/usr/bin/env python3
"""Run spinless matrix discretization and write Grace-ready spectra."""

import argparse
import configparser
from contextlib import contextmanager
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import time

# Set the defaults before importing NumPy so the seed solver shares them.
for name in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(name, "1")

import numpy as np

from model import GAUSSIAN_FACTOR, coefficients, continuum, plotting_mesh, write_gamma
from seed import read_chain, write_seed


HERE = Path(__file__).resolve().parent
MODELS = ("two-orbital", "constant-phase", "three-orbital")
PRESETS = {"quick": (2, 8, 36, 384), "refined": (1.8, 16, 44, 512)}


def show(message):
    print(message, flush=True)


def read_parameters(path, preset):
    parser = configparser.ConfigParser(interpolation=None, delimiters=("=",), comment_prefixes=("#",))
    parser.optionxform = str
    source = path.read_text()
    parser.read_string(source, source=str(path))
    return (source, dict(parser["param"]), dict(parser[preset]) if preset in parser else {},
            dict(parser["mixchain"]) if "mixchain" in parser else {}, dict(parser["extra"]))


def write_parameters(path, values):
    with path.open("w") as stream:
        print("[param]", file=stream)
        for key, value in values.items():
            print(f"{key}={value}", file=stream)


def tools(build_dir):
    env = os.environ.copy()
    if build_dir:
        lib = str(build_dir / "c++")
        for key in ("LD_LIBRARY_PATH", "DYLD_FALLBACK_LIBRARY_PATH"):
            paths = [lib, env.get(key)]
            env[key] = os.pathsep.join(filter(None, paths))
    paths = {}
    for name in ("mixchain", "nrg", "broaden"):
        subdir = "c++" if name == "nrg" else "tools"
        default = str(build_dir / subdir / name) if build_dir else name
        command = env.get(name.upper(), default)
        executable = shutil.which(command)
        if executable is None:
            raise ValueError(f"{name}: executable {command!r} was not found. Use --build-dir or {name.upper()}.")
        paths[name] = str(Path(executable).absolute())
    return paths, env


def run_tool(command, directory, log, stage, env, append=False):
    with log.open("a" if append else "w") as stream:
        print(shlex.join(command), file=stream, flush=True)
        try:
            subprocess.run(command, cwd=directory, env=env, stdout=stream, stderr=subprocess.STDOUT, check=True)
        except (OSError, subprocess.CalledProcessError) as error:
            raise RuntimeError(f"{stage} failed ({error}). See {log}") from error


def positive_number(value, name):
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return number


@contextmanager
def output_lock(directory):
    with (directory / ".lock").open("a") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        yield


def claim_run(directory, preset, identity):
    directory.mkdir(parents=True, exist_ok=True)
    metadata = directory / "model.json"
    with output_lock(directory):
        if metadata.exists():
            previous = json.loads(metadata.read_text())
            previous.pop("mesh", None)
            if "coefficients" not in previous and "bath" in previous:
                coeffs = coefficients(previous["bath"], previous["Gamma"], previous.get("phase", math.pi / 3))
                previous["coefficients"] = {"real": coeffs.real.tolist(), "imag": coeffs.imag.tolist()}
            if previous != identity:
                raise ValueError(f"{directory} contains a different physical model. Choose a different WORK directory.")
        else:
            temporary = directory / ".model.json.tmp"
            temporary.write_text(json.dumps(identity, indent=2) + "\n")
            temporary.replace(metadata)
    return Path(tempfile.mkdtemp(prefix=f".{preset}-", dir=directory))


def observable_pairs(channels):
    return [(i, j) for i in range(1, channels + 1) for j in range(i, channels + 1)]


def raw_spectrum(i, j, adaptive=False):
    extension = "h5" if adaptive else "bin"
    return f"spec_FDM_dens_d{i}-d{j}.{extension}"


def plot_components(name, channels, use_complex):
    for i, j in observable_pairs(channels):
        basename = f"{name}_A{i}{j}"
        if use_complex and i != j:
            yield i, j, f"{basename}_re", "-2", np.real
            yield i, j, f"{basename}_im", "-3", np.imag
        else:
            yield i, j, basename, "-2", np.real


def plot_files(directory, preset, components, adaptive):
    suffixes = (preset, f"{preset}_adaptive") if adaptive else (preset,)
    return [directory / f"{basename}_{suffix}.dat" for suffix in suffixes for _, _, basename, _, _ in components]


def supports_zero_mesh(broaden, env):
    with tempfile.TemporaryDirectory(prefix="sl-broaden-") as directory:
        work = Path(directory)
        np.array([[0.05, 1.0]]).tofile(work / "bins")
        (work / "mesh.dat").write_text("-0.01 0\n0 0\n0.01 0\n")
        result = subprocess.run([broaden, "-o", "-n", "-L", "mesh.dat", "bins", "1", "0.15", "0.1", "1"],
                                cwd=work, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if result.returncode:
            return False
        try:
            return bool(np.isfinite(np.loadtxt(work / "spec.dat")).all())
        except (OSError, ValueError):
            return False


def broaden_curves(stage, source, paths, env, settings, preset, freq, components, zero_mesh):
    nz = settings["Nz"]
    stage.mkdir()
    np.savetxt(stage / "mesh.dat", np.column_stack((freq, np.zeros_like(freq))), fmt="%.17g")
    tool_mesh = "mesh.dat"
    tool_freq = freq
    if not zero_mesh:
        tool_mesh = "nonzero-mesh.dat"
        tool_freq = freq[freq != 0]
        np.savetxt(stage / tool_mesh, np.column_stack((tool_freq, np.zeros_like(tool_freq))), fmt="%.17g")
    for twist in range(1, nz + 1):
        (stage / str(twist)).symlink_to(source / str(twist), target_is_directory=True)
    log = source / "broaden.log"
    adaptive = settings.get("adaptive", False)
    for i, j, basename, option, _ in components:
        filename = raw_spectrum(i, j, adaptive)
        fixed_flags = ["--fixed-width", "-n"] if adaptive else ["-n"]
        log_width = settings["alpha"]
        jobs = [(preset, fixed_flags, tool_mesh, tool_freq, log_width, ["1"])]
        if adaptive:
            multiplier = log_width * nz / math.log(settings["Lambda"])
            jobs.append((f"{preset}_adaptive", [], "mesh.dat", freq, multiplier, []))
        for suffix, flags, mesh, axis, alpha, tail in jobs:
            show(f"  {basename}_{suffix}")
            run_tool([paths["broaden"], *flags, "-f", str(GAUSSIAN_FACTOR), option, "-L", mesh, filename,
                      str(nz), str(alpha), str(settings["T"]), *tail],
                     stage, log, f"Broadening {basename}_{suffix}", env, append=True)
            generated = stage / "spec.dat"
            broadened = np.loadtxt(generated, ndmin=2)
            generated.unlink()
            if (broadened.shape != (len(axis), 2) or not np.array_equal(broadened[:, 0], axis)
                    or not np.isfinite(broadened).all()):
                raise ValueError(f"{basename}_{suffix}: invalid spectrum or frequency mesh. See {log}")
            if mesh == "nonzero-mesh.dat":
                # Interpolate the smoothed curve for older fixed-width tools.
                index = np.searchsorted(axis, 0)
                center = np.interp(0, axis[index - 1:index + 1], broadened[index - 1:index + 1, 1])
                broadened = np.insert(broadened, index, [0.0, center], axis=0)
            np.savetxt(stage / f"{basename}_{suffix}.dat", broadened, fmt="%.17g")


def publish_plots(directory, identity, coeffs, temperature, paths, env, incoming=None):
    """Keep the exact and completed NRG curves on a shared, up-to-date mesh."""
    name = identity["model"]
    channels = len(identity["eps"])
    band = identity["bandrescale"]
    with output_lock(directory), tempfile.TemporaryDirectory(prefix=".plots-", dir=directory) as temporary:
        staging = Path(temporary)
        completed = {}
        for preset in PRESETS:
            source = directory / preset
            settings_file = source / "settings.json"
            if settings_file.is_file():
                completed[preset] = source, json.loads(settings_file.read_text())
        if incoming is not None:
            preset, source, settings = incoming
            completed[preset] = source, settings

        temperatures = {temperature, *(settings["T"] for _, settings in completed.values())}
        grids = [plotting_mesh(band, T) for T in temperatures]
        replot = set()
        for preset, (source, settings) in completed.items():
            pairs = observable_pairs(channels)
            if all((source / str(twist) / raw_spectrum(i, j, settings.get("adaptive", False))).is_file()
                   for twist in range(1, settings["Nz"] + 1) for i, j in pairs):
                replot.add(preset)
            elif (source / "mesh.dat").is_file():
                grids.append(np.loadtxt(source / "mesh.dat", usecols=0, ndmin=1))
        freq = np.unique(np.concatenate(grids))
        mesh_id = hashlib.sha256(freq.astype("<f8").tobytes()).hexdigest()

        if coeffs is not None:
            exact = continuum(freq, identity["eps"], coeffs, band)
            if not np.isfinite(exact).all():
                raise ValueError("Nonfinite values in the exact continuum spectrum")
            for i, j, basename, _, component in plot_components(name, channels, np.iscomplexobj(coeffs)):
                table = np.column_stack((freq, component(exact[:, i - 1, j - 1])))
                np.savetxt(staging / f"{basename}_exact.dat", table, fmt="%.17g")

        updated = {}
        zero_mesh = None
        for preset, (source, settings) in completed.items():
            components = list(plot_components(name, channels, settings["complex"]))
            outputs = plot_files(directory, preset, components, settings.get("adaptive", False))
            if settings.get("mesh") == mesh_id and all(file.is_file() for file in outputs):
                continue
            if preset not in replot:
                show(f"Keeping any existing {preset} plots. Saved spectral bins are incomplete.")
                continue
            if source == directory / preset:
                show(f"Refreshing {preset} plots from saved spectral bins")
            stage = staging / preset
            if zero_mesh is None:
                zero_mesh = supports_zero_mesh(paths["broaden"], env)
            broaden_curves(stage, source, paths, env, settings, preset, freq, components, zero_mesh)
            (stage / "settings.json").write_text(json.dumps(dict(settings, mesh=mesh_id), indent=2) + "\n")
            updated[preset] = source, outputs, plot_files(directory, preset, components, True)

        count = 0
        for preset, (source, outputs, possible_outputs) in updated.items():
            destination = directory / preset
            if source != destination and destination.exists():
                archive = Path(tempfile.mkdtemp(prefix=f"{preset}-previous-", dir=directory))
                destination.rename(archive / "run")
            elif any(file.exists() for file in possible_outputs):
                archive = Path(tempfile.mkdtemp(prefix="previous-plots-", dir=source))
            else:
                archive = None
            if archive is not None:
                for file in possible_outputs:
                    if file.is_file():
                        shutil.copy2(file, archive / file.name)
            if source != destination:
                source.rename(destination)
                count = len(outputs)
            stage = staging / preset
            for file in outputs:
                (stage / file.name).replace(file)
            for file in ("mesh.dat", "settings.json"):
                (stage / file).replace(destination / file)
            for file in possible_outputs:
                if file not in outputs:
                    file.unlink(missing_ok=True)
        for file in staging.glob("*_exact.dat"):
            file.replace(directory / file.name)
        return count


def calculate(args):
    source = HERE / f"{args.model}.param" if args.model in MODELS else Path(args.model).resolve()
    name = source.stem
    input_text, param, preset, mixchain, extra = read_parameters(source, args.preset)
    if param.get("discretization", "Z") != "Z":
        raise ValueError("The spinless matrix workflow requires discretization=Z")
    eps = list(map(float, extra["eps"].split()))
    if not 1 <= len(eps) <= 9 or not np.isfinite(eps).all():
        raise ValueError("eps must list one to nine finite impurity energies")
    band = positive_number(param.get("bandrescale", 1), "bandrescale")
    temperature = positive_number(os.getenv("T", param.get("T", 1e-5)), "T")
    lam, nz, nmax, keep = PRESETS[args.preset]
    lam = positive_number(os.getenv("LAMBDA", preset.get("Lambda", param.get("Lambda", lam))), "Lambda")
    nz = int(os.getenv("NZ", preset.get("Nz", nz)))
    nmax = int(os.getenv("NMAX", preset.get("Nmax", param.get("Nmax", nmax))))
    keep = int(os.getenv("KEEP", preset.get("keep", param.get("keep", keep))))
    if lam <= 1 or nz < 1 or not 1 <= nmax <= 998 or keep < 2:
        raise ValueError("Require Lambda > 1, NZ >= 1, 1 <= NMAX <= 998 and KEEP >= 2")
    default_alpha = float(preset.get("alpha_factor", 1)) * math.log(lam) / nz
    alpha = positive_number(os.getenv("ALPHA", default_alpha), "ALPHA")
    dz = None
    if args.adaptive:
        dz = positive_number(os.getenv("ADAPTIVE_DZ", param.get("adaptive_dz", 0.0001)), "adaptive_dz")
        if dz > 0.25:
            raise ValueError("adaptive_dz must be in (0, 0.25]")
    paths, env = tools(args.build_dir)
    identity = {"model": name, "eps": eps, "bandrescale": band}
    gamma_dir = args.gamma_dir
    if gamma_dir is None:
        bath = extra["bath"]
        scale = positive_number(extra["Gamma"], "Gamma")
        phase = float(extra.get("phase", math.pi / 3))
        if not math.isfinite(phase):
            raise ValueError("phase must be finite")
        coeffs = coefficients(bath, scale, phase)
        if len(eps) != coeffs.shape[1]:
            raise ValueError("eps must contain one energy per orbital of the selected bath")
        identity.update(bath=bath, Gamma=scale, phase=phase, coefficients={
            "real": coeffs.real.tolist(), "imag": coeffs.imag.tolist()})
        bath_description = f"{bath}, Gamma prefactor {scale:g}"
    else:
        coeffs = None
        gamma_files = sorted(gamma_dir.glob("Gamma_*-*.dat"))
        if not gamma_files:
            raise ValueError(f"{gamma_dir}: expected Gamma_ij-re.dat component files")
        identity["tables"] = {file.name: hashlib.sha256(file.read_bytes()).hexdigest() for file in gamma_files}
        bath_description = f"tabulated Gamma in {gamma_dir}"

    directory = Path(os.getenv("WORK", f"runs/{name}")).resolve()
    run = claim_run(directory, args.preset, identity)
    mixchain.update(channels=len(eps), dos_prefix="Gamma", chain_gauge="polar", Lambda=lam, Nmax=nmax,
                    bandrescale=band)
    show(f"{name} {args.preset} | SL, {len(eps)} orbitals, eps={eps}, D={band:g}")
    show(f"Bath {bath_description}")
    show(f"Lambda={lam:g}  Nz={nz}  Nmax={nmax}  keep={keep}  T={temperature:g}  alpha={alpha:g}")
    if dz is not None:
        show(f"Adaptive broadening | dz={dz:g}  alpha multiplier={alpha * nz / math.log(lam):g}")
    show(f"Discretization {mixchain}")
    show(f"Plots in {directory}\nRun files in {run}")

    start = time.monotonic()
    publish_plots(directory, identity, coeffs, temperature, paths, env)
    if coeffs is not None:
        show(f"Exact curves in {directory}")
    prepared = time.monotonic()
    (run / "input.param").write_text(input_text)
    if gamma_dir is None:
        write_gamma(run, coeffs, band)
    else:
        for file in gamma_files:
            table = file.read_bytes()
            if hashlib.sha256(table).hexdigest() != identity["tables"][file.name]:
                raise ValueError(f"{file} changed during staging. Choose a fresh WORK directory and retry.")
            (run / file.name).write_bytes(table)
    write_parameters(run / "param-mixchain", mixchain)
    show(f"Discretizing {nz} twists with mixchain")
    derivative_options = ["--adaptive-dz", str(dz)] if dz is not None else []
    run_tool([paths["mixchain"], "--Nz", str(nz), *derivative_options, "param-mixchain"],
             run, run / "mixchain.log", "Discretization", env)
    discretized = time.monotonic()
    show(f"Discretization finished in {discretized - prepared:.1f} s")

    pairs = observable_pairs(len(eps))
    for key in ("Tmin", "Tmin_ratio"):
        param.pop(key, None)
    param.update(symtype="SL", Ninit=0, Lambda=lam, Nmax=nmax, bandrescale=band, T=temperature, keep=keep,
                 chain_file="chain.dat", data_has_rescaled_energies="false", fdm="true", reim="true",
                 savebins="true", broaden="false", adaptive_broadening=str(args.adaptive).lower(), substeps="false",
                 specd=" ".join(f"d{i}-d{j}" for i, j in pairs))
    if dz is not None:
        param["adaptive_dz"] = dz
    use_complex = None
    for twist in range(1, nz + 1):
        twist_dir = run / str(twist)
        log = twist_dir / "nrg.log"
        stage = f"Twist {twist}/{nz}"
        began = time.monotonic()
        show(f"{stage} (z={twist / nz:.8g}) starting")
        try:
            chain = read_chain(twist_dir / "chain.dat")
            neighbors = (tuple(read_chain(twist_dir / folder / "chain.dat") for folder in ("dz-1", "dz-2"))
                         if args.adaptive else None)
            write_seed(twist_dir / "data", chain, eps, neighbors)
        except (OSError, ValueError, KeyError) as error:
            raise RuntimeError(f"{stage} seed preparation failed ({error}). See {run / 'mixchain.log'}") from error
        if use_complex is not None and chain.complex != use_complex:
            raise ValueError(f"{stage}: inconsistent chain arithmetic. See {run / 'mixchain.log'}")
        use_complex = chain.complex
        write_parameters(twist_dir / "param", dict(param, z=chain.header["z"]))
        run_tool([paths["nrg"]], twist_dir, log, stage, env)
        if not (twist_dir / "DONE").is_file() or any(not (twist_dir / raw_spectrum(i, j, args.adaptive)).is_file()
                                                   for i, j in pairs):
            raise RuntimeError(f"{stage} is missing DONE or spectral bins. See {log}")
        show(f"{stage} finished in {time.monotonic() - began:.1f} s")
    solved = time.monotonic()

    show(f"Broadening and averaging {len(pairs)} spectral components")
    settings = dict(identity, Nz=nz, Lambda=lam, Nmax=nmax, keep=keep, alpha=alpha, T=temperature, complex=use_complex,
                    adaptive=args.adaptive)
    if dz is not None:
        settings["adaptive_dz"] = dz
    count = publish_plots(directory, identity, coeffs, temperature, paths, env, (args.preset, run, settings))
    finished = time.monotonic()
    show(f"Completed {nz}/{nz} twists in {finished - start:.1f} s "
         f"(plot preparation {prepared - start:.1f} s, discretization {discretized - prepared:.1f} s, NRG {solved - discretized:.1f} s, "
         f"broadening {finished - solved:.1f} s)")
    show(f"{count} {args.preset} plot files in {directory}")
    show(f"Run files in {directory / args.preset}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", nargs="?", default=MODELS[0], help="a built-in case or a path to a parameter file")
    parser.add_argument("preset", choices=PRESETS, nargs="?", default="quick")
    parser.add_argument("--build-dir", type=lambda value: Path(value).resolve())
    parser.add_argument("--gamma-dir", type=lambda value: Path(value).resolve(), help="use tabulated Gamma files")
    parser.add_argument("--adaptive", action="store_true", help="also plot z-derivative adaptive spectra")
    args = parser.parse_args()
    try:
        calculate(args)
    except (OSError, ValueError, RuntimeError, KeyError, configparser.Error) as error:
        parser.exit(1, f"run.py: {error}\n")


if __name__ == "__main__":
    main()
