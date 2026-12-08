"""Check QST orbital-triplet and QJ fermionic quadruplet spectra on a free two-site bath."""

import argparse
import math
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile


SOURCE = Path(__file__).resolve().parents[2]
FIXTURES = Path(__file__).resolve().parent / "fixtures" / "tensor_spectra"


def run(command, directory, log_name):
    with (directory / log_name).open("w") as log:
        result = subprocess.run(command, cwd=directory, stdout=log, stderr=subprocess.STDOUT, timeout=120)
    if result.returncode != 0:
        raise ValueError(f"{Path(command[0]).name} exited {result.returncode}; see {directory / log_name}")


def check_bins(filename, frequency, expected, bins_per_decade):
    weights = {1: 0.0, -1: 0.0}
    leakage = 0.0
    log_bin_width = math.log(10) / bins_per_decade
    for energy, weight in struct.iter_unpack("=dd", filename.read_bytes()):
        if not (math.isfinite(energy) and energy != 0 and math.isfinite(weight)):
            raise ValueError(f"invalid bin at {energy}: {weight}")
        if abs(math.log(abs(energy) / frequency)) <= log_bin_width + 1e-14:
            weights[1 if energy > 0 else -1] += weight
        else:
            leakage += abs(weight)
    for sign, target in expected.items():
        if not math.isclose(weights[sign], target, rel_tol=0.0, abs_tol=2e-12):
            raise ValueError(f"weight near {sign * frequency:.10g}: got {weights[sign]:.15g}, expected {target:.15g}")
    if leakage > 2e-12:
        raise ValueError(f"unexpected weight outside the analytical peaks: {leakage}")
    print(f"PASS: weights {weights} at frequencies ±{frequency:.10g}")


def validate(nrg, symmetry, work_root, kernel, initializer=None):
    fixture = FIXTURES / symmetry.lower()
    work_root.mkdir(parents=True, exist_ok=True)
    # Legacy module lookup includes '..'; keep it inside this run as well.
    directory = Path(tempfile.mkdtemp(prefix=f"{symmetry.lower()}-", dir=work_root.resolve())) / "case"
    directory.mkdir()
    print(f"{symmetry} run directory: {directory}", flush=True)
    shutil.copyfile(fixture / "param", directory / "param")
    if kernel is None and initializer is None:
        shutil.copyfile(fixture / "data", directory / "data")
    else:
        model_source = SOURCE / "test" / "c++sym_conventions" / f"conv_orbital_3ch_{symmetry}"
        if symmetry == "QST":
            if kernel is not None:
                for name in ("QSTbasis.m", "one_site_basis.dat"):
                    shutil.copyfile(model_source / name, directory / name)
            shutil.copyfile(fixture / "model.m", directory / "model.m")
        else:
            shutil.copyfile(model_source / "model.m", directory / "model.m")
            shutil.copyfile(fixture / "modeloperators.m", directory / "modeloperators.m")
        if initializer is None:
            run([str(SOURCE / "test" / "nrginit" / "run"), str(kernel.resolve())], directory, "init.log")
        else:
            run([str(initializer.resolve())], directory, "init.log")

    run([str(nrg.resolve()), "-w", str(directory)], directory, "log")
    if not (directory / "DONE").is_file():
        raise ValueError(f"missing fresh DONE; see {directory / 'log'}")

    params = dict(line.split("=", 1) for line in (fixture / "param").read_text().splitlines() if "=" in line)
    lam = float(params["Lambda"])
    # First hopping of the unit-half-bandwidth flat chain with Z discretization at z=1.
    hopping = (1 - 1 / lam) / math.log(lam) * math.sqrt((1 - 1 / lam) / (1 - lam**-3))
    if symmetry == "QST":
        # Tz on the first site has interband matrix element m/2. The trace
        # over m=-1,0,1 and both spins gives 2*sum(m^2/4)=1 per direction.
        weight = math.tanh(hopping / (2 * float(params["T"])))
        filename = "orbspin_FDM_dens_orbsigma_F-orbsigma_F.bin"
        expected = {1: weight, -1: -weight}
        frequency = 2 * hopping
    else:
        # A normalized j=3/2 component on the first site overlaps equally
        # with the bonding and antibonding levels.
        filename = "specq_FDM_dens_A_q-A_q.bin"
        expected = {1: 0.5, -1: 0.5}
        frequency = hopping
    check_bins(directory / filename, frequency, expected, int(params["bins"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nrg", type=Path, required=True)
    parser.add_argument("--symmetry", choices=("QST", "QJ"), required=True)
    parser.add_argument("--work-root", type=Path, required=True)
    generator = parser.add_mutually_exclusive_group()
    generator.add_argument("--kernel", type=Path, help="regenerate the data with this Mathematica kernel")
    generator.add_argument("--initializer", type=Path, help="generate the data with this nrginit++ executable")
    args = parser.parse_args()
    try:
        validate(args.nrg, args.symmetry, args.work_root, args.kernel, args.initializer)
    except (OSError, ValueError, struct.error, subprocess.SubprocessError) as error:
        parser.exit(1, f"tensor spectrum validation failed: {error}\n")


if __name__ == "__main__":
    main()
