"""Automated checks for derivative preparation, solver replay, and spectrum readers."""

import argparse
import re
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
ASYMMETRIC = ROOT / "test" / "c++" / "test46_adapt"
SPECTRUM = "spec_FDM_dens_A_d-A_d-u.h5"
PHASED_MODEL = """def1ch[1];
H1 = eps number[d[]] + U hubbard[d[]] + B spinz[d[]];
forward = Total[Table[nc[f[CR, 0, sp], d[AN, sp]], {sp, {UP, DO}}]];
Hc = gammaPolCh[1] (Exp[I z] forward + Exp[-I z] conj[forward]);
H = H0 + H1 + Hc;
"""


def run(directory, executable, *args, reject=None, log=None):
    log = log or Path(executable).name + ".log"
    result = subprocess.run([str(executable), *map(str, args)], cwd=directory, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
    (directory / log).write_text(result.stdout)
    if reject:
        assert result.returncode != 0 and reject in result.stdout, (directory, result.stdout[-2500:])
    else:
        assert result.returncode == 0, (directory, result.stdout[-2500:])
    return result.stdout


def run_initializer(directory, initializer, kernel=None, **kwargs):
    return run(directory, initializer, *((kernel,) if kernel is not None else ()), **kwargs)


def array(path, dataset, dtype=np.float64):
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "values"
        subprocess.run(["h5dump", "-d", dataset, "-b", "NATIVE", "-o", str(binary), str(path)],
                       check=True, stdout=subprocess.DEVNULL)
        return np.fromfile(binary, dtype=dtype)


def write_parameters(directory, parameters):
    (directory / "param").write_text("[param]\n" + "".join(f"{k}={v}\n" for k, v in parameters.items()) +
                                     "[extra]\neps=-0.058\nU=0.15\nGamma=0.048\ndelta=0\nB=0.018\n")


def parameters(z):
    return dict(symtype="QSZ", model="SIAM", variant="MAGFIELDEPS", band="asymode", solpath=".", Lambda=2.0,
                z=z, Nmax=2, mMAX=80, keep=1000, T=0.09, diag_mode="serial", fixeps=0,
                broaden="false", finite="false", fdm="true", ops="A_d n_d",
                specd="A_d-A_d-u A_d-A_d-d", specs="n_d-n_d", reim="true", bins=100,
                h5raw="true", h5all="true", discard_trim=0, discard_immediately=0)


def spectrum_weights(directory):
    for path in directory.glob("*_dens_*.h5"):
        assert array(path, "/adaptive", np.int32)[0] == 1, path
        weight = array(path, "/bins").reshape(-1, 3)[:, 1:].sum(axis=0)
        joint = array(path, "/sensitivity/bins").reshape(-1, 4)[:, 2:].sum(axis=0)
        elastic = array(path, "/sensitivity/elastic")
        np.testing.assert_allclose(joint + elastic, weight, atol=2e-12, rtol=2e-12, err_msg=str(path))


def state_energies(directory, sectors):
    fname = directory / "raw.h5"
    args = ["h5dump", "-y", "-m", "%.17g"]
    for shell, sector in sectors:
        key = "absenergy_zero" if shell == 0 else "absenergy"
        args += ["-d", f"/{shell}/eigen/{sector}/{key}"]
    raw = subprocess.check_output([*args, str(fname)], text=True)
    blocks = re.findall(r"DATA\s*\{([^}]+)\}", raw)
    assert len(blocks) == len(sectors), (fname, len(blocks), len(sectors))
    data = (directory / "data").read_text().splitlines()
    ground = float(data[data.index("e") + 1])
    return {pair: np.fromstring(values.strip().replace(",", " "), sep=" ") + (ground if pair[0] == 0 else 0.0)
            for pair, values in zip(sectors, blocks)}


def state_slopes(directory):
    slopes = {}
    for line in (directory / "dhdz-states.dat").read_text().splitlines()[1:]:
        iteration, sector, i, slope = shlex.split(line)
        block = slopes.setdefault((int(iteration), sector), [])
        assert len(block) == int(i)
        block.append(float(slope))
    assert max(abs(x) for block in slopes.values() for x in block) > 1e-3, directory
    return slopes


def derivative_case(args, work, tag, z, *, tri="rkpw", absolute=False, complex_seed=False,
                    multichannel=False, resume=False, algorithms=False):
    directory = work / tag
    directory.mkdir()
    p = parameters(z)
    p.update(tri=tri, absolute=str(absolute).lower())
    if absolute:
        p.update(data_has_rescaled_energies="false")
    if tri == "cpp":
        p.update(tridiag_method="rkpw")
    if complex_seed:
        p.update(options="COMPLEX", model="model.m")
    if multichannel:
        p.update(model="model.m", Nmax=1)
    # This gradient uses an independent step. Use both one-sided stencils as well as an interior stencil.
    h = 0.00017
    if z - h <= 0.0:
        nearby, weights = (z + h, z + 2 * h), (2 / h, -0.5 / h)
    elif z + h > 1.0:
        nearby, weights = (z - h, z - 2 * h), (-2 / h, 0.5 / h)
    else:
        nearby, weights = (z - h, z + h), (-0.5 / h, 0.5 / h)

    def execute(case, config, adaptive):
        case.mkdir()
        for name in ("Delta.dat", "FSOL.dat", "FSOLNEG.dat"):
            shutil.copyfile(ASYMMETRIC / name, case / name)
            if multichannel:
                shutil.copyfile(ASYMMETRIC / name, case / (name + "2"))
        if multichannel:
            (case / "model.m").write_text("def2ch[1]; H = H0 + H1 + Hc;\n")
        elif complex_seed:
            (case / "model.m").write_text(PHASED_MODEL)
        write_parameters(case, config)
        run_initializer(case, args.nrginit, args.kernel)
        command = ["--checkpoint-dir", case / "checkpoint"] if adaptive and resume else []
        run(case, args.nrg, *command)
        assert (case / "DONE").is_file(), case
        return command

    base = directory / "base"
    config = p | dict(adaptive_broadening="true")
    if resume:
        config.update(resume="true")
    if algorithms:
        config.update(dmnrg="true", cfs="true", cfsgt="true", cfsls="true", fdmgt="true", fdmls="true")
    command = execute(base, config, True)
    if complex_seed:
        seed = (base / "dhdz.in").read_text().split("\nstars ", 1)[0].splitlines()[3:]
        rows = [line.split() for line in seed]
        assert max(abs(float(x)) for row in rows if len(row) % 2 == 0 for x in row[1::2]) > 1e-3
    slopes = state_slopes(base)
    sectors = list(slopes)
    energies = state_energies(base, sectors)
    shifted = []
    for index, twist in enumerate(nearby):
        case = directory / f"nearby-{index}"
        execute(case, p | dict(z=twist), False)
        shifted.append(state_energies(case, sectors))
    for pair in sectors:
        expected = sum(w * (spectrum[pair] - energies[pair]) for w, spectrum in zip(weights, shifted))
        np.testing.assert_allclose(slopes[pair], expected, atol=3e-6, rtol=3e-5, err_msg=f"{tag} {pair}")
    spectrum_weights(base)

    if resume:
        original = (base / "dhdz-states.dat").read_bytes()
        original_bins = array(base / SPECTRUM, "/sensitivity/bins")
        run(base, args.nrg, *command, log="replay.log")
        assert (base / "dhdz-states.dat").read_bytes() == original
        np.testing.assert_array_equal(original_bins, array(base / SPECTRUM, "/sensitivity/bins"))
        with (base / "dhdz.in").open("a") as derivative:
            derivative.write("\n")
        run(base, args.nrg, *command, reject="Checkpoint", log="wrong-checkpoint.log")
    print(f"{tag} physical slopes and weights verified", flush=True)
    return base


def reader_compatibility(args, base):
    ordinary = base.parent / "ordinary"
    ordinary.mkdir()
    shutil.copyfile(base / "data", ordinary / "data")
    params = re.sub(r"^(adaptive_broadening|resume)=.*\n", "", (base / "param").read_text(), flags=re.MULTILINE)
    (ordinary / "param").write_text(params.replace("[param]\n", "[param]\nsavebins=true\n", 1))
    run(ordinary, args.nrg)
    assert (ordinary / "DONE").is_file() and not (ordinary / "dhdz-states.dat").exists()
    assert not list(ordinary.glob("*_dens_*.h5"))
    for adaptive_file in base.glob("*_dens_*.h5"):
        native = ordinary / adaptive_file.with_suffix(".bin").name
        # Independent diagonalizations can perturb weights, but never the bin grid or record layout.
        expected = np.frombuffer(native.read_bytes(), dtype=np.float64).reshape(-1, 3)
        actual = array(adaptive_file, "/bins").reshape(-1, 3)
        np.testing.assert_array_equal(actual[:, 0], expected[:, 0], err_msg=str(native))
        np.testing.assert_allclose(actual[:, 1:], expected[:, 1:], atol=1e-13, rtol=1e-12, equal_nan=False, err_msg=str(native))

    path = base / SPECTRUM
    # Give both readers identical weights so the fixed-width results must still match byte for byte.
    records = array(path, "/bins").reshape(-1, 3)
    records.tofile(ordinary / "from-h5.bin")
    run(base, args.broaden, "--fixed-width", "-o", "-2", path.name, 1, 0.3, 0.09)
    run(ordinary, args.broaden, "-o", "-2", "from-h5.bin", 1, 0.3, 0.09)
    assert (base / "spec.dat").read_bytes() == (ordinary / "spec.dat").read_bytes()
    run(base, args.binavg, "-2", "-o", path.name, 1)
    np.testing.assert_array_equal(np.fromfile(base / "spec.bin").reshape(-1, 2), records[records[:, 0].argsort(), :2])
    run(base, args.mats, "-2", "-o", path.name, 1, 0.09, 3)
    run(base, args.specmoments, "-o", path.name, 1)
    run(base, args.bw, "-o", path.name, 0.3, 1)
    for i in ("1", "2"):
        (base / i).mkdir()
        shutil.copyfile(path, base / i / path.name)
    run(base, args.broaden, path.name, 2, 1.0, 0.09, reject="uniformly spaced")


def check_instantiate(args, work):
    case = work / "instantiate"
    case.mkdir()
    z, h = 0.8, 1e-5  # Resolve the nearby levels in the third shell when differencing eigenvalues.
    p = parameters(z) | dict(symtype="QS", band="flat", variant="EPS", tri="rkpw", Nmax=3,
                             specd="A_d-A_d", data_has_rescaled_energies="false")
    # Template generation keeps the seed matrix symbolic and leaves tridiagonalization to instantiate.
    write_parameters(case, p | dict(options="GENERATE_TEMPLATE", tri="old"))
    run_initializer(case, args.nrginit, args.kernel)
    write_parameters(case, p | dict(adaptive_broadening="true"))
    run(case, args.instantiate, "--template-dir", ".")
    run(case, args.nrg)
    assert (case / "dhdz.in").is_file() and (case / "DONE").is_file()
    spectrum_weights(case)
    slopes = state_slopes(case)
    shifted = []
    for index, twist in enumerate((z - h, z + h)):
        neighbor = case / f"nearby-{index}"
        neighbor.mkdir()
        write_parameters(neighbor, p | dict(z=twist))
        run(neighbor, args.instantiate, "--template-dir", case)
        run(neighbor, args.nrg)
        shifted.append(state_energies(neighbor, slopes))
    for pair, values in slopes.items():
        np.testing.assert_allclose(values, (shifted[1][pair] - shifted[0][pair]) / (2 * h),
                                   atol=3e-6, rtol=3e-5, err_msg=f"instantiate {pair}")


def check_invalid_parameters(args, work, base):
    invalid = work / "invalid"
    invalid.mkdir()
    write_parameters(invalid, parameters(1.0) | dict(adaptive_broadening="true", savebins="false"))
    run_initializer(invalid, args.nrginit, args.kernel, reject="requires savebins=true")
    shutil.copyfile(base / "data", invalid / "data")
    for tool in (args.nrg, args.instantiate):
        run(invalid, tool, reject="requires savebins=true")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("nrg", "nrginit", "work-root"):
        parser.add_argument(f"--{option}", type=lambda s: Path(s).resolve(), required=True)
    readers = ("broaden", "binavg", "mats", "bw", "specmoments")
    for option in ("kernel", "instantiate", *readers):
        parser.add_argument(f"--{option}", type=lambda s: Path(s).resolve())
    parser.add_argument("--case", choices=("all", "instantiate", "interior", "upper-edge", "lower-edge"), default="all")
    args = parser.parse_args()
    if args.case in ("all", "instantiate", "interior") and args.instantiate is None:
        parser.error(f"--case {args.case} requires --instantiate")
    if args.case in ("all", "interior") and any(getattr(args, name) is None for name in readers):
        parser.error(f"--case {args.case} requires " + ", ".join(f"--{name}" for name in readers))
    args.work_root.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="derivatives-", dir=args.work_root))
    print(work, flush=True)
    if args.case in ("all", "interior"):
        base = derivative_case(args, work, "interior", 0.64, algorithms=True, resume=True)
        reader_compatibility(args, base)
        check_invalid_parameters(args, work, base)
    if args.case in ("all", "upper-edge"):
        derivative_case(args, work, "upper-edge", 1.0, tri="cpp", absolute=True, complex_seed=True)
    if args.case in ("all", "lower-edge"):
        derivative_case(args, work, "lower-edge", 0.00005, tri="old", multichannel=True)
    if args.case in ("all", "instantiate"):
        check_instantiate(args, work)


if __name__ == "__main__":
    main()
