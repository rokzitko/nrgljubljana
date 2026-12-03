"""Reproduce the Wilson susceptibility scale and zero-field SIAM occupation."""

import argparse
import configparser
import tempfile
from pathlib import Path

import numpy as np

from check_solver import run, run_initializer


def measure(args, work):
    example = Path(__file__).resolve().parents[1] / "siam.param"
    config = configparser.ConfigParser(interpolation=None)
    config.optionxform = str
    config.read(example)
    values = config["param"]
    for key in ("Tmin_ratio", "adaptive_broadening", "fdmexpv", "specd"):
        del values[key]
    values.update(Lambda="2", Nmax="64", keep="600", T="1e-7", finite="false", fdm="false", silent="true")
    config["extra"]["B"] = "0"
    chis, occupations = [], []
    for i in range(1, 9):
        values["z"] = str(i / 8)
        chi = {}
        for model in ("SIAM", "CLEAN"):
            values.update(model=model, variant="EPS" if model == "SIAM" else "", ops="n_d" if model == "SIAM" else "")
            directory = work / f"{model}-{i}"
            directory.mkdir()
            with (directory / "param").open("w") as f:
                config.write(f, space_around_delimiters=False)
            run_initializer(directory, args.nrginit, args.kernel)
            run(directory, args.nrg)
            td = np.loadtxt(directory / "td")
            chi[model] = (td[:, 1] - td[:, 2]**2) / td[:, 0]
            if model == "SIAM":
                occupations.append(np.loadtxt(directory / "custom")[-4:, 1].mean())
        plateau = (td[:, 0] >= 2e-7) & (td[:, 0] <= 3e-6)
        chis.append(np.mean((chi["SIAM"] - chi["CLEAN"])[plateau]))
    return 1 / (4 * np.mean(chis)), np.mean(occupations)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("nrg", "nrginit", "work-root"):
        parser.add_argument("--" + name, type=lambda s: Path(s).resolve(), required=True)
    parser.add_argument("--kernel", type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    args.work_root.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="siam-calibration-", dir=args.work_root))
    t_k, occupation = measure(args, work)
    print(f"{work}\nT_K={t_k:.7g}, n_d={occupation:.7g}")
    assert 8e-5 < t_k < 1.2e-4 and 1.08 < occupation < 1.12


if __name__ == "__main__":
    main()
