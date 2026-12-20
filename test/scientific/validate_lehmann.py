"""Compare fresh NRG outputs with spin-resolved shell sums and thermal/charge identities."""

import argparse
from configparser import ConfigParser
from pathlib import Path
import shutil
import tempfile

import numpy as np

from lehmann import Broadening, chain, ensemble, frequency_grid, scale, spectra
from validate_siam import compare, read_table, require, run_nrg


FIXTURES = {
    "gt_ls": "c++/test55_gt_ls",
    "mats": "c++/test65_algorithms_mats",
    "average": "c++/test65_algorithms_mats",
    "complex": "c++/test225_project_SPSU2_trivial",
    "doublet": "c++sym_basic/legacy_qs_nrg1",
    "charge_qs": "c++sym_all/legacy_globalop_Q1Q2-QS",
    "charge_spsu2": "c++sym_all/legacy_globalop_Q1Q2-SPSU2",
}


def stage(case, directory):
    source = Path(__file__).resolve().parents[1] / FIXTURES[case]
    for name in ("param", "data"):
        shutil.copyfile(source / name, directory / name)
    config = ConfigParser(interpolation=None)
    config.optionxform = str
    config.read(directory / "param")
    p = config["param"]
    if case == "average":
        # The cutoff removes the first nonempty discarded shell from thermodynamics.
        p.update(T="0.4", fdm_cutoff="0.01", NN2avg="true", goodE="1.2", bins="200", broaden_min="0.02")
    if case == "complex":
        # Rotate only the pairing on f1. The d+f0 seed is unchanged.
        lines = (directory / "data").read_text().splitlines()
        start = lines.index("Z") + 1
        require(int(lines[start]) == 10 and float(lines[start + 2]) == 0.1, "unexpected pairing table")
        lines[start + 2] = "(0,0.1)"
        (directory / "data").write_text("# COMPLEX\n" + "\n".join(lines) + "\n")
        p.update(T="0.1", keep="20", options="COMPLEX", NN1="true", lastall="true",
                 specs="n_d-n_d", specd="A_d-A_d", dmnrg="true", dmnrgmats="true", mats="10",
                 cfs="false", fdm="false", fdmexpv="false", fdmmats="false", reim="true", clip_tol_imag="0")
    if case in ("average", "complex"):
        with (directory / "param").open("w") as stream:
            config.write(stream, space_around_delimiters=False)
    return p


def predictions(case, p):
    T, Lambda = p.getfloat("T"), p.getfloat("Lambda")
    if case == "complex":
        gaps = [0.1, 0.1j] + [0.1] * 9
        methods = ["DMNRG"]
    else:
        gaps = [0.] * 5
        methods = ["FT", "DMNRG", "FDM"]
        if case == "gt_ls":
            methods.append("CFS")
    shells = chain(p.getfloat("U"), p.getfloat("delta"), p.getfloat("Gamma"), Lambda, gaps, p.getint("keep"))
    require(sum(s.kept < len(s.energy) for s in shells) >= 2, "expected repeated truncation")
    populations = None
    if "FDM" in methods:
        cutoff = p.getfloat("fdm_cutoff", 1e-16)
        populations, thermo = ensemble(shells, T, cutoff)
        if case == "average":
            require(0 < populations[2].sum() < cutoff < populations[3].sum(), "cutoff misses the intended shell")
        yield "tdfdm", thermo
    last = len(shells) - 1
    mesh = Broadening(last, Lambda, T, p.getint("bins", 1000), p.getfloat("broaden_ratio", 1.05),
                      p.getfloat("broaden_min", 3 * scale(last, Lambda)), p.getfloat("alpha", 0.3),
                      p.getfloat("broaden_max", 10.))
    scheme = {"average": "NN2avg", "complex": "NN1"}.get(case, "NN2even")
    results = spectra(shells, methods, T, Lambda, mesh, populations, mats=p.getint("mats", 0),
                      split=case == "gt_ls", scheme=scheme, goodE=p.getfloat("goodE", 2.))
    for (algorithm, name), omega, values in results:
        prefix = {"A_d": "spec", "n_d": "corr", "sigma_d": "spin"}[name]
        both = algorithm.endswith("mats") or case == "complex"
        table = np.c_[omega, values.real, values.imag] if both else np.c_[omega, values.real]
        yield f"{prefix}_{algorithm}_dens_{name}-{name}.dat", table


def check_values(label, actual, expected, checks, *, thermo=False):
    # Apply both the usual strict regression policy and the pointwise audit bound.
    atol, rtol = (1e-9, 1e-5) if thermo else (1e-12, 0.02)
    compare(label, actual, expected, checks, atol=atol, rtol=rtol)
    np.testing.assert_allclose(actual, expected, atol=1e-10, rtol=1e-7, equal_nan=False, err_msg=label)


def check_doublet(directory, checks):
    # The odd-length chain has a spin-doublet ground state, with T far below the gap.
    row = read_table(directory / "tdfdm", ["T", "E_fdm", "C_fdm", "F_fdm", "S_fdm"], 1)
    require(row["T"] == 1e-99, "expected the low-temperature doublet fixture")
    check_values("doublet C, F, S", [row["C_fdm"], row["F_fdm"], row["S_fdm"]],
                 [0., row["E_fdm"], np.log(2.)], checks, thermo=True)


def check_charges(directory, p, checks):
    # Identical baths and couplings imply invariance under channel exchange.
    # The global Qdiff=Q2-Q1 must include the same sign on the seed and added sites.
    grid = frequency_grid(p.getfloat("broaden_max"), p.getfloat("broaden_min"), p.getfloat("broaden_ratio"))
    response = {}
    for pair in ("Q1-Q1", "Q2-Q2", "Q1-Q2", "Qdiff-Q1", "Qdiff-Q2", "Qdiff-Qdiff"):
        table = np.loadtxt(directory / f"corr_CFS_dens_{pair}.dat", ndmin=2)
        require(table.shape == (len(grid), 2) and np.isfinite(table).all(), f"invalid {pair} spectrum")
        np.testing.assert_allclose(table[:, 0], grid, atol=0., rtol=1e-8, err_msg=pair + "/grid")
        response[pair] = table[:, 1]
    diff = response["Qdiff-Qdiff"]
    require(diff[grid > 0].max() > 1e-10, "missing positive-frequency charge response")
    check_values("odd charge commutator", diff, -diff[::-1], checks)
    check_values("channel exchange", response["Q1-Q1"], response["Q2-Q2"], checks)
    check_values("Qdiff-Q1", response["Qdiff-Q1"], response["Q1-Q2"] - response["Q1-Q1"], checks)
    check_values("Qdiff-Q2", response["Qdiff-Q2"], response["Q2-Q2"] - response["Q1-Q2"], checks)
    check_values("Qdiff-Qdiff", diff, response["Qdiff-Q2"] - response["Qdiff-Q1"], checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=FIXTURES, required=True)
    parser.add_argument("--nrg", type=Path, required=True)
    parser.add_argument("--work-root", type=Path, required=True)
    args = parser.parse_args()
    args.work_root.mkdir(parents=True, exist_ok=True)
    directory = Path(tempfile.mkdtemp(prefix="run-", dir=args.work_root.resolve()))
    print(f"{args.case}: {directory}", flush=True)
    p = stage(args.case, directory)
    run_nrg(args.nrg.resolve(), directory)
    checks = []
    if args.case == "doublet":
        check_doublet(directory, checks)
    elif args.case.startswith("charge_"):
        check_charges(directory, p, checks)
    else:
        tables = dict(predictions(args.case, p))
        outputs = {path.name for path in directory.glob("*_dens_*.dat")}
        mismatch = outputs ^ (tables.keys() - {"tdfdm"})
        require(not mismatch, f"missing or unexpected spectral outputs: {mismatch}")
        for name, expected in tables.items():
            actual = np.loadtxt(directory / name, ndmin=2)
            require(actual.shape == expected.shape, f"{name}: got {actual.shape}, expected {expected.shape}")
            compare(name + "/grid", actual[:, 0], expected[:, 0], checks, atol=1e-12, rtol=1e-5)
            np.testing.assert_allclose(actual[:, 0], expected[:, 0], atol=0., rtol=1e-8, err_msg=name + "/grid")
            check_values(name, actual[:, 1:], expected[:, 1:], checks, thermo=name == "tdfdm")
    print(f"PASS: {sum(c['count'] for c in checks)} values, "
          f"largest absolute error {max(c['max_absolute_error'] for c in checks):.3g}")


if __name__ == "__main__":
    main()
