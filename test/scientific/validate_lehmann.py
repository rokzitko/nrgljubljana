"""Compare fresh NRG outputs with spin-resolved shell sums and thermal/charge identities."""

import argparse
from configparser import ConfigParser
from pathlib import Path
import shutil
import tempfile

import numpy as np

from ed_siam import wilson_hopping
from lehmann import Broadening, chain, ensemble, frequency_grid, matsubara, projected_ensemble, scale, spectra, transitions
from validate_siam import compare, read_table, require, run_nrg


FIXTURES = {
    "gt_ls": "c++/test55_gt_ls",
    "mats": "c++/test65_algorithms_mats",
    "average": "c++/test65_algorithms_mats",
    "complex": "c++/test225_project_SPSU2_trivial",
    "parity": "c++/test213_project_evenQ",
    "parity_cold": "c++/test226_project_SPSU2_even",
    "parity_charge": "c++/test213_project_evenQ",
    "parity_long": "c++/test213_project_evenQ",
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
    if case == "parity_long":
        # 4**512 overflows, and some normalized shell weights are subnormal.
        n = 540
        data = (directory / "data").read_text().split("\nz\n")[0]
        require("1\t4\t6\n" in data, "unexpected seed header")
        data = data.replace("1\t4\t6\n", f"1\t{n}\t6\n")
        xi = "".join(f"{wilson_hopping(i, p.getfloat('Lambda')):.17g}\n" for i in range(n + 1))
        (directory / "data").write_text(data + f"\nz\n{n}\n{xi}{n}\n" + "0\n" * (n + 1))
        p.update(Nmax=str(n), keep="3", T="1e12", checkrho="true", prec_td="16", width_td="24",
                 fdm="false", cfs="false", fdmmats="false", specs="", log="", dumpannotated="0")
    elif case == "parity_charge":
        # Q is constant in each seed block. At infinite T the full even
        # ensemble gives <Q^2>=3 for twelve spin orbitals at half filling.
        data = (directory / "data").read_text()
        blocks = ["gQtot", "6"]
        for q, ss, dim in [(-2, 1, 1), (-1, 2, 2), (0, 1, 3), (0, 3, 1), (1, 2, 2), (2, 1, 1)]:
            blocks.append(f"{q} {ss} {q} {ss}")
            blocks.extend(" ".join(map(str, row)) for row in q * np.eye(dim, dtype=int))
        (directory / "data").write_text(data.replace("sI\n", "\n".join(blocks) + "\nsI\n"))
        p.update(T="1e12", ops="Qtot", specs="Qtot-Qtot", keep="20", fdmexpvn="3",
                 cfs="false", broaden="false", prec_xy="17", betabar="1e-12", td_truncation="true")
    elif case.startswith("parity"):
        p.update(specs="n_d-n_d", specd="A_d-A_d", spect="sigma_d-sigma_d", savebins="true", checkrho="true",
                 discard_immediately="0", discard_trim="0")
        if case == "parity":
            p.update(finite="true", finitemats="true", dmnrg="true", dmnrgmats="true",
                     cfsgt="true", cfsls="true", fdmgt="true", fdmls="true",
                     specgt="A_d-A_d", specchit="n_d-n_d", gtp="0.7", chitp="0.4")
        else:
            p.update(T="1e-5", betabar="125")
    if case in ("average", "complex") or case.startswith("parity"):
        with (directory / "param").open("w") as stream:
            config.write(stream, space_around_delimiters=False)
    return p


def predictions(case, p):
    T, Lambda = p.getfloat("T"), p.getfloat("Lambda")
    project = p["project"] if case.startswith("parity") else None
    if case == "parity_cold":
        gaps = [p.getfloat("bcsgap")] * 11
        methods = ["CFS", "FDM"]
    elif case == "complex":
        gaps = [0.1, 0.1j] + [0.1] * 9
        methods = ["DMNRG"]
    else:
        gaps = [0.] * 5
        methods = ["FT", "DMNRG", "FDM"]
        if case in ("gt_ls", "parity"):
            methods.append("CFS")
    model = p.parser["extra"]
    shells = chain(model.getfloat("U"), model.getfloat("delta"), model.getfloat("Gamma"), Lambda, gaps, p.getint("keep"), project)
    require(sum(s.kept < len(s.energy) for s in shells) >= 2, "expected repeated truncation")
    if case == "parity":
        gt, chit = [], []
        for n, shell in enumerate(shells):
            temp = p.getfloat("gtp") * scale(n, Lambda)
            delta, g, l = transitions(shell, "A_d", "FT", temp, None, None, False)
            gt.append([temp, (g + l) @ (1 / (4 * temp * np.cosh(delta / (2 * temp))**2))])
            temp = p.getfloat("chitp") * scale(n, Lambda)
            delta, g, l = transitions(shell, "n_d", "FT", temp, None, None, False)
            chit.append([temp, -temp * matsubara([0.], delta, g, l, temp, True)[0].real])
        yield "gt_GT_dens_A_d-A_d.dat", np.array(gt[::-1])
        yield "chit_CHIT_dens_n_d-n_d.dat", np.array(chit[::-1])
    if case == "parity_cold":
        gap = shells[-1].energy[shells[-1].selected].min() - shells[-1].energy.min()
        temp = scale(len(shells) - 1, Lambda) / p.getfloat("betabar")
        # A nondegenerate singlet dominates; the unrestricted ground state sets the energy zero.
        x = gap / temp
        yield "td", np.array([[temp, 0., x, x*x, 0., x, 0.]])
    populations = None
    if "FDM" in methods:
        cutoff = p.getfloat("fdm_cutoff", 1e-16)
        if project:
            populations, thermo = projected_ensemble(shells, T, cutoff, project)
            occupation = sum(w @ s.operators["n_d"].diagonal()[0 if s is shells[-1] else s.kept:]
                             for s, w in zip(shells, populations))
            yield "customfdm", np.array([[T, 1., occupation]])
        else:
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
                      split=case in ("gt_ls", "parity"), scheme=scheme, goodE=p.getfloat("goodE", 2.))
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
    elif args.case == "parity_long":
        sites = p.getint("Nmax") + 2  # impurity and f0,...,fNmax
        expected = (2 * sites - 1) * np.log(2.)
        row = np.loadtxt(directory / "tdfdm")
        np.testing.assert_allclose(row[-1], expected, atol=2e-12, rtol=0.)
        check_values("long-chain C, S", row[[2, -1]], [0., expected], checks, thermo=True)
        check_values("long-chain I, n_d", np.loadtxt(directory / "customfdm")[1:], [1., 1.], checks)
    elif args.case == "parity_charge":
        response = np.loadtxt(directory / "corr_FDMmats_dens_Qtot-Qtot.dat")
        check_values("total charge variance", -p.getfloat("T") * response[0, 1], 3., checks)
        check_values("sector entropy", np.loadtxt(directory / "tdfdm")[-1], np.log(2048.), checks, thermo=True)
        # At infinite T restoring the previous discards multiplies the previous
        # parity dimension by four, including both parities of the parent.
        entropy = np.loadtxt(directory / "td")[:, -1]
        trunc = np.loadtxt(directory / "td_truncation.dat")
        ds = np.log(4.) + entropy[:-1] - entropy[1:]
        require(np.any(ds > 0.1), "expected a truncated shell")
        np.testing.assert_allclose(trunc[1:, 4:6], np.c_[-np.expm1(-ds), ds], rtol=6e-7, atol=1e-8)
    elif args.case.startswith("charge_"):
        check_charges(directory, p, checks)
    else:
        tables = dict(predictions(args.case, p))
        outputs = {path.name for path in directory.glob("*_dens_*.dat")}
        mismatch = outputs ^ (tables.keys() - {"tdfdm", "customfdm", "td"})
        require(not mismatch, f"missing or unexpected spectral outputs: {mismatch}")
        for name, expected in tables.items():
            actual = np.loadtxt(directory / name, ndmin=2)
            if name == "td":
                actual = actual[-1:]
            require(actual.shape == expected.shape, f"{name}: got {actual.shape}, expected {expected.shape}")
            compare(name + "/grid", actual[:, 0], expected[:, 0], checks, atol=1e-12, rtol=1e-5)
            np.testing.assert_allclose(actual[:, 0], expected[:, 0], atol=0., rtol=1e-8, err_msg=name + "/grid")
            check_values(name, actual[:, 1:], expected[:, 1:], checks, thermo=name in ("tdfdm", "td"))
        if args.case.startswith("parity"):
            for method in ("FDM", "CFS"):
                bins = np.fromfile(directory / f"spec_{method}_dens_A_d-A_d.bin").reshape(-1, 2)
                np.testing.assert_allclose(bins[:, 1].sum(), 1., atol=1e-12, rtol=0., err_msg=method)
        if args.case == "parity_cold":
            # The last shell temperature also lies far below the parity gap.
            td = np.loadtxt(directory / "td")
            custom = np.loadtxt(directory / "custom")
            require(np.isfinite(td).all() and np.isfinite(custom).all(), "nonfinite projected shell trace")
            check_values("last shell I, n_d", custom[-1, 1:], tables["customfdm"][0, 1:], checks)
    print(f"PASS: {sum(c['count'] for c in checks)} values, "
          f"largest absolute error {max(c['max_absolute_error'] for c in checks):.3g}")


if __name__ == "__main__":
    main()
