#!/usr/bin/env python3
"""Local TDNRG preparations against independent Fock-space evolution and complete-basis identities."""

from pathlib import Path
import re
import shutil
import sys

try:
    import numpy as np
except ImportError:
    print("numpy not available: skipped")
    sys.exit(77)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scientific"))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tdnrg"))
import check_quench as cq
from ed_siam import creation_operator, dense_hamiltonian, flat_band_model
from quench import read_customfdm, read_header, write_param
from tdnrgavg import evaluate, read_bins, read_spec, spec_weights


MODEL = dict(eps=-0.17, U=0.7, Gamma=0.08)
BASE = dict(model="SIAM", variant="EPS", symtype="QSZ", Ninit=0, Nmax=2, Lambda=2, z=1, band="flat",
            bandrescale=1, tri="old", discretization="Z", keep=100000, keepenergy=-1, keepmin=0, T=0.23,
            tdnrg="local", tdnrg_bins=10000000, tdnrg_tmax=10, tdnrg_ppd=6)


def model(sites):
    return flat_band_model(dict(D=1.0, Lambda=BASE["Lambda"], z=1.0, bath_sites=sites,
                                epsilon_d=MODEL["eps"], U=MODEL["U"], Gamma=MODEL["Gamma"]))


def reference(sites, apply, times, thermal=False, field=0.0):
    """Apply the operator to individual initial eigenvectors, then propagate them in the full Fock space."""
    E, V = np.linalg.eigh(dense_hamiltonian(model(sites), (0, 0, field)))
    weights = np.exp(-(E - E.min()) / BASE["T"]) if thermal else (E - E.min() < 1e-10)
    weights = weights / weights.sum()
    up, down = (creation_operator(sites + 1, i) for i in (0, 1))
    nu, nd = up @ up.T, down @ down.T
    double = nu @ nd
    single = nu + nd - 2 * double
    observables = {"n_d_up": nu, "n_d_down": nd, "n_d": nu + nd, "n_d_ud": double, "P1": single}
    preparations = {"P1": single, "A_d-u": up, "adjoint:A_d-d": down.T,
                    "SPd": up @ down.T, "adjoint:kick": np.eye(len(E)) - (1 + 1j) * double}
    states = preparations[apply] @ (V[:, weights > 0] * np.sqrt(weights[weights > 0]))
    norm = np.linalg.norm(states)**2
    amplitudes = V.conj().T @ states / np.sqrt(norm)
    probabilities = np.empty((len(times), len(E)))
    for i, t in enumerate(times):
        psi = V @ (np.exp(-1j * E * t)[:, None] * amplitudes)
        probabilities[i] = np.sum(abs(psi)**2, axis=1)
    return norm, {name: probabilities @ matrix.diagonal() for name, matrix in observables.items()}


def main():
    nrg, init, work = (Path(s).resolve() for s in sys.argv[1:4])
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir()

    def run(label, apply, ops, extra=MODEL, cut=False, definition=None, error=None, **options):
        case = work / label
        case.mkdir()
        param = dict(BASE, tdnrg_apply=apply, ops=ops, **options)
        if cut:
            # Keep all states through f_2, then discard states only in the decoupled tail.
            param.update(band="manual", tri="manual", Nmax=6, keep=260)
            xi = model(3).t
            np.savetxt(case / "xi.dat", [*xi, *([0.] * (param["Nmax"] + 1 - len(xi)))])
            np.savetxt(case / "zeta.dat", np.zeros(param["Nmax"] + 1))
            np.savetxt(case / "theta.dat", [2.])
        if definition:
            (case / "modeloperators.m").write_text(definition + "\n")
        write_param(case / "param", param, extra)
        cq.run([init], case)
        assert not (case / "seed.vec").exists()
        result = cq.run([nrg], case, expect_ok=error is None)
        if error:
            assert result.returncode and error in result.stdout and not (case / "DONE").exists(), result.stdout[-2000:]
            return
        assert (case / "DONE").exists()
        shells = case / "tdnrg_shells.dat"
        weight = re.search(r"p_A=(\S+)", shells.read_text())
        assert weight.group() in result.stdout
        p = float(weight.group(1))
        for path in case.glob("tdnrg_*.dat"):
            if path != shells:
                assert weight.group() in path.read_text().splitlines()[0]
        contributions = np.loadtxt(shells, ndmin=2)[:, 2]
        np.testing.assert_allclose(contributions.sum(), 1, atol=1e-11, rtol=0)
        if apply == "1" and param.get("tdnrg_state") != "thermal":
            np.testing.assert_allclose(contributions[-1], 1, atol=1e-11, rtol=0)
        elif cut or param["keep"] < 1000:
            assert contributions[:-1].sum() > 1e-6, "missing earlier discarded states"
        return case, p

    def trace(case, name):
        path = case / f"tdnrg_{name}.dat"
        _, tr = read_header(path)
        np.testing.assert_allclose(tr, 1, atol=1e-11, rtol=0)
        t, y, kd, dd = np.loadtxt(path).T
        np.testing.assert_allclose(y, kd + dd, atol=1e-12, rtol=0)
        omega, w, _, sine = read_bins(case / f"tdnrg_{name}.bin")
        np.testing.assert_allclose(evaluate(omega, w, t, sine=sine), y, atol=1e-8, rtol=0)
        return t, y

    def compare(label, apply, ops, names, **options):
        case, p = run(label, apply, ops, **options)
        times = np.loadtxt(case / f"tdnrg_{names[0]}.dat", usecols=0)
        expected, observables = reference(options.get("Nmax", BASE["Nmax"]) + 1, apply, times,
                                          options.get("tdnrg_state") == "thermal", options.get("extra", {}).get("B", 0.))
        np.testing.assert_allclose(p, expected, rtol=0, atol=1e-11)
        for name in names:
            _, y = trace(case, name)
            np.testing.assert_allclose(y, observables[name], rtol=0, atol=1e-10, err_msg=label + " " + name)
            print(f"{label} {name}: p_A={p:.9f}, max |O(t)-ED|={max(abs(y-observables[name])):.2e}")
        return case, p

    case, p = compare("projection", "P1", "P1 n_d n_d_ud A_d", ["P1", "n_d", "n_d_ud"],
                      symtype="QS", tdnrg_state="ground", tdnrg_spec="A_d-A_d", tdnrg_spec_bins=1000000)
    cells = read_spec(case / "tdnrg_spec_A_d-A_d.bin")
    times, occupation = trace(case, "n_d")
    # For the spin-symmetric SIAM the first two pole moments are 1 and eps + U <n_down(t)>.
    for t, n in zip(times, occupation):
        x, a, _ = spec_weights(cells, t)
        np.testing.assert_allclose(a.sum(), 1, atol=1e-11, rtol=0)
        np.testing.assert_allclose(x @ a, MODEL["eps"] + MODEL["U"] * n / 2, atol=1e-9, rtol=0)
    # A small prefactor changes p_A, but cannot turn an allowed projection into a forbidden one.
    scaled, q = run("scaled", "scaled", "scaled n_d", symtype="QS",
                    definition='mtSingletOp["scaled", 10^(-30) projector1[d[]]];')
    np.testing.assert_allclose(q, p * 1e-60, atol=0, rtol=1e-11)
    np.testing.assert_allclose(trace(scaled, "n_d")[1], occupation, atol=1e-11, rtol=0)
    # Shell scales and damping are physical, independent of the eigensystem units.
    damped = []
    for absolute in ("false", "true"):
        path, _ = run("damped_" + absolute, "P1", "P1 n_d", symtype="QS", absolute=absolute,
                      data_has_rescaled_energies="false", tdnrg_alpha=0.5)
        scales = np.loadtxt(path / "tdnrg_shells.dat", ndmin=2)[:, 1]
        damped.append(np.loadtxt(path / "tdnrg_n_d.dat")[:, 1])
        np.testing.assert_allclose(scales, np.loadtxt(case / "tdnrg_shells.dat", ndmin=2)[:, 1], rtol=1e-10)
    np.testing.assert_allclose(damped[0], damped[1], rtol=0, atol=1e-10)
    # No truncation: only the last shell contributes.
    static, _ = read_header(case / "tdnrg_n_d.dat")
    omega = (1 - 1 / BASE["Lambda"]) / np.log(BASE["Lambda"]) / np.sqrt(BASE["Lambda"])
    expected = static + np.exp(-0.5 * omega * times) * (occupation - static)
    np.testing.assert_allclose(damped[0], expected, rtol=0, atol=1e-10)
    # A decoupled level gives one pole. Straddle the physical zero-bin threshold
    # (5.10e-11); a threshold of 1e-10 in absolute mode would hide both poles.
    for eps in (4e-11, 7e-11):
        path, _ = run(f"pole_{eps}", "1", "A_d n_d", symtype="QS", absolute="true", data_has_rescaled_energies="false",
                      extra=dict(eps=eps, U=0., Gamma=0.), tdnrg_state="thermal", tdnrg_spec="A_d-A_d")
        x, a, _ = spec_weights(read_spec(path / "tdnrg_spec_A_d-A_d.bin"), 0.)
        np.testing.assert_allclose(a.sum(), 1., atol=1e-11, rtol=0.)
        np.testing.assert_allclose(x @ a, eps if eps > 1e-10 * omega else 0., atol=1e-14, rtol=0.)
    spin_ops = "n_d_up n_d_down n_d_ud"
    compare("injection", "A_d-u", "A_d " + spin_ops, spin_ops.split())
    # Two bath sites give a ground doublet: average its partners before conditioning.
    compare("removal", "adjoint:A_d-d", "A_d " + spin_ops, spin_ops.split(), Nmax=1)
    compare("flip", "SPd", "SPd " + spin_ops, spin_ops.split())
    case, _ = compare("complex", "adjoint:kick", "kick n_d_ud", ["n_d_ud"], options="COMPLEX", symtype="QS",
                      definition='mtSingletOp["kick", 1 + (I - 1) hubbard[d[]]];')
    assert np.max(abs(read_bins(case / "tdnrg_n_d_ud.bin")[3])) > 1e-4

    # The thermal cut chain tests the forward term from previously discarded states, and
    # simultaneous FDM measurements must still have access to the unperturbed density.
    case, p = compare("thermal", "A_d-u", "A_d " + spin_ops, spin_ops.split(), tdnrg_state="thermal", cut=True,
                      fdmexpv="true", fdmexpvn=0, prec_custom=17, variant="MAGFIELDEPS", extra=dict(MODEL, B=0.07))
    fdm = read_customfdm(case / "customfdm")
    np.testing.assert_allclose(p, 1 - fdm["n_d_up"], atol=1e-11, rtol=0)
    compare("thermal_projection", "P1", "P1 n_d_ud", ["P1", "n_d_ud"], symtype="QS", tdnrg_state="thermal")

    # On a coupled, truncated chain these identities still hold at t=0. Check the normalization
    # against independent unperturbed observables, including all spin multiplicities.
    trunc = dict(Nmax=12, keep=90)
    case, p = run("identity_thermal", "1", "P1", symtype="QS", tdnrg_state="thermal",
                  fdmexpv="true", fdmexpvn=0, prec_custom=17, **trunc)
    np.testing.assert_allclose(p, 1, atol=1e-11, rtol=0)
    np.testing.assert_allclose(trace(case, "P1")[1], read_customfdm(case / "customfdm")["P1"], atol=1e-11, rtol=0)
    for sym, apply, ops, outcome, expected in (
            ("QS", "P1", "P1 n_d_ud", "P1", 1.0),
            ("QSZ", "A_d-u", "A_d n_d_up n_d_down", "n_d_up", 1.0)):
        base, norm = run("identity_" + sym, "1", ops, symtype=sym, **trunc)
        _, equilibrium = trace(base, outcome)
        np.testing.assert_allclose(norm, 1, atol=1e-11, rtol=0)
        np.testing.assert_allclose(equilibrium, equilibrium[0], atol=1e-11, rtol=0)
        case, p = run("truncated_" + sym, apply, ops, symtype=sym, **trunc)
        np.testing.assert_allclose(p, equilibrium[0] if apply == "P1" else 1 - equilibrium[0], atol=1e-11, rtol=0)
        _, result = trace(case, outcome)
        np.testing.assert_allclose(result[0], expected, atol=1e-11, rtol=0)
        assert np.ptp(result) > 1e-2
        if apply == "P1":
            np.testing.assert_allclose(trace(case, "n_d_ud")[1][0], 0, atol=1e-11)

    run("missing", "P1", "n_d", error="tdnrg_apply")
    run("no_spin", "A_d", "A_d n_d", error="select a doublet component")
    run("reduced", "A_d-u", "A_d n_d", symtype="QS", error="use QSZ")
    run("mixed", "mixed", "mixed n_d", error="single spin transfer",
        definition='mtTripletOp["mixed", {spinplus[d[]], 0, spinminus[d[]]}];')
    run("zero", "P0", "P0 n_d", symtype="QS", extra=dict(MODEL, Gamma=0.), Nmax=1, error="zero or invalid preparation weight")


if __name__ == "__main__":
    main()
