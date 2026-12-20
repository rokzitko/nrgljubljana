"""Short-chain tests of per-twist IFG and of the two FDM contractions."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

from ed_siam import AndersonModel, creation_operator, dense_hamiltonian
from ifg import PAIRS, bins, chain, generate, run, spectra


def resolvent(energy, weight, grid):
    return np.einsum("fe,eij->fij", 1/(grid[:, None]-energy), weight)


def ifg(h, a):
    return h + a[:, 1, 1] - a[:, 1, 0]/a[:, 0, 0]*a[:, 0, 1]


def projected_chain(path, keep, T, U, eps):
    """Exact dynamics in the projected Wilson Hamiltonian, and shell-local FDM.

    The first shell contains the impurity plus two bath sites. On adding
    site 3, its hopping and onsite energy act only in K x site 3. Each
    discarded level is repeated four times with its original shell energy.
    """
    V, t, onsite = chain(path)
    assert len(onsite) == 3

    def operators(sites):
        cd, down = (creation_operator(1+sites, i) for i in range(2))
        return np.array([cd, U*down@down.T@cd])

    def h(sites):
        model = AndersonModel(eps, U, V, tuple(onsite[:sites]), tuple(t[:sites-1]))
        return dense_hamiltonian(model, (0, 0, 0)).real

    def lehm(e, a, population, mask=None):
        delta = e[:, None]-e
        w = np.einsum("aji,bji,ji->jiab", a, a, population[:, None]+population)
        if mask is None:
            mask = np.ones(delta.shape, bool)
        return delta[mask], w[mask]

    e, u = np.linalg.eigh(h(2))
    k = int(re.search(r"nrkeptmult=(\d+)", (path / "nrg.log").read_text())[1])
    assert (k == len(e)) == (keep >= 35)
    if k < len(e):
        assert e[k]-e[k-1] > 1e-8, "truncation splits a degenerate multiplet"
    kept, discarded = np.kron(np.eye(4), u[:, :k]), np.kron(np.eye(4), u[:, k:])
    ef, vf = np.linalg.eigh(kept.T @ h(3) @ kept)
    energies = np.r_[ef, np.tile(e[k:], 4)]
    basis = np.c_[kept@vf, discarded]
    weights = np.exp(-(energies-energies.min())/T)
    weights /= weights.sum()
    a = basis.T @ operators(3) @ basis
    full_e, full_w = lehm(energies, a, weights)
    # Evaluate the approximate shell dynamics independently, using real Fock
    # states and no reduced matrix elements or spectral bins.
    n = len(ef)
    final_e, final_w = lehm(ef, a[:, :n, :n], weights[:n])
    rho = np.einsum("eki,i,eli->kl", vf.reshape(4,k,n), weights[:n], vf.reshape(4,k,n))
    p = np.zeros(len(e))
    p[k:] = weights[n:].reshape(4,-1).sum(axis=0)
    op = u.T @ operators(2) @ u
    # Report the first discarded shell's share of the full Hartree trace.
    discarded_h = (p * (U*op[0]@op[0].T).diagonal()).sum()
    mask = np.ones((len(e), len(e)), bool)
    mask[:k, :k] = False
    shell_e, shell_w = lehm(e, op, p, mask)
    amplitudes = (vf*np.sqrt(weights[:n])).reshape(4,k,n).transpose(1,0,2).reshape(k,-1)

    def contract(density, sqrt):
        r = np.zeros_like(mask, float)
        r[:k, :k] = density
        w = shell_w.copy()
        for transformed in (op@r, r@op):
            w += np.einsum("aji,bji->jiab", transformed if sqrt else op, transformed)[mask]
        return np.r_[shell_e, final_e], np.concatenate((w, final_w))

    return full_e, full_w, discarded_h, e[:k]-e[0], rho, amplitudes, contract


def ed_reference(path, keep, T, U, eps, sqrt):
    full_e, full_w, discarded_h, _, rho, _, contract = projected_chain(path, keep, T, U, eps)
    if sqrt:
        d, v = np.linalg.eigh(rho)
        assert d.min() > -1e-14
        rho = (v*np.sqrt(np.maximum(d, 0.))) @ v.T
    fdm_e, fdm_w = contract(rho, sqrt)
    return full_e, full_w, fdm_e, fdm_w, discarded_h


def check_bins(path, energies, weights):
    # Assign the entire 2x2 residue at once. The solver accumulates the four
    # components separately; zero trimming thresholds should give the same bins.
    tables = [bins(path, "FDM", pair) for pair in PAIRS]
    mesh = tables[0][:,0]
    n = len(mesh)//2
    assert mesh[0] == 1.e-7 and np.all(mesh[n:] == -mesh[:n])
    expected = np.zeros((len(mesh), 2, 2))
    k = 150*(np.log10(np.maximum(abs(energies), 1.e-7))+7)
    j = np.floor(k).astype(int)
    assert j.max() < n-1
    fraction = (k-j)[:,None,None]
    j[energies < 0] += n
    np.add.at(expected, j, weights*(1-fraction))
    np.add.at(expected, j+1, weights*fraction)
    for pair, table, column in zip(PAIRS, tables, expected.reshape(-1,4).T, strict=True):
        np.testing.assert_array_equal(table[:,0], mesh)
        np.testing.assert_allclose(table[:,1], column, atol=2.e-11, rtol=0.)
        gt, ls = (bins(path, algo, pair) for algo in ("FDMgt","FDMls"))
        np.testing.assert_array_equal(gt[:,0], mesh)
        np.testing.assert_array_equal(ls[:,0], mesh)
        np.testing.assert_allclose(gt[:,1]+ls[:,1], table[:,1], atol=2.e-14, rtol=0.)


def validate_case(build, path, z, keep, sqrt, tools, nrg):
    T, U, eps = .05, .7, -.17
    m = generate(build, path, z, nmax=2, keep=keep, T=T, eps=eps, U=U, sqrt=sqrt, emin=1.e-7, separate=True,
                 tools=tools, nrg=nrg)
    e, W, freq, direct = spectra(path)
    full_e, full_w, fdm_e, fdm_w, discarded_h = ed_reference(path, keep, T, U, eps, sqrt)
    check_bins(path, fdm_e, fdm_w)
    h = m["hartree"]
    np.testing.assert_allclose(h, full_w[:, 0, 1].sum(), atol=2e-12, rtol=0)
    # In the exact projected Lehmann sum, the occupied weights of d and
    # U n_down d_up give the per-spin occupation and U^2 times double occupancy.
    f = np.exp(-np.logaddexp(full_e/T, 0.))
    np.testing.assert_allclose(m["occupancy"], 2 * (f @ full_w[:, 0, 0]), atol=2e-12, rtol=0)
    np.testing.assert_allclose(m["double_occupancy"], (f @ full_w[:, 1, 1])/U**2, atol=2e-12, rtol=0)
    np.testing.assert_allclose(W.sum(axis=0), full_w.sum(axis=0), atol=2e-12, rtol=0)
    expected = resolvent(fdm_e, fdm_w, 1j*freq)
    exact = resolvent(full_e, full_w, 1j*freq)
    np.testing.assert_allclose(direct, expected, atol=2e-11, rtol=0)
    if keep >= 35:
        V, t, onsite = chain(path)
        inv = 1j*freq-onsite[-1]
        for j in reversed(range(len(t))):
            inv = 1j*freq-onsite[j]-t[j]**2/inv
        dyson = 1j*freq-eps-V**2/inv-1/direct[:,0,0]
        np.testing.assert_allclose(ifg(h, direct), dyson, atol=2e-11, rtol=0)
    binned = resolvent(e, W, 1j*freq)
    np.savetxt(path/"probes", np.c_[np.zeros_like(freq), freq])
    cli = tools/"nrg-selfenergy"
    run(path, cli, "--probes", "probes", "--out", "direct.dat")
    probe = np.loadtxt(path/"direct.dat")
    np.testing.assert_allclose(probe[:,2]+1j*probe[:,3], ifg(h,binned), atol=3e-13, rtol=0)
    args = [cli, "--order", "discrete-per-z", "--save-poles"]
    if sqrt or keep >= 35:
        run(path, *args)
        rows = np.loadtxt(path/"poles.dat", ndmin=2)
        x, w = rows[1:, 2:4].T
        assert w.min() >= 0. and np.all(rows[:,4] == 0.)
        np.testing.assert_allclose(w.sum(), h*(U-h), atol=2e-12, rtol=0)
        reconstructed = rows[0,3] + (1/(1j*freq[:,None]-x))@w
        np.testing.assert_allclose(reconstructed, ifg(h,binned), atol=3e-12, rtol=0)
    else:
        p = subprocess.run(args, cwd=path, text=True, capture_output=True)
        assert p.returncode and "spectral residue" in p.stderr, p
    return dict(kept=keep, sqrt=sqrt, z=z, hartree=h, discarded_hartree=discarded_h, min_eigenvalue=m["min_eigenvalue"],
                mats_error=m["mats_error"], fdm_check=np.max(np.abs(direct-expected)),
                full_error=np.max(np.abs(direct-exact)), sigma_error=np.max(np.abs(ifg(h,direct)-ifg(h,exact))),
                first_error=np.max(np.abs(np.einsum("e,eij->ij",full_e,full_w)-np.einsum("e,eij->ij",fdm_e,fdm_w))))


def validate(build, root, tools, nrg):
    records = []
    for keep in (10000, 8):
        for z in (.5, 1.):
            for sqrt in (False, True):
                result = validate_case(build, root/f"k{keep}-sqrt{int(sqrt)}"/str(int(2*z)), z, keep, sqrt, tools, nrg)
                if sqrt:
                    np.testing.assert_allclose(result["hartree"], records[-1]["hartree"], atol=1e-14, rtol=0)
                records.append(result)
                print(json.dumps(result), flush=True)
    (root/"reference.json").write_text(json.dumps(records, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--tools", type=Path)
    parser.add_argument("--nrg", type=Path)
    args = parser.parse_args()
    build = args.build.resolve()
    root = Path(tempfile.mkdtemp(dir=build, prefix="validate-ifg-"))
    print(root, flush=True)
    validate(build, root, (args.tools or build/"tools").resolve(), (args.nrg or build/"c++/nrg").resolve())
