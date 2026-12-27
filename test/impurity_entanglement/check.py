#!/usr/bin/env python3
"""Zero-temperature impurity spectra against a direct partial trace, independent of seed operators."""

from fractions import Fraction
from pathlib import Path
import shutil
import subprocess
import sys

try:
    import numpy as np
except ImportError:
    print("numpy not available: skipped")
    sys.exit(77)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scientific"))
from ed_siam import creation_operator, dense_hamiltonian, flat_band_model, wilson_hopping


def add_gap(h, sites, first, gap):
    for i in range(first, sites):
        pair = creation_operator(sites, 2*i) @ creation_operator(sites, 2*i + 1)
        h += gap * pair + gap.conjugate() * pair.T


def reference(extra, sites, gap, tol):
    """The impurity is the fastest index for both models. Trace out every bath state, including f_0."""
    field = extra.get("B", 0.)
    if "Jkondo" not in extra:
        dim = 4
        model = flat_band_model(dict(D=1., Lambda=2., z=1., bath_sites=sites, epsilon_d=extra["eps"],
                                     U=extra["U"], Gamma=extra["Gamma"]))
        h = dense_hamiltonian(model, (0, 0, field))
        if gap:
            add_gap(h, sites + 1, 1, gap)
    else:
        spin = float(Fraction(extra.get("spin", "1/2")))
        dim = int(2*spin + 1)
        cd = [creation_operator(sites, k) for k in range(2*sites)]
        bath = np.zeros_like(cd[0], dtype=complex)
        for i in range(sites - 1):
            for s in (0, 1):
                hop = cd[2*i+s] @ cd[2*i+s+2].T
                bath += wilson_hopping(i, 2.) * (hop + hop.T)
        if gap:
            add_gap(bath, sites, 0, gap)
        m = spin - np.arange(dim)
        sz = (cd[0] @ cd[0].T - cd[1] @ cd[1].T) / 2
        sp = cd[0] @ cd[1].T
        lower = np.diag(np.sqrt((spin + m[:-1]) * (spin - m[:-1] + 1)), -1)
        flip = np.kron(sp, lower)
        h = np.kron(bath, np.eye(dim)) + field * np.kron(np.eye(len(bath)), np.diag(m))
        h += extra["Jkondo"] * (np.kron(sz, np.diag(m)) + (flip + flip.T) / 2)

    energies, vectors = np.linalg.eigh(h)
    ground = vectors[:, energies - energies[0] <= tol]
    g = ground.shape[1]
    psi = ground.reshape(-1, dim, g)
    rho = np.einsum("big,bjg->ij", psi, psi.conj()) / g
    spectrum = np.linalg.eigvalsh(rho)[::-1]
    positive = spectrum[spectrum > 0]
    return g, -positive @ np.log(positive), spectrum


def run(executable, case, error=None):
    result = subprocess.run([executable], cwd=case, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if error:
        assert result.returncode and error in result.stdout and not (case / "DONE").exists(), result.stdout[-2000:]
    else:
        assert result.returncode == 0, f"{case}: {result.stdout[-3000:]}"


def main():
    init, nrg, work = map(lambda p: Path(p).resolve(), sys.argv[1:4])
    pairing = sys.argv[4].upper() in ("ON", "TRUE", "1")
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir()
    siam = dict(eps=-0.17, U=0.7, Gamma=0.08)
    kondo = dict(spin="1/2", Jkondo=0.5, B=0.)

    def case(name, sym, extra, sites=3, gap=0., **settings):
        path = work / name
        path.mkdir()
        param = dict(symtype=sym, model="SIAM", Nmax=sites-1, Lambda=2, z=1, band="flat", tri="old",
                     discretization="Z", keep=10000, keepenergy=-1, keepmin=0, T=0.31, impurity_entanglement="true")
        if "spin" in extra:
            param["model"] = "KONDO"
        else:
            param["variant"] = "MAGFIELDEPS" if "B" in extra else "EPS"
        if gap:
            param.update(bcsgap=f"!{gap.real}+{gap.imag}I", options="COMPLEX")
        param.update(settings)
        with (path / "param").open("w") as out:
            for section, entries in (("param", param), ("extra", extra)):
                print(f"[{section}]", file=out)
                for key, value in entries.items():
                    print(f"{key}={value}", file=out)
        return path

    def measure(name, sym, extra=siam, sites=3, gap=0., exact=True, **settings):
        path = case(name, sym, extra, sites, gap, **settings)
        run(init, path)
        run(nrg, path)
        assert (path / "DONE").exists()
        fields = (path / "custom").read_text().splitlines()[1].split()[2:]
        assert fields == sorted(settings.get("ops", "").split()), fields
        output = path / "impurity_entanglement.dat"
        row = np.loadtxt(output)
        n, g, mixed, trace, entropy = row[:5]
        spectrum = row[5:]
        assert n == sites-1 and mixed == (g > 1)
        assert ("mixture" in output.read_text()) == bool(mixed)
        assert np.all(spectrum >= 0) and np.all(np.diff(spectrum) <= 0)
        np.testing.assert_allclose([trace, spectrum.sum()], 1, atol=1e-12, rtol=0)
        if exact:
            # The only non-default grouping tolerance below uses unscaled physical energies.
            ref_g, ref_s, ref_p = reference(extra, sites, gap, settings.get("grouptol", 1e-10))
            assert g == ref_g, (name, g, ref_g)
            np.testing.assert_allclose(spectrum, ref_p, rtol=0, atol=1e-11, err_msg=name)
            np.testing.assert_allclose(entropy, ref_s, rtol=0, atol=1e-11, err_msg=name)
        print(f"{name}: g={g:g}, S={entropy:.12g}, spectrum={spectrum}", flush=True)
        return row

    # Pure, degenerate and field-split orbital states. Check the seed/site-zero cut also with an enlarged seed.
    empty = measure("empty", "QS", dict(siam, eps=0.5, Gamma=0.), sites=2)
    resonant = measure("resonant", "QS", dict(siam, eps=0., U=0.))
    np.testing.assert_allclose([empty[4], resonant[4]], [0., np.log(4.)], rtol=0, atol=1e-12)
    measure("interacting", "QS", ops="P1 n_d")
    measure("larger_seed", "QSZ", Ninit=1, strategy="all")
    measure("doublet", "QS", sites=2)
    # One singlet and one doublet at the same energy: weight them 1:2, not 1:1.
    measure("charge_crossing", "QS", dict(siam, eps=0., Gamma=0.), sites=2, calc0="false")
    measure("field", "QSZ", dict(siam, B=0.08))
    # The tolerance includes three levels but the nominal cutoff would keep just two.
    measure("grouped", "QSZ", dict(siam, Gamma=0., eps=1e-4, B=1e-4), sites=2, keep=2, safeguard=0,
            absolute="true", data_has_rescaled_energies="false", grouptol=2e-4, diag="dsyevr", diagratio=0.2)

    # Same entropy for a screened spin and a completely free spin, different global-state purity.
    singlet = measure("screened", "QS", kondo)
    free = measure("free", "QSZ", dict(kondo, Jkondo=0.), sites=2)
    assert singlet[1] == 1 and free[1] == 2
    np.testing.assert_allclose([singlet[4], free[4]], np.log(2.), atol=1e-12, rtol=0)
    measure("polarized", "QSZ", dict(kondo, Jkondo=0., B=0.3), sites=2)
    measure("spin_one", "QSZ", dict(kondo, spin="1", B=0.07))
    measure("spin_one_su2", "QS", dict(kondo, spin="1"))
    measure("projected", "QSZ", dict(Jkondo=0.5), variant="KONDO")
    if pairing:
        # Empty and doubly occupied impurity states share a spin-singlet sector. Both eigenvectors must be computed.
        measure("grouped_singlets", "SPSU2", dict(eps=1e-4, U=1e-4, Gamma=0.), sites=2, keep=2, safeguard=0, bcsgap=0,
                absolute="true", data_has_rescaled_energies="false", grouptol=4e-4, diag="dsyevr", diagratio=0.01)
        paired = dict(siam, eps=-0.03, U=0.18, Gamma=0.21)
        for sym in ("SPSU2", "SPU1"):
            measure("paired_" + sym, sym, paired, gap=0.12j, ops="pair_d")
            measure("paired_spin_" + sym, sym, kondo, gap=0.05+0.04j)
        measure("paired_field", "SPU1", dict(paired, B=0.1), gap=0.1+0.06j)

    # The same projection and trace should hold with either operator strategy after actual truncation.
    kept = measure("truncated", "QS", sites=13, keep=60, exact=False)
    all_states = measure("truncated_all", "QS", sites=13, keep=60, exact=False, strategy="all", fdmexpv="true", ops="P2")
    np.testing.assert_allclose(kept, all_states, rtol=0, atol=1e-11)
    path = case("disabled", "QS", siam, impurity_entanglement="false")
    run(init, path)
    run(nrg, path)
    assert not (path / "impurity_entanglement.dat").exists()
    (path / "DONE").unlink()
    p = path / "param"
    p.write_text(p.read_text().replace("impurity_entanglement=false", "impurity_entanglement=true"))
    run(nrg, path, error="regenerated with nrginit++")
    run(init, path)
    data = path / "data"
    data.write_text(data.read_text().replace("\nsP0\n", "\nsother\n"))
    run(nrg, path, error="Missing impurity_entanglement operator P0")
    run(init, case("multi", "QS", dict(siam, delta=0., t=0.1), model="SIDE", variant=""), error="one spinful impurity")
    run(init, case("unsupported", "U1", siam), error="impurity_entanglement requires QS")
    run(init, case("bad_tol", "QS", siam, grouptol=-1), error="non-negative grouptol")


if __name__ == "__main__":
    main()
