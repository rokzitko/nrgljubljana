#!/usr/bin/env python3
"""Check structured SP2K Wilson chains against the discrete bath spectral measure."""

import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from numpy.polynomial.legendre import leggauss

from validate_spin1_kondo import expanded, fock_hamiltonians, run_command, run_solver
from validate_spin1_kondo_cross import read_native_seed


D, LAM, Z, MMAX = 1.7, 3., 0.5, 4
MODE = "SP2KSU2"


def param(band, nmax, *, scheme="Z", backend="rkpw", mmax=MMAX, twist=Z):
    return f"""[param]
symtype={MODE}
bandrescale={D}
Lambda={LAM}
z={twist}
mMAX={mmax}
Nmax={nmax}
discretization={scheme}
tridiag_method={backend}
calc0=true
dumpgroups=false
dumpannotated=10000
dumpprecision=17
dumpabs=true
dumpscaled=false
keep=10000
{band}
[extra]
channels=2
spin=1/2
jz=0.4
"""


def bath_correction(r):
    """Ratio of |w|^r to the density of the Yoshida shells [x/Lambda,x] averaged over x."""
    nodes, weights = leggauss(40)
    lower = 1/LAM
    omega = lower + (1-lower)*(1+nodes)/2
    mass = (1-lower)*np.dot(weights/2, omega**r)
    energy = (1-lower)*np.dot(weights/2, omega**(r+1)) / mass
    # The mean energy of a shell is proportional to x: |dE/dz| = E ln(Lambda).
    return energy**r * energy*np.log(LAM) / mass


def generate(args, work, settings, nmax, *, correction=None):
    (work / "param").write_text(settings)
    run_command([args.instantiate, "--sp2k-kondo"], work, "init.log")
    seed = read_native_seed(work / "data", MODE, 2, nmax+1)
    np.testing.assert_array_equal(seed.zeta, 0)
    np.testing.assert_array_equal(seed.xi[0], seed.xi[1])
    if correction is not None:
        # Spin 1/2 and the unit spin of site zero: the doublet is lowest, at -J.
        np.testing.assert_allclose(seed.ground, -0.4*correction, rtol=1e-12)
    return seed.xi[0]


def reference_star(r, scheme):
    """Direct quadrature of the shell mass and the defining Y or Z average."""
    nodes, weights = leggauss(40)
    u, weights = (1+nodes)/2, weights/2
    poles, masses = [], []
    for m in range(MMAX+1):
        x = 1 + Z + m
        upper = LAM**min(0., 2-x)
        lower = LAM**(1-x)
        omega = lower + (upper-lower)*u
        mass = (upper-lower)*np.dot(weights, omega**r)
        if scheme == "Y":
            energy = (upper-lower)*np.dot(weights, omega**(r+1)) / mass
        else:
            # Split the outer interval at x=2, where the guiding mesh has a kink.
            width = min(1., x-1)
            mesh = upper * LAM**(-width*u)
            log_weight = np.log1p(width*np.dot(weights, np.expm1((r+1)*np.log(mesh))))
            energy = np.exp(log_weight/(r+1))
        poles.append(D*energy)
        masses.append(mass)
    return np.array(poles), np.array(masses)/sum(masses)


def analytic(args, work):
    # Full finite star: test every pole and its site-zero spectral weight.
    nmax = 2*MMAX+1
    for scheme in ("Y", "Z"):
        for r in (-1+2**-40, -0.6, 0., 0.25):
            powers = f"band=powerlaw\nexponent={r}"
            correction = bath_correction(r) if scheme == "Y" else 1.
            xi = generate(args, work, param(powers, nmax, scheme=scheme), nmax, correction=correction)
            assert xi[-1] == 0.
            h = np.diag(xi[:-1], 1) + np.diag(xi[:-1], -1)
            e, v = np.linalg.eigh(h)
            poles, weights = reference_star(r, scheme)
            np.testing.assert_allclose(e, np.r_[-poles, poles[::-1]], atol=2e-14, rtol=2e-13)
            np.testing.assert_allclose(v[0]**2, np.r_[weights, weights[::-1]]/2, atol=2e-14, rtol=2e-13)
            gmp = generate(args, work, param(powers, 5, scheme=scheme, backend="lanczos"), 5)
            np.testing.assert_allclose(gmp, xi[:6], atol=0., rtol=2e-13)

    for scheme, twist in (("Y", 1.), ("Z", 1.), ("Z", Z)):
        flat = generate(args, work, param("band=flat", 12, scheme=scheme, twist=twist, mmax=80), 12)
        settings = param("band=powerlaw\nexponent=0", 12, scheme=scheme, twist=twist, mmax=80)
        power = generate(args, work, settings.replace("tridiag_method=rkpw\n", ""), 12)
        assert "Using scalar RKPW" in (work / "init.log").read_text()
        np.testing.assert_allclose(power, flat, atol=0., rtol=2e-13)

    # At z=1 the geometrically spaced poles give xi[2l+1]/xi[2l] -> Lambda^(-(1+r)/2).
    for r in (-0.4, 0.3):
        xi = generate(args, work, param(f"band=powerlaw\nexponent={r}", 61, twist=1., mmax=100), 61)
        np.testing.assert_allclose(xi[-1]/xi[-2], LAM**(-(1+r)/2), rtol=1e-10)


def tabulated(args, work):
    # Linear interpolation reproduces |w| down to the innermost sample.
    w = D*np.array([-1., -0.5, -1e-12, 1e-12, 0.5, 1.])
    dos = work / "rho.dat"
    np.savetxt(dos, np.column_stack((w, abs(w))))
    band = "band=asymode\ndos=rho.dat\nsolpath=.\nxmax=8\noutputstep=0.25"
    settings = param(band, 1)
    (work / "param").write_text(settings)
    for sign in ("P", "N"):
        run_command([args.adapt, "--integral", sign], work, f"adapt-{sign}.log")
    xi = generate(args, work, settings, 1)
    poles, weights = reference_star(1., "Z")
    first = np.sqrt(np.dot(weights, poles**2))
    np.testing.assert_allclose(xi[0], first, atol=0., rtol=1e-10)

    flow, _, _ = run_solver(args.nrg, work, 2)
    for i, block in enumerate(flow):
        ref = [np.linalg.eigvalsh(h) for _, _, h in
               fock_hamiltonians(2, i+1, (0.4, 0.4, 0.), LAM, spin=0.5, hoppings=[first])]
        np.testing.assert_allclose(expanded(block, MODE), np.sort(np.concatenate(ref)), atol=3e-10, rtol=0.)

    # Rejection must not leave the previous seed.
    def reject(settings, message):
        (work / "param").write_text(settings)
        (work / "data").write_text("previous seed")
        result = subprocess.run([args.instantiate, "--sp2k-kondo"], cwd=work, capture_output=True, text=True)
        assert result.returncode and message in result.stderr+result.stdout
        assert not (work / "data").exists()

    reject(param("band=powerlaw\nexponent=-1", 1), "exponent > -1")
    reject(param("band=powerlaw", 1), "exponent")
    negative = work / "FSOLNEG.dat"
    saved = negative.read_bytes()
    negative.write_text("1 0.3\n2 0.6\n")
    reject(settings, "representative-energy tables")
    negative.write_bytes(saved)
    density = abs(w)
    density[0] *= 1.001
    np.savetxt(dos, np.column_stack((w, density)))
    reject(settings, "mirrored grid")

    # A bounded, constant DOS: the fixed mesh and its Z representatives
    # are an affine image of the flat star on each half-band.
    gap = 0.2
    np.savetxt(dos, np.column_stack((w, np.ones_like(w))))
    settings = param(band + f"\nhardgap=true\nboundary={gap}\nmax_abs=500", 1)
    (work / "param").write_text(settings)
    for sign in ("P", "N"):
        run_command([args.adapt, "--integral", sign], work, f"gap-{sign}.log")
    xi = generate(args, work, settings, 1)
    poles, weights = reference_star(0., "Z")
    first = np.sqrt(np.dot(weights, (gap*D + (1.-gap)*poles)**2))
    np.testing.assert_allclose(xi[0], first, atol=0., rtol=1e-10)


def nonmonotone_table(args, work):
    # A DOS with an interior peak and dip, constant below the lowest sample.
    knots = D*np.array([0.025, 0.15, 0.4, 0.7, 1.])
    density = np.array([0.1, 0.7, 0.05, 0.4, 0.2])
    np.savetxt(work / "rho.dat", np.column_stack((np.r_[-knots[::-1], knots], np.r_[density[::-1], density])))
    nmax = 2*MMAX+1
    settings = param("band=asymode\ndos=rho.dat\nsolpath=.\nxmax=8\noutputstep=0.25", nmax)
    settings = settings.replace("tridiag_method=rkpw\n", "")
    (work / "param").write_text(settings)
    for sign in ("P", "N"):
        run_command([args.adapt, "--integral", sign], work, f"peak-{sign}.log")
    xi = generate(args, work, settings, nmax)
    assert "Using scalar RKPW" in (work / "init.log").read_text()
    e, v = np.linalg.eigh(np.diag(xi[:-1], 1) + np.diag(xi[:-1], -1))

    x = 1+Z+np.arange(MMAX+1)
    grid, f = np.loadtxt(work / "FSOL.dat").T
    poles = D*np.interp(x, grid, f)*LAM**(2-x)
    masses = []
    for upper, lower in zip(D*LAM**np.minimum(0., 2-x), D*LAM**(1-x), strict=True):
        w = np.r_[lower, knots[(knots > lower) & (knots < upper)], upper]
        rho = np.interp(w, knots, density)
        masses.append(np.dot(np.diff(w), (rho[1:]+rho[:-1])/2))
    weights = np.array(masses)/(2*sum(masses))
    np.testing.assert_allclose(e, np.r_[-poles, poles[::-1]], atol=2e-14, rtol=2e-13)
    np.testing.assert_allclose(v[0]**2, np.r_[weights, weights[::-1]], atol=2e-14, rtol=2e-13)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for program in ("instantiate", "nrg", "adapt"):
        parser.add_argument("--"+program, required=True, type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as name:
        analytic(args, Path(name))
        tabulated(args, Path(name))
        nonmonotone_table(args, Path(name))
