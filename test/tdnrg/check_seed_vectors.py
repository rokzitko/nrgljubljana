#!/usr/bin/env python3
"""Check instantiate --seed-vectors, the seed of the TDNRG overlap recursion.

Usage: check_seed_vectors.py NRGINIT INSTANTIATE WORKDIR

A QS SIAM template (variant=EPS) is generated once and instantiated for an initial and a
final parameter set, which differ in eps and U. The checks:
  - seed.vec eigenvalues equal the seed energies in data, and its data fingerprint matches;
  - the eigenvectors are orthonormal and diagonalize the seed Hamiltonians (ham.<qn>);
  - both runs share the basis fingerprint, so S(m0) = V_f V_i^T is orthogonal, and it is
    not the identity for the quench;
  - a repeated instantiation reproduces seed.vec exactly;
  - a large scalar Hamiltonian contribution changes only the physical ground energy;
  - --seed-vectors is rejected outside full instantiation.
Needs NumPy; exits with 77 (skipped) without it.
"""

import os
import shutil
import subprocess
import sys

try:
    import numpy as np
except ImportError:
    print("numpy not available: skipped")
    sys.exit(77)

FNV_OFFSET, FNV_PRIME = 14695981039346656037, 1099511628211

PARAM = """[param]
tri=old
symtype=QS
model=SIAM
variant=EPS
Ninit=0
band=flat
discretization=Z
Lambda=2.0
Nmax=8
keep=100
ops=n_d n_d^2
{options}
[extra]
U={U}
eps={eps}
Gamma=0.05
"""


def fnv1a(path):
    h = FNV_OFFSET
    for byte in open(path, "rb").read():
        h = ((h ^ byte) * FNV_PRIME) & 0xFFFFFFFFFFFFFFFF
    return h


def read_seed_vectors(path):
    lines = [l for l in open(path) if not l.startswith("#")]
    header = dict(l.split() for l in lines[:3])
    pos, subspaces = 3, {}
    for _ in range(int(header["subspaces"])):
        qn = lines[pos].strip()
        dim = int(lines[pos + 1])
        values = np.array(lines[pos + 2].split(), dtype=float)
        vectors = np.array([l.split() for l in lines[pos + 3:pos + 3 + dim]], dtype=float).reshape(dim, dim)
        subspaces[qn] = (values, vectors)
        pos += 3 + dim
    return int(header["basis"]), int(header["data"]), subspaces


def read_data_seed(path):
    lines = [l for l in open(path) if not l.startswith("#")]
    nsubs = int(lines[0].split()[2])  # "channels Nmax nsubs"; the "#!9" version line is a comment here
    seed = {}
    for k in range(nsubs):
        qn, dim, values = lines[1 + 3 * k].strip(), int(lines[2 + 3 * k]), lines[3 + 3 * k].split()
        seed[qn] = np.array(values, dtype=float)
        assert len(values) == dim
    return seed


def main():
    nrginit, instantiate, work = (os.path.abspath(a) for a in sys.argv[1:4])
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    runs = {"bundle": (-0.2, 0.4), "initial": (-0.2, 0.4), "repeat": (-0.2, 0.4), "final": (0.1, 0.7)}
    for name, (eps, U) in runs.items():
        os.makedirs(os.path.join(work, name))
        options = "options=GENERATE_TEMPLATE" if name == "bundle" else ""
        with open(os.path.join(work, name, "param"), "w") as f:
            f.write(PARAM.format(options=options, eps=eps, U=U))
    subprocess.run([nrginit], cwd=os.path.join(work, "bundle"), check=True, stdout=subprocess.DEVNULL)
    for name in ("initial", "repeat", "final"):
        subprocess.run([instantiate, "--template-dir", "../bundle", "--seed-vectors", "--generate-temporaries"],
                       cwd=os.path.join(work, name), check=True, stdout=subprocess.DEVNULL)
    failures = []

    def check(condition, message):
        if not condition:
            failures.append(message)

    parsed = {}
    for name in ("initial", "final"):
        directory = os.path.join(work, name)
        basis, data_fp, subspaces = read_seed_vectors(os.path.join(directory, "seed.vec"))
        parsed[name] = (basis, subspaces)
        check(data_fp == fnv1a(os.path.join(directory, "data")), f"{name}: data fingerprint mismatch")
        seed = read_data_seed(os.path.join(directory, "data"))
        check(list(seed) == list(subspaces), f"{name}: subspace order differs from data")
        raw, written = [], []
        for qn, (values, vectors) in subspaces.items():
            check(np.array_equal(values, seed[qn]), f"{name} {qn}: eigenvalues differ from data")
            dim = len(values)
            check(np.allclose(vectors @ vectors.T, np.eye(dim), atol=1e-14, rtol=0), f"{name} {qn}: not orthonormal")
            ham = np.loadtxt(os.path.join(directory, "ham." + qn.replace(" ", ".")), ndmin=2)
            rotated = vectors @ ham @ vectors.T
            check(np.allclose(rotated - np.diag(np.diag(rotated)), 0, atol=1e-13), f"{name} {qn}: not diagonal")
            raw.extend(np.diag(rotated))
            written.extend(values)
        # data holds a*E + b: a rescaling to the seed energy unit and the ground-energy shift, common to all subspaces.
        design = np.column_stack([raw, np.ones(len(raw))])
        (a, b), *_ = np.linalg.lstsq(design, np.array(written), rcond=None)
        check(a > 0 and np.allclose(design @ [a, b], written, atol=1e-13, rtol=0),
              f"{name}: eigenvalues are not an affine image of the ham eigenvalues")

    basis_i, initial = parsed["initial"]
    basis_f, final = parsed["final"]
    check(basis_i == basis_f, "basis fingerprints differ between the two parameter sets")
    rotated_somewhere = False
    for qn in initial:
        overlap = final[qn][1] @ initial[qn][1].T
        dim = overlap.shape[0]
        check(np.allclose(overlap @ overlap.T, np.eye(dim), atol=1e-14, rtol=0), f"overlap {qn} not orthogonal")
        rotated_somewhere |= not np.allclose(np.abs(overlap), np.eye(dim), atol=1e-3)
    check(rotated_somewhere, "the quench does not rotate any seed subspace")

    check(open(os.path.join(work, "initial", "seed.vec")).read() == open(os.path.join(work, "repeat", "seed.vec")).read(),
          "seed.vec is not reproducible")
    rejected = subprocess.run([instantiate, "--wilson-only", "--seed-vectors"], cwd=os.path.join(work, "initial"),
                              stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    check(rejected.returncode != 0 and "--seed-vectors" in rejected.stderr, "--seed-vectors --wilson-only not rejected")

    # A native recipe with a large constant must retain small physical splittings.
    for label, model, options in [
        ("real", "H = eps number[d[]] + {offset};", ""),
        ("complex", "H = eps number[d[]] + {offset};", " COMPLEX"),
        ("phonon", "nph=1; MAKEPHONON=1;\nH = eps number[d[]] + phononnumber[nph]/10 + {offset} phononid[nph];", ""),
    ]:
        shifted_seeds, origins = [], []
        for offset in (0, 10**12):
            directory = os.path.join(work, f"offset_{label}_{offset}")
            os.makedirs(directory)
            param = PARAM.format(options="options=GENERATE_TEMPLATE" + options, eps=1e-6, U=0)
            param = param.replace("model=SIAM", "model=local.m").replace("Gamma=0.05", "Gamma=0")
            with open(os.path.join(directory, "local.m"), "w") as f:
                f.write("def1ch[1];\n" + model.format(offset=offset) + "\n")
            with open(os.path.join(directory, "param"), "w") as f:
                f.write(param)
            subprocess.run([nrginit], cwd=directory, check=True, stdout=subprocess.DEVNULL)
            with open(os.path.join(directory, "param"), "w") as f:
                f.write(param.replace("GENERATE_TEMPLATE", ""))
            subprocess.run([instantiate, "--template-dir", ".", "--seed-vectors"], cwd=directory, check=True, stdout=subprocess.DEVNULL)
            path = os.path.join(directory, "data")
            shifted_seeds.append(read_data_seed(path))
            lines = open(path).read().splitlines()
            origins.append(float(lines[lines.index("e") + 1]))
        check(origins == [0, 10**12], f"{label} template: the absolute ground energy includes the scalar shift")
        check(any(np.max(values) > 0 for values in shifted_seeds[0].values()), f"{label} template: unshifted seed has nonzero excitation energies")
        check(all(np.array_equal(values, shifted_seeds[1][qn]) for qn, values in shifted_seeds[0].items()),
              f"{label} template: large scalar shift preserves excitation energies")

    for message in failures:
        print("FAIL:", message)
    print("seed vectors:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
