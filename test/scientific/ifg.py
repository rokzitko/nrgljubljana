"""Matched four-correlator FDM runs. All energies in units of D=1."""

import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np


TEMPLATE = Path(__file__).resolve().parents[1] / "mixchain+nrgrun/templates/QS"
PAIRS = ("A_d-A_d", "A_d-self_d", "self_d-A_d", "self_d-self_d")


def run(path, *args):
    log = path / (Path(args[0]).name + ".log")
    with log.open("a") as out:
        p = subprocess.run(args, cwd=path, stdout=out, stderr=subprocess.STDOUT,
                           env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                                    VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1"))
    if p.returncode:
        raise RuntimeError(f"{path}: {args} failed\n{log.read_text()[-1500:]}")


def generate(build, path, z, *, eps=-0.17, U=0.7, gamma=0.08, T=0.01, Lambda=3, nmax=7,
             keep=80, bins=150, trim=0, immediate=0, sqrt=False, semicircle=False, emin=None, separate=False,
             tools=None, nrg=None):
    path.mkdir(parents=True)
    extra = dict(eps1=eps, U1=U)
    params = dict(symtype="QS", Lambda=Lambda, z=z, Nmax=nmax, T=T, keep=keep, keepmin=1,
                  keepenergy=-1, data_has_rescaled_energies="false", band="asymode",
                  adapt="false", polarized="false", bandrescale=1, dos="Delta.dat",
                  density_interpolation="steffen", tridiag_method="rkpw", xmax=12,
                  fdm="true", fdmexpv="true", fdmmats="true", mats=16, broaden="false",
                  savebins="true", bins=bins, discard_trim=trim, discard_immediately=immediate,
                  prec_xy=17, prec_custom=17, width_custom=25, ops="n_d n_d_ud SigmaHartree",
                  specd=" ".join(PAIRS), done="true")
    if sqrt:
        params["fdm_sqrt"] = "true"
    if separate:
        params.update(fdmgt="true", fdmls="true")
    if emin is not None:
        params["emin"] = emin
    text = "".join(f"[{section}]\n" + "".join(f"{k}={v}\n" for k, v in data.items())
                   for section, data in [("extra", extra), ("param", params)])
    (path / "param").write_text(text)
    x = np.linspace(-1, 1, 4097 if semicircle else 9)
    x = x[x != 0]
    np.savetxt(path / "Delta.dat", np.c_[x, gamma * (np.sqrt(1-x*x) if semicircle else np.ones_like(x))])
    tools = tools or build/"tools"
    for branch in ("P", "N"):
        run(path, tools/"adapt", "--integral", branch, "param")
    run(path, tools/"instantiate", "--template-dir", TEMPLATE)
    run(path, nrg or build/"c++/nrg")
    if not (path / "DONE").is_file():
        raise RuntimeError(f"Missing DONE: {path}")
    return inspect(path, U, check_moment=not (trim or immediate))


def bins(path, algo, op):
    prefix = path / f"spec_{algo}_dens_{op}"
    if prefix.with_suffix(".bin").exists():
        return np.fromfile(prefix.with_suffix(".bin")).reshape(-1, 2)
    import h5py
    with h5py.File(prefix.with_suffix(".h5")) as h:
        return h["bins"][...]


def spectra(path):
    weights = {}
    mats = []
    for k, op in enumerate(PAIRS):
        for e, w in bins(path, "FDM", op):
            if w:
                weights.setdefault(e, np.zeros(4))[k] += w
        grid, real, im = np.loadtxt(path / f"spec_FDMmats_dens_{op}.dat").T
        if mats:
            np.testing.assert_array_equal(grid, freq)
        freq = grid
        mats.append(real + 1j*im)
    e = np.array(list(weights))
    W = np.array(list(weights.values())).reshape(-1, 2, 2)
    direct = np.array(mats).T.reshape(-1, 2, 2)
    return e, W, freq, direct


def chain(path):
    """Coefficients in data and the finite star weight actually used for the seed."""
    data = (path / "data").read_text().rsplit("\nz\n", 1)[1].split()
    sites = int(data[0])+1
    assert int(data[sites+1])+1 == sites
    theta = float(re.search(r"theta2=(\S+)", (path / "instantiate.log").read_text())[1])
    return np.sqrt(theta/np.pi), np.array(data[1:sites], float), np.array(data[sites+2:2*sites+2], float)


def inspect(path, U, check_moment=True):
    e, W, freq, direct = spectra(path)
    binned = np.einsum("fe,eij->fij", 1/(1j*freq[:, None]-e), W)
    names, values = (path / "customfdm").read_text().splitlines()[-2:]
    obs = dict(zip(names.lstrip("#").split(), map(float, values.split()), strict=True))
    h = obs["SigmaHartree"]
    np.testing.assert_allclose(h, U*obs["n_d"]/2, atol=1e-11)
    expected = [[1, h], [h, U*h]]
    if check_moment:
        np.testing.assert_allclose(W.sum(axis=0), expected, atol=2e-10, rtol=0)
    eig = np.linalg.eigvalsh((W + W.transpose(0, 2, 1))/2)
    metrics = dict(bins=len(W), occupancy=obs["n_d"], double_occupancy=obs["n_d_ud"], hartree=h,
                   negative_g=W[:, 0, 0].clip(max=0).sum(), min_eigenvalue=eig.min(),
                   negative_mass=-eig.clip(max=0).sum(), asymmetry=np.abs(W[:, 0, 1]-W[:, 1, 0]).sum(),
                   mats_error=np.max(np.abs(binned-direct)), moments=W.sum(axis=0).tolist(),
                   first_moment=np.einsum("e,eij->ij", e, W).tolist(),
                   moment_defect=np.max(np.abs(W.sum(axis=0)-expected)))
    (path / "diagnostics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    return metrics


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--sqrt", action="store_true")
    args = parser.parse_args()
    build = args.build.resolve()
    root = Path(tempfile.mkdtemp(dir=build, prefix="ifg-benchmark-"))
    print(root, flush=True)
    for name, options in [("free", dict(U=0)), ("exact", dict(nmax=2, keep=10000)),
                          ("symmetric", dict(eps=-0.35)), ("asymmetric", {})]:
        for k in (1, 2):
            print(name, k, generate(build, root / name / str(k), k/2, sqrt=args.sqrt, **options), flush=True)
