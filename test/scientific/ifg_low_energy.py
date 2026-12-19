"""SIAM, D=1: compare discrete IFG with the Fig. 1(b) data from Zenodo 22829586."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat
from scipy.optimize import least_squares

from ifg import generate, run
from benchmark_ifg import references
from validate_ifg import ifg


def fit(sigma, damping):
    # Logarithmic fit of C*sigma^2 + 3*C'*sigma^4. Parametrize the
    # polynomial by its two positive endpoint values after dividing by sigma^2.
    x = (sigma/.01)**2
    y = np.log10(damping/sigma**2)
    log10 = np.log(10.)

    def residual(p):
        return np.logaddexp(np.log1p(-x)+log10*p[0], np.log(x)+log10*p[1])/log10-y

    weights = np.ones_like(y)
    p = np.full(2, np.median(y))
    for _ in range(30):
        solution = least_squares(lambda v: weights*residual(v), p, method="lm", ftol=1.e-13, xtol=1.e-13)
        if not solution.success:
            raise RuntimeError(solution.message)
        change = np.max(np.abs(p-solution.x))
        p = solution.x
        r = residual(p)
        scale = np.median(abs(r-np.median(r)))/.67449
        if change < 1.e-11 or scale < 1.e-14:
            break
        weights = np.maximum(0., 1-(r/(4.685*scale))**2)  # square root of bisquare weight
    return 10**p[0], np.sqrt(np.mean(r**2))


def analyze(e, w):
    assert e.shape == w.shape and np.all(w >= 0.) and np.all(np.isfinite([e, w]))
    scales = np.array([1.e-7, 1.e-6, 1.e-5, 1.e-4, 3.e-4, 1.e-3, 3.e-3, 1.e-2])
    # Eq. (133) uses *all* poles, including any at the Fermi level.
    z = [1/(1+np.sum(w/(e**2+cut**2))) for cut in scales]
    sigma = 10.**(np.arange(-300, -199)/100.)
    # Only for the fit, apply the simultaneous weight and energy cut of
    # plot_figures_1_2.m. The stored measure is never altered.
    use = (abs(e) > 1.e-14) | (w > 1.e-14)
    rate = np.array([np.sqrt(np.pi/2)/s*np.sum(w[use]*np.exp(-.5*(e[use]/s)**2)) for s in sigma])
    windows = np.arange(0,51,5)
    fits = [fit(sigma[start+1:-1],rate[start+1:-1]) for start in windows]
    c, rms = np.array(fits).T

    def deviation(v):
        center = np.median(v)
        return (v-center)/max(1.4826*np.median(abs(v-center)), np.finfo(float).eps)

    stable = np.abs(deviation(np.log(c))) <= 2.
    accepted = stable & (deviation(rms) <= 2.)
    if accepted.sum() < 3:
        accepted = stable if stable.sum() >= 3 else np.ones_like(stable)
    return dict(poles=len(e), mass=w.sum(), low_mass=w[abs(e)<1.e-5].sum(), excluded_mass=w[~use].sum(),
                cutoff=scales.tolist(), Z=z, C=np.median(c[accepted]), lower=sigma[windows].tolist(),
                C_windows=c.tolist(), rms_log10=rms.tolist(), accepted=accepted.tolist(),
                sigma=sigma.tolist(), damping=rate.tolist())


def published(path):
    if hashlib.md5(path.read_bytes()).hexdigest() != "9c5c69ca116e8c0e9b873f44f23397a9":
        raise ValueError("Expected Figs1-2_SIAM-low-energy.zip from Zenodo 22829586")
    with ZipFile(path) as archive:
        def data(name):
            with archive.open("SIAM-low-energy/"+name+"_Lambda1.7.mat") as f:
                return loadmat(f, simplify_cells=True)
        rpt = data("RPT")
        nrg = data("SEdisc_NRGSemiCirc_U2")
        return dict(RPT=dict(C=rpt["C"], Z=rpt["Z"]), NRG=analyze(nrg["wdiscavgT"],nrg["SEdiscavgT"]))


def pooled(build, source, destination, nz, jobs):
    destination.mkdir()
    run(destination, build/"tools/nrg-selfenergy", "--order", "discrete-averaged", "--save-poles",
        "--jobs", str(jobs), *(source/str(i+1) for i in range(nz)))
    rows = np.loadtxt(destination/"poles.dat")
    assert np.all(rows[:,0] == 0.) and np.all(rows[:,4] == 0.)
    poles = rows[rows[:,1] == 1]
    np.testing.assert_allclose(poles[:,3].sum(), 1., atol=2.e-11, rtol=0.)
    return analyze(poles[:,2],poles[:,3])


def compare_orders(freq, binned, rows, pooled_rows):
    """Check the change from pooling against the mixed-correlator covariance."""
    g, right, left, _ = np.asarray(binned).reshape(len(binned),len(freq),4).transpose(2,0,1)
    a = left/g - left.mean(axis=0)/g.mean(axis=0)
    b = right/g - right.mean(axis=0)/g.mean(axis=0)
    change = np.mean(g*a*b, axis=0)

    def dynamic(table):
        poles = table[table[:,1] == 1]
        return (1/(1j*freq[:,None]-poles[:,2])) @ poles[:,3]

    difference = dynamic(pooled_rows) - dynamic(rows)/len(binned)
    np.testing.assert_allclose(difference, change, rtol=0., atol=2.e-11)
    return dict(matsubara=freq.tolist(), pooled_minus_mean=np.c_[difference.real,difference.imag].tolist(),
                covariance_error=max(abs(change-difference)))


def local(build, root, keep, nz, bins, sqrt, jobs):
    options = dict(keep=keep, nmax=48, T=2.e-5, Lambda=1.7, eps=-1., U=2., gamma=.5,
                   semicircle=True, sqrt=sqrt, bins=bins, emin=1.e-11)
    results = dict(inputs=options, nz=nz, twists=[])
    correlators = []
    for j in range(1, nz+1):
        directory = root/str(j)
        generate(build, directory, j/nz, **options)
        freq, h, direct, binned, diagnostics = references(directory, -1.)
        correlators.append(binned)
        diagnostics.update(z=j/nz, sigma_bin_error=max(abs(ifg(h,binned)-ifg(h,direct))))
        results["twists"].append(diagnostics)
        print(root.name, j, diagnostics["negative_mass"], diagnostics["dyson_error"], flush=True)
    try:
        run(root, build/"tools/nrg-selfenergy", "--order", "discrete-per-z", "--save-poles",
            "--jobs", str(jobs), "--nz", str(nz), "--diagnostics")
    except RuntimeError as err:
        if sqrt or "spectral residue" not in str(err):
            raise
        results["rejected"] = str(err).strip().splitlines()[-1]
        return results
    rows = np.loadtxt(root/"poles.dat")
    assert np.all(rows[:,4] == 0.)
    for j in range(1, nz+1):
        poles = rows[(rows[:,0] == j) & (rows[:,1] == 1)]
        np.testing.assert_allclose(poles[:,3].sum(), 1., atol=2.e-11, rtol=0.)
        results["twists"][j-1]["fit"] = analyze(poles[:,2],poles[:,3])
    poles = rows[rows[:,1] == 1]
    results.update(analyze(poles[:,2],poles[:,3]/nz))
    results["pooled"] = pooled(build, root, root/"pooled", nz, jobs)
    results["comparison"] = compare_orders(freq, correlators, rows, np.loadtxt(root/"pooled/poles.dat"))
    if nz > 1:
        for j, twist in enumerate(results["twists"], 1):
            rest = poles[poles[:,0] != j]
            twist["C_without_twist"] = analyze(rest[:,2],rest[:,3]/(nz-1))["C"]
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--published", type=Path, help="Figs1-2_SIAM-low-energy.zip")
    parser.add_argument("--keep", type=int, nargs="*", default=[160, 400])
    parser.add_argument("--bins", type=int, default=150)
    parser.add_argument("--nz", type=int, default=4)
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    build = args.build.resolve()
    root = Path(tempfile.mkdtemp(dir=build, prefix="ifg-semicircle-"))
    print(root, flush=True)
    results = published(args.published) if args.published else {}
    dest = root/"summary.json"
    dest.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    for keep in args.keep:
        for sqrt in (False, True):
            name = f"keep{keep}-sqrt{int(sqrt)}"
            results[name] = local(build, root/name, keep, args.nz, args.bins, sqrt, args.jobs)
            dest.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    for name, result in results.items():
        print(name, result.get("C"), result.get("Z"), result.get("rejected"))
