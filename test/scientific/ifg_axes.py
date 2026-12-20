"""Matsubara, time and real-frequency tests on the same saved SIAM weights."""
import argparse
import json
from pathlib import Path
import re
import subprocess

import numpy as np

from benchmark_ifg import METHODS, ORDERS, pole_metrics, references
from ifg import PAIRS, bins, chain
from ifg_cthyb import bath
from ifg_siam import BETA, EPS, IW, NZ, T, U


MODES = ("standard", "sqrt")


def estimate(m, h, method):
    """Scalar estimators on complex arguments. The last two indices are (d,q)."""
    g, r, l, i = (m[...,a,b] for a in range(2) for b in range(2))
    if method == "fg":
        return l/g
    if method == "fg-right":
        return r/g
    if method == "ifg":
        return h+i-l*r/g
    raise ValueError(method)


def measure(path):
    names, values = (path/"customfdm").read_text().splitlines()[-2:]
    obs = dict(zip(names.lstrip("#").split(), map(float, values.split()), strict=True))
    v, _, _ = chain(path)
    n = obs["n_d"]
    double = obs["n_d_ud"]
    np.testing.assert_allclose(obs["n_d^2"], n+2*double, rtol=0., atol=2e-13)
    assert obs["T"] == T
    counts = list(map(int, re.findall(r"nrkept=(\d+)", (path/"nrg.log").read_text())))
    return [n, double, v*obs["hop0"], obs["SigmaHartree"], max(counts[:-1]), len(counts)]


def read_twists(work, mode):
    paths = [work/mode/str(j) for j in range(1,NZ+1)]
    data = [references(p,EPS) for p in paths]
    weights = []
    for j,p in enumerate(paths):
        np.testing.assert_allclose(1j*data[j][0], IW, atol=1e-16, rtol=0.)
        rows = []
        for pair in PAIRS:
            e, w = bins(p,"FDM",pair).T
            if not rows and not weights:
                energy = e
            np.testing.assert_array_equal(e,energy)
            rows.append(w)
        weights.append(np.column_stack(rows))
    w = np.array(weights).reshape(NZ,-1,2,2)
    used = (w != 0.).any(axis=(0,2,3))
    return paths, data, energy[used], w[:,used]


def extract(cli, work, mode, jobs):
    """Check all six discrete recipes, including failures, against the saved inputs."""
    paths, data, _, _ = read_twists(work,mode)
    directory = work/"poles"/mode
    directory.mkdir(parents=True)
    np.savetxt(directory/"grid", np.c_[IW.real,IW.imag])
    summary = {}
    for order in ORDERS[:2]:
        for method in METHODS[:3]:
            key = order+"-"+method
            dest = directory/key
            dest.mkdir()
            cmd = [cli, "--order", order, "--estimator", method, "--jobs", str(jobs), *paths]
            subprocess.run([*cmd, "--probes", directory/"grid"], cwd=dest, check=True)
            probe = np.loadtxt(dest/"sigma.dat")
            sigma = probe[:,2]+1j*probe[:,3]
            m = np.stack([r[3] for r in data])
            h = np.array([r[1] for r in data])[:,None]
            ref = (estimate(m,h,method).mean(axis=0) if order == ORDERS[0]
                   else estimate(m.mean(axis=0),h.mean(),method))
            np.testing.assert_allclose(sigma, ref, rtol=0., atol=2e-13)
            r = subprocess.run([*cmd,"--save-poles"], cwd=dest, text=True, capture_output=True)
            if r.returncode:
                if mode != "standard" or r.returncode != 1 or "residue" not in r.stderr:
                    raise RuntimeError(f"{dest}: {r.stderr}")
                summary[key] = {"rejected": r.stderr.strip()}
            else:
                check, approx = pole_metrics(dest,data,method)
                np.testing.assert_allclose(approx, sigma, atol=2e-13, rtol=0.)
                summary[key] = {"expansions": check}
            print(mode, key, summary[key].get("rejected", "ok"), flush=True)
    (directory/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")


def mesh(n, span, scale):
    """Midpoint rule in s, x = scale sinh(s), with the physical Jacobian."""
    assert n%2 == 0
    step = 2*np.arcsinh(span/scale)/n
    s = step*(np.arange(n)-(n-1)/2)
    return scale*np.sinh(s), scale*step*np.cosh(s)


def hilbert(x, dx, density):
    """PV on interleaved grids. Each target lies halfway between quadrature nodes."""
    out = np.empty_like(density)
    for parity in (0,1):
        y = x[parity::2]
        source = density[...,parity::2]*(2*dx[parity::2])
        target = x[1-parity::2]
        out[...,1-parity::2] = source @ (1/(target-y[:,None]))
    return out-1j*np.pi*density


def broaden(x, e, w, alpha, omega0):
    """Independent quadrature of the peak-frequency hybrid kernel in broadening.hpp.

    w has shape (number of poles, number of spectra). The Gaussian and
    log-Gaussian tails beyond 12 widths are below exp(-144).
    """
    a = np.zeros((len(x), w.shape[1]))
    logmax = 12*alpha+alpha**2/4
    for sign in (-1,1):
        indices = np.flatnonzero(e >= 0 if sign == 1 else e < 0)
        indices = indices[np.argsort(sign*e[indices])]
        y = sign*e[indices]
        weights = w[indices]
        mix = np.zeros_like(y)
        nz = y > 0
        mix[nz] = np.exp(-(np.minimum(0.,np.log(y[nz]/omega0))/alpha)**2)
        lo = np.searchsorted(x,-13*omega0)
        hi = np.searchsorted(x,13*omega0)
        end = np.searchsorted(y,omega0)
        # Gaussian peaks close to the origin may contribute on both sides.
        for k in range(0,end,512):
            part = slice(k,min(k+512,end))
            ker = np.exp(-((x[lo:hi,None]-sign*y[part])/omega0)**2)/omega0
            a[lo:hi] += ker @ ((1-mix[part,None])*weights[part])
        for j in np.flatnonzero(x*sign > 0):
            t = abs(x[j])
            lo,hi = np.searchsorted(y,[t*np.exp(-logmax),t*np.exp(logmax)])
            part = slice(lo,hi)
            ker = np.exp(-(np.log(t/y[part])/alpha-alpha/4)**2)/(alpha*t)
            a[j] += (ker*mix[part]) @ weights[part]
    return a.T/np.sqrt(np.pi)


def time_values(e, w):
    """Fermionic 0+, beta/2 and beta- limits, integrated spectral weights along last axis."""
    half = e*(BETA/2)
    f = np.exp(-np.logaddexp(2*half,0.))
    return -w @ np.stack([1-f,np.exp(-np.logaddexp(half,-half)),f],axis=-1)


def crossover(x, full, imaginary, center=3*T):
    u = np.clip(.5*(1+np.log(abs(x)/center)/np.log(3.)),0.,1.)
    blend = u**3*(10+u*(-15+6*u))
    return blend*full+(1-blend)*imaginary


def continuous(x, dx, a, h):
    """Return self-energy spectral densities per twist and for the pooled input."""
    ret = hilbert(x,dx,a).transpose(0,3,1,2)
    result = {m: -estimate(ret,h[:,None],m).imag for m in METHODS[:3]}
    g,r,l,i = a.reshape(len(h),4,-1).transpose(1,0,2)
    if (g == 0).any():
        raise ValueError("Zero electron density")
    result["ifg-im"] = np.pi*(i-l/g*r)
    result["ifg-crossover"] = crossover(x,result["ifg"],result["ifg-im"])
    return np.array([result[m] for m in METHODS])/np.pi


def curve(x, dx, a, h):
    w = a*dx
    sigma = h+w @ (1/(IW-x[:,None]))
    return dict(sigma=sigma, mass=w.sum(), negative=-np.minimum(w,0).sum(),
                im_max=max(0.,-np.pi*a.min()), damping=np.pi*np.mean(a[len(a)//2-1:len(a)//2+1]))


def broadened(work, mode, n, alpha, ratio, span):
    _, refs, e, weights = read_twists(work,mode)
    x, dx = mesh(n,span,ratio*T)
    h = np.array([r[1] for r in refs])
    a = broaden(x,e,weights.transpose(1,0,2,3).reshape(len(e),-1),alpha,ratio*T).reshape(NZ,2,2,n)
    cor = np.concatenate([a,a.mean(axis=0,keepdims=True)])
    hh = np.r_[h,h.mean()]
    density = continuous(x,dx,cor,hh)
    # Independent route: apply the analytic estimators to the Cauchy transforms
    # of the broadened correlators. Agreement requires no poles off the real axis.
    transformed = ((cor*dx) @ (1/(IW-x[:,None]))).transpose(0,3,1,2)
    data = dict(x=x, dx=dx, a=a, masses=a @ dx)
    for k,method in enumerate(METHODS):
        for pooled in (False,True):
            key = ORDERS[2+int(pooled)]+"-"+method
            d = density[k,-1] if pooled else density[k,:-1].mean(axis=0)
            row = curve(x,dx,d,h.mean())
            if k < 3:
                check = estimate(transformed,hh[:,None],method)
                ref = check[-1] if pooled else check[:-1].mean(axis=0)
                row["analytic_difference"] = np.max(abs(ref-row["sigma"]))
            data.update({key+"."+f: v for f,v in dict(row,density=d).items()})
    for key, checks in json.loads((work/"poles"/mode/"summary.json").read_text()).items():
        if "rejected" in checks:
            continue
        path = work/"poles"/mode/key/"poles.dat"
        p = np.loadtxt(path)
        c = p[:,1]==0
        values = p[~c,3,None]/c.sum()
        d = broaden(x,p[~c,2],values,alpha,ratio*T)[0]
        row = curve(x,dx,d,p[c,3].mean())
        data.update({key+"."+f: v for f,v in dict(row,density=d).items()})
    return data


def raw(work, mode):
    paths, refs, e, w = read_twists(work,mode)
    obs = np.array([measure(p) for p in paths])
    h = obs[:,3,None]
    direct = np.array([r[2] for r in refs])
    binned = np.array([r[3] for r in refs])
    v = np.stack([bath(work,j,IW) for j in range(1,NZ+1)])
    m = np.stack([np.einsum("zeij,e->zij", w, e**k) for k in range(3)])
    g = direct[:,:,0,0]
    data = dict(obs=obs, direct=direct, binned=binned, hybridization=v, moments=m,
                dyson=IW-EPS-v-1/g, tau=time_values(e,w[:,:,0,0]), negative_g=-w[:,:,0,0].clip(max=0).sum(axis=1),
                mixed=np.abs(w[:,:,0,1]-w[:,:,1,0]).sum(axis=1))
    for method in METHODS[:3]:
        z = estimate(direct,h,method)
        pooled = estimate(direct.mean(axis=0),h.mean(),method)
        data[method] = z
        data[method+".pooled"] = pooled
        data[method+".bin_error"] = np.max(abs(z-estimate(binned,h,method)))
    return data


def label(mode,n,alpha,ratio,span):
    return f"{mode}-{n}-{alpha:g}-{ratio:g}-{span:g}.npz"


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--cli",type=Path,help="Generate the unbroadened poles and probes first")
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--mode",nargs="+",choices=MODES,default=MODES)
    p.add_argument("--raw",action="store_true")
    p.add_argument("--points",type=int,default=2048)
    p.add_argument("--alpha",type=float,nargs="*",default=[])
    p.add_argument("--ratio",type=float,default=1.)
    p.add_argument("--span",type=float,default=8.)
    args = p.parse_args()
    work = args.work.resolve()
    out = work/"axes"
    out.mkdir(exist_ok=True)
    for mode in args.mode:
        if args.raw:
            with (out/f"{mode}.npz").open("xb") as f:
                np.savez_compressed(f,**raw(work,mode))
        if args.cli:
            extract(args.cli.resolve(),work,mode,args.jobs)
        for alpha in args.alpha:
            path = out/label(mode,args.points,alpha,args.ratio,args.span)
            result = broadened(work,mode,args.points,alpha,args.ratio,args.span)
            with path.open("xb") as f:
                np.savez_compressed(f,**result)
            print(path, result["continuous-per-z-ifg.analytic_difference"],flush=True)
