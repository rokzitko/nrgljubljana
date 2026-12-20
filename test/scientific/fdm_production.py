"""Truncation and temperature dependence of paired flat-band SIAM results."""
import argparse
import configparser
from pathlib import Path

import numpy as np

from fdm_benchmark import fermi, rms, save
from fdm_runs import MODES, production
from ifg import PAIRS, bins
from ifg_axes import estimate
from ifg_compare import V2, lookup, paired_error
from ifg_cthyb import bath
from ifg_fl import TEMPS, curvature, fits, fixed_point, gaussian_after, width_sweep
from ifg_siam import EPS, NZ, T, U


def read(base, mode, temp, cut, j):
    p = base/mode/str(j)
    cfg = configparser.ConfigParser()
    cfg.read(p/"param")
    par = cfg["param"]
    assert (p/"DONE").is_file() and par.getboolean("fdm_sqrt") == (mode == "sqrt")
    assert (par.getfloat("T"),par.getfloat("z"),par.getfloat("keepenergy")) == (temp,j/NZ,cut)
    assert (par.getint("keep"),par.getfloat("Lambda")) == (10000,2.)
    assert (cfg["extra"].getfloat("eps1"),cfg["extra"].getfloat("U1")) == (EPS,U)
    assert par.getfloat("discard_trim") == par.getfloat("discard_immediately") == 0.
    assert par.getint("bins") == (600 if temp == T else 1200)
    names,values = (p/"customfdm").read_text().splitlines()[-2:]
    obs = dict(zip(names.lstrip("#").split(), map(float,values.split()), strict=True))
    h = obs["SigmaHartree"]
    np.testing.assert_allclose(h,U*obs["n_d"]/2,rtol=0.,atol=2.e-13)
    iw = 1j*np.pi*temp*(2*np.arange(8 if temp == T else 3)+1)
    columns, direct = [], []
    for pair in PAIRS:
        e,w = bins(p,"FDM",pair).T
        if not columns:
            energy = e
        np.testing.assert_array_equal(e,energy)
        columns.append(w)
        freq,re,im = np.loadtxt(p/f"spec_FDMmats_dens_{pair}.dat").T
        np.testing.assert_allclose(1j*freq,iw,rtol=1.e-14,atol=0.)
        direct.append(re+1j*im)
    w = np.column_stack(columns)
    np.testing.assert_allclose(w.sum(0),[1.,h,h,U*h],atol=2.e-10,rtol=0.)
    if mode == "sqrt":
        np.testing.assert_allclose(w[:,1],w[:,2],atol=1.e-14,rtol=0.)
        assert np.all(w[:,[0,3]] >= 0.) and np.all(w[:,1]**2 <= (1.+1.e-12)*w[:,0]*w[:,3])
    m = np.column_stack(direct).reshape(-1,2,2)
    binned = (1/(iw[:,None]-e) @ w).reshape(-1,2,2)
    g,r,l,i = direct
    bare = iw-EPS-bath(base,j,iw)
    fg,ifg = (estimate(m,h,method) for method in ("fg","ifg"))
    electron = w[:,0]
    c1,c2 = curvature(ifg,temp)
    subnormal = ((abs(w) > 0.) & (abs(w) < np.finfo(float).tiny)).any(axis=1)
    metrics = dict(T=temp,cut=cut,j=j,nmax=par.getint("Nmax"),mode=mode,subnormal_bins=subnormal.sum(),
                   negative=abs(electron.clip(max=0.).sum()),
                   dn=fermi(e,temp)@electron-obs["n_d"]/2,
                   dm1=e@electron-(EPS+h), dm2=e**2@electron-(EPS**2+(2*EPS+U)*h+V2),
                   rd=rms(bare*g-1-l), rq=rms(bare*r-h-i), Gbin=rms(g-binned[:,0,0]),
                   IFGbin=rms(ifg-estimate(binned,h,"ifg")), ReFG=fg[0].real, ReIFG=ifg[0].real,
                   ImFG=fg[0].imag, ImIFG=ifg[0].imag, C012=3*c2-2*c1)
    return e,w,h,metrics,dict(G=g,FG=fg,IFG=ifg)


def matched(samples, estimates):
    """Paired RMS changes. Delete one replica in one bath at a time."""
    for cut in (8,10,12):
        for obs in ("G","FG","IFG"):
            key = "g" if obs=="G" else "sigma"
            conventional,sqrt = (np.mean([estimates[cut,j,m][obs] for j in range(1,NZ+1)],axis=0) for m in MODES)
            for kind,subset in (("continuum",samples[:1]),("matched",samples[1:])):
                ref = np.mean([s[0][key] for s in subset],axis=0)
                se = []
                for mean,_,drop in subset:
                    leave = ref+(drop[key]-mean[key])/len(subset)
                    se.append(paired_error(sqrt,conventional,leave))
                a,b = rms(conventional-ref),rms(sqrt-ref)
                yield dict(cut=cut,obs=obs,bath=kind,standard=a,sqrt=b,change=b-a,se=np.linalg.norm(se))


def common_grid(e, difference, temp):
    """Half the absolute difference at 600 bins/decade with a common floor."""
    if temp == T:
        return .5*abs(difference).sum()
    # Every second cold grid point is on the warm grid. Split odd points
    # equally and collect all smaller frequencies in the first bin per sign.
    n = np.searchsorted(e[:len(e)//2],1.e-10)
    assert e[n] == 1.e-10
    fine = difference.reshape(2,-1)
    coarse = fine[:,n::2].copy()
    coarse[:,0] += fine[:,:n].sum(axis=1)
    coarse[:,1:] += .5*fine[:,n+1::2]
    coarse[:,:-1] += .5*fine[:,n+1::2]
    return .5*abs(coarse).sum()


def study(warm,cold,out):
    ensembles = [lookup(warm,"segment",j) for j in range(NZ+1)]
    # TRIQS 4.0.2 sets the low bit of each seed.
    assert len({seed | 1 for _,_,seeds in ensembles for seed in seeds}) == 288
    samples = [s[0] for s in ensembles]
    runs = list(production(warm,cold))
    runs.extend((t/1.e6,10,j,cold/f"t{t}") for t in TEMPS[1:] for j in range(1,NZ+1))
    all_rows,low,estimates = [],[],{}
    for temp,cut,j,base in runs:
        a,b = [read(base,m,temp,cut,j) for m in MODES]
        assert (base/"standard"/str(j)/"data").read_bytes() == (base/"sqrt"/str(j)/"data").read_bytes()
        np.testing.assert_array_equal(a[0],b[0])
        assert a[2] == b[2]
        difference = a[1][:,0]-b[1][:,0]
        moved = .5*abs(difference)
        moved600 = common_grid(a[0],difference,temp)
        changes = {f"d{k}":rms(a[-1][k]-b[-1][k]) for k in a[-1]}
        for e,w,h,row,values in (a,b):
            if temp == T:
                assert (base/"standard"/str(j)/"data").read_bytes() == (warm/"standard"/str(j)/"data").read_bytes()
                estimates[cut,j,row["mode"]] = values
                ref = samples[j][0]
                row.update(G_error=rms(values["G"]-ref["g"]),FG_error=rms(values["FG"]-ref["sigma"]),
                           IFG_error=rms(values["IFG"]-ref["sigma"]))
            all_rows.append(dict(**row,moved=moved.sum(),moved600=moved600,moved_10T=moved[abs(e)<10*temp].sum(),**changes))
        if temp == 1.e-6:
            levels = fixed_point(base/"standard"/str(j))
            window = levels[np.isin(levels[:,0],[44,46,48])]
            assert len(window) == 3
            e,w,h = b[:3]
            use = (w != 0.).any(axis=1)
            data = e[use],w[use],h,None,None
            slope = fits(width_sweep(data,temp),temp)[2]
            assert tuple(slope[:2]) == (16,48)
            rate = -gaussian_after(*data[:3],temp)[1].imag
            low.append(dict(cut=cut,j=j,Re_fp=window[:,4].mean(),C_fp=window[:,9:].mean(),
                            C_omega=slope[5],R_T=rate))
    save(out/"warm.dat",[r for r in all_rows if r["T"] == T])
    save(out/"cold.dat",[r for r in all_rows if r["T"] != T])
    save(out/"ctseg.dat",list(matched(samples,estimates)))
    save(out/"slopes.dat",low)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("warm","cold","out"):
        parser.add_argument(name,type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    study(args.warm,args.cold,args.out)
