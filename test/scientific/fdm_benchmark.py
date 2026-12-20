"""Compare paired solver runs with one-body and projected many-body dynamics."""
import argparse
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

from fdm_density import indicators
from fdm_runs import GAP, MODES, SUITES, cases, resonance_path
from ifg import PAIRS, bins, chain, spectra
from validate_ifg import ifg, projected_chain, resolvent


def save(path, records):
    keys = list(records[0])
    with path.open("w") as out:
        print("#", *keys, file=out)
        for row in records:
            assert list(row) == keys
            assert all(isinstance(v,str) or np.isfinite(v) for v in row.values())
            print(*(v if isinstance(v,str) else f"{v:.12g}" for v in row.values()), file=out)


def fermi(e, T):
    return np.exp(-np.logaddexp(e/T,0.))


def rms(a):
    return np.sqrt(np.mean(abs(a)**2))


def one_body(path, c):
    if c.bath == "bcs":
        normal, pairing = (path/"data").read_text().rsplit("\nz\n",1)[1].split("\nZ\n")
        n = c.nmax+1
        x, y = np.fromstring(normal,sep=" "), np.fromstring(pairing,sep=" ")
        np.testing.assert_array_equal(y, np.r_[n-1,np.full(n,GAP),n-1,np.zeros(n)])
        assert x[0] == x[n+1] == n-1 and len(x) == 2*n+2
        v,t,onsite = np.sqrt(.16/np.pi), x[1:n], x[n+2:]
    else:
        v,t,onsite = chain(path)
    assert len(t) == c.nmax and len(onsite) == c.nmax+1
    bond = np.r_[v,t]
    h = np.diag(np.r_[c.eps,onsite])+np.diag(bond,1)+np.diag(bond,-1)
    if c.bath == "bcs":
        delta = np.diag(np.r_[0.,y[1:n+1]])
        h = np.block([[h,delta],[delta,-h]])
    e,u = np.linalg.eigh(h)
    w = u[0]**2
    np.testing.assert_allclose([w.sum(),e@w,e**2@w],[1.,c.eps,c.eps**2+v*v],rtol=0.,atol=5.e-14)
    return e,w


def integrals(e, w):
    return dict(m1=e@w, m2=e**2@w, W002=w[abs(e)<.002].sum(), W008=w[abs(e)<.008].sum(),
                W01=w[abs(e)<.01].sum(), W05=w[abs(e)<.05].sum())


def electron(path, c):
    assert (path/"DONE").is_file()
    e,w = bins(path,"FDM",PAIRS[0]).T
    gt,ls = (bins(path,a,PAIRS[0]) for a in ("FDMgt","FDMls"))
    np.testing.assert_array_equal(e,ls[:,0])
    np.testing.assert_array_equal(e,gt[:,0])
    np.testing.assert_allclose(w,ls[:,1]+gt[:,1],rtol=0.,atol=5.e-14)
    np.testing.assert_allclose(w.sum(),1.,rtol=0.,atol=5.e-11)
    f,re,im = np.loadtxt(path/f"spec_FDMmats_dens_{PAIRS[0]}.dat").T[:,:8]
    np.testing.assert_allclose(f,np.pi*c.T*(2*np.arange(8)+1),rtol=1.e-14,atol=0.)
    g = re+1j*im
    binned = 1/(1j*f[:,None]-e) @ w
    balance = ls[:,1]-fermi(e,c.T)*w
    info = dict(negative=abs(w.clip(max=0.).sum()), **integrals(e,w), n_ls=ls[:,1].sum(),
                balance=np.sum(abs(balance)), dn=-balance.sum(), ReG=g[0].real, ImG=g[0].imag,
                bin_max=max(abs(binned-g)))
    if path.name == "sqrt":
        assert w.min() >= 0.
    return e,w,f,g,info


def pair_data(work,c):
    root = c.path(work)
    assert (root/"standard/data").read_bytes() == (root/"sqrt/data").read_bytes()
    a,b = (electron(root/m,c) for m in MODES)
    np.testing.assert_array_equal(a[0],b[0])
    np.testing.assert_allclose(a[-1]["n_ls"],b[-1]["n_ls"],rtol=0.,atol=5.e-11)
    moved = .5*np.sum(abs(a[1]-b[1]))
    for mode,(e,w,f,g,info) in zip(MODES,(a,b),strict=True):
        yield mode,e,w,1j*f,g,dict(**asdict(c), mode=mode, moved=moved, **info)


def reference_bins(e,x,y,c):
    """Interpolate the exact poles on the solver grid, including its low-energy floor."""
    n = len(e)//2
    np.testing.assert_array_equal(e[n:],-e[:n])
    index = c.bins*np.log10(np.maximum(abs(x),e[0])/e[0])
    i = np.floor(index).astype(int)
    frac = index-i
    assert i.max()+1 < n
    i[x<0] += n
    result = np.zeros_like(e)
    np.add.at(result,i,(1-frac)*y)
    np.add.at(result,i+1,frac*y)
    return result


def bands(work,c,peaks):
    x,y = one_body(c.path(work)/"standard",c)
    exact = {"ref_"+k:v for k,v in integrals(x,y).items()}
    for mode,e,w,iw,g,row in pair_data(work,c):
        ref = 1/(iw[:,None]-x) @ y
        ref_bins = reference_bins(e,x,y,c)
        ref_ls = reference_bins(e,x,y*fermi(x,c.T),c)
        order = np.argsort(e)
        cdf = np.diff(e[order]) @ abs(np.cumsum((w-ref_bins)[order])[:-1])
        if c.keep == 10000:
            np.testing.assert_allclose(g,ref,rtol=0.,atol=2.e-10)
            np.testing.assert_allclose(w,ref_bins,rtol=0.,atol=1.e-10)
        if c.bath in ("hard","bcs") and c.nmax > 2:
            subgap = abs(x) < GAP
            assert subgap.sum() == (2 if c.bath == "bcs" else 1)
            distance = abs(e[:,None]-x[subgap]).min(axis=1)
            for pole,mass in zip(x[subgap],y[subgap],strict=True):
                # Include the displaced peak even at keep=40, staying inside the gap.
                assert abs(pole)+.005 < GAP
                near = abs(e-pole) < .005
                area = w[near].sum()
                assert area > 0
                peaks.append(dict(**asdict(c),mode=mode,pole=pole,mass=mass,
                                  center=e[near]@w[near]/area,area=area))
            region = abs(e) < .09
            outside = region & (distance >= .005)
            row.update(offpole=w[outside].sum(),offpole_abs=abs(w[outside]).sum(),
                       offpole_abs004=abs(w[region & (distance >= .004)]).sum(),
                       offpole_abs006=abs(w[region & (distance >= .006)]).sum())
        else:
            row.update(offpole=0.,offpole_abs=0.,offpole_abs004=0.,offpole_abs006=0.)
        gap = min(abs(x))
        yield dict(**row, **exact, ref_n=fermi(x,c.T)@y, ref_ReG=ref[0].real, ref_ImG=ref[0].imag,
                   G0=abs(g[0]-ref[0]), G_rel=rms(g-ref)/rms(ref), cdf=cdf,
                   dm2_grid=e**2@(w-ref_bins), ref_balance=abs(ref_ls-fermi(e,c.T)*ref_bins).sum(),
                   gap=gap, below_gap=w[abs(e)<.95*gap].sum(), floor=w[abs(e)==e[0]].sum())


def truncation_gaps(work):
    """Can any kept-discarded transition contribute to the first bin?"""
    import h5py
    root = resonance_path(work)
    assert (root/"audit/data").read_bytes() == (root/"standard/data").read_bytes()
    e,w = bins(root/"standard","FDM",PAIRS[0]).T
    mask = abs(e) == e[0]
    np.testing.assert_array_equal(w[mask],bins(root/"sqrt","FDM",PAIRS[0])[mask,1])
    with h5py.File(root/"audit/raw.h5") as h:
        for n in range(1,36):
            kept,discarded = [],[]
            for block in h[f"{n}/eigen"].values():
                k = int(block["nrkept"][0])
                levels = block["absenergy"][:]
                kept.extend(levels[:k])
                discarded.extend(levels[k:])
            if discarded:
                gap = min(discarded)-max(kept)
                assert gap > e[1]
                yield dict(N=n,states=len(kept),separation=gap,bin_upper=e[1])


def short(work,c,cache):
    key = c.bath,c.z,c.T
    if key not in cache:
        p = replace(c,keep=10000).path(work)/"standard"
        x,y,*_ = projected_chain(p,10000,c.T,c.U,c.eps)
        cache[key] = x,y
    x,y = cache[key]
    path = c.path(work)
    untruncated = replace(c,keep=10000).path(work)/"standard"
    assert (untruncated/"data").read_bytes() == (path/"standard/data").read_bytes()
    a,b,discarded_h,energies,rho,mat,contract = projected_chain(path/"standard",c.keep,c.T,c.U,c.eps)
    np.testing.assert_allclose(mat@mat.T,rho,atol=2.e-15,rtol=0.)
    v,s,_ = np.linalg.svd(mat,full_matrices=False)
    root = (v*s)@v.T
    d,u = np.linalg.eigh(rho)
    assert d.min() > -1.e-14
    eig_root = (u*np.sqrt(d.clip(min=0.)))@u.T
    np.testing.assert_allclose(root@root,rho,atol=5.e-15,rtol=0.)
    k = len(energies)
    _,comm,edge = indicators([(1,energies,rho)]) if k < 64 else (0.,0.,0.)

    def nearest(energy,weight):
        indices = np.flatnonzero(abs(weight[:,0,0]) > 1.e-12)
        return energy[indices[np.argmin(abs(energy[indices]))]]

    for mode,e,w,iw,g,row in pair_data(work,c):
        full = resolvent(x,y,iw)
        proj = resolvent(a,b,iw)
        if c.U == 0.:
            xb,yb = one_body(path/mode,c)
            np.testing.assert_allclose(full[:,0,0],1/(iw[:,None]-xb)@yb,atol=2.e-12,rtol=0.)
        _,weights,_,direct = spectra(path/mode)
        direct = direct[:8]
        np.testing.assert_allclose(weights.sum(0),b.sum(0),atol=2.e-12,rtol=0.)
        sqrt = mode == "sqrt"
        q,r = contract(root if sqrt else rho, sqrt)
        check = np.max(abs(resolvent(q,r,iw)-direct))
        assert check < (1.e-7 if sqrt else 2.e-11)
        sensitivity = np.max(abs(resolvent(*contract(eig_root,True),iw)-direct)) if sqrt else 0.
        h = b[:,0,1].sum()
        # Use the complete projected trace, including first-step discards,
        # for both the shell and exact projected IFG evaluations.
        np.testing.assert_allclose(h,c.U*row["n_ls"],atol=2.e-12,rtol=0.)
        np.testing.assert_allclose(row["n_ls"],fermi(a,c.T)@b[:,0,0],atol=2.e-12,rtol=0.)
        G, P = full[:,0,0], proj[:,0,0]
        sigma, projected = ifg(y[:,0,1].sum(),full), ifg(h,proj)
        v0,t,onsite = chain(path/mode)
        bath = iw-onsite[-1]
        for i in reversed(range(len(t))):
            bath = iw-onsite[i]-t[i]**2/bath
        np.testing.assert_allclose(sigma,iw-c.eps-v0**2/bath-1/G,atol=2.e-11,rtol=0.)
        approx = ifg(h,direct)
        cutoff = .05 if c.U else .01
        low = abs(q)<cutoff
        if c.keep == 10000:
            np.testing.assert_allclose(direct,full,atol=2.e-11,rtol=0.)
        if c.z == .5 and c.T == .001 and (c.keep,c.bath) in ((4,"free"),(8,"siam")):
            expected = {"free":(0.,.025498921),"siam":(-.01916784,.00409339)}[c.bath][sqrt]
            assert y[abs(x)<cutoff,0,0].sum() < 1.e-12 and b[abs(a)<cutoff,0,0].sum() < 1.e-12
            np.testing.assert_allclose([w[abs(e)<cutoff].sum(),r[low,0,0].sum()],expected,rtol=0.,atol=1.e-8)
        yield dict(**row, states=k, comm=comm, edge=edge, discarded_H=discarded_h,
                   full_ImG=G[0].imag, proj_ImG=P[0].imag, full_low=y[abs(x)<cutoff,0,0].sum(),
                   proj_low=b[abs(a)<cutoff,0,0].sum(), shell_low=r[low,0,0].sum(),
                   full_nearest=nearest(x,y), proj_nearest=nearest(a,b), shell_nearest=nearest(q,r),
                   full_m1=x@y[:,0,0], proj_m1=a@b[:,0,0], shell_m1=q@r[:,0,0],
                   shell_dn=fermi(q,c.T)@r[:,0,0]-row["n_ls"],
                   G_trunc=rms(P-G), G_shell=rms(g-P), G_total=rms(g-G),
                   IFG_trunc=rms(projected-sigma), IFG_shell=rms(approx-projected), IFG_total=rms(approx-sigma),
                   check=check, check_eigh=sensitivity)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("suite",nargs="+",choices=SUITES)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    for suite in args.suite:
        peaks,cache = [],{}
        rows = [r for c in cases(suite) for r in
                (short(args.work,c,cache) if suite == "short" else bands(args.work,c,peaks))]
        save(args.out/f"{suite}.dat",rows)
        if peaks:
            save(args.out/f"{suite}-poles.dat",peaks)
        if suite == "resonance":
            save(args.out/"separation.dat",list(truncation_gaps(args.work)))
        print(suite,len(rows),len(peaks),flush=True)
