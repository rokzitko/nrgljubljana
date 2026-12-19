"""Reproducible matched-twist sweep. All raw solver and postprocessing results stay in the build tree."""
import argparse
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np

from ifg import chain, generate, spectra
from validate_ifg import ed_reference, ifg, resolvent


METHODS = ("fg", "fg-right", "ifg", "ifg-im", "ifg-crossover")
ORDERS = ("discrete-per-z", "discrete-averaged", "continuous-per-z", "continuous-averaged")


def area(x, y):
    return np.sum(np.diff(x)*(y[...,1:]+y[...,:-1])/2, axis=-1)


def references(path, eps):
    e, w, freq, direct = spectra(path)
    m = json.loads((path/"diagnostics.json").read_text())
    h = m["hartree"]
    binned = resolvent(e, w, 1j*freq)
    V, t, onsite = chain(path)
    inv = 1j*freq-onsite[-1]
    for k in reversed(range(len(t))):
        inv = 1j*freq-onsite[k]-t[k]**2/inv
    g, r, l, i = direct.reshape(-1,4).T
    bare = 1j*freq-eps-V**2/inv
    m.update(eom_left=max(abs(bare*g-1-l)), eom_right=max(abs(bare*g-1-r)),
             eom_composite=max(abs(bare*r-h-i)), dyson_error=max(abs(bare-1/g-ifg(h,direct))))
    return freq, h, direct, binned, m


def pole_metrics(path, ref, method):
    p = np.loadtxt(path/"poles.dat", ndmin=2)
    assert np.all(p[:,4] == 0.)
    results = []
    values = []
    for index in np.unique(p[:,0]).astype(int):
        rows = p[p[:,0] == index]
        assert rows[0,1] == 0.
        e, w = rows[1:,2:4].T
        group = [ref[index-1]] if index else ref
        h = np.mean([r[1] for r in group])
        m = np.mean([r[3] for r in group], axis=0)
        analytic = ifg(h,m) if method == "ifg" else m[:,1,0]/m[:,0,0] if method == "fg" else m[:,0,1]/m[:,0,0]
        approx = rows[0,3] + (1/(1j*group[0][0][:,None]-e))@w
        values.append(approx)
        np.testing.assert_allclose(approx, analytic, atol=3e-10, rtol=2e-11)
        if method == "ifg":
            assert np.all(w >= 0.)
        results.append(dict(twist=int(index), poles=len(w), constant=rows[0,3], mass=w.sum(), negative=-w.clip(max=0).sum(),
                            identity_error=max(abs(approx-analytic)),
                            mats_error=max(abs(approx-np.mean([ifg(r[1],r[2]) for r in group], axis=0)))))
    return results, np.mean(values, axis=0)


def finite_reference(case, refs, options):
    """Mean of the per-twist IFG expressions from full Lehmann dynamics."""
    values = []
    for k, ref in enumerate(refs, 1):
        e, w, *_ = ed_reference(case/str(k), options["keep"], options["T"], .7, -.17, options.get("sqrt", False))
        values.append(ifg(w[:,0,1].sum(), resolvent(e, w, 1j*ref[0])))
    return np.mean(values, axis=0)


def comparison(cli, case, directory, refs, args, kernel, width, order, method, T, fixed_bath=False, targets=None):
    discrete = order.startswith("discrete")
    record = dict(case=case.name, nz=len(refs), order=order, estimator=method, kernel=kernel, alpha=width)
    if discrete and method in METHODS[3:]:
        record.update(status="inapplicable")
        return record
    path = directory/f"{order}-{method}"
    path.mkdir()
    twists = [case/str(i+1) for i in range(len(refs))]
    cmd = [cli, "--order", order, "--estimator", method, "--temperature", str(T),
           "--mesh", directory/"mesh", "--kernel", kernel, "--alpha", str(width), "--jobs", str(args.jobs)]
    if method == "ifg-crossover":
        cmd += ["--crossover", str(3*T), "--width", "3"]
    if fixed_bath:
        cmd += ["--hartree", "SigmaHd", "--gamma", "0.2"]
    if discrete:
        cmd += ["--save-poles"]
    start = time.monotonic()
    with (path/"log").open("w") as log:
        proc = subprocess.Popen([*cmd, *twists], cwd=path, stdout=log, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
    record.update(seconds=time.monotonic()-start, rss_MiB=usage.ru_maxrss/(1048576 if sys.platform == "darwin" else 1024))
    if proc.returncode:
        if proc.returncode != 1:
            raise RuntimeError(f"abnormal termination: {path}")
        record.update(status="rejected", reason=(path/"log").read_text().strip())
        return record
    x, real, im = np.loadtxt(path/"sigma.dat").T
    assert np.all(np.isfinite([x, real, im]))
    density = -im/np.pi
    record.update(status="ok", mass=area(x,density), negative=area(x,-density.clip(max=0)),
                  positive_im=max(0.,max(im)), scattering=-im[len(x)//2], re0=real[len(x)//2],
                  slope=(real[len(x)//2]-real[len(x)//2-1])/(x[len(x)//2]-x[len(x)//2-1]))
    if fixed_bath:
        return record
    static = np.mean([r[1] for r in refs])
    if discrete:
        results, approx = pole_metrics(path, refs, method)
        record.update(twists=results)
        static = np.mean([p["constant"] for p in results])
    # This metric includes broadening, finite-window and mesh quadrature errors.
    # The reference is independent of the saved bins and fixed across all orders.
    freq = refs[0][0]
    mats = static+area(x,density/(1j*freq[:,None]-x))
    target = np.mean([ifg(r[1],r[2]) for r in refs],axis=0)
    record.update(mats_max=max(abs(mats-target)), mats_rms=np.sqrt(np.mean(abs(mats-target)**2)))
    if targets:
        for name, reference in targets.items():
            record[name+"_rms"] = np.sqrt(np.mean(abs(mats-reference)**2))
            if discrete:
                record[name+"_pole_rms"] = np.sqrt(np.mean(abs(approx-reference)**2))
    return record


def sweep(args, root):
    cases = {
        "exact": dict(nmax=2, keep=10000, T=.05),
        "standard": {}, "sqrt": dict(sqrt=True),
        "ph-standard": dict(eps=-.35), "ph-sqrt": dict(eps=-.35,sqrt=True),
        "free": dict(U=0,sqrt=True),
        "projected": dict(nmax=2,keep=8,T=.05,sqrt=True),
        "lambda2": dict(Lambda=2,sqrt=True,keep=160,nmax=10),
        "fine": dict(sqrt=True,bins=600), "coarse": dict(sqrt=True,bins=50),
        "immediate": dict(sqrt=True,immediate=1e-16), "trim": dict(sqrt=True,trim=1e-16),
        "keep160": dict(sqrt=True,keep=160),
    }
    if args.fixed_bath:
        cases = {"fixed": dict(T=args.temperature)}
    targets = {}
    for name, options in cases.items():
        case = args.fixed_bath.resolve() if args.fixed_bath else root/name
        nz = args.nz if args.fixed_bath else 4 if name == "sqrt" else 2
        refs = []
        if args.fixed_bath:
            refs = [None]*nz
        else:
            for k in range(1,nz+1):
                path = case/str(k)
                generate(args.build,path,k/nz,**options)
                ref = references(path,options.get("eps",-.17))
                refs.append(ref)
                (path/"reference.json").write_text(json.dumps(ref[-1],indent=2)+"\n")
        if name == "exact":
            targets["ed"] = finite_reference(case, refs, options)
        if name == "projected":
            for k in range(1, nz+1):
                for a, b in zip(chain(root/"exact"/str(k)), chain(case/str(k)), strict=True):
                    np.testing.assert_array_equal(a, b)
            targets["projected"] = finite_reference(case, refs, options)
        configurations = [("peak",.3,args.points)]
        if name == "sqrt":
            configurations += [("peak",.15,args.points), ("peak",.5,args.points),
                               ("output",.3,args.points), ("gaussian",.025,args.points)]
        if name in ("sqrt", "exact", "projected"):
            configurations.append(("peak",.3,2*args.points))
        groups = [refs] if nz != 4 or args.fixed_bath else [refs[-1:],refs[1::2],refs]
        for group in groups:
            for kernel,width,points in configurations:
                if len(group) != 2 and (kernel,width,points) != configurations[0]:
                    continue
                directory = root/f"{name}-{len(group)}-{kernel}-{width}-{points}"
                directory.mkdir()
                if args.fixed_bath:
                    mesh = np.loadtxt(case/"mesh.used.dat")[:,0]
                    width = args.alpha
                else:
                    x = np.geomspace(1.e-4,4.,points)
                    mesh = np.r_[-x[::-1],x]
                np.savetxt(directory/"mesh", mesh)
                # The four-twist run supplies the nested z=1 and z=1/2,1 subsets.
                source = case
                if len(group) != len(refs):
                    source = directory/name
                    source.mkdir()
                    for j in range(len(group)):
                        (source/str(j+1)).symlink_to(case/str((j+1)*len(refs)//len(group)), target_is_directory=True)
                methods = METHODS if args.fixed_bath or name in ("standard","sqrt","ph-standard","ph-sqrt","exact","projected") else ("ifg",)
                if points != args.points:
                    methods = ("ifg",)
                counts = {}
                with (root/"summary.jsonl").open("a") as out:
                    for order,method in itertools.product(ORDERS,methods):
                        data = comparison(args.build/"tools/nrg-selfenergy", source,directory,group,args,kernel,width,order,method,
                                           options.get("T",.01), bool(args.fixed_bath),
                                           targets if name in ("exact","projected") else None)
                        data["points"] = len(mesh)
                        out.write(json.dumps(data,allow_nan=False)+"\n")
                        out.flush()
                        counts[data["status"]] = counts.get(data["status"],0)+1
                print(directory.name, counts, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build",type=Path)
    parser.add_argument("--points",type=int,default=48,help="points per sign")
    parser.add_argument("--jobs",type=int,default=2)
    parser.add_argument("--fixed-bath",type=Path,help="Jamova iteration with saved twists, SigmaHd and mesh.used.dat")
    parser.add_argument("--nz",type=int,default=2)
    parser.add_argument("--temperature",type=float,default=.01)
    parser.add_argument("--alpha",type=float,default=.3)
    args = parser.parse_args()
    args.build = args.build.resolve()
    root = Path(tempfile.mkdtemp(dir=args.build, prefix="ifg-orders-"))
    print(root,flush=True)
    sweep(args,root)
