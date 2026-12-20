"""Compare one- and three-frequency estimates of Z from the two SIAM studies."""
import argparse
import json
from pathlib import Path

import numpy as np

from benchmark_ifg import references
from ifg_axes import estimate


def quasiparticle_weights(d, temperature):
    """D_m = -Im Sigma(i nu_m). A quadratic fit allows a constant damping offset."""
    d0,d1,d2 = d
    x = np.pi*temperature
    return 1/(1+d0/x), 1/(1+(3*d1-2*d0-d2)/(2*x))


def report(bath, temperature, keep, cutoff, mode, method, twists, pooled):
    # Average the self-energy before taking the reciprocal in Z.
    negative = np.count_nonzero(twists[:,0]<0)
    for order,d in (("per-z",twists.mean(0)),("averaged",pooled)):
        z0,z012 = quasiparticle_weights(d,temperature)
        c012 = (2*d[1]-d[0]-d[2])/(8*(np.pi*temperature)**2)
        print(bath, temperature, keep, cutoff, len(twists), mode, method, order,
              *(f"{v:.12g}" for v in (*d,z0,z012,c012)),negative)


def flat(root):
    for cutoff,folder in ((10,root),(12,root/"e12")):
        rows = np.genfromtxt(folder/"damping.dat",names=True,dtype=None,encoding="utf-8")
        for t,mode,method in np.unique(rows[["T","mode","method"]]):
            group = rows[(rows["T"]==t)&(rows["mode"]==mode)&(rows["method"]==method)]
            group.sort(order="j")
            np.testing.assert_array_equal(group["j"],np.arange(9))
            d = np.column_stack([group[k] for k in ("D0","D1","D2")])
            report("flat",t,10000,cutoff,mode,method,d[1:],d[0])


def semicircle(root):
    for name,run in json.loads((root/"summary.json").read_text()).items():
        if not name.startswith("keep"):
            continue
        cfg = run["inputs"]
        assert cfg["semicircle"] and (cfg["eps"],cfg["U"],cfg["gamma"]) == (-1.,2.,.5)
        t = cfg["T"]
        mode = "sqrt" if cfg["sqrt"] else "standard"
        # Direct FDM Matsubara values remain available even for rejected pole inputs.
        data = [references(root/name/str(j+1),cfg["eps"]) for j in range(run["nz"])]
        for freq,*_ in data:
            np.testing.assert_allclose(freq[:3],np.pi*t*np.array([1,3,5]),rtol=1.e-14,atol=0.)
        h = np.array([v[1] for v in data])
        m = np.stack([v[2][:3] for v in data])
        for method in ("fg","ifg"):
            twists = -estimate(m,h[:,None],method).imag
            pooled = -estimate(m.mean(0),h.mean(),method).imag
            report("semicircle",t,cfg["keep"],-1,mode,method,twists,pooled)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("flat",type=Path,help="Directory with damping.dat and e12/damping.dat")
    p.add_argument("--semicircle",type=Path,nargs="+",default=[],help="Output directories of ifg_low_energy.py")
    args = p.parse_args()
    print("# Direct Matsubara data, D=1. Dm = -Im Sigma(i (2m+1) pi T). No broadening.")
    print("# per-z: mean of self-energies. averaged: estimator on mean correlators.")
    print("# Finite-T diagnostics only. A negative D0 invalidates a physical interpretation of Z.")
    print("# negative_twists counts D0 < 0 before either average. keepenergy=-1 disables the energy cutoff.")
    print("# bath T keep keepenergy nz mode method order D0 D1 D2 Z0 Z012 C012 negative_twists")
    flat(args.flat)
    for path in args.semicircle:
        semicircle(path)
