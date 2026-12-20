"""Compare real-frequency damping with Gaussian-smoothed exact finite-chain dynamics."""
import argparse
import configparser
from pathlib import Path

import numpy as np

from benchmark_ifg import area
from ifg import chain, spectra
from ifg_axes import crossover, estimate
from ifg_fl import zero_kernel
from validate_ifg import ed_reference


T, U, EPS = .05, .7, -.17


def gaussian(x, eta, sigma, height=1.):
    """Convolve an analytic retarded function on a line above its real poles."""
    dx = x[1]-x[0]
    m = int(np.ceil(7*eta/dx))
    z = x[0]+dx*np.arange(-m,len(x)+m)+1j*height*eta
    t = dx/eta*np.arange(-m,m+1)+1j*height
    kernel = np.exp(-t*t)*dx/(np.sqrt(np.pi)*eta)
    return np.convolve(sigma(z),kernel[::-1],mode="valid")


def exact(path):
    """Dyson self-energy of the untruncated chain, independent of all saved bins."""
    e,w,*_ = ed_reference(path,10000,T,U,EPS,False)
    weights = np.ascontiguousarray(w[:,:,0],dtype=complex)
    v,t,onsite = chain(path)

    def sigma(z):
        den = z-onsite[-1]
        for j in reversed(range(len(t))):
            den = z-onsite[j]-t[j]**2/den
        # Limit the size of the resolvent for the 256^2 transitions.
        gl = np.vstack([1/(a[:,None]-e) @ weights for a in np.array_split(z,int(np.ceil(len(z)/16)))])
        g,l = gl.T
        result = z-EPS-v**2/den-1/g
        np.testing.assert_allclose(result,l/g,atol=2.e-12,rtol=0.)
        return result
    return sigma


def damping(case, poles, x, eta):
    # Kramers-Kronig transform of each Gaussian is known analytically.
    inputs = []
    for j in ("1","2"):
        e,w,*_ = spectra(case/j)
        m = np.vstack([zero_kernel(e-y[:,None],eta) @ w.reshape(-1,4) for y in np.array_split(x,32)])
        inputs.append(m.reshape(len(x),2,2))
    m = np.array(inputs)
    for order,values in (("per-z",m),("averaged",m.mean(0,keepdims=True))):
        # The real Hartree term drops out of the damping.
        continuous = {k:-estimate(values,0.,k).imag for k in ("fg","ifg")}
        for method,continuous_rate in continuous.items():
            p = np.loadtxt(poles/f"discrete-{order}-{method}"/"poles.dat")
            np.testing.assert_array_equal(p[p[:,1]==0,0],[1,2] if order=="per-z" else [0])
            assert np.all(p[:,4]==0.)
            e,w = p[p[:,1]==1,2:4].T
            rate = np.concatenate([np.exp(-((e-y[:,None])/eta)**2) @ w for y in np.array_split(x,32)])
            yield "discrete-"+order,method,rate*np.sqrt(np.pi)/(eta*len(values))
            yield "continuous-"+order,method,continuous_rate.mean(0)
        g,r,l,i = values.imag.reshape(len(values),len(x),4).transpose(2,0,1)
        assert np.all(g<0.)
        imaginary = l*r/g-i
        yield "continuous-"+order,"ifg-im",imaginary.mean(0)
        with np.errstate(divide="ignore"):  # the crossover has its low-frequency limit at x=0
            blend = crossover(x,continuous["ifg"],imaginary,center=3*T)
        yield "continuous-"+order,"ifg-crossover",blend.mean(0)


def compare(root, points):
    refs = []
    for j in ("1","2"):
        for case,keep in (("exact",10000),("projected",8)):
            config = configparser.ConfigParser()
            config.read(root/case/j/"param")
            model,params = config["extra"],config["param"]
            assert (model.getfloat("eps1"),model.getfloat("U1")) == (EPS,U)
            assert (params.getfloat("T"),params.getfloat("z"),params.getfloat("Lambda")) == (T,int(j)/2,3.)
            assert (params.getint("keep"),params.getint("bins")) == (keep,150)
            assert params.getboolean("fdm_sqrt",fallback=False) == (case=="projected")
        for a,b in zip(chain(root/"exact"/j),chain(root/"projected"/j),strict=True):
            np.testing.assert_array_equal(a,b)
        refs.append(exact(root/"exact"/j))
    x = np.linspace(-1.,1.,4097)
    for eta in (T,2*T,4*T):
        ref = -np.mean([gaussian(x,eta,s).imag for s in refs],axis=0)
        assert np.all(ref>0.)
        for name in ("exact","projected"):
            # Only the unbroadened poles are reused from the peak-kernel sweep.
            poles = root/f"{name}-2-peak-0.3-{points}"
            for order,method,rate in damping(root/name,poles,x,eta):
                assert np.all(np.isfinite(rate))
                errors = [area(x[::k],abs(rate-ref)[::k])/area(x[::k],ref[::k]) for k in (1,2)]
                print(name,eta,order,method,*(f"{v:.12g}" for v in (*errors,rate.min())))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sweep",type=Path,help="Output directory of benchmark_ifg.py")
    p.add_argument("--points",type=int,default=48,help="Value of --points in the original sweep")
    args = p.parse_args()
    print("# D=1, T=0.05. Gaussian exp[-(omega/eta)^2]. Mean of two exact Dyson spectra as reference.")
    print("# U=0.7, eps=-0.17, flat Gamma=0.08, Lambda=3, Nmax=2, z=0.5,1. Crossover c=3T, w=3.")
    print("# Relative integrated absolute error in -Im Sigma on [-1,1], 4096 and 2048 intervals.")
    print("# exact: no truncation. projected: keep=8, square-root FDM. Both use 150 bins per decade.")
    print("# input eta order estimator relative_error coarse_error min_damping")
    compare(args.sweep,args.points)
