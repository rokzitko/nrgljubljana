"""Numerical controls for the optional SIAM comparison, independent of TRIQS."""
import argparse
from pathlib import Path
import subprocess

import numpy as np

from ifg_axes import METHODS, MODES, ORDERS, broaden, crossover, curve, hilbert, label, mesh
from ifg_compare import V2, dyson, matsubara_sum_grid, midpoint
from ifg_cthyb import bath, thermal_kernel, transform
from ifg_siam import BETA, EPS, IW, NZ, T, U


def exact():
    # A noninteracting auxiliary level represents a self-energy pole. This tests
    # the equal-time and energy sums against a finite Hamiltonian with no NRG.
    h, mass = .018, .053
    v, t = np.sqrt(V2), np.sqrt(mass)
    e, u = np.linalg.eigh([[EPS+h,v,t],[v,.013,0.],[t,0.,-.17]])
    f = np.exp(-np.logaddexp(e/T,0.))
    for grid in (matsubara_sum_grid(),matsubara_sum_grid(18,26)):
        iw = grid[0]
        result = dyson(grid,h+mass/(iw+.17),h,mass,V2/(iw-.013))
        target = dict(n=2*u[0]**2 @ f, hybrid=4*v*(u[0]*u[1]) @ f,
                      double=((h*u[0]+t*u[2])*u[0] @ f)/U,
                      midpoint=-u[0]**2 @ np.exp(-np.logaddexp(e/(2*T),-e/(2*T))),
                      g=1/(IW[:,None]-e) @ u[0]**2)
        for key,value in target.items():
            np.testing.assert_allclose(result[key],value,atol=1.e-11,rtol=0.)
    # Exact trapezoidal sum for a constant histogram. Its finite-spacing
    # correction to 1/iw is visible on the segment solver's measurement grid.
    step = BETA/8192
    np.testing.assert_allclose(transform(np.full(8193,-.5)),-.5j*step/np.tan(IW.imag*step/2),atol=2.e-12,rtol=0.)
    np.testing.assert_allclose(transform(np.full(65537,-.5)),1/IW,atol=1.e-6,rtol=0.)
    # A unit-area Gaussian and the large-frequency expansion of its Hilbert transform.
    x, dx = mesh(2048,8,T)
    a = broaden(x,np.array([0.]),np.ones((1,1)),.2,T)[0]
    np.testing.assert_allclose(a@dx,1.,atol=2.e-14,rtol=0.)
    np.testing.assert_allclose(hilbert(x,dx,a).real,-hilbert(x,dx,a).real[::-1],atol=5.e-11,rtol=0.)
    far = x > 1.
    np.testing.assert_allclose((x*hilbert(x,dx,a).real)[far],1.+.5*(T/x[far])**2,atol=1.e-12,rtol=0.)


def histogram(x, weight):
    """Apply the time-bin estimator to a known spectrum, without Monte Carlo noise."""
    for size in (8193,16385):
        step = BETA/(size-1)
        # A histogram counts each event at the nearest grid time. Integrate the
        # two half bins and sum the interior bins as a geometric progression.
        en = abs(x)
        norm = 1+np.exp(-en*BETA)
        edge = -np.expm1(-en*step/2)/en  # the staggered grid omits zero
        q = (IW[:,None]-en)*step
        inside = np.exp(q)*np.expm1((size-2)*q)/np.expm1(q)
        integral = edge*(1-np.exp(-en*(BETA-step/2))+(np.exp(en*step/2)+1)*inside)
        exact = 1/(IW[:,None]-x) @ weight
        approx = -np.where(x>=0,integral,-integral.conj()) @ (weight/norm)
        print(size,"histogram error in G:",max(abs(approx-exact)))
        assert max(abs(approx-exact)) < 1.e-4
    tau = np.linspace(0.,1.,1251)
    y = -np.exp(-tau[:,None]*abs(x)/T)
    values = np.where(x>=0,y,y[::-1]) @ (weight/norm)
    fit = midpoint(values,.12)
    print("Midpoint fit error:",fit-values[len(tau)//2])
    assert abs(fit-values[len(tau)//2]) < 1.e-6


def check(work):
    for j in range(NZ+1):
        for size in (65537,131073):
            delta = thermal_kernel(work,j,size)
            np.testing.assert_allclose(transform(delta),bath(work,j,IW),atol=6.e-9,rtol=0.)
        if j:
            for name in ("data","customfdm"):
                assert (work/"standard"/str(j)/name).read_bytes() == (work/"sqrt"/str(j)/name).read_bytes()
    for mode in MODES:
        raw = np.load(work/"axes"/f"{mode}.npz")
        for j in range(NZ):
            np.testing.assert_allclose(raw["hybridization"][j],bath(work,j+1,IW),atol=2.e-15,rtol=0.)
        g,r,l,i = raw["direct"].reshape(NZ,len(IW),4).transpose(2,0,1)
        bare = IW-EPS-raw["hybridization"]
        residual = (bare*g-1-l)*r/g-(bare*r-raw["obs"][:,3,None]-i)
        np.testing.assert_allclose(residual,raw["ifg"]-raw["fg-right"],atol=2.e-15,rtol=0.)
        cov = g*(l/g-l.mean(0)/g.mean(0))*(r/g-r.mean(0)/g.mean(0))
        np.testing.assert_allclose(cov.mean(0),raw["ifg.pooled"]-raw["ifg"].mean(0),atol=2e-15,rtol=0.)
        base = np.load(work/"axes"/label(mode,2048,.2,1.,8.))
        histogram(base["x"],base["dx"]*base["a"][:,0,0].mean(0))
        full = base["continuous-per-z-ifg.density"]
        imaginary = base["continuous-per-z-ifg-im.density"]
        for c in (.1,.3,1.,3.,10.):
            density = crossover(base["x"],full,imaginary,c*T)
            row = curve(base["x"],base["dx"],density,raw["obs"][:,3].mean())
            print(mode,"c/T",c,"mass",row["mass"],"Sigma(i pi T)",row["sigma"][0])
            if c == 3.:
                np.testing.assert_allclose(row["sigma"],base["continuous-per-z-ifg-crossover.sigma"],atol=2.e-15,rtol=0.)
        for alpha,size,span in ((.1,4096,8.),(.2,4096,8.),(.3,4096,8.),(.2,2048,12.)):
            fine = np.load(work/"axes"/label(mode,size,alpha,1.,span))
            coarse = np.load(work/"axes"/label(mode,2048,alpha,1.,8.))
            worst = max(abs(coarse[k]-fine[k]).max() for k in coarse if k.endswith(".sigma"))
            print(mode,alpha,size,span,"largest change in Sigma:",worst)
            assert worst < 2.e-11
        expected = {o+"-"+m+".sigma" for o in ORDERS[2:] for m in METHODS}
        if mode == "sqrt":
            expected.update(o+"-"+m+".sigma" for o in ORDERS[:2] for m in METHODS[:3])
        for alpha,ratio in ((.1,1.),(.2,1.),(.3,1.),(.1,.25),(.2,.25)):
            assert (work/"axes"/label(mode,2048,alpha,ratio,8.)).is_file()
        for path in (work/"axes").glob(mode+"-*.npz"):
            with np.load(path) as a:
                assert {k for k in a if k.endswith(".sigma")} == expected
                np.testing.assert_allclose(a["masses"],raw["moments"][0],atol=1.e-11,rtol=0.)
                assert max(a[k] for k in a if k.endswith(".analytic_difference")) < 2.e-11
        if mode == "sqrt":
            # With equal mixed correlators, the imaginary-part prescription
            # drops exactly the nonnegative square below.
            a = base["a"]
            x, dx = base["x"],base["dx"]
            g,l = hilbert(x,dx,a[:,[0,1],0]).transpose(1,0,2)
            extra = (l.real-l.imag/g.imag*g.real)**2*(-g.imag)/abs(g)**2
            diff = base["continuous-per-z-ifg.density"]-base["continuous-per-z-ifg-im.density"]
            np.testing.assert_allclose(np.pi*diff,extra.mean(0),atol=2.e-14,rtol=0.)
            np.testing.assert_allclose(raw["fg"],raw["fg-right"],atol=2.e-14,rtol=0.)
            assert not raw["negative_g"].any()
            h = raw["obs"][:,3]
            for order, mass in (("per-z",np.mean(h*(U-h))), ("averaged",h.mean()*(U-h.mean()))):
                key = f"discrete-{order}-ifg"
                np.testing.assert_allclose(base[key+".mass"],mass,atol=2.e-14,rtol=0.)
                assert base[key+".negative"] == 0.
        else:
            assert (raw["negative_g"] > 0).all()


def cli_check(work, cli):
    # The production Steffen KK integration is much more expensive than
    # interleaved quadrature. Compare the pooled IFG results on a smaller grid.
    d = work/"cli-kk"
    d.mkdir()
    x,dx = mesh(320,8,T)
    np.savetxt(d/"mesh",x)
    for order in ("continuous-averaged","discrete-averaged"):
        cmd = [cli,"--estimator","ifg","--order",order,"--temperature",str(T),"--alpha","0.2",
               "--mesh","mesh","--out",order+".dat",*[work/"sqrt"/str(j) for j in range(1,NZ+1)]]
        subprocess.run(cmd,cwd=d,check=True)
        sampled = np.loadtxt(d/(order+".dat"))
        raw = np.load(work/"axes"/label("sqrt",2048,.2,1.,8.))
        h = np.load(work/"axes/sqrt.npz")["obs"][:,3].mean()
        q = curve(x,dx,-sampled[:,2]/np.pi,h)
        error = max(abs(q["sigma"]-raw[order+"-ifg.sigma"]))
        print(order,"320-point CLI discrepancy:",error,flush=True)
        assert error < (2.e-6 if order == "continuous-averaged" else 2.e-12)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--cli",type=Path)
    args = p.parse_args()
    exact()
    check(args.work)
    if args.cli:
        cli_check(args.work.resolve(),args.cli.resolve())
