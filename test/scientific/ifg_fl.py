"""SIAM Fermi-liquid coefficient from excitation energies and from FG/IFG dynamics."""
import argparse
import configparser
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.special import dawsn

from ifg import PAIRS, bins, chain
from ifg_axes import MODES, estimate
from ifg_siam import EPS, GAMMA, NZ, U


TEMPS = (1, 3, 10, 30, 100, 250)  # in 10^-6 D
METHODS = ("fg", "ifg")
WIDTHS = np.arange(8,65,4)  # Gaussian width parameter in units of T at T=10^-6


def quasiparticles(bath, particle, hole):
    """Fit the two nearest one-body levels, including the finite bath's energy dependence."""
    v, t, e = bath
    z = np.array([particle,-hole])
    d, dd = z-e[-1], 1.
    for k in reversed(range(len(t))):
        dd = 1+t[k]**2*dd/d**2
        d = z-e[k]-t[k]**2/d
    delta, derivative = v*v/d, -v*v*dd/d**2
    Z = (particle+hole)/(delta[0]-delta[1])
    level = particle-Z*delta[0]
    return Z, level, 1/(1-Z*derivative)


def fixed_point(path):
    v,t,e = chain(path)
    meta = json.loads((path/"flow.json").read_text())
    assert meta["symtype"] == "QS" and meta["energy_unit"] == "omega" and meta["Ninit"] == 0
    assert [q["name"] for q in meta["quantum_numbers"]] == ["Q","SS"]
    np.testing.assert_array_equal(meta["chain"]["xi"][0][:-1],t)
    np.testing.assert_array_equal(meta["chain"]["zeta"][0],e)
    points = []
    for line in (path/"flow.jsonl").read_text().splitlines():
        rec = json.loads(line)
        n, scale = rec["N"], rec["omega"]
        if n%2 or n < 30:
            continue
        # The seed contains site zero. For even n the ground state is a Q=0 singlet.
        assert rec["levels"][0][1] == [0,1]
        energies = {}
        for energy, sector, _, _ in rec["levels"]:
            energies.setdefault(tuple(sector),energy*scale)
        p,h = energies[1,2],energies[-1,2]
        Z, level, (ap,ah) = quasiparticles((v,t[:n],e[:n+1]),p,h)
        assert 0 < Z < 1 and 0 < ap < 1 and 0 < ah < 1
        interactions = np.array([(energies[2,1]-2*p)/ap**2, (energies[-2,1]-2*h)/ah**2,
                                 (p+h-energies[0,3])/(ap*ah)])
        width = Z*GAMMA
        rho = width/(np.pi*(level**2+width**2))
        coeff = np.pi*interactions**2*rho**3/(2*Z)
        points.append([n,scale,Z,level,level/Z-EPS,rho,*interactions,*coeff])
    return np.array(points)


def susceptibility(path):
    """Subtract the bath with exactly the sites present on each thermodynamic shell."""
    _,t,e = chain(path)
    td = np.loadtxt(path/"td")
    assert len(td) == len(e)
    rows = []
    for n,(temp,sz2,*_) in enumerate(td):
        if 3.e-6 <= temp < 3.e-5:
            bath = np.diag(e[:n+1])+np.diag(t[:n],1)+np.diag(t[:n],-1)
            x = np.exp(-abs(np.linalg.eigvalsh(bath))/temp)
            rows.append([n,temp,(sz2-.5*np.sum(x/(1+x)**2))/temp])
    return np.array(rows)


def zero_kernel(energy, width, alpha=None):
    """Retarded value at zero for one broadened pole. alpha=None selects a pure Gaussian."""
    y = -energy/width
    g = (2*dawsn(y)-1j*np.sqrt(np.pi)*np.exp(-y*y))/width
    if alpha is None:
        return g
    # With the alpha/4 shift of the peak kernel its log-Gaussian part has
    # inverse moment 1/energy. It contributes no imaginary part at zero.
    nz = energy != 0
    mix = np.zeros_like(energy)
    mix[nz] = np.exp(-(np.minimum(0.,np.log(abs(y[nz])))/alpha)**2)
    return (1-mix)*g-np.divide(mix,energy,out=np.zeros_like(energy),where=nz)


def gaussian_after(energy, weights, hartree, width, *, step=.2, height=1.25):
    """Convolve the two discrete ratios without solving for all their poles.

    Shift the integration line into the upper half plane. This requires
    a causal electron propagator; used only on the square-root spectra.
    """
    m = int(np.ceil(7/step))
    x = step*np.arange(-m,m+1)+1j*height
    g = (1/(width*x[:,None]-energy) @ weights).reshape(-1,2,2)
    kernel = np.exp(-x*x)*step/np.sqrt(np.pi)
    return np.array([hartree+kernel@(estimate(g,hartree,k)-hartree) for k in METHODS])


def curvature(sigma, temperature):
    """Effective C from the lowest two or the first and third Matsubara points."""
    d = -sigma.imag
    x = np.pi*temperature
    return np.stack([(3*d[...,0]-d[...,1])/(8*x*x),(5*d[...,0]-d[...,2])/(24*x*x)],axis=-1)


def inputs(path, temperature, j, cutoff, mode, bin_count=1200):
    p = configparser.ConfigParser()
    p.read(path/"param")
    cfg = p["param"]
    assert (path/"DONE").is_file() and cfg.getboolean("fdm_sqrt") == (mode == "sqrt")
    assert (cfg.getfloat("Lambda"),cfg.getfloat("z"),cfg.getfloat("keepenergy"),cfg.getint("keep")) == (2.,j/NZ,cutoff,10000)
    assert (p["extra"].getfloat("eps1"),p["extra"].getfloat("U1")) == (EPS,U)
    assert cfg.getfloat("T") == temperature
    assert cfg.getint("bins") == bin_count and cfg.getfloat("emin") == temperature*1.e-7
    assert cfg.getfloat("discard_trim") == cfg.getfloat("discard_immediately") == 0.
    names, values = (path/"customfdm").read_text().splitlines()[-2:]
    obs = dict(zip(names.lstrip("#").split(), map(float, values.split()), strict=True))
    assert obs["T"] == temperature
    h = obs["SigmaHartree"]
    np.testing.assert_allclose(obs["n_d^2"],obs["n_d"]+2*obs["n_d_ud"],atol=2.e-13,rtol=0.)
    np.testing.assert_allclose(h,U*obs["n_d"]/2,atol=2.e-14,rtol=0.)
    v, _, _ = chain(path)
    np.testing.assert_allclose(v*v,2*GAMMA/np.pi,rtol=0.,atol=1.e-15)
    w, mats = [], []
    for op in PAIRS:
        e, r = bins(path,"FDM",op).T
        if not w:
            energy = e
        np.testing.assert_array_equal(energy,e)
        w.append(r)
        f, re, im = np.loadtxt(path/f"spec_FDMmats_dens_{op}.dat").T
        np.testing.assert_allclose(f[:3],np.pi*temperature*np.array([1,3,5]),rtol=1.e-14,atol=0.)
        mats.append(re[:3]+1j*im[:3])
    w = np.array(w).T
    use = (w != 0).any(axis=1)
    energy, w = energy[use], w[use]
    np.testing.assert_allclose(w.sum(0),[1.,h,h,U*h],atol=2.e-10,rtol=0.)
    if mode == "sqrt":
        assert np.all(w[:,[0,3]] >= 0.) and np.all(w[w[:,0]==0,1:3] == 0.)
        np.testing.assert_allclose(w[:,1],w[:,2],atol=1.e-14,rtol=0.)
        assert np.all(w[:,1]**2 <= (1.+1.e-12)*w[:,0]*w[:,3])
    return energy, w, h, np.array(mats).T.reshape(3,2,2), [obs["n_d"],obs["n_d_ud"],v*obs["hop0"]]


def pool(twists):
    """Average correlators, including bins occupied on only a subset of the twists."""
    e,index = np.unique(np.concatenate([t[0] for t in twists]),return_inverse=True)
    w = np.zeros((len(e),4))
    np.add.at(w,index,np.vstack([t[1] for t in twists])/len(twists))
    return e,w,*(np.mean([t[i] for t in twists],axis=0) for i in (2,3,4))


def dynamics(data, temperature, mode):
    e,w,h,direct,static = data
    x = np.pi*temperature
    binned = (1/(1j*x*np.array([1,3,5])[:,None]-e) @ w).reshape(3,2,2)
    cols = {"peak":(1.,.2), "peak_quarter":(.25,.2), "gauss_half":(.5,None), "gauss":(1.,None), "gauss_two":(2.,None)}
    before = {name:(zero_kernel(e,r*temperature,a)@w).reshape(2,2) for name,(r,a) in cols.items()}
    gauss = before["gauss"]
    im = gauss.imag
    schur = -(im[1,1]-im[1,0]*im[0,1]/im[0,0])
    if mode == "sqrt":
        after = gaussian_after(e,w,h,temperature)
    rows = {}
    for i, method in enumerate(METHODS):
        sig = estimate(direct,h,method)
        c1,c2 = curvature(sig,temperature)
        error = abs(curvature(estimate(binned,h,method),temperature)[0]-c1)
        ret = {k:estimate(g,h,method) for k,g in before.items()}
        row = dict(n=static[0],double=static[1],hybrid=static[2],negative_g=-w[:,0].clip(max=0.).sum(),
                   D0=-sig[0].imag,D1=-sig[1].imag,D2=-sig[2].imag,Re0=sig[0].real,
                   C01=c1,C02=c2,C012=3*c2-2*c1,bin_C01=error,Re_peak=ret["peak"].real,Re_gauss=ret["gauss"].real,
                   **{k:-z.imag for k,z in ret.items()})
        if mode == "sqrt":
            row["extract_gauss"] = -after[i].imag
        if method == "ifg":
            row["schur_gauss"] = schur
        rows[method] = row
    return rows


def width_sweep(data, temperature):
    e,w,h,_,_ = data
    rows = []
    for r in WIDTHS:
        eta = temperature*r
        g = (zero_kernel(e,eta)@w).reshape(2,2)
        before = np.array([estimate(g,h,k) for k in METHODS])
        after = gaussian_after(e,w,h,eta)
        rows.append([r,*(-before.imag),*(-after.imag)])
    return np.array(rows)


def fits(widths, temperature):
    # A pure Gaussian has second moment eta^2/2. Allow an independent offset
    # for the physical thermal rate and any residual zero-frequency error.
    result = []
    for lo,hi in ((8,32),(12,40),(16,48),(20,48),(16,64),(24,64)):
        subset = widths[(widths[:,0]>=lo)&(widths[:,0]<=hi)]
        x = subset[:,0]**2/2
        intercept, slope, _ = np.polynomial.polynomial.polyfit(x,subset[:,1:]/temperature**2,2)
        result.append([lo,hi,*slope,*(intercept/np.pi**2)])
    return np.array(result)


def thermal_fits(cold, warm, temperature):
    """Fit at identical widths, removing the T^2 term before the frequency fit."""
    t1 = 1.e-6
    slope = (warm-cold)/(np.pi**2*(temperature**2-t1**2))
    limit = cold-(np.pi*t1)**2*slope
    # The independent variable in both fits is eta/T1, even for the warm data.
    fit = fits(np.column_stack([WIDTHS,warm,limit]),t1)
    return slope,fit[:,:6]


def thermal_slope(series, temperature, widths):
    """Compare two temperatures at the same physical resolution, twist by twist."""
    rows, extrapolated = [], []
    for j,base,data in zip([*range(1,NZ+1),0],widths,[*series,pool(series)],strict=True):
        np.testing.assert_array_equal(base[:,0],WIDTHS)
        e,w,h,_,_ = data
        rate = np.array([-gaussian_after(e,w,h,r*1.e-6).imag for r in WIDTHS])
        slope,fit = thermal_fits(base[:,3:],rate,temperature)
        rows.extend([[j,temperature,r,*d,*c] for r,d,c in zip(WIDTHS,rate,slope,strict=True)])
        extrapolated.extend([[j,temperature,*f] for f in fit])
    return rows,extrapolated


def cli_check(cli, root, out, data, temperature):
    """Validate the contour quadrature against explicit interlacing poles."""
    e,w,h,_,_ = data
    checks = []
    for r in (.5,1.,8.,24.,48.,64.):
        a = gaussian_after(e,w,h,r*temperature)
        b = gaussian_after(e,w,h,r*temperature,step=.125,height=.9)
        np.testing.assert_allclose(a,b,rtol=0.,atol=2.e-13)
        checks.append((r,a))
    for i,method in enumerate(METHODS):
        path = out/("cli-"+method)
        path.mkdir()
        subprocess.run([cli.resolve(),"--order","discrete-per-z","--estimator",method,"--save-poles",
                        (root/"sqrt"/str(NZ)).resolve()],cwd=path,check=True)
        p = np.loadtxt(path/"poles.dat")
        energy, residue = p[p[:,1]==1,2:4].T
        if method == "ifg":
            assert residue.min() >= 0
            np.testing.assert_allclose(residue.sum(),h*(U-h),atol=1.e-13,rtol=0.)
        diffs = [abs(p[0,3]+zero_kernel(energy,r*temperature)@residue-z[i]) for r,z in checks]
        print(method,"maximum discrepancy against CLI poles:",max(diffs),flush=True)
        assert max(diffs) < 2.e-13


def resolution_check(work, source, cutoff, bin_count):
    rows = []
    for j in (4,8):
        p = source/"t1/sqrt"/str(j)
        original = work/"t1/sqrt"/str(j)
        if bin_count == 1200:
            for a,b in zip(chain(p)[1:],chain(original)[1:],strict=True):
                assert len(a) > len(b)
                np.testing.assert_allclose(a[:len(b)],b,atol=1.e-15,rtol=0.)
        else:
            for name in ("data","flow.jsonl","customfdm"):
                assert (p/name).read_bytes() == (original/name).read_bytes()
        data = inputs(p,1.e-6,j,cutoff,"sqrt",bin_count)
        rates = dynamics(data,1.e-6,"sqrt")
        for fit in fits(width_sweep(data,1.e-6),1.e-6):
            rows.append([j,len(chain(p)[2]),*[rates[k]["C01"] for k in METHODS],*fit[:2],*fit[4:6]])
    return rows


def reduce_nrg(work, out, cutoff, cases, cli=None, thermal=(), longer=None, finer=None):
    out.mkdir(parents=True)
    table, levels, widths, chi = [], [], [], []
    # A thermal control outside the main sweep needs only square-root data.
    # Include its direct Matsubara points in the same table as the sweep.
    main = dict(cases)
    controls = {t/1.e6:work/f"t{t}" for t in thermal}
    thermal_data = {}
    for temperature,root in (main | controls).items():
        series = {mode:[] for mode in (MODES if temperature in main else ("sqrt",))}
        for j in range(1,NZ+1):
            standard, sqrt = [root/mode/str(j) for mode in MODES]
            if temperature in main:
                for name in ("data","flow.jsonl","customfdm","td"):
                    assert (standard/name).read_bytes() == (sqrt/name).read_bytes()
            if temperature == 1.e-6:
                levels.append(fixed_point(standard))
                chi.append(susceptibility(standard))
            for mode in series:
                series[mode].append(inputs(root/mode/str(j),temperature,j,cutoff,mode))
        if temperature in controls:
            thermal_data[temperature] = series["sqrt"]
        for mode,twists in series.items():
            for j,data in zip([*range(1,NZ+1),0],[*twists,pool(twists)],strict=True):
                for method,row in dynamics(data,temperature,mode).items():
                    table.append((temperature,j,mode,method,row))
                if mode == "sqrt" and temperature == 1.e-6:
                    widths.append(width_sweep(data,temperature))
                    if j == NZ and cli:
                        cli_check(cli,root,out,data,temperature)
        print("reduced",cutoff,temperature,flush=True)
    columns = list(dict.fromkeys(k for *_,row in table for k in row))
    with (out/"damping.dat").open("x") as f:
        print("# T j mode method", *columns, file=f)
        for temp,j,mode,method,row in table:
            print(temp,j,mode,method,*(f"{row[k]:.12g}" if k in row else "nan" for k in columns),file=f)
    if widths:
        for name,header,rows in (
            ("levels","N scale Z level ReSigma0 rho U_pp U_hh U_ph C_pp C_hh C_ph",levels),
            ("susceptibility","N T chi_imp",chi),
            ("widths","eta_over_T FG IFG extract_FG extract_IFG",widths),
            ("fits","lo hi C_FG C_IFG C_extract_FG C_extract_IFG offset_FG offset_IFG offset_extract_FG offset_extract_IFG",
             [fits(a,1.e-6) for a in widths])):
            np.savetxt(out/(name+".dat"),np.vstack([np.c_[np.full(len(a),j%(NZ+1)),a] for j,a in enumerate(rows,1)]),
                       header="j "+header,fmt="%.12g")
        if thermal:
            rows,extrapolated = zip(*(thermal_slope(thermal_data[temp],temp,widths) for temp in controls),strict=True)
            np.savetxt(out/"thermal.dat",np.vstack(rows),fmt="%.12g",header="j T eta_over_1e_6 FG IFG C_T_FG C_T_IFG")
            np.savetxt(out/"extrapolated.dat",np.vstack(extrapolated),fmt="%.12g",
                       header="j T2 lo hi C_omega_T2_FG C_omega_T2_IFG C_omega_zero_FG C_omega_zero_IFG")
        for name,source,count in (("length",longer,1200),("bins",finer,2400)):
            if source:
                rows = resolution_check(work,source,cutoff,count)
                np.savetxt(out/(name+".dat"),rows,header="j sites C01_FG C01_IFG lo hi C_extract_FG C_extract_IFG",fmt="%.12g")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--cutoff",type=float,default=10.)
    grid = p.add_mutually_exclusive_group()
    grid.add_argument("--temperatures",type=int,nargs="+",default=TEMPS)
    grid.add_argument("--beta",type=int,help="read a single matched inverse temperature from bBETA")
    p.add_argument("--cli",type=Path)
    p.add_argument("--thermal",type=int,nargs="+",default=[],help="temperatures for fixed-width comparisons against t1")
    p.add_argument("--longer",type=Path,help="additional longer chains for twists 4 and 8")
    p.add_argument("--finer",type=Path,help="additional 2400-bin spectra for twists 4 and 8")
    args = p.parse_args()
    if args.beta is not None and args.beta <= 0:
        p.error("beta must be positive")
    if any(t <= 0 for t in args.temperatures) or len(set(args.temperatures)) != len(args.temperatures):
        p.error("temperatures must be distinct and positive")
    if (args.thermal or args.longer or args.finer or args.cli) and (args.beta is not None or 1 not in args.temperatures):
        p.error("the fixed-width, resolution and CLI controls require t1")
    if any(t <= 1 for t in args.thermal) or len(set(args.thermal)) != len(args.thermal):
        p.error("thermal temperatures must be distinct and exceed 1 in units of 10^-6 D")
    cases = [(t/1.e6,args.work/f"t{t}") for t in args.temperatures]
    if args.beta is not None:
        cases = [(1/args.beta,args.work/f"b{args.beta}")]
    reduce_nrg(args.work,args.out,args.cutoff,cases,args.cli,args.thermal,args.longer,args.finer)
