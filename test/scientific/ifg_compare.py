"""Reduce the eight-twist measurements and CT-HYB replicas. No analytic continuation."""
import argparse
import configparser
import json
from pathlib import Path

import numpy as np

from ifg_axes import MODES, estimate, label, raw as raw_axes, read_twists
from ifg_cthyb import bath, thermal_kernel, transform
from ifg_siam import BETA, EPS, GAMMA, IW, NF, NZ, T, U
from benchmark_ifg import METHODS, ORDERS


V2 = 2*GAMMA/np.pi


def midpoint(g, width):
    """Local quartic regression at beta/2. Odd powers drop out for the symmetric window."""
    i = len(g)//2
    r = int(width*(len(g)-1))
    x = np.arange(-r,r+1)/r
    return np.polynomial.polynomial.polyfit(x,g[i-r:i+r+1],4)[0]


def local(n, double, energy, mid):
    p = n/2
    h = p*U
    return dict(n=n, double=double, hybrid=energy, H=h, empty=1-n+double, single=p-double,
                g0=p-1, midpoint=mid, gbeta=-p, m1=EPS+h, m2=EPS**2+(2*EPS+U)*h+V2, s1=h*(U-h))


def replica(path, solver, j, kernels):
    with np.load(path) as a:
        cfg = json.loads(str(a["config"]))
        k = int(path.stem)
        assert cfg["solver"] == solver and cfg["replica"] == k and cfg["bath"] == j
        assert (cfg["beta"],cfg["U"],cfg["epsilon"],cfg["gamma"]) == (BETA,U,EPS,GAMMA)
        assert cfg["n_tau"] == (65536 << (k%2))+1
        assert cfg["length_cycle"] == (24 if solver == "segment" else 40)
        assert cfg["measure_G_tau"] and cfg["measure_pert_order"]
        assert abs(float(a["sign"])-1.) < 1e-12
        np.testing.assert_allclose(a["delta"], kernels[k%2], atol=2.e-15, rtol=0.)
        hist = a["hist"]
        np.testing.assert_allclose([hist.sum(),hist@np.arange(len(hist))],[1.,a["order"].item()],atol=2.e-10,rtol=0.)
        n = a["occ"].sum()
        g = a["g_tau"].mean(axis=0)
        assert len(g) == cfg.get("n_tau_G",8193 if solver == "segment" else cfg["n_tau"])
        if solver == "segment":
            assert len(g) == (8193 if cfg["n_warmup_cycles"] == 20000 else 16385)
        else:
            assert len(g) == cfg["n_tau"]
        delta = a["delta_iw"]
        # A check of the time histogram. The order estimator avoids this
        # quadrature's endpoint error at finite bin width.
        kernel = kernels[k%2][::(cfg["n_tau"]-1)//(len(g)-1)]
        energy = -4*BETA/(len(g)-1)*(kernel@g[::-1]-.5*(kernel[0]*g[-1]+kernel[-1]*g[0]))
        row = dict(n=n, double=a["double"].item(), hybrid=-2*T*a["order"].item(),
                   spin=np.diff(a["occ"])[0], g=a["g_iw"].mean(axis=0),
                   jump=-g[0]-g[-1], energy_diff=energy+2*T*a["order"].item(),
                   mid=midpoint(g,.12), narrow=midpoint(g,.08), wide=midpoint(g,.16))
        np.testing.assert_allclose(row["g"],transform(g),atol=2.e-12,rtol=0.)
        if solver == "segment":
            row["f"] = a["f_iw"].mean(axis=0)
            np.testing.assert_allclose(row["f"],transform(a["f_tau"].mean(axis=0)),atol=2.e-13,rtol=0.)
        return cfg, row, delta


def jackknife(x, delta):
    """Real and imaginary standard errors, retaining covariance in derived values."""
    vals = {k:v.mean(axis=0) for k,v in x.items()}
    n = len(x["g"])
    leave = {k:(n*vals[k]-v)/(n-1) for k,v in x.items()}

    def derived(v):
        d = local(v["n"],v["double"],v["hybrid"],v["mid"])
        d.update(g=v["g"], sigma=IW-EPS-delta-1/v["g"], spin=v["spin"],
                 narrow=v["narrow"], wide=v["wide"], jump=v["jump"], energy_diff=v["energy_diff"])
        if "f" in v:
            d["fg"] = v["f"]/v["g"]
            d["difference"] = d["fg"]-d["sigma"]
            d["g_fg"] = 1/(IW-EPS-delta-d["fg"])
            d["g_difference"] = d["g_fg"]-d["g"]
        return d

    m, drop = derived(vals), derived(leave)
    se = {}
    for k,v in drop.items():
        scale = np.sqrt(n-1)
        se[k] = scale*np.std(v.real,axis=0)
        if np.iscomplexobj(v):
            se[k] = se[k]+1j*scale*np.std(v.imag,axis=0)
    return m, se, drop


def lookup(work, solver, j, indices=None):
    files = sorted((work/"qmc"/solver/str(j)).glob("*.npz"))
    initial = (12 if j else 48) if solver == "segment" else (8 if j else 16)
    if indices is None:
        indices = range((24 if j else 96) if solver == "segment" else (8 if j else 64))
    cycles = (500000 if j else 1000000) if solver == "segment" else (200000 if j else 250000)
    if len(files) != len(indices):
        raise ValueError(f"{solver} bath {j}: expected {len(indices)} replicas, found {len(files)}")
    rows = []
    delta = bath(work,j,IW)
    kernels = [thermal_kernel(work,j,n) for n in (65537,131073)]
    seeds = []
    for path, index in zip(files,indices,strict=True):
        cfg, row, actual = replica(path, solver, j, kernels)
        assert cfg["n_cycles"] == cycles and cfg["replica"] == index
        assert cfg["n_warmup_cycles"] == (20000 if index < initial else 60000)
        np.testing.assert_allclose(actual,delta,atol=2e-15,rtol=0.)
        seeds.append(cfg["random_seed"])
        rows.append(row)
    data = {k:np.asarray([r[k] for r in rows]) for k in rows[0]}
    full = jackknife(data, delta)
    sets = {}
    groups = {"grid":np.asarray(indices)%2}
    if indices[0] < initial <= indices[-1]:
        groups["batch"] = np.asarray(indices) >= initial
    for name,group in groups.items():
        sets[name] = [jackknife({k:v[group==i] for k,v in data.items()},delta)[:2] for i in range(2)]
    return full, sets, seeds


def component(x):
    return np.stack((x.real,x.imag),axis=-1) if np.iscomplexobj(x) else np.asarray(x)


def average(samples):
    # Equal weight for each bath. Nonlinear estimates have already been formed.
    result = {}
    for k in samples[0][0]:
        mean = np.mean([s[0][k] for s in samples],axis=0)
        err = np.linalg.norm([component(s[1][k]) for s in samples],axis=0)/len(samples)
        if np.iscomplexobj(mean):
            err = err[...,0]+1j*err[...,1]
        result[k] = (mean,err)
    return [{k:v[i] for k,v in result.items()} for i in (0,1)]


def rms(a,b):
    return np.sqrt(np.mean(abs(a-b)**2,axis=-1))


def paired_error(values, baseline, drop):
    change = rms(values,drop)-rms(baseline,drop)
    return change.std()*np.sqrt(len(change)-1)


def quality(sigma, green, reference, baseline=None):
    """Jackknife the full RMS and its change relative to a fixed NRG estimate."""
    m, _, drop = reference
    row = {}
    for key, values in (("g",green), ("sigma",sigma), ("fg",sigma)):
        target = m[key]
        err = rms(values,target)
        leave = rms(values,drop[key])
        row[key+"_rms"] = err
        row[key+"_se"] = leave.std()*np.sqrt(len(leave)-1)
        row[key+"_first"] = abs(values[0]-target[0])
        if baseline is not None and key != "fg":
            row[key+"_change_se"] = paired_error(values,baseline[key],drop[key])
    return row


def matsubara_sum_grid(power=17, degree=20):
    """Exact initial sum and Chebyshev interpolation on dyadic blocks of Matsubara indices."""
    nodes = [np.arange(32)]
    weights = [np.ones(32)]
    alternating = [(-1.)**nodes[0]]
    x = np.cos(np.pi*(np.arange(degree)+.5)/degree)
    inv = np.linalg.inv(np.polynomial.chebyshev.chebvander(x,degree-1))
    for k in range(5,power):
        n = 2**k
        nodes.append(n+(x+1)*(n-1)/2)
        v = np.polynomial.chebyshev.chebvander(np.linspace(-1,1,n),degree-1)
        weights.append(v.sum(axis=0) @ inv)
        alternating.append((v[::2]-v[1::2]).sum(axis=0) @ inv)
    iw = 1j*np.pi*T*(2*np.concatenate(nodes)+1)
    # Sum 1/omega_n^2 for n >= 2^power by the midpoint Euler-Maclaurin formula.
    n = 2**power
    tail = (1/n-1/(12*n**3))/(2*np.pi*T)**2
    return iw,np.concatenate(weights),np.concatenate(alternating),tail


def dyson(grid, sigma, h, mass, delta):
    """Integrated observables predicted by a self-energy and the specified bath."""
    iw, weights, alt, tail = grid
    g = 1/(iw-EPS-delta-sigma)
    n = 1+4*T*(g.real @ weights-(EPS+h)*tail)
    double = (h/2+2*T*((sigma*g).real @ weights-(mass+h*(EPS+h))*tail))/U
    hybrid = 8*T*((g*delta).real @ weights-V2*tail)
    mid = -.5+2*T*((g-1/iw).imag @ alt)
    return dict(n=n, double=double, hybrid=hybrid, midpoint=mid, g=g[:NF], sigma=sigma[:NF])


def process(work, mode, reference, grid):
    _, _, e, w = read_twists(work,mode)
    raw = np.load(work/"axes"/f"{mode}.npz")
    h = raw["obs"][:,3]
    iw = grid[0]
    delta = bath(work,0,iw)
    # Use the saved measures to evaluate the long frequency sum, direct solver
    # Matsubara values for the first eight points in the unbroadened comparison.
    m = np.einsum("fe,zeij->zfij",1/(iw[:,None]-e),w,optimize=True)
    np.testing.assert_allclose(raw["binned"],m[:,:NF],atol=2e-12,rtol=0.)
    m[:,:NF] = raw["direct"]
    base = np.load(work/"axes/standard.npz")["fg"].mean(0)
    baseline = dict(sigma=base, g=1/(IW-EPS-delta[:NF]-base))
    rows = {}
    direct = raw["direct"][:,:,0,0].mean(0)
    inverse = raw["dyson"].mean(0)
    # Independent equal-time and energy checks from the binned measures.
    chains = np.array([bath(work,j,iw) for j in range(1,NZ+1)])
    _, weights, _, tail = grid
    hybrid = 8*T*((m[:,:,0,0]*chains).real.mean(0) @ weights-V2*tail)
    f = np.exp(-np.logaddexp(e/T,0.))
    rows["direct"] = dict(g=direct, sigma=inverse, n=2*(w[:,:,0,0].mean(0) @ f), double=(w[:,:,1,0].mean(0) @ f)/U,
                          hybrid=hybrid, midpoint=raw["tau"][:,1].mean(), **quality(inverse,direct,reference,baseline))
    for method in METHODS[:3]:
        for pooled in (False,True):
            key = ("raw-averaged-" if pooled else "raw-per-z-")+method
            z = estimate(m.mean(0),h.mean(),method) if pooled else estimate(m,h[:,None],method).mean(0)
            # 1/iw coefficients of the unbroadened estimates.
            if method == "ifg":
                mass = h.mean()*(U-h.mean()) if pooled else (h*(U-h)).mean()
            else:
                a = raw["moments"][1]
                mass = a[:,1,0] if method == "fg" else a[:,0,1]
                mass = mass.mean()-np.mean(a[:,0,0]*(h.mean() if pooled else h))
            v = dyson(grid,z,h.mean(),mass,delta)
            rows[key] = dict(v, mass=mass, **quality(v["sigma"],v["g"],reference,baseline))
    for path in sorted((work/"axes").glob(f"{mode}-*.npz")):
        with np.load(path) as data:
            x, dx = data["x"],data["dx"]
            kernel = 1/(iw[:,None]-x)
            for key in (f"{o}-{m}" for o in ORDERS for m in METHODS):
                if key+".sigma" not in data:
                    continue
                mass = data[key+".mass"].item()
                z = h.mean()+kernel @ (dx*data[key+".density"])
                np.testing.assert_allclose(z[:NF],data[key+".sigma"],rtol=0.,atol=2.e-15)
                v = dyson(grid,z,h.mean(),mass,delta)
                rows[path.stem+"."+key] = dict(v, mass=mass, damping=data[key+".damping"].item(),
                    negative=data[key+".negative"].item(), **quality(v["sigma"],v["g"],reference,baseline))
    for name,row in rows.items():
        if ".discrete-" in name:
            continuous = rows[name.replace(".discrete-",".continuous-")]
            for key in ("g","sigma"):
                row[key+"_order_se"] = paired_error(row[key],continuous[key],reference[2][key])
    return rows


def matched(data, samples):
    """Keep the Wilson bath fixed when applying Dyson, including in the CT-HYB inverse."""
    response = {}
    for j in range(NZ):
        delta = data["hybridization"][j]
        direct = data["direct"][j,:,0,0]
        ref = samples[j+1]
        n,d,energy,h,k,length = data["obs"][j]
        row = dict(local(n,d,energy,data["tau"][j,1]), tau=data["tau"][j], max_kept=k, Nmax=length,
                   delta=delta, moments=data["moments"][:,j], negative_g=data["negative_g"][j],
                   mixed=data["mixed"][j])
        np.testing.assert_allclose(h,row["H"],atol=2.e-14,rtol=0.)
        for key in ("dyson",*METHODS[:3]):
            sigma = data[key][j]
            g = 1/(IW-EPS-delta-sigma)
            if key == "dyson":
                np.testing.assert_allclose(g,direct,rtol=0.,atol=5.e-14)
            row[key] = dict(g=g, sigma=sigma, **quality(sigma,g,ref))
        response[j+1] = row
    return response


def matched_mean(rows, samples):
    """Jackknife the mean response, deleting a replica from just one bath at a time."""
    m, _ = average(samples)
    result = {}
    for method in ("dyson",*METHODS[:3]):
        d = {}
        for key in ("g","sigma"):
            d[key] = np.mean([r[method][key] for r in rows.values()],axis=0)
            d[key+"_rms"] = rms(d[key],m[key])
            variance = 0.
            for value, _, drop in samples:
                leave = m[key]+(drop[key]-value[key])/len(samples)
                variance += (len(leave)-1)*np.var(rms(d[key],leave))
            d[key+"_se"] = np.sqrt(variance)
        result[method] = d
    return result


def truncation(work, samples, chains):
    """Vary the many-body cutoff at fixed bath, with no spectral broadening."""
    result = {}
    for cutoff in (8,10,12):
        source = work if cutoff == 10 else work.with_name(work.name+f"-e{cutoff}")
        for j in range(1,NZ+1):
            standard = source/"standard"/str(j)
            assert (standard/"data").read_bytes() == (work/"standard"/str(j)/"data").read_bytes()
            for name in ("data","customfdm"):
                assert (standard/name).read_bytes() == (source/"sqrt"/str(j)/name).read_bytes()
            for mode in MODES:
                cfg = configparser.ConfigParser()
                cfg.read(source/mode/str(j)/"param")
                p = cfg["param"]
                assert p.getfloat("keepenergy") == cutoff and p.getint("keep") == 10000
                assert p.getboolean("fdm_sqrt") == (mode == "sqrt")
                assert p.getfloat("z") == j/NZ and p.getfloat("T") == T and p.getfloat("Lambda") == 2.
        for mode in MODES:
            rows = chains[mode] if cutoff == 10 else matched(raw_axes(source,mode),samples)
            mean = matched_mean(rows,samples[1:])
            continuum = {}
            for key,v in mean.items():
                sigma = v["sigma"]
                g = v["g"] if key == "dyson" else 1/(IW-EPS-bath(work,0,IW)-sigma)
                continuum[key] = dict(g=g, sigma=sigma, **quality(sigma,g,samples[0]))
            result[f"{mode}-{cutoff}"] = dict(twists=rows, matched=mean, continuum=continuum)
    for name,run in result.items():
        base = result[name.split("-")[0]+"-10"]["continuum"]
        for method,row in run["continuum"].items():
            for key in ("sigma","g"):
                row[key+"_cutoff_se"] = paired_error(row[key],base[method][key],samples[0][2][key])
    return result


def save(path, d):
    def to_json(obj):
        if isinstance(obj, np.ndarray):
            return component(obj).tolist()
        if isinstance(obj, complex):
            return [obj.real,obj.imag]
        if isinstance(obj, np.generic):
            return obj.item()
        raise TypeError(type(obj))
    with path.open("x") as f:
        json.dump(d,f,default=to_json,indent=2,allow_nan=False)
        f.write("\n")


def tables(out, results, chains, estimates, cutoffs):
    """Small text tables for readers who want the numbers without rerunning the solvers."""
    def line(f, prefix, values):
        print(prefix, *(f"{v:.10g}" for v in values),file=f)

    with (out/"local.dat").open("x") as f:
        keys = ("n","double","hybrid","H","empty","single","g0","midpoint","gbeta")
        print("# Total occupancy, P2, hybridization energy, Hartree, P0, P_up, and per-spin G(tau).",file=f)
        print("# Bath: 0 continuum, 1..8 index 8z, mean of the eight independent baths.",file=f)
        print("# segment_check is a separate follow-up excluded from all means over baths.",file=f)
        print("# Endpoints from n. NRG static quantities from the trace, midpoint from the raw G spectrum.",file=f)
        print("# solver bath statistic",*keys,file=f)
        for name, result in results.items():
            for stat in ("mean","error"):
                line(f,name.replace("-"," ")+" "+stat,[result[stat][k] for k in keys])
        for mode,rows in chains.items():
            for j,row in rows.items():
                line(f,f"{mode} {j} value",[row[k] for k in keys])
            line(f,f"{mode} mean value",[np.mean([r[k] for r in rows.values()]) for k in keys])

    with (out/"matsubara.dat").open("x") as f:
        print("# Per spin. Bath: 0 continuum, 1..8 index 8z, mean of the eight independently solved baths.",file=f)
        print("# dyson: measured G and its Dyson inverse. Other rows: G reconstructed from the indicated Sigma.",file=f)
        print("# segment_check is a separate follow-up excluded from all means over baths.",file=f)
        print("# NRG bath 0 uses continuum Delta and the mean of unbroadened per-twist self-energies.",file=f)
        print("# solver bath estimator statistic n omega_n Re_G Im_G Re_Sigma Im_Sigma",file=f)

        def series(prefix, g, sigma):
            for i, omega in enumerate(IW.imag):
                line(f,f"{prefix} {i}",(omega,g[i].real,g[i].imag,sigma[i].real,sigma[i].imag))

        for name, result in results.items():
            for stat in ("mean","error"):
                v = result[stat]
                series(name.replace("-"," ")+" dyson "+stat,v["g"],v["sigma"])
                if "fg" in v:
                    series(name.replace("-"," ")+" fg "+stat,v["g_fg"],v["fg"])
        for mode,rows in chains.items():
            for j,row in rows.items():
                for method in ("dyson",*METHODS[:3]):
                    series(f"{mode} {j} {method} value",row[method]["g"],row[method]["sigma"])
            for method in ("dyson",*METHODS[:3]):
                mean = cutoffs[mode+"-10"]["matched"][method]
                series(f"{mode} mean {method} value",mean["g"],mean["sigma"])
            for method in METHODS[:3]:
                row = estimates[mode]["raw-per-z-"+method]
                series(f"{mode} 0 {method} value",row["g"],row["sigma"])

    with (out/"processing.dat").open("x") as f:
        print("# Continuum CTSEG Dyson reference. RMS over eight complex values. SE from independent replicas.",file=f)
        print("# fg_rms compares Sigma with CTSEG F/G. Raw: no broadening; damping undefined (nan). Energies in units D=1.",file=f)
        print("# *_first: absolute error at n=0. *_change_se: SE of RMS difference from standard raw-per-z-fg.",file=f)
        print("# *_order_se: paired SE of discrete minus continuous RMS at fixed settings (discrete rows only).",file=f)
        keys = ("sigma_rms","sigma_se","g_rms","g_se","sigma_first","g_first","fg_rms","mass",
                "n","double","hybrid","midpoint","fg_se","sigma_change_se","g_change_se")
        print("# mode alpha omega0/T order-estimator",*keys,"damping_near_zero sigma_order_se g_order_se",file=f)
        for mode,rows in estimates.items():
            for name,v in rows.items():
                if name == "direct":
                    continue
                if name.startswith("raw-"):
                    alpha, ratio, recipe = 0, 0, name
                else:
                    mesh, _, recipe = name.rpartition(".")
                    _,size,alpha,ratio,span = mesh.split("-")
                    if size != "2048" or span != "8":
                        continue
                extras = [v.get(k,np.nan) for k in ("damping","sigma_order_se","g_order_se")]
                line(f,f"{mode} {alpha} {ratio} {recipe}",[v[k] for k in keys]+extras)

    with (out/"cutoff.dat").open("x") as f:
        print("# Unbroadened. Reference: 1..8 index 8z, matched mean of eight chains, or continuum CTSEG.",file=f)
        print("# n, double, hybrid from the trace. negative_g is the absolute negative electron weight.",file=f)
        print("# max_kept excludes the last shell. G and Sigma at n=0; RMS and SE over n=0..7.",file=f)
        print("# M1_G and M2_G from the raw electron bins. *_cutoff_se: paired RMS change from cutoff 10 (continuum only).",file=f)
        keys = ("n","double","hybrid","midpoint","negative_g")
        scores = ("sigma_rms","sigma_se","g_rms","g_se")
        print("# mode keepenergy reference estimator max_kept",*keys,"M1_G M2_G Re_G Im_G Re_Sigma Im_Sigma",
              *scores,"sigma_cutoff_se g_cutoff_se",file=f)
        for name,run in cutoffs.items():
            rows = run["twists"]
            for ref,values in [*rows.items(),("matched",run["matched"]),("continuum",run["continuum"])]:
                group = [rows[ref]] if ref in rows else rows.values()
                static = [max(r["max_kept"] for r in group)]+[np.mean([r[k] for r in group]) for k in keys]
                static.extend(np.mean([r["moments"][1:,0,0] for r in group],axis=0))
                for method in ("dyson",*METHODS[:3]):
                    v = values[method]
                    first = [*component(v["g"][0]),*component(v["sigma"][0])]
                    errors = [v.get(k,np.nan) for k in ("sigma_cutoff_se","g_cutoff_se")]
                    line(f,name.replace("-"," ")+f" {ref} {method}",static+first+[v[k] for k in scores]+errors)


def compare(work, out, check_z7=False):
    results = {}
    chains, estimates = {}, {}
    seeds = []
    for solver in ("segment","matrix"):
        samples = []
        for j in range(NZ+1):
            full, sets, ids = lookup(work,solver,j)
            samples.append(full)
            seeds.extend(ids)
            results[f"{solver}-{j}"] = dict(mean=full[0],error=full[1],splits=sets)
        mean, err = average(samples[1:])
        results[solver+"-mean"] = dict(mean=mean,error=err)
        if solver == "segment":
            reference = samples[0]
            for mode in MODES:
                with np.load(work/"axes"/f"{mode}.npz") as data:
                    rows = matched(dict(data),samples)
                chains[mode] = rows
                save(out/f"{mode}-matched.json",rows)
            cutoffs = truncation(work,samples,chains)
            save(out/"truncation.json",cutoffs)
            for mode in MODES:
                save(out/f"{mode}-mean.json",cutoffs[mode+"-10"]["matched"])
    if check_z7:
        # This bath was selected after inspecting the first eight. Keep the
        # independent repeat out of the original estimates and their errors.
        check = work/"check-z7"
        for name in ("data","instantiate.log"):
            assert (check/"standard/7"/name).read_bytes() == (work/"standard/7"/name).read_bytes()
        full, sets, ids = lookup(check,"segment",7,range(24,72))
        seeds.extend(ids)
        results["segment_check-7"] = dict(mean=full[0],error=full[1],splits=sets)
    # TRIQS 4.0's default RandMT sets the least significant bit at initialization.
    assert len({seed | 1 for seed in seeds}) == len(seeds)
    save(out/"reference.json",results)
    grid = matsubara_sum_grid()
    refined = matsubara_sum_grid(18,26)
    for mode in MODES:
        rows = process(work,mode,reference,grid)
        finer = process(work,mode,reference,refined)
        for name, row in rows.items():
            for k in ("n","double","hybrid","midpoint"):
                np.testing.assert_allclose(row[k],finer[name][k],atol=1.e-11,rtol=0.)
        estimates[mode] = rows
        save(out/(mode+".json"),rows)
        key = label(mode,2048,.2,1.,8.)[:-4]
        for name, row in rows.items():
            if name.startswith(("raw",key+".")):
                print(mode,name,*(f"{row[k]:.7g}" for k in ("sigma_rms","sigma_se","g_rms","g_se","n","double","hybrid","midpoint")))
    tables(out,results,chains,estimates,cutoffs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--check-z7",action="store_true",help="Include the separate check-z7 ensemble")
    args = p.parse_args()
    args.out.mkdir(parents=True)
    compare(args.work,args.out,args.check_z7)
