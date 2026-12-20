"""Reduce the continuum CTSEG ensembles, treating each grid pair as one random stream."""
import argparse
import json
from pathlib import Path

import numpy as np

from ifg_compare import save
from ifg_cthyb import bath, box_kernel, transform
from ifg_fl import curvature
from ifg_siam import BETA, EPS, GAMMA, IW, U


def replicas(root, beta, count, first=0):
    rows, configs = [], []
    iw = IW*(BETA/beta)
    delta = bath(None,0,iw)
    for j in range(first,first+count):
        path = root/f"b{beta}/qmc/segment/0/{j:03d}.npz"
        with np.load(path) as a:
            cfg = json.loads(str(a["config"]))
            assert (cfg["beta"],cfg["U"],cfg["epsilon"],cfg["gamma"]) == (beta,U,EPS,GAMMA)
            assert (cfg["bath"],cfg["solver"],cfg["replica"]) == (0,"segment",j)
            assert cfg["random_seed"] == 20000000+1000*beta+j and cfg["energy_scale"] == 32
            assert cfg["measure_G_tau"] and cfg["measure_pert_order"]
            assert cfg["n_tau"] == (32 << ((beta-1).bit_length()+j%2))+1
            np.testing.assert_array_equal(a["delta"],box_kernel(beta,cfg["n_tau"]))
            np.testing.assert_allclose(a["delta_iw"],delta,atol=2.e-15,rtol=0.)
            hist = a["hist"]
            np.testing.assert_allclose([hist.sum(),hist@np.arange(len(hist)),float(a["sign"])],
                                       [1.,float(a["order"]),1.],rtol=0.,atol=2.e-10)
            assert not hist[-1] and np.all(hist >= 0.)
            row = dict(n=a["occ"].sum(),spin=np.diff(a["occ"])[0],double=a["double"].item(),
                       order=a["order"].item(),hybrid=-2*a["order"].item()/beta,seconds=a["seconds"].item())
            for k in ("g","f"):
                time = a[k+"_tau"]
                assert time.shape == (2,cfg["n_tau_G"])
                np.testing.assert_allclose(a[k+"_iw"],transform(time,beta),atol=1.e-11,rtol=0.)
                row[k] = a[k+"_iw"].mean(0)
            rows.append(row)
            configs.append(cfg)
    for key in ("n_cycles","n_warmup_cycles","length_cycle","n_tau_G","version","triqs"):
        assert len({c[key] for c in configs}) == 1
    return {k:np.asarray([r[k] for r in rows]) for k in rows[0]}, configs


def jackknife(rows, beta, reference=None):
    """Apply the nonlinear ratios and curvature combinations within each omission."""
    iw = IW*(BETA/beta)
    n = len(rows["n"])
    assert n >= 2

    def derived(v):
        result = {k:v[k] for k in ("n","double","spin","order","hybrid")}
        result.update(g0real=v["g"][...,0].real,g0imag=v["g"][...,0].imag)
        dyson = iw-EPS-bath(None,0,iw)-1/v["g"]
        ratio = v["f"]/v["g"]
        for method,s in (("dyson",dyson),("fg",ratio),("difference",ratio-dyson)):
            c = curvature(s,1/beta)
            for i in range(3):
                result[method+f"_D{i}"] = -s[...,i].imag
            result[method+"_Re0"] = s[...,0].real
            result[method+"_C01"] = c[...,0]
            result[method+"_C02"] = c[...,1]
            result[method+"_C012"] = 3*c[...,1]-2*c[...,0]
            result[method+"_spread"] = c[...,0]-c[...,1]
        return result

    def estimates(data):
        assert all(len(v) == n for v in data.values())
        means = {k:v.mean(0) for k,v in data.items()}
        omit = {k:(n*means[k]-v)/(n-1) for k,v in data.items()}
        return derived(means), derived(omit)

    central, drops = estimates(rows)
    if reference is not None:
        # Compare grids at fixed stream, taking the difference after the ratios.
        base, omitted = estimates(reference)
        central = {k:v-base[k] for k,v in central.items()}
        drops = {k:v-omitted[k] for k,v in drops.items()}
    return {k:[v,np.sqrt(n-1)*drops[k].std(),(n-1)*(drops[k].mean()-v)] for k,v in central.items()}


def paired(rows, configs):
    """TRIQS 4.0 uses seed | 1 for its default generator, including in CTSEG."""
    seeds = [cfg["random_seed"] | 1 for cfg in configs]
    assert seeds[::2] == seeds[1::2] and len(set(seeds)) == len(seeds)//2
    return {k:(v[::2]+v[1::2])/2 for k,v in rows.items()}


def summarize(root, beta, count, first=0):
    if count < 4 or count%2 or first%2:
        raise ValueError("Require an even starting index and an even count of at least four replicas")
    rows, configs = replicas(root,beta,count,first)
    groups = paired(rows,configs)
    coarse, fine = [{k:v[i::2] for k,v in rows.items()} for i in range(2)]
    grid = [jackknife(coarse,beta),jackknife(fine,beta)]
    return dict(all=jackknife(groups,beta),grid=grid,grid_change=jackknife(fine,beta,coarse),
                seconds=rows["seconds"].sum(),configs=configs,
                streams=[cfg["random_seed"] | 1 for cfg in configs[::2]],
                spin_rms=np.sqrt(np.mean(rows["spin"]**2)),measurements=rows)


def measurements(samples,out):
    """Keep enough digits for recomputing the nonlinear estimates and paired errors."""
    with (out/"samples.dat").open("x") as f:
        keys = ("n","double","spin","order")
        columns = [part+k+str(i) for k in ("G","F") for i in range(3) for part in ("Re","Im")]
        print("# beta replica seed stream n_tau n_tau_G warmup cycles length",*keys,*columns,file=f)
        for sample in samples.values():
            rows = sample["measurements"]
            for i,cfg in enumerate(sample["configs"]):
                values = [rows[k][i] for k in keys]
                for k in ("g","f"):
                    for z in rows[k][i,:3]:
                        values.extend([z.real,z.imag])
                print(cfg["beta"],cfg["replica"],cfg["random_seed"],sample["streams"][i//2],
                      cfg["n_tau"],cfg["n_tau_G"],cfg["n_warmup_cycles"],cfg["n_cycles"],cfg["length_cycle"],
                      *(f"{v:.17g}" for v in values),file=f)


def pilots(root,out):
    """Keep the same-seed unit and equilibration checks out of the jackknife."""
    data = []
    for folder,beta,warmup,cycles,scale in (("",4000,15000,25000,1),("s32",4000,15000,25000,32),
                                           ("s32",100000,12000,300,32),("extended",100000,80000,2000,32)):
        with np.load(root/"timing"/folder/f"b{beta}/qmc/segment/0/900.npz") as a:
            cfg = json.loads(str(a["config"]))
            assert (cfg["beta"],cfg["n_warmup_cycles"],cfg["n_cycles"],cfg["length_cycle"]) == (beta,warmup,cycles,24)
            assert (cfg["U"],cfg["epsilon"],cfg["gamma"],cfg.get("energy_scale",1.)) == (U,EPS,GAMMA,scale)
            seed = cfg["random_seed"]
            assert seed == 20000000+1000*beta+900 and a["sign"] == 1.
            if beta == 4000:
                if scale == 1:
                    unscaled = {k:a[k] for k in a.files if k not in ("config","seconds")}
                else:
                    for k,v in unscaled.items():
                        np.testing.assert_array_equal(a[k],v)
            g = a["g_iw"][:,0].mean()
            data.append([beta,seed,scale,warmup,cycles,a["order"].item(),*a["occ"],a["double"].item(),g.real,g.imag])
    np.savetxt(out/"pilots.dat",data,fmt="%.12g",header="beta seed scale warmup cycles order up dn double ReG0 ImG0")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--ensemble",nargs=3,metavar=("BETA","FIRST","COUNT"),type=int,action="append",required=True)
    p.add_argument("--pilots",action="store_true",help="also check the four single-stream runs under timing/")
    args = p.parse_args()
    samples = {f"{beta}-{first}":summarize(args.work,beta,count,first) for beta,first,count in args.ensemble}
    seeds = [s for sample in samples.values() for s in sample["streams"]]
    assert len(set(seeds)) == len(seeds) and len(samples) == len(args.ensemble)
    args.out.mkdir(parents=True)
    save(args.out/"replicas.json",samples)
    measurements(samples,args.out)
    if args.pilots:
        pilots(args.work,args.out)
    with (args.out/"cthyb.dat").open("x") as f:
        print("# beta first streams warmup cycles length n_tau_G sample observable estimate jackknife_SE jackknife_bias",file=f)
        for res in samples.values():
            cfg = res["configs"][0]
            print(cfg["beta"],cfg["replica"],len(res["streams"]),"streams",round(res["seconds"]),"worker seconds")
            for subset,group in [("all",res["all"]),("even",res["grid"][0]),("odd",res["grid"][1]),("odd-even",res["grid_change"])]:
                for k,values in group.items():
                    print(cfg["beta"],cfg["replica"],len(res["streams"]),
                          cfg["n_warmup_cycles"],cfg["n_cycles"],cfg["length_cycle"],cfg["n_tau_G"],subset,
                          k,*(f"{v:.12g}" for v in values),file=f)
                    if subset == "all" and k in ("n","double","hybrid","spin","dyson_C01","dyson_C02","fg_C01"):
                        print(k,*(f"{v:.6g}" for v in values))
