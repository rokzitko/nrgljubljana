"""TRIQS replicas for the continuum and eight finite Wilson baths."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from ifg_siam import BETA, EPS, GAMMA, IW, NZ, U, chain


SPINS = ("up", "dn")
STRUCTURE = [(b, 1) for b in SPINS]


def bath(work, j, z):
    """Analytic box or continued fraction of the finite chain in the actual seed."""
    if not j:
        return GAMMA/np.pi*np.log((z+1)/(z-1))
    v, t, e = chain(work/"standard"/str(j))
    den = z-e[-1]
    for k in reversed(range(len(t))):
        den = z-e[k]-t[k]**2/den
    return v*v/den


def quadrature(work, j):
    if j:
        v, t, e = chain(work/"standard"/str(j))
        energy, u = np.linalg.eigh(np.diag(e)+np.diag(t,1)+np.diag(t,-1))
        weights = (v*u[0])**2
    else:
        # Composite Gauss-Legendre on a dyadic mesh resolving the Fermi function.
        x, w = np.polynomial.legendre.leggauss(16)
        edge = np.r_[0., 2.**np.arange(-10,1)]
        h = np.diff(edge)[:,None]/2
        energy = (edge[:-1,None]+h*(1+x)).ravel()
        weights = (h*w).ravel()*GAMMA/np.pi
        energy, weights = np.r_[-energy,energy], np.tile(weights,2)
    test = 1/(IW[:,None]-energy) @ weights
    np.testing.assert_allclose(test, bath(work,j,IW), atol=2e-14, rtol=0.)
    np.testing.assert_allclose(weights.sum(), 2*GAMMA/np.pi, atol=1e-15, rtol=0.)
    return energy, weights


def thermal_kernel(work, j, ntau):
    e, w = quadrature(work,j)
    tau = np.linspace(0., BETA, ntau)
    delta = np.zeros_like(tau)
    for en, weight in zip(e, w, strict=True):
        t = tau if en >= 0 else tau[::-1]
        delta -= weight*np.exp(-abs(en)*t)/(1+np.exp(-abs(en)*BETA))
    np.testing.assert_allclose(delta, delta[::-1], atol=2.e-15, rtol=0.)
    np.testing.assert_allclose(delta[[0,-1]], -GAMMA/np.pi, atol=1.e-15, rtol=0.)
    return delta


def box_kernel(beta, nt):
    """Flat band at beta >= 1000. Integrate the infinite band and subtract both tails."""
    if beta < 1000 or nt%2 != 1:
        raise ValueError("Require beta >= 1000 and an odd grid size")
    t = np.arange(1, nt//2+1)*(beta/(nt-1))
    # The omitted Fermi corrections outside [-1,1] are O(exp(-beta)).
    half = (1/np.sinc(t/beta)-1-np.expm1(-t))/t-np.exp(-(beta-t))/(beta-t)
    return -GAMMA/np.pi*np.r_[1.,half,half[-2::-1],1.]


def transform(g, beta=BETA):
    """Fourier transform a histogram with half-width end cells."""
    t = np.linspace(0., beta, g.shape[-1])
    kernel = np.exp((IW*(BETA/beta))[:,None]*t)*(beta/(len(t)-1))
    kernel[:,[0,-1]] *= .5
    return g @ kernel.T


def sample(work, solver, j, index, cycles, warmup, n_tau_g, beta=BETA, length_cycle=None, scale=1.):
    from triqs.operators import n
    from triqs.utility import mpi
    from triqs.version import version

    if mpi.size != 1:
        raise ValueError("Launch one process per independent replica")
    # Alternate refinements within each bath. At beta=1000 all streams are distinct.
    seed = 43117+10000000*(solver == "matrix")+1000000*j+7919*index
    nt = (65536 << (index%2))+1
    if beta == BETA:
        delta = thermal_kernel(work, j, nt)
    else:
        if j != 0 or solver != "segment" or not 1000 < beta <= 1000000 or not 0 <= index < 1000:
            raise ValueError("Low-temperature mode requires segment, bath 0, 1000 < beta <= 1e6 and replica 0..999")
        # TRIQS 4.0 RandMT forces the low bit to one. Adjacent even/odd
        # indices therefore use common random numbers for the two grids.
        # ifg_fl_ct.py always drops the entire pair in the jackknife.
        seed = 20000000+1000*int(beta)+index
        nt = (32 << (int(beta-1).bit_length()+index%2))+1
        delta = box_kernel(beta,nt)
    up, dn = (n(b,0) for b in SPINS)
    config = dict(n_cycles=cycles, n_warmup_cycles=warmup, length_cycle=length_cycle or (24 if solver == "segment" else 40),
                  random_seed=seed, verbosity=0, measure_pert_order=True, measure_G_tau=True)
    args = dict(h_int=(scale*U)*up*dn, h_loc0=(scale*EPS)*(up+dn), **config)
    start = time.monotonic()
    extra = {}
    if solver == "segment":
        from triqs_ctseg import Solver
        from triqs_ctseg.version import version as solver_version

        # Change energy units to keep the per-spin hybridization determinants
        # representable. Delta(tau) has two powers of energy, G none, F one.
        s = Solver(beta=beta/scale, gf_struct=STRUCTURE, n_tau=nt, n_tau_bosonic=65)
        for _, g in s.Delta_tau:
            g.data[:,0,0] = scale**2*delta
        if scale != 1.:
            config["energy_scale"] = scale
        if beta != BETA:
            args["histogram_max_order"] = max(1000,int(.05*beta))
            config["histogram_max_order"] = args["histogram_max_order"]
        status = s.solve(**args, n_tau_G=n_tau_g, measure_F_tau=True, measure_nn_static=True,
                         det_n_operations_before_check=1000)
        if status:
            raise RuntimeError("CTSEG stopped early")
        r = s.results
        occ = [r.densities[b][0] for b in SPINS]
        double = r.nn_static[SPINS][0,0]
        f = np.array([r.F_tau[b].data[:,0,0].real for b in SPINS])/scale
        extra.update(f_tau=f, f_iw=transform(f,beta))
        hist = np.asarray(r.pert_order_Delta)
        order = r.average_order_Delta
    else:
        from triqs.atom_diag import trace_rho_op
        from triqs_cthyb import Solver
        from triqs_cthyb.version import version as solver_version

        s = Solver(beta=BETA, gf_struct=STRUCTURE, n_tau=nt, n_iw=1024, delta_interface=True)
        for _, g in s.Delta_tau:
            g.data[:,0,0] = delta
        flip = {("up",0): ("dn",0), ("dn",0): ("up",0)}
        s.solve(**args, move_global={"flip": flip}, use_norm_as_weight=True,
                measure_density_matrix=True, perform_post_proc=False)
        if s.solve_status:
            raise RuntimeError("CT-HYB stopped early")
        r = s
        a, b, double = [trace_rho_op(s.density_matrix, op, s.h_loc_diagonalization)
                        for op in (up,dn,up*dn)]
        occ = [a,b]
        hist = np.asarray(s.perturbation_order_total.data)/cycles
        order = s.average_order
        extra.update(auto_corr_time=s.auto_corr_time)
    g = np.array([r.G_tau[b].data[:,0,0].real for b in SPINS])
    np.testing.assert_allclose([hist.sum(), hist @ np.arange(len(hist)), r.average_sign],
                               [1., order, 1.], atol=2e-10, rtol=0.)
    if not np.all(np.isfinite(g)) or not 0 <= double <= min(occ):
        raise RuntimeError("Invalid Monte Carlo data")
    config.update(solver=solver, triqs=version, version=solver_version, bath=j, replica=index,
                  n_tau=nt, n_tau_G=g.shape[-1], U=U, epsilon=EPS, gamma=GAMMA, beta=beta)
    return dict(config=json.dumps(config, sort_keys=True), seconds=time.monotonic()-start, delta=delta,
                sign=r.average_sign, order=order, hist=hist, occ=occ, double=double, g_tau=g, g_iw=transform(g,beta),
                delta_iw=bath(work,j,IW*(BETA/beta)), **extra)


def filename(work, solver, j, index):
    return work/"qmc"/solver/str(j)/f"{index:03d}.npz"


def produce(work, solver, j, index, cycles, warmup, n_tau_g, beta=BETA, length_cycle=None, scale=1.):
    path = filename(work,solver,j,index)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(path)
    data = sample(work,solver,j,index,cycles,warmup,n_tau_g,beta,length_cycle,scale)
    tmp = path.with_suffix(".partial")
    with tmp.open("xb") as f:
        np.savez_compressed(f, **data)
    os.link(tmp, path)
    tmp.unlink()


def launch(args):
    def replica(item):
        j, k = item
        path = filename(args.work,args.solver,j,k)
        path.parent.mkdir(parents=True, exist_ok=True)
        cmd = [sys.executable, "-B", __file__, args.work, args.solver, "--single", str(j), str(k),
               str(args.cycles if j == 0 else args.chain_cycles), "--warmup", str(args.warmup),
               "--segment-grid", str(args.segment_grid), "--beta", str(int(args.beta)), "--scale", str(args.scale)]
        if args.length_cycle is not None:
            cmd.extend(["--length-cycle",str(args.length_cycle)])
        with path.with_suffix(".log").open("x") as log:
            p = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        if p.returncode:
            raise RuntimeError(f"Replica failed: {path}")
        return path
    tasks = [(j,k) for k in range(args.first, max(args.replicas,args.chain_replicas)) for j in args.baths
             if k < (args.replicas if j == 0 else args.chain_replicas)]
    with ThreadPoolExecutor(args.jobs) as pool:
        for i, path in enumerate(pool.map(replica,tasks),1):
            if i%10 == 0 or i == len(tasks):
                print(args.solver, i, "/", len(tasks), path, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("solver", choices=("segment","matrix"))
    p.add_argument("--single", type=int, nargs=3, metavar=("BATH","INDEX","CYCLES"))
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--baths", type=int, nargs="+", choices=range(NZ+1), default=range(NZ+1))
    p.add_argument("--first", type=int, default=0)
    p.add_argument("--replicas", type=int, default=48)
    p.add_argument("--chain-replicas", type=int, default=12)
    p.add_argument("--cycles", type=int, default=1000000)
    p.add_argument("--chain-cycles", type=int, default=500000)
    p.add_argument("--warmup", type=int, default=20000)
    p.add_argument("--segment-grid", type=int, default=8193)
    p.add_argument("--beta", type=int, default=BETA, help="override for low-temperature continuum CTSEG")
    p.add_argument("--length-cycle", type=int)
    p.add_argument("--scale", type=float, default=1., help="internal CTSEG energy unit multiplier")
    args = p.parse_args()
    if args.beta != BETA and (args.solver != "segment" or (args.single[:1] if args.single else args.baths) != [0]):
        p.error("low-temperature runs require segment --baths 0")
    if args.length_cycle is not None and args.length_cycle < 1:
        p.error("length-cycle must be positive")
    if not 0 < args.scale < np.inf or (args.scale != 1. and args.solver != "segment"):
        p.error("scale must be finite and positive and requires CTSEG")
    if args.single:
        produce(args.work,args.solver,*args.single,args.warmup,args.segment_grid,args.beta,args.length_cycle,args.scale)
    else:
        launch(args)
