"""Reconstruct the production QS reduced densities from forward HDF5 output."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from fdm_runs import production


def indicators(blocks):
    """Entries: (spin multiplicity, kept energies, unnormalised kept density)."""
    top = max(e[-1] for mult,e,rho in blocks if len(e))
    assert top > 0
    comm, edge, trace = 0., 0., 0.
    for mult,e,rho in blocks:
        comm += mult*np.sum(((e[:,None]-e)*rho)**2)
        edge += mult*np.sum(rho.diagonal()[e >= .95*top])
        trace += mult*np.trace(rho)
    return trace, np.sqrt(comm)/top, edge


def mult(label):
    return int(label.split("_")[1])


def backward(f, T):
    """Trace out one site at a time; the final shell counts entirely as discarded."""
    first, last = map(int, f["store/range"][:])
    assert first == 0
    gs = f["stats/GS_energy"][0]
    weights = {}
    norm = 0.
    for n in range(1, last+1):
        weights[n] = {}
        for label,group in f[f"{n}/eigen"].items():
            k = int(group["nrkept"][0]) if n != last else 0
            e = group["absenergy"][:]-gs
            p = np.exp((last-n)*np.log(4)-e[k:]/T)
            norm += mult(label)*p.sum()
            weights[n][label] = (e[:k], p)
    assert np.isfinite(norm) and norm > 0
    rho, rows = {}, []
    trace = 0.
    for n in range(last, 0, -1):
        shell = weights[n]
        if n < last and any(len(p) for e,p in shell.values()):
            ground = f[f"stats/{n}/energy_offset"][0]-gs
            blocks = [(mult(q),e-ground,rho[q]) for q,(e,p) in shell.items() if len(e)]
            kept, comm, edge = indicators(blocks)
            np.testing.assert_allclose(kept, trace, rtol=0., atol=2.e-11)
            rows.append([n, kept, comm, edge])
        parent = {}
        for label,(e,p) in shell.items():
            k = len(e)
            trace += mult(label)*p.sum()/norm
            for name,rotation in f[f"{n}/U/{label}"].items():
                q = name.split("|")[0]
                u = rotation[:]
                assert len(u) == k+len(p)
                term = u[k:].T @ ((p/norm)[:,None]*u[k:])
                if k:
                    term += u[:k].T @ rho[label] @ u[:k]
                parent[q] = parent.get(q, 0.) + (mult(label)/mult(q))*term
        rho = parent
    np.testing.assert_allclose(sum(mult(q)*np.trace(r) for q,r in rho.items()), 1., rtol=0., atol=2.e-11)
    charge = sum(mult(q)*np.sum(r*f[f"0/s/n_d/{q}/{q}/matrix"][:].T) for q,r in rho.items())
    return charge, np.array(rows[::-1])


def reduce_run(job):
    import h5py
    work,T,cut,j,base = job
    path = work/"forward"/f"T{T}-e{cut}"/str(j)
    source = base/"standard"/str(j)
    assert (source/"data").read_bytes() == (path/"data").read_bytes()
    assert (path/"DONE").is_file()
    with h5py.File(path/"raw.h5") as h:
        charge, rows = backward(h, T)
    names, values = (source/"customfdm").read_text().splitlines()[-2:]
    obs = dict(zip(names.lstrip("#").split(), map(float, values.split()), strict=True))
    np.testing.assert_allclose(charge, obs["n_d"], rtol=0., atol=1.e-9)
    print(T, cut, j, charge-obs["n_d"], rows[:,2:].max(axis=0), flush=True)
    return np.column_stack((np.tile([T,cut,j],(len(rows),1)), rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work","warm","cold","out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    runs = [(args.work,*case) for case in production(args.warm, args.cold)]
    with ProcessPoolExecutor(args.jobs) as pool:
        data = np.vstack(list(pool.map(reduce_run, runs)))
    np.savetxt(args.out, data, fmt="%.12g", header="T keepenergy 8z N trace_kept commutator edge")
