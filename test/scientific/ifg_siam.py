"""Prepare and solve the finite-temperature SIAM used for the CT-HYB comparison."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import re
import time

import numpy as np

from ifg import PAIRS, TEMPLATE, chain, inspect, run


U, GAMMA, EPS, T = .1, .01, -.045, .001
BETA, NZ, NF = 1/T, 8, 8
IW = 1j*np.pi*T*(2*np.arange(NF)+1)


def prepare(build, path, j, sqrt, *, keep=10000, cutoff=10, bins=600, temperature=T, flow=0, mats=NF, ratio=.001):
    z = j/NZ
    # The symbolic QS template needs an explicit Nmax. Use the same stopping
    # condition as resolve_chain_length (Z discretization, D=1).
    scale = .5/math.log(2)*2**(1-z)
    nmax = 0
    if not (0 < temperature <= 1 and 0 < ratio < 1 and temperature*ratio > 0):
        raise ValueError("require 0 < temperature <= 1 and 0 < ratio < 1 with nonzero product")
    while scale*2**(-nmax/2) >= temperature*ratio:
        nmax += 1
    path.mkdir(parents=True)
    params = dict(symtype="QS", Lambda=2, z=z, Nmax=nmax, T=temperature, keep=keep, keepenergy=cutoff,
                  discretization="Z", data_has_rescaled_energies="false", band="asymode",
                  adapt="false", polarized="false", bandrescale=1, dos="Delta.dat",
                  tridiag_method="rkpw", xmax=30, fdm="true", fdmexpv="true", fdmmats="true", mats=mats,
                  fdm_sqrt=str(sqrt).lower(), broaden="false", savebins="true", bins=bins,
                  emin=min(1.e-10,temperature*1.e-7), discard_trim=0, discard_immediately=0, prec_xy=17, prec_custom=17,
                  width_custom=25, ops="n_d n_d_ud hop0 SigmaHartree", specd=" ".join(PAIRS), done="true")
    if flow:
        params["dumpflow"] = flow
    (path/"param").write_text(f"[extra]\neps1={EPS}\nU1={U}\n[param]\n" +
                              "".join(f"{k}={v}\n" for k,v in params.items()))
    np.savetxt(path/"Delta.dat", [[x, GAMMA] for x in (-1., -.5, .5, 1.)])
    for sign in ("P", "N"):
        run(path, build/"tools/adapt", "--integral", sign, "param")
    run(path, build/"tools/instantiate", "--template-dir", TEMPLATE)
    v, t, e = chain(path)
    np.testing.assert_allclose(v*v, 2*GAMMA/np.pi, atol=1e-15, rtol=0.)
    np.testing.assert_allclose(e, 0., atol=2e-14)
    assert len(t) == nmax and np.all(t > 0)


def solve(build, path):
    if (path/"nrg.log").exists():
        raise FileExistsError(path)
    start = time.monotonic()
    run(path, build/"c++/nrg")
    if not (path/"DONE").is_file():
        raise RuntimeError(f"No DONE marker: {path}")
    m = inspect(path, U)
    log = (path/"nrg.log").read_text()
    # FDM uses all states on the last shell; it is not a truncation step.
    kept = list(map(int, re.findall(r"nrkept=(\d+)", log)))
    m.update(elapsed=time.monotonic()-start, peak_MB=int(re.search(r"Peak usage: (\d+) MB", log)[1]),
             max_kept=max(kept[:-1]), last_shell=kept[-1])
    (path/"diagnostics.json").write_text(json.dumps(m, indent=2)+"\n")
    print(path, m["elapsed"], m["peak_MB"], m["max_kept"], m["occupancy"], m["mats_error"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--keep", type=int, default=10000)
    parser.add_argument("--cutoff", type=float, default=10.)
    parser.add_argument("--bins", type=int, default=600)
    parser.add_argument("--temperature", type=float, default=T)
    parser.add_argument("--ratio", type=float, default=.001, help="chain-length criterion Tmin/T (compared with SCALE(Nmax+1))")
    parser.add_argument("--flow", type=int, default=0, help="multiplets per shell in flow.jsonl")
    parser.add_argument("--mats", type=int, default=NF)
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--solve-only", action="store_true")
    parser.add_argument("--twists", type=int, nargs="+", choices=range(1,NZ+1), default=range(1,NZ+1))
    parser.add_argument("--contraction", nargs="+", choices=("standard", "sqrt"), default=["standard", "sqrt"])
    args = parser.parse_args()
    build = args.build.resolve()
    paths = []
    for j in args.twists:
        for mode in args.contraction:
            path = args.work/mode/str(j)
            if not args.solve_only:
                prepare(build, path, j, mode == "sqrt", keep=args.keep, cutoff=args.cutoff, bins=args.bins,
                        temperature=args.temperature, ratio=args.ratio, flow=args.flow, mats=args.mats)
            paths.append(path)
        if len(args.contraction) == 2:
            assert (paths[-1]/"data").read_bytes() == (paths[-2]/"data").read_bytes()
    if not args.prepare_only:
        with ThreadPoolExecutor(args.jobs) as pool:
            list(pool.map(lambda p: solve(build, p), paths))
