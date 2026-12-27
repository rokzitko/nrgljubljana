"""Paired conventional and square-root FDM calculations. Energies in units of D."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from itertools import product
from pathlib import Path
import shutil
import time

import numpy as np

from ifg import TEMPLATE, generate, run


@dataclass(frozen=True)
class Case:
    bath: str
    eps: float
    lam: int
    z: float
    keep: int
    T: float
    nmax: int
    U: float = 0.
    bins: int = 1200

    def path(self, work):
        return work/self.bath/f"e{self.eps}-L{self.lam}-z{self.z}-k{self.keep}-T{self.T}-N{self.nmax}-b{self.bins}"


TWISTS = (.25, .5, .75, 1.)
KEEPS = (40, 160, 640)
MODES = ("standard", "sqrt")
GAP = .1
SUITES = ("short", "flat", "hard", "power", "bcs", "control", "resonance")


def cases(suite):
    if suite == "short":
        # Two short-chain examples and the interacting truncation sweep.
        for keep, T in product((3, 4, 5, 10000), (.001, .003)):
            yield Case("free", -.43, 3, .5, keep, T, 2, bins=150)
        for z, keep, T in product(TWISTS, (4, 6, 7, 8, 9, 12, 16, 24, 10000), (.001, .05)):
            yield Case("siam", -.17, 3, z, keep, T, 2, U=.7, bins=150)
    elif suite == "flat":
        for eps, lam, z, keep, T in product((-.43, -.04, 0.), (2, 3), TWISTS, KEEPS, (.001, .01)):
            yield Case(suite, eps, lam, z, keep, T, 36 if lam == 2 else 24)
    elif suite in ("hard", "bcs", "power"):
        levels = (0., -.04) if suite == "power" else (-.04, -.17)
        for eps, z, keep in product(levels, TWISTS, KEEPS):
            yield Case(suite, eps, 2, z, keep, .001, {"power": 36, "hard": 21, "bcs": 20}[suite])
    elif suite == "control":
        for bath, n in (("flat", 36), ("power", 36), ("hard", 21), ("bcs", 20)):
            yield Case(bath, -.04, 2, .5, 160, .001, n, bins=2400)
            if bath != "hard":  # The bounded star already uses every bath orbital.
                yield Case(bath, -.04, 2, .5, 160, .001, n+6)
            yield Case(bath, -.04, 2, .5, 10000, .001, 2)
    elif suite == "resonance":
        for n,T in product((30,36,42), (.001,1.e-5,1.e-7)):
            if (n,T) != (36,.001):  # Already in power.
                yield Case("power", 0., 2, .5, 640, T, n)


def prepare(build, path, case, sqrt):
    path.mkdir(parents=True)
    bcs = case.bath == "bcs"
    params = dict(symtype="SPSU2" if bcs else "QS", Lambda=case.lam, z=case.z,
                  Nmax=case.nmax, T=case.T, keep=case.keep, keepmin=1, keepenergy=-1,
                  data_has_rescaled_energies="false", bandrescale=1, discretization="Z",
                  tridiag_method="rkpw", fdm="true", fdmgt="true", fdmls="true",
                  fdmexpv="true", fdmmats="true", mats=8, fdm_sqrt=str(sqrt).lower(),
                  broaden="false", savebins="true", bins=case.bins, emin=1.e-11,
                  discard_trim=0, discard_immediately=0, prec_xy=17, prec_custom=17,
                  width_custom=25, ops="n_d", specd="A_d-A_d", done="true")
    if bcs:
        params.update(band="flat", bcsgap=GAP, model="SIAM", ops="n_d A_d")
    else:
        params.update(band="asymode", adapt="false", polarized="false", dos="Delta.dat",
                      density_interpolation="steffen", xmax=30)
        if case.bath == "hard":
            params.update(hardgap="true", boundary=GAP, mMAX=10, xmax=16, max_abs=1.e6)
        if case.bath == "power":
            pos = np.geomspace(1.e-14, 1., 4097)
            x = np.r_[-pos[::-1], pos]
            gamma = .08*np.sqrt(abs(x))
        else:
            x = np.array([-1., -.5, .5, 1.])
            gamma = np.full_like(x, .08)
        np.savetxt(path/"Delta.dat", np.c_[x, gamma])
    extra = f"[extra]\nU=0\ndelta={case.eps}\nGamma=0.08\n" if bcs else f"[extra]\neps1={case.eps}\nU1=0\n"
    (path/"param").write_text(extra+"[param]\n" +
                              "".join(f"{key}={value}\n" for key,value in params.items()))
    if bcs:
        run(path, build/"nrginit++/nrginit++")
    else:
        for sign in ("P", "N"):
            run(path, build/"tools/adapt", "--integral", sign, "param")
        run(path, build/"tools/instantiate", "--template-dir", TEMPLATE)


def pair(build, work, case):
    root = case.path(work)
    start = time.monotonic()
    for mode in MODES:
        path = root/mode
        if case.bath in ("free", "siam"):
            generate(build, path, case.z, eps=case.eps, U=case.U, T=case.T, keep=case.keep,
                     nmax=2, sqrt=mode=="sqrt", separate=True, emin=1.e-7)
        else:
            prepare(build, path, case, mode=="sqrt")
            run(path, build/"c++/nrg")
        if not (path/"DONE").is_file():
            raise RuntimeError(f"No DONE marker: {path}")
    assert (root/"standard/data").read_bytes() == (root/"sqrt/data").read_bytes()
    print(root, f"{time.monotonic()-start:.2f} s", flush=True)


def forward(build, path, source):
    """Save rotations for an independent partial trace; no spectra needed."""
    path.mkdir(parents=True)
    shutil.copyfile(source/"data", path/"data")
    lines = (source/"param").read_text().splitlines()
    lines = [line for line in lines if not line.startswith(("fdm", "specd=", "ops=", "dumpflow="))]
    (path/"param").write_text("\n".join(lines)+"\nlastall=true\nh5all=true\nh5raw=true\nh5U=true\n")
    run(path, build/"c++/nrg")
    if not (path/"DONE").is_file():
        raise RuntimeError(f"No DONE marker: {path}")
    print(path, (path/"raw.h5").stat().st_size//10**6, "MB", flush=True)


def resonance_path(work):
    return Case("power",0.,2,.5,640,.001,36).path(work)


def production(warm, cold):
    for T, root, cuts in ((.001, warm, (8,10,12)), (1.e-6, cold, (8,10,12))):
        for cut in cuts:
            if T == .001:
                base = root if cut == 10 else root.with_name(root.name+f"-e{cut}")
            else:
                base = (root if cut == 10 else root/f"e{cut}")/"t1"
            for j in range(1,9):
                yield T, cut, j, base


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("suite", nargs="+", choices=(*SUITES, "forward"))
    parser.add_argument("--warm", type=Path)
    parser.add_argument("--cold", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    build = args.build.resolve()
    with ThreadPoolExecutor(args.jobs) as pool:
        for suite in args.suite:
            if suite == "forward":
                if not args.warm or not args.cold:
                    parser.error("forward requires --warm and --cold")
                inputs = [(args.work/"forward"/f"T{T}-e{cut}"/str(j), base/"standard"/str(j))
                          for T,cut,j,base in production(args.warm, args.cold)]
                list(pool.map(lambda p: forward(build, *p), inputs))
            else:
                list(pool.map(lambda c: pair(build, args.work, c), cases(suite)))
                if suite == "resonance":
                    root = resonance_path(args.work)
                    forward(build, root/"audit", root/"standard")
