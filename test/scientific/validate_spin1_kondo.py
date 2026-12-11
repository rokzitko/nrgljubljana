#!/usr/bin/env python3
"""Check native symplectic NRG against the spin-1 Fock Hamiltonian."""

import argparse
from collections import defaultdict
from functools import cache
from itertools import combinations, product
import math
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np


def wilson_hopping(n, lam):
    x = 1 / lam
    return (1 + x) / 2 * x ** (n / 2) * (1 - x ** (n + 1)) / math.sqrt(
        (1 - x ** (2 * n + 1)) * (1 - x ** (2 * n + 3))
    )


def shell_scale(n, lam):
    return (1 + 1 / lam) / 2 * lam ** ((1 - n) / 2)


def move(state, to, source):
    if state >> to & 1 or not (state >> source & 1):
        return None
    lo, hi = sorted((to, source))
    between = (1 << hi) - (1 << (lo + 1))
    return state ^ (1 << to) ^ (1 << source), (-1) ** ((state & between).bit_count() % 2)


def fock_hamiltonians(k, sites, coupling, lam, selected_charge=None, impurity=True, *, total_charge=False, field=0.):
    jz, jperp, anisotropy = coupling
    by_sector = defaultdict(list)
    if selected_charge is None:
        states = range(1 << (2 * k * sites))
    else:
        orbitals = [[2 * (n * k + a) + s for n in range(sites) for s in range(2)] for a in range(k)]
        choices = [tuple(sum(1 << j for j in pair) for pair in combinations(o, q + sites))
                   for o, q in zip(orbitals, selected_charge)]
        states = map(sum, product(*choices))
    for state in states:
        up = [(state >> (2 * i)) & 1 for i in range(k * sites)]
        down = [(state >> (2 * i + 1)) & 1 for i in range(k * sites)]
        charge = (sum(up) + sum(down) - k * sites if total_charge else
                  tuple(sum(up[a::k]) + sum(down[a::k]) - sites for a in range(k)))
        mz = sum(up) - sum(down)
        for m in (-1, 0, 1) if impurity else (0,):
            by_sector[charge, mz + 2 * m].append((state, m))
    for sector, basis in by_sector.items():
        where = {state: i for i, state in enumerate(basis)}
        h = np.zeros((len(basis), len(basis)))
        for i, (state, m) in enumerate(basis):
            site_sz = sum(((state >> (2 * a)) & 1) - ((state >> (2 * a + 1)) & 1) for a in range(k)) / 2
            h[i, i] = jz * m * site_sz + anisotropy * m * m + field * m
            if impurity and m < 1:
                for a in range(k):
                    change = move(state, 2 * a + 1, 2 * a)
                    if change is not None:
                        j = where[change[0], m + 1]
                        h[i, j] = h[j, i] = jperp * change[1] / math.sqrt(2)
            for n in range(sites - 1):
                for a in range(2 * k):
                    source = n * 2 * k + a
                    change = move(state, source + 2 * k, source)
                    if change is not None:
                        j = where[change[0], m]
                        h[i, j] = h[j, i] = wilson_hopping(n, lam) * change[1]
        yield sector, basis, h


def exact(k, sites, coupling, lam, selected_charge=None, impurity=True):
    return {sector: np.linalg.eigvalsh(h) for sector, _, h in
            fock_hamiltonians(k, sites, coupling, lam, selected_charge, impurity)}


def high_weight(labels):
    return tuple(sum(labels[i:]) for i in range(len(labels)))


@cache
def dimension(labels):
    x = [a + len(labels) - i for i, a in enumerate(high_weight(labels))]
    rho = list(range(len(x), 0, -1))
    return math.prod(x) * math.prod(a*a - b*b for a, b in combinations(x, 2)) // (
        math.prod(rho) * math.prod(a*a - b*b for a, b in combinations(rho, 2))
    )


@cache
def positive_roots(k):
    roots = [tuple(2 if t == i else 0 for t in range(k)) for i in range(k)]
    for i, j in combinations(range(k), 2):
        roots.extend(tuple(1 if t == i else s if t == j else 0 for t in range(k)) for s in (-1, 1))
    return roots


def dominant(w):
    return tuple(sorted(map(abs, w), reverse=True))


@cache
def weight_count(hi, w):
    """Cartan weight multiplicity via the Freudenthal recursion."""
    if w == hi:
        return 1
    difference = 0
    for a, b in zip(hi, w):
        difference += a - b
        if difference < 0:
            return 0
    if difference % 2:
        return 0
    k = len(w)
    denominator = sum((a-b) * (a+b+2*(k-i)) for i, (a,b) in enumerate(zip(hi,w)))
    numerator = 0
    for root in positive_roots(k):
        for step in range(1, hi[0] + w[0] + 1):
            next_weight = tuple(a + step*b for a,b in zip(w,root))
            if max(map(abs,next_weight)) > hi[0]:
                break
            numerator += 2 * sum(a*b for a,b in zip(next_weight,root)) * weight_count(hi,dominant(next_weight))
    assert numerator % denominator == 0
    return numerator // denominator


def run(args, directory, k, sites, coupling, mode, *, lam=10, complex_data=False,
        bath=False, keepenergy=-1, resume=False, nrg_prefix=(), discretization="Y", twist=1):
    directory.mkdir(exist_ok=True, parents=True)
    jz, jperp, anisotropy = coupling
    (directory / "param").write_text(
        f"[param]\nsymtype={mode}\nLambda={lam}\nz={twist}\ndiscretization={discretization}\nNmax={sites-1}\n"
        "calc0=true\ndumpgroups=false\ndumpannotated=1000000\ndumpprecision=17\n"
        "fixeps=0\nsafeguard=1e-9\nsafeguardmax=100000\nkeep=20000\n"
        f"keepenergy={keepenergy}\nresume={str(resume).lower()}\n"
        + ("options=COMPLEX\ndiag=zheevd\n" if complex_data else "diag=dsyevd\n")
        + f"[extra]\nchannels={k}\njz={jz}\njperp={jperp}\nanisotropy={anisotropy}\n"
    )
    generate = [args.instantiate, "--spin1-kondo"] + (["--bath-only"] if bath else [])
    run_command(generate,directory,"init.log")
    return run_solver(args.nrg, directory, sites, resume=resume, nrg_prefix=nrg_prefix)


def run_solver(nrg, directory, sites, *, resume=False, nrg_prefix=()):
    for filename in ("DONE", "annotated.dat", "td"):
        (directory / filename).unlink(missing_ok=True)
    checkpoint = ["--checkpoint-dir", str(directory / "unitaries")] if resume else []
    run_command([*nrg_prefix, nrg, *checkpoint], directory, "run.log")
    if not (directory / "DONE").is_file():
        raise AssertionError(f"{directory.name}: missing fresh DONE marker")
    flow = []
    for block in (directory / "annotated.dat").read_text().strip().split("\n\n"):
        flow.append([(float(energy), tuple(map(int, labels))) for energy, *labels in map(str.split, block.splitlines())])
    if len(flow) != sites or not all(flow):
        raise AssertionError(f"{directory.name}: expected {sites} nonempty annotated shells, found {len(flow)}")
    td_path = directory / "td"
    headers = [line[1:].split() for line in td_path.read_text().splitlines() if line.startswith("#")]
    names = next((names for names in headers if names and names[0] == "T"), [])
    td = np.loadtxt(td_path, ndmin=2)
    if not names or td.shape != (sites, len(names)):
        raise AssertionError(f"{directory.name}: expected {sites} rows with named thermodynamic columns, found {td.shape}")
    kept = [int(n) for n in re.findall(r"nrkeptmult=(\d+)", (directory / "run.log").read_text())]
    return flow, dict(zip(names, td.T)), kept


def run_command(command, directory, filename):
    path = directory / filename
    with path.open("w") as log:
        result = subprocess.run(command,cwd=directory,stdout=log,stderr=subprocess.STDOUT)
    if result.returncode:
        tail = "\n".join(path.read_text().splitlines()[-35:])
        raise RuntimeError(f"{directory.name}: {command} exited {result.returncode}\n{tail}")


def expanded(block, mode, charge=None, projection=None):
    su2 = mode == "SP2KSU2"
    result = []
    for energy, invariants in block:
        spin, labels = invariants[0], invariants[1:]
        if projection is not None:
            if su2 and (abs(projection) > spin-1 or (projection-spin+1) % 2):
                continue
            if not su2 and projection != spin-1:
                continue
        multiplicity = dimension(labels) if charge is None else weight_count(high_weight(labels), dominant(charge))
        if su2 and projection is None:
            multiplicity *= spin
        result.extend([energy] * multiplicity)
    return np.sort(result)


def compare(actual, expected, where, atol=1e-8):
    if np.shape(actual) != np.shape(expected):
        raise AssertionError(f"{where}: have {np.shape(actual)}, expected {np.shape(expected)}")
    if not np.all(np.isfinite(actual)) or not np.all(np.isfinite(expected)):
        raise AssertionError(f"{where}: nonfinite values")
    np.testing.assert_allclose(actual, expected, rtol=0, atol=atol, err_msg=where)


def check_exact(args, root, k, mode, coupling, *, sites=2, complex_data=False):
    directory = root / f"exact-{k}-{mode}"
    flow, td, _ = run(args,directory,k,sites,coupling,mode,complex_data=complex_data)
    for n, block in enumerate(flow):
        if k > 3 and n:
            charge = (-1,) * k
            data = exact(k, n+1, coupling, 10, charge)
            selected_ground = min(values[0] for values in data.values())
            actual_blocks = {sector: expanded(block,mode,*sector) for sector in data}
            actual_ground = min(values[0] for values in actual_blocks.values() if len(values))
            for (q, m), values in data.items():
                expected = (values-selected_ground) / shell_scale(n,10)
                actual = actual_blocks[q,m]
                compare(actual-actual_ground,expected,f"{directory.name}, shell {n}, spin {m}")
            assert sum(dimension(q[1:]) * (q[0] if mode == "SP2KSU2" else 1) for _, q in block) == 3 * 4 ** (k*(n+1))
            continue
        data = exact(k, n+1, coupling, 10)
        all_energies = np.sort(np.concatenate(list(data.values())))
        expected = (all_energies-all_energies[0]) / shell_scale(n,10)
        compare(expanded(block,mode),expected,f"{directory.name}, shell {n}")
        temp = td["T"][n]
        energies = all_energies-all_energies[0]
        z = np.exp(-energies/temp).sum()
        entropy = np.dot(energies,np.exp(-energies/temp))/(temp*z) + np.log(z)
        spin_variance = sum((m/2)**2 * np.exp(-(values-all_energies[0])/temp).sum()
                            for (_,m), values in data.items()) / z
        compare(td["S"][n],entropy,f"entropy, {directory.name}, shell {n}",1e-6)
        compare(td["Tchi_z"][n],spin_variance,f"Tchi_z, {directory.name}, shell {n}",1e-6)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instantiate", type=Path, required=True)
    parser.add_argument("--nrg", type=Path, required=True)
    parser.add_argument("--rank", type=int, choices=range(1,6))
    parser.add_argument("--mpi-prefix", nargs=argparse.REMAINDER, default=[])
    args = parser.parse_args()
    args.instantiate = args.instantiate.resolve()
    args.nrg = args.nrg.resolve()
    with tempfile.TemporaryDirectory(prefix="scientific-spin1-") as name:
        root = Path(name)
        for k in [args.rank] if args.rank else range(1,6):
            check_exact(args,root,k,"SP2KSU2",(0.2,0.2,0.),sites=3 if k <= 2 else 2)
            check_exact(args,root,k,"SP2KSZ",(0.24,0.18,0.05),sites=3 if k <= 2 else 2,complex_data=(k == 2))
        if args.rank is None:
            _, impurity, _ = run(args,root/"disconnected",2,3,(0.,0.,0.),"SP2KSU2")
            _, bath, _ = run(args,root/"bath",2,3,(0.,0.,0.),"SP2KSU2",bath=True)
            compare(impurity["S"]-bath["S"],np.full(3,math.log(3)),"disconnected entropy",1e-6)
            compare(impurity["Tchi_z"]-bath["Tchi_z"],np.full(3,2/3),"disconnected Tchi_z",1e-6)
            parameters = (2,4,(0.24,0.18,0.05),"SP2KSZ")
            serial, td, _ = run(args,root/"checkpoints",*parameters,resume=True,discretization="Z",twist=0.6)
            replay, td_replay, _ = run(args,root/"checkpoints",*parameters,resume=True,discretization="Z",twist=0.6)
            assert "Loading checkpoint" in (root / "checkpoints" / "run.log").read_text()
            assert serial == replay
            compare(td["Tchi_z"],td_replay["Tchi_z"],"replayed thermodynamics",1e-10)
            if args.mpi_prefix:
                mpi, _, _ = run(args,root/"mpi",*parameters,nrg_prefix=args.mpi_prefix,discretization="Z",twist=0.6)
                for n, (a,b) in enumerate(zip(serial,mpi)):
                    compare(expanded(a,"SP2KSZ"),expanded(b,"SP2KSZ"),f"MPI shell {n}")
            for k in (3,5):
                isotropic = (0.2,0.2,0.)
                full, _, first = run(args,root/f"flow-{k}-su2",k,12,isotropic,"SP2KSU2",keepenergy=1.5)
                axial, _, second = run(args,root/f"flow-{k}-sz",k,12,isotropic,"SP2KSZ",keepenergy=1.5)
                assert first and first == second
                for n, (a,b) in enumerate(zip(full,axial)):
                    compare(expanded(a,"SP2KSU2"),expanded(b,"SP2KSZ"),f"matched flow k={k}, shell {n}")


if __name__ == "__main__":
    main()
