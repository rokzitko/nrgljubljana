#!/usr/bin/env python3
"""Check the charge-fluctuating Hund impurity in the physical orbital basis."""

import argparse
from collections import defaultdict
from itertools import product
from math import comb, sqrt
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from validate_sp2k_impurity import EXAMPLES, TEMP, check_mats, matsubara, parameters
from validate_spin1_kondo import bath_correction, compare, dimension, expanded, move, run_command, run_solver, wilson_hopping
from validate_spin1_kondo_cross import read_native_seed


HOPPING = sqrt(bath_correction(10))  # The seed contains HOPPING*V. The Hamiltonians below use this product.


def run(args, work, k, jh, v, settings=""):
    work.mkdir()
    extra = f"[extra]\nchannels={k}\nJH={jh}\nV={v/HOPPING}"
    (work/"param").write_text(parameters("SP2KSU2", f"{settings}\n{extra}"))
    run_command([args.instantiate, "--sp2k-anderson-hund"], work, "init.log")
    return run_solver(args.nrg, work, 2)


def fock(k, nsites, jh, v):
    """Block by physical occupancy of each orbital (impurity plus chain) and number of up spins."""
    basis = defaultdict(list)
    modes = 2*k*nsites  # impurity first, then Wilson sites
    up_mask = sum(1 << i for i in range(0, modes, 2))
    for f in range(1 << modes):
        occ = tuple(sum(((f >> (2*a+2*k*n)) & 3).bit_count() for n in range(nsites)) for a in range(k))
        basis[occ, (f & up_mask).bit_count()].append(f)
    rows = {key: {f: i for i, f in enumerate(states)} for key, states in basis.items()}
    blocks = {}
    for (occ, up), states in basis.items():
        index = rows[occ, up]
        lower = rows.get((occ, up-1), {})
        minus = np.zeros((len(lower), len(states)))
        h = np.zeros((len(states),)*2)
        m, orb, charge2 = np.zeros((3, len(states)))
        for i, f in enumerate(states):
            nd = [(f >> (2*a) & 3).bit_count() for a in range(k)]
            m[i] = (f & up_mask & ((1 << (2*k))-1)).bit_count()-sum(nd)/2
            orb[i] = (nd[0]-nd[1])/2
            charge2[i] = (sum(nd)-k)**2
            for a in range(k):
                flip = move(f, 2*a+1, 2*a)
                if flip:
                    minus[lower[flip[0]], i] = flip[1]
            for dest in range(2*k, modes):
                hop = move(f, dest, dest-2*k)
                if hop:
                    j = index[hop[0]]
                    link = v if dest < 4*k else wilson_hopping(dest//(2*k)-2, 10)
                    h[i, j] = h[j, i] = link*hop[1]
        s2 = minus.T@minus + np.diag(m*(m-1))
        e, u = np.linalg.eigh(h-jh*s2)
        blocks[occ, up] = (e, u, s2, orb, charge2)
    return basis, rows, blocks


def interacting(args, root):
    k, jh, v = 2, 0.21, -0.16
    work = root/"interacting"
    flow, _, kept = run(args, work, k, jh, v,
        "options=COMPLEX\ndiag=zheevd\nops=S2_imp d f0 Orb_imp\nspecd=d-d d-f0\nspect=Orb_imp-Orb_imp\nwidth_custom=27\nprec_custom=17")
    assert kept == [4**6]
    means = np.genfromtxt(work/"custom", names=True, skip_header=1)
    for n, shell in enumerate(flow):
        fermion = np.zeros((2, 4), complex)
        orbital = np.zeros(4, complex)
        sites = n+2
        basis, rows, blocks = fock(k, sites, jh, v)
        z = sum(np.exp(-e/TEMP).sum() for e, *_ in blocks.values())
        t = means["T"][n]
        zshell = sum(np.exp(-e/t).sum() for e, *_ in blocks.values())
        mean_s2 = mean_charge2 = sum_rule = 0.
        for (occ, up), (e, u, s2, orb, charge2) in blocks.items():
            charge = tuple(i-sites for i in occ)
            compare(expanded(shell, "SP2KSU2", charge, 2*up-sum(occ)), e, f"shell {n}, {occ}, up={up}", 3e-11)
            p = np.exp(-e/t)/zshell
            mean_s2 += np.dot(p, np.diag(u.T@s2@u))
            mean_charge2 += np.dot(p, (u**2).T@charge2)
            orbital += (np.exp(-e/TEMP).sum()/z)*matsubara(e, u, np.diag(orb))
            target = ((occ[0]+1, occ[1]), up+1)
            if target not in blocks:
                continue
            ep, up_vec, *_ = blocks[target]
            matrices = []
            for mode in (0, 2*k):  # up electron in orbital 1, on d or bath site 0
                op = np.zeros((len(ep), len(e)))
                for col, state in enumerate(basis[occ, up]):
                    if not state & (1 << mode):
                        op[rows[target][state | (1 << mode)], col] = (-1)**(state & ((1 << mode)-1)).bit_count()
                matrices.append(up_vec.T@op@u)
            pop = (np.exp(-ep[:, None]/TEMP)+np.exp(-e/TEMP))/z
            weights = pop*matrices[0]*np.array(matrices)
            sum_rule += weights[0].sum()
            for j in range(4):
                fermion[:, j] += (weights/(1j*np.pi*TEMP*(2*j+1) - (ep[:, None]-e))).sum(axis=(1, 2))
        compare(sum_rule, 1., "one spin and orbital", 2e-12)
        compare(means["S2_imp"][n], mean_s2, "Hund moment", 2e-11)
        compare((k*(k+2)-4*means["S2_imp"][n])/(2*k+1), mean_charge2, "charge variance", 2e-11)
    check_mats(work, "spin", "Orb_imp", orbital)
    check_mats(work, "spec", "d", fermion[0])
    mix = np.loadtxt(work/"spec_FTmats_dens_d-f0.dat")
    compare(mix[:, 1]+1j*mix[:, 2], fermion[1], "signed impurity-bath propagator", 2e-10)


def limits(args, root):
    jh, v = 0.2, 0.15
    flow, _, _ = run(args, root/"atomic", 2, jh, 0)
    # The free site-zero bath supplies 16 copies of the 16-state atom.
    compare(expanded(flow[0], "SP2KSU2"), np.repeat([-2*jh, -0.75*jh, 0], np.array([3, 8, 5])*16), "atomic multiplets", 2e-12)
    flow, _, _ = run(args, root/"free", 2, 0, v)
    for n, shell in enumerate(flow):
        links = [v] + ([wilson_hopping(0, 10)] if n else [])
        e = np.linalg.eigvalsh(np.diag(links, 1)+np.diag(links, -1))
        levels = np.repeat(e, 4)  # two orbitals and two spins
        exact = np.sort(np.array(list(product((0, 1), repeat=len(levels))))@levels)
        compare(expanded(shell, "SP2KSU2"), exact, f"resonant levels, shell {n}", 3e-12)

    # k=1: the centered Hubbard Hamiltonian is -JH S^2 + U/4, U=3 JH/2.
    # Check odd physical parity as well as the opposite-site Nambu phase.
    settings = "ops=d f0\nspecd=d-d d-f0"
    work = root/"one"
    flow, _, _ = run(args, work, 1, 0.4*2/3, 0.16*HOPPING, settings)
    other = root/"one-reference"
    other.mkdir()
    (other/"param").write_text(parameters("SP2KSU2", settings))
    run_command([args.instantiate, "--sp2k-impurity", EXAMPLES/"anderson.sp"], other, "init.log")
    reference, _, _ = run_solver(args.nrg, other, 2)
    for shell, ref in zip(flow, reference, strict=True):
        compare(expanded(shell, "SP2KSU2")+0.1, expanded(ref, "SP2KSU2"), "single-orbital Anderson", 3e-12)
    for pair in ("d-d", "d-f0"):
        filename = f"spec_FTmats_dens_{pair}.dat"
        compare(np.loadtxt(work/filename), np.loadtxt(other/filename), pair, 2e-11)

    # For larger k check every free seed energy and its physical degeneracy
    # without expanding multiplets. The one-particle levels are +/-V.
    for k in range(3, 7):
        work = root/f"free-seed-{k}"
        work.mkdir()
        (work/"param").write_text(parameters("SP2KSU2", f"absolute=true\n[extra]\nchannels={k}\nJH=0\nV={v/HOPPING}"))
        run_command([args.instantiate, "--sp2k-anderson-hund"], work, "init.log")
        seed = read_native_seed(work/"data", "SP2KSU2", k, 2)
        compare(seed.ground, -2*k*v, "free seed ground energy", 2e-12)
        counts = np.zeros(4*k+1, dtype=int)
        for (ss, *labels), energies in seed.energies.items():
            idx = np.rint(energies/v).astype(int)
            compare(energies, v*idx, f"k={k} free shell", 3e-12)
            assert min(idx) >= 0 and max(idx) <= 4*k
            np.add.at(counts, idx, ss*dimension(tuple(labels)))
        np.testing.assert_array_equal(counts, [comb(4*k, j) for j in range(4*k+1)])


def rejected(args, root):
    work = root/"invalid"
    work.mkdir()
    for mode, extra, message in [
        ("SP2KSU2", "channels=2\nV=0.16", "requires channels, JH and V"),
        ("SP2KSU2", "channels=2\nJH=0.21\nV=0.16\nU=1", "Unknown Anderson-Hund model parameter"),
        ("SP2KSU2", "channels=0\nJH=0\nV=0", "rank"),
        ("SP2KSZ", "channels=2\nJH=0\nV=0", "requires symtype=SP2KSU2"),
    ]:
        (work/"param").write_text(parameters(mode, "[extra]\n"+extra))
        (work/"data").write_text("previous seed")
        p = subprocess.run([args.instantiate, "--sp2k-anderson-hund"], cwd=work, text=True, capture_output=True)
        assert p.returncode and message in p.stderr, p.stderr
        assert not (work/"data").exists()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("instantiate", "nrg"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        limits(args, root)
        interacting(args, root)
        rejected(args, root)
