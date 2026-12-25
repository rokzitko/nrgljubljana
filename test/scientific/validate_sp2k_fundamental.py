#!/usr/bin/env python3
"""Symplectic Kondo exchange and responses in the physical, number-conserving lead basis."""

import argparse
from collections import defaultdict
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from validate_sp2k_impurity import TEMP, check_mats, creation, matsubara, parameters
from validate_spin1_kondo import bath_correction, compare, dimension, expanded, move, run_command, run_solver, wilson_hopping
from validate_spin1_kondo_cross import read_native_seed


MODE = "SP2KSU2"
COMMAND = "--sp2k-fundamental-kondo"
JSP = 0.4  # in the seed: the parameter file holds JSP/A_Lambda


def create_case(root, k, name, settings="", jsp=JSP):
    work = root/name
    work.mkdir()
    (work/"param").write_text(parameters(MODE, f"{settings}\n[extra]\nchannels={k}\njsp={jsp/bath_correction(10)}"))
    return work


def generators(k):
    """Pauli x,y,z times real symmetric channel matrices; identity times imaginary antisymmetric ones."""
    pauli = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
    basis = []
    for i in range(k):
        for j in range(i+1):
            e = np.zeros((k,k))
            e[i,j] = 1
            basis.extend(np.kron(s, e+e.T) for s in pauli)
            if j < i:
                basis.append(np.kron(np.eye(2), 1j*(e-e.T)))
    return [t/np.sqrt(2*np.vdot(t, t).real) for t in basis]


def local_operators(k):
    d = 2*k
    create = np.array([creation(d, i) for i in range(d)])
    h = np.zeros((d*2**d,)*2, complex)
    vertex = np.zeros_like(h)
    for t in generators(k):
        # J^A = c^dag T^A c; [H_K,c^dag_0] = J sum_A (c^dag T^A)_0 S^A.
        current = sum(t[i,j]*(create[i]@create[j].T) for i,j in zip(*np.nonzero(t)))
        h += JSP*np.kron(current,t)
        vertex += JSP*np.kron(sum(t[i,0]*create[i] for i in range(d)),t)
    np.testing.assert_allclose(h, h.conj().T, atol=1e-14)
    return np.real_if_close(h), np.real_if_close(vertex), np.kron(create[0], np.eye(d))


def block_states(k, sites):
    d = 2*k
    groups = defaultdict(list)
    for f in range(1 << (d*sites)):
        w = [sum((f >> (d*n+i) & 1)-(f >> (d*n+k+i) & 1) for n in range(sites)) for i in range(k)]
        for p in range(d):
            total = w.copy()
            total[p%k] += 1 if p < k else -1
            groups[f.bit_count(),tuple(total)].append(d*f+p)
    return {key: np.array(states) for key, states in groups.items()}


def lift(matrix, bra, ket):
    """Leave all Wilson sites beyond site zero untouched."""
    size = matrix.shape[0]
    return matrix[np.ix_(bra%size, ket%size)] * (bra[:, None]//size == ket//size)


def exact_shell(k, sites, shell, local):
    h0, vertex, electron = local
    d = 2*k
    blocks = {}
    for (n, w), states in block_states(k, sites).items():
        h = lift(h0, states, states)
        if sites == 2:
            rows = {state: idx for idx, state in enumerate(states)}
            for idx, state in enumerate(states):
                f, p = divmod(int(state), d)
                for i in range(d):
                    hop = move(f, d+i, i)
                    if hop:
                        j = rows[d*hop[0]+p]
                        h[idx,j] = h[j,idx] = hop[1]*wilson_hopping(0, 10)
        e, u = np.linalg.eigh(h)
        compare(expanded(shell, MODE, w, n-k*sites), e, f"k={k} sites={sites} n={n} w={w}", 2e-11)
        blocks[n,w] = (states, e, u)

    z = sum(np.exp(-e/TEMP).sum() for _, e, _ in blocks.values())
    response = np.zeros((4,4), complex)
    generator = np.zeros(d)
    generator[[0,k]] = [0.5,-0.5]
    complementary = np.zeros(d)
    complementary[[0,k,1,k+1]] = np.array([1,1,-1,-1])/np.sqrt(8)
    for (n,w), (states, e, u) in blocks.items():
        for i, op in enumerate((generator, complementary)):
            response[i] += np.exp(-e/TEMP).sum()/z*matsubara(e, u, np.diag(op[states%d]))
        target = (n+1,(w[0]+1,*w[1:]))
        if target not in blocks:
            continue
        out, ep, up = blocks[target]
        v = up.T@lift(vertex, out, states)@u
        f = up.T@lift(electron, out, states)@u
        thermal = (np.exp(-ep[:,None]/TEMP)+np.exp(-e/TEMP))/z
        for iw in range(4):
            kernel = thermal/(1j*np.pi*TEMP*(2*iw+1)-(ep[:,None]-e))
            response[2,iw] += np.sum(v*v*kernel)
            response[3,iw] += np.sum(f*v*kernel)
    return response


def interacting(args, root, k):
    settings = "ops=G_imp C_imp f0 T_imp\nspect=G_imp-G_imp C_imp-C_imp\nspecd=T_imp-T_imp f0-T_imp"
    if k == 2:
        settings += "\noptions=COMPLEX\ndiag=zheevd"
    work = create_case(root, k, f"physical-{k}", settings)
    run_command([args.instantiate, COMMAND], work, "init.log")
    flow, _, kept = run_solver(args.nrg, work, 2)
    assert kept == [2*k*4**(2*k)]
    local = local_operators(k)
    for n, shell in enumerate(flow):
        response = exact_shell(k, n+1, shell, local)
    for i, op in enumerate(("G_imp","C_imp","T_imp")):
        check_mats(work, "spin" if i < 2 else "spec", op, response[i])
    mix = np.loadtxt(work/"spec_FTmats_dens_f0-T_imp.dat")
    compare(mix[:,1]+1j*mix[:,2], response[3], "mixed scattering vertex (sign)", 2e-10)


def seed_checks(args, root):
    for k in range(1,7):
        work = create_case(root, k, f"seed-{k}", "absolute=true")
        run_command([args.instantiate, COMMAND], work, "init.log")
        seed = read_native_seed(work/"data", MODE, k, 2)
        # Pieri rule for F x omega_a: add or remove a box in the column,
        # or add one to its first row. Energies here are absolute, not rescaled.
        expected = {}
        def column(b):
            return tuple(int(i == b) for i in range(1,k+1))
        for a in range(k+1):
            ss = k-a+1
            if a < k:
                expected[(ss,*column(a+1))] = -JSP*a/4
            if a:
                expected[(ss,*column(a-1))] = -JSP*(2*k+2-a)/4
                hook = tuple(i+j for i,j in zip(column(1),column(a)))
                expected[(ss,*hook)] = JSP/4
        assert seed.energies.keys() == expected.keys()
        for sector, energy in expected.items():
            compare(seed.ground+seed.energies[sector], [energy], f"k={k}, {sector}", 2e-12)
        assert sum(labels[0]*dimension(labels[1:]) for labels in expected) == 2*k*4**k

    work = create_case(root, 1, "rank-one", "ops=G_imp\nspect=G_imp-G_imp")
    run_command([args.instantiate, COMMAND], work, "init.log")
    flow, _, _ = run_solver(args.nrg, work, 2)
    spin = root/"spin-half"
    spin.mkdir()
    (spin/"param").write_text(parameters(MODE, f"ops=S_imp\nspect=S_imp-S_imp\n[extra]\nchannels=1\nspin=1/2\njz={JSP/bath_correction(10)}"))
    run_command([args.instantiate,"--sp2k-kondo"], spin, "init.log")
    control, _, _ = run_solver(args.nrg, spin, 2)
    for x, y in zip(flow, control):
        # Charge and spin SU(2) exchange roles. Check the irreps as well as energies.
        mapped = sorted((s+1,i-1,e) for e,(i,s) in x)
        reference = sorted((s,i,e) for e,(s,i) in y)
        compare(mapped, reference, "Sp(2) vs ordinary Kondo", 2e-12)
    compare(np.loadtxt(work/"spin_FTmats_dens_G_imp-G_imp.dat"), np.loadtxt(spin/"spin_FTmats_dens_S_imp-S_imp.dat"), "Sp(2) generator", 2e-11)


def bath_and_rejections(args, root):
    work = create_case(root, 3, "free", jsp=0.)
    run_command([args.instantiate, COMMAND], work, "init.log")
    _, td, _ = run_solver(args.nrg, work, 2)
    run_command([args.instantiate, COMMAND, "--bath-only"], work, "bath-init.log")
    _, bath, _ = run_solver(args.nrg, work, 2)
    compare(td["S"]-bath["S"], np.full(2, np.log(6)), "free moment minus bath", 2e-6)
    good = (work/"data").read_bytes()
    (work/"param").write_text(parameters(MODE, "[extra]\nchannels=3"))
    run_command([args.instantiate, COMMAND, "--bath-only"], work, "optional-jsp.log")
    assert (work/"data").read_bytes() == good
    for mode, settings, extra in [
        (MODE, "", "channels=2"), (MODE, "", "channels=7\njsp=0"), (MODE, "", "channels=1\njsp=nan"),
        (MODE, "", "channels=2\njsp=0\njz=1"), ("SP2KSZ", "", "channels=2\njsp=0"),
        (MODE, "ops=C_imp", "channels=1\njsp=0"),
    ]:
        (work/"param").write_text(parameters(mode, f"{settings}\n[extra]\n{extra}"))
        (work/"data").write_bytes(good)
        p = subprocess.run([args.instantiate, COMMAND], cwd=work, capture_output=True)
        assert p.returncode and not (work/"data").exists()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("instantiate", "nrg"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        seed_checks(args, root)
        for k in (2,3):
            interacting(args, root, k)
        bath_and_rejections(args, root)
