#!/usr/bin/env python3
"""Full Fock-space checks of unrestricted spin and the three pi rotations."""

import argparse
from collections import defaultdict
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from validate_sp2k_impurity import check_mats, creation, hopping, matsubara, parameters
from validate_spin1_kondo import bath_correction, compare, dimension, run_command, run_solver, wilson_hopping


JZ, JPERP = (j/bath_correction(10) for j in (0.27, 0.18))  # as in fock(), before the discretization correction


def fock(k, sites, spin, field, extra):
    m = np.arange(-spin, spin+1)
    plus = np.diag(np.sqrt((spin-m[:-1])*(spin+m[:-1]+1)), -1)
    x, y, z = (plus+plus.T)/2, (plus-plus.T)/(2j), np.diag(m)
    rhombic = x@x-y@y
    local = 0.12*z@z+0.013*np.linalg.matrix_power(z, 4)+0.071*rhombic+extra
    local += sum(b*s for b, s in zip(field, (x, y, z)))
    creators = [creation(2*k*sites, i) for i in range(2*k*sites)]
    unit = np.eye(len(creators[0]))
    h = np.kron(local, unit)
    components = [np.kron(s, unit) for s in (x, y, z)]
    total = [s.astype(complex) for s in components]
    for i, (up, down) in enumerate(zip(creators[::2], creators[1::2])):
        sp = up@down.T
        electrons = [(sp+sp.T)/2, (sp-sp.T)/(2j), (up@up.T-down@down.T)/2]
        for axis, (s, e, j) in enumerate(zip((x, y, z), electrons, (0.18, 0.18, 0.27))):
            total[axis] += np.kron(np.eye(len(m)), e)
            if i < k:
                h += j*np.kron(s, e)
        if i >= k:
            hop = hopping(up, creators[2*(i-k)])+hopping(down, creators[2*(i-k)+1])
            h += wilson_hopping(i//k-1, 10)*np.kron(np.eye(len(m)), hop)
    return h, components, total


def check(args, root, mode, axis, field, *, spin=1, k=1, sites=2, custom=False):
    work = root/mode
    work.mkdir()
    extra = np.zeros((int(2*spin+1),)*2, complex)
    if custom:
        extra[0, 1], extra[1, 0], extra[-1, -1] = 0.02+0.03j, 0.02-0.03j, -0.07
    probe_axis = axis if axis is not None else 1
    op = f"S{'xyz'[probe_axis]}_imp"
    settings = f"ops={op}\nspecs={op}-{op}\nprec_custom=17\nwidth_custom=27"
    if custom:
        settings += "\noptions=COMPLEX\ndiag=zheevd"
    terms = f"[extra]\nchannels={k}\nspin={spin}\njz={JZ}\njperp={JPERP}\nanisotropy=0.12\nD4=0.013\nE=0.071\n"
    terms += f"Bx={field[0]}\nBy={field[1]}\nB={field[2]}\n"
    if custom:
        terms += "spinmatrix="+" ".join(f"({v.real},{v.imag})" for v in extra.flat)
    (work/"param").write_text(parameters(mode, settings+"\n"+terms).replace("Nmax=1", f"Nmax={sites-1}"))
    run_command([args.instantiate, "--sp2k-kondo"], work, "init.log")
    flow, td, _ = run_solver(args.nrg, work, sites)
    assert "Tchi_z" not in td and "<Sz>" not in td
    means = np.genfromtxt(work/"custom", names=True, skip_header=1)
    for n, block in enumerate(flow):
        h, components, total = fock(k, n+1, spin, field, extra)
        e, u = np.linalg.eigh(h)
        probe = components[probe_axis]
        p = np.exp(-(e-e.min())/means["T"][n])
        compare(means[op][n], np.dot(p, np.diag(u.conj().T@probe@u).real)/p.sum(), op, 1e-11)
        if axis is None:
            actual = np.repeat([v for v, _ in block], [dimension(q) for _, q in block])
            compare(np.sort(actual), e, f"{mode}, shell {n}", 1e-11)
        else:
            # Determine each rotation sector from the physical total spin,
            # independently of the initializer's choice of spin coordinates.
            m, vec = np.linalg.eigh(total[axis])
            residues = np.rint(2*m).astype(int) % 4
            assert {q[0] for _, q in block} == set(residues)
            for r in set(residues):
                basis = vec[:, residues == r]
                projected = basis.conj().T@h@basis
                compare(h@basis, basis@projected, "rotation invariance", 2e-12)
                actual = [v for v, (label, *q) in block if label == r for _ in range(dimension(tuple(q)))]
                compare(np.sort(actual), np.linalg.eigvalsh(projected), f"{mode}, shell {n}, R4={r}", 1e-11)
    check_mats(work, "corr", op, matsubara(e, u, probe))


def rejected(args, root):
    work = root/"invalid"
    work.mkdir()
    for mode, term, error in [
        ("SP2KZ4", "Bx=1e-16", "breaks the selected pi rotation"),
        ("SP2KX4", "B=0.03", "breaks the selected pi rotation"),
        ("SP2K", "By=0.03", "requires options=COMPLEX"),
        ("SP2K", "spinmatrix=1 2", "row-major entries"),
        ("SP2K", "spinmatrix=0 0 1 0 0 0 0 0 0", "Hermitian"),
        ("SP2KSZ", "E=0.03", "require SP2K"),
    ]:
        (work/"param").write_text(parameters(mode, "[extra]\nchannels=1\njz=0.2\n"+term))
        p = subprocess.run([args.instantiate, "--sp2k-kondo"], cwd=work, text=True, capture_output=True)
        assert p.returncode and error in p.stderr and not (work/"data").exists(), (mode, term, p.stderr)


def restored_axial(args, root):
    settings = ("keepenergy=2.2\nsafeguard=1e-8\nsafeguardmax=1000\nstrategy=kept\n"
                "[extra]\nchannels=5\njz=0.27\njperp=0.18\nanisotropy=0.12\nB=0.037")
    for mode in ("SP2KSZ", "SP2K", "SP2KZ4"):
        work = root/("five-"+mode)
        work.mkdir()
        (work/"param").write_text(parameters(mode, settings).replace("Nmax=1", "Nmax=3"))
        run_command([args.instantiate, "--sp2k-kondo"], work, "init.log")
        flow, _, kept = run_solver(args.nrg, work, 4)
        if mode == "SP2KSZ":
            reference, counts = flow, kept
            assert kept[0] < 3*4**10
            continue
        assert kept == counts
        for n, (old, new) in enumerate(zip(reference, flow)):
            expected, actual = defaultdict(list), defaultdict(list)
            for e, (ssz, *w) in old:
                q = tuple(w) if mode == "SP2K" else ((ssz-1)%4, *w)
                expected[q].append(e)
            for e, q in new:
                actual[q].append(e)
            assert actual.keys() == expected.keys()
            for q in expected:
                compare(sorted(actual[q]), sorted(expected[q]), f"{mode}, shell {n}, sector {q}", 1e-10)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("nrg", "instantiate"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        check(args, root, "SP2K", None, (0.08, -0.03, 0.06), sites=3, custom=True)
        check(args, root, "SP2KZ4", 2, (0, 0, 0.06), spin=1.5, k=2)
        check(args, root, "SP2KX4", 0, (0.08, 0, 0), sites=3)
        check(args, root, "SP2KY4", 1, (0, -0.03, 0))
        rejected(args, root)
        restored_axial(args, root)
