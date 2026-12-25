#!/usr/bin/env python3
"""Verify product-group Kondo spectra and per-channel probes against Fock ED."""

import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from validate_spin1_kondo import (bath_correction, compare, dimension, dominant, exact, fermion_transitions, fock_hamiltonians,
                                  high_weight, run_command, run_solver, shell_scale, thermal_fermions, weight_count)
from validate_sp2k_impurity import TEMP, check_mats, matsubara, parameters


def multiplicity(labels, groups, charge=None, projection=None, *, axial=False):
    spin = labels[0]
    if projection is not None:
        if axial and projection != spin-1:
            return 0
        if not axial and (abs(projection) >= spin or (projection-spin+1) % 2):
            return 0
    result = spin if projection is None and not axial else 1
    offset = 0
    for k in groups:
        irrep = labels[1+offset:1+offset+k]
        result *= dimension(irrep) if charge is None else weight_count(high_weight(irrep), dominant(charge[offset:offset+k]))
        offset += k
    return result


def expand(block, groups, *sector, axial=False):
    return np.repeat([e for e, _ in block], [multiplicity(s, groups, *sector, axial=axial) for _, s in block])


def run(args, work, groups, exchange, *, settings="", sites=2, bath=False, spin=1, axial=False, terms=""):
    work.mkdir()
    extra = f"[extra]\nchannels={sum(groups)}\ngroups={' '.join(map(str, groups))}\nspin={spin}\n"
    if not bath:
        extra += f"exchange={' '.join(str(j/bath_correction(10)) for j in exchange)}\n"
    param = parameters("SP2KGSZ" if axial else "SP2KGSU2", settings+"\n"+extra+terms).replace("Nmax=1", f"Nmax={sites-1}")
    param = param.replace("dumpannotated=10000", "dumpannotated=1000000")
    (work / "param").write_text(param)
    run_command([args.instantiate, "--sp2k-kondo"] + (["--bath-only"] if bath else []), work, "init.log")
    return run_solver(args.nrg, work, sites)


def partitions(args, root):
    probes_32 = "ops=f0_A f0_B T_imp_A T_imp_B\nspecgt=f0_A-f0_A f0_B-f0_B T_imp_A-T_imp_A T_imp_B-T_imp_B\ngtp=0.4"
    for groups in [(5,), (4, 1), (3, 2), (3, 1, 1), (2, 2, 1)]:
        exchange = (0.41, 0.26, 0.13)[:len(groups)]
        j = np.repeat(exchange, groups)
        work = root / "".join(map(str, groups))
        settings = probes_32 if groups == (3, 2) else ""
        flow, _, _ = run(args, work, groups, exchange, settings=settings)
        seed = np.sort(np.concatenate(list(exact(5, 1, (j, j, 0), 10).values())))
        compare(expand(flow[0], groups), seed, f"{groups} seed", 2e-12)
        if groups == (3, 2):
            assert len(flow[0]) == 49
            scattering_32(work, j)
        # All states by dimension, one electron in each channel by energy
        # and Cartan weight. This also distinguishes repeated equal ranks.
        assert sum(multiplicity(s, groups) for _, s in flow[1]) == 3*4**10
        for sector, levels in exact(5, 2, (j, j, 0), 10, (-1,)*5).items():
            compare(expand(flow[1], groups, *sector), levels, f"{groups} {sector}", 2e-11)

    groups, exchange, d = (3, 2), (0.41, 0.26), 0.13
    j = np.repeat(exchange, groups)
    work = root / "axial32"
    flow, _, _ = run(args, work, groups, exchange, settings=probes_32, axial=True, terms=f"anisotropy={d}\n")
    seed = np.sort(np.concatenate(list(exact(5, 1, (j, j, d), 10).values())))
    compare(expand(flow[0], groups, axial=True), seed, "axial 3+2 seed", 2e-12)
    assert sum(multiplicity(s, groups, axial=True) for _, s in flow[1]) == 3*4**10
    for sector, levels in exact(5, 2, (j, j, d), 10, (-1,)*5).items():
        compare(expand(flow[1], groups, *sector, axial=True), levels, f"axial 3+2 {sector}", 2e-11)
    scattering_32(work, j, anisotropy=d)


def scattering_32(work, couplings, *, anisotropy=0.):
    # Unequal ranks: each site-zero trace must be per channel of the active group.
    t = 0.4*shell_scale(0, 10)
    for group, exchange in zip("AB", (couplings, couplings[::-1])):
        reference = thermal_fermions(*fermion_transitions(5, 1, exchange, 1, 10, anisotropy=anisotropy), t)
        for i, prefix in enumerate(("f0_", "T_imp_")):
            op = prefix+group
            values = np.loadtxt(work / f"gt_GT_dens_{op}-{op}.dat")
            compare(values[-1], [t, reference[i]], op, 3e-11)


def probes(args, root, complex_data, axial=False):
    groups, j = (1, 1), (0.51, 0.21)
    work = root / (("axial-" if axial else "")+("complex" if complex_data else "real"))
    sz_name, q_name = ("Sz_imp", "Qzz_imp") if axial else ("S_imp", "Q_imp")
    spin_pairs = (" " if axial else "\nspect=")+f"{sz_name}-{sz_name} {q_name}-{q_name}"
    settings = f"""ops=E_A E_B Channel_imp {sz_name} {q_name} f0_A f0_B T_imp_A T_imp_B
specs=Channel_imp-Channel_imp E_A-E_A E_B-E_B{spin_pairs}
specd=f0_A-f0_A f0_B-f0_B
specgt=f0_A-f0_A f0_B-f0_B T_imp_A-T_imp_A T_imp_B-T_imp_B
gtp=0.5
prec_custom=17
width_custom=26
"""
    if complex_data:
        settings += "options=COMPLEX\ndiag=zheevd"
    d = (-0.13 if complex_data else 0.19) if axial else 0.
    field, quartic = (0.06, 0.023) if axial else (0., 0.)
    terms = f"anisotropy={d}\nB={field}\nD4={quartic}\n"
    flow, _, kept = run(args, work, groups, j, settings=settings, axial=axial, terms=terms)
    assert kept == [768]
    responses = np.zeros((5, 4), complex)
    for n, block in enumerate(flow):
        # Derivatives of the physical Hamiltonian in the same Fock order.
        def matrices(couplings):
            return list(fock_hamiltonians(2, n+1, (couplings, couplings, d), 10, field=field, d4=quartic))
        sectors = matrices(j)
        bare, a, b = [matrices(x) for x in ((0, 0), (1, 0), (0, 1))]
        levels = np.sort(np.concatenate([np.linalg.eigvalsh(h) for _, _, h in sectors]))
        if axial:
            for (charge, m), _, h in sectors:
                compare(expand(block, groups, charge, m, axial=True), np.linalg.eigvalsh(h), f"{work.name}, shell {n}, {charge}, {m}", 2e-12)
        else:
            compare(expand(block, groups), levels, f"{work.name}, shell {n}", 2e-12)
        if n != len(flow)-1:
            continue
        z = np.exp(-(levels-levels.min())/TEMP).sum()
        for i, (_, basis, h) in enumerate(sectors):
            e, u = np.linalg.eigh(h)
            ma, mb = a[i][2]-bare[i][2], b[i][2]-bare[i][2]
            sz = np.array([m for _, m in basis])
            ops = [ma, mb, (ma-mb)/np.sqrt(2), np.diag(sz), np.diag(sz**2-2/3)]
            factor = np.exp(-(e-levels.min())/TEMP).sum()/z
            responses += factor*np.array([matsubara(e, u, op) for op in ops])
    for i, name in enumerate(("E_A", "E_B", "Channel_imp", sz_name, q_name)):
        check_mats(work, "corr" if axial or i < 3 else "spin", name, responses[i])
    # Permute the two channels so ED always creates the first up electron.
    for group, exchange in zip("AB", (j, j[::-1])):
        thermal = []
        for n in range(2):
            e, transitions = fermion_transitions(2, n+1, exchange, 1, 10, anisotropy=d, field=field, d4=quartic)
            t = shell_scale(n, 10)/2
            thermal.append([t, *thermal_fermions(e, transitions, t)[:2]])
        a, b, weight = transitions[:3]
        strength = weight*(np.exp(-a/TEMP)+np.exp(-b/TEMP))/np.exp(-e/TEMP).sum()
        mats = strength @ (1/(1j*np.pi*TEMP*(2*np.arange(4)+1)-(a-b)[:, None]))
        check_mats(work, "spec", "f0_"+group, mats)
        for i, prefix in enumerate(("f0_", "T_imp_")):
            op = prefix+group
            values = np.loadtxt(work / f"gt_GT_dens_{op}-{op}.dat")
            compare(values, np.array(thermal)[::-1, [0, i+1]], op, 3e-11)


def controls(args, root):
    for spin in (0, 0.5, 1.5):
        work = root / f"spin{spin}"
        j = (-0.21, 0.33)
        flow, _, _ = run(args, work, (1, 1), j, spin=spin, settings="ops=Q_imp\nspect=Q_imp-Q_imp")
        for n, block in enumerate(flow):
            ref = exact(2, n+1, (j, j, 0), 10, spin=spin)
            compare(expand(block, (1, 1)), np.sort(np.concatenate(list(ref.values()))), work.name, 2e-11)
        if spin < 1:
            check_mats(work, "spin", "Q_imp", np.zeros(4))
    # At spin one Sz^4 = Sz^2. Use spin two to distinguish the two coefficients.
    flow, _, _ = run(args, root / "axial-spin2", (1, 1), (0., 0.), axial=True, spin=2,
                     terms="anisotropy=0.12\nB=-0.08\nD4=0.03\n")
    m = np.arange(-2, 3)
    levels = 0.12*m**2-0.08*m+0.03*m**4
    compare(expand(flow[0], (1, 1), axial=True), np.repeat(np.sort(levels), 4**2), "free axial spin two", 2e-12)
    for bath in (False, True):
        groups = (2, 1)
        exchange = (0.4, 0.)
        work = root / ("bath" if bath else "spectator")
        flow, _, _ = run(args, work, groups, exchange, bath=bath)
        for n, block in enumerate(flow):
            j = np.repeat(exchange, groups)
            ref = exact(3, n+1, (j, j, 0), 10, impurity=not bath)
            compare(expand(block, groups), np.sort(np.concatenate(list(ref.values()))), work.name, 2e-11)
    # Two successive extensions test the staggered sign and both end tensors.
    a, _, _ = run(args, root / "equal", (1, 1), (0.4, 0.4), sites=3)
    b, _, _ = run(args, root / "single", (2,), (0.4,), sites=3)
    for x, y in zip(a, b, strict=True):
        compare(expand(x, (1, 1)), expand(y, (2,)), "restored Sp(4)", 3e-11)


def malformed(args, work):
    param, data = [(work / name).read_text() for name in ("param", "data")]
    exchange = next(line for line in param.splitlines() if line.startswith("exchange="))
    for source, target in [("groups=1 1", "groups=2 1"), ("groups=1 1", "groups=0 2"),
                           ("groups=1 1", "groups=1+1"), (exchange, "exchange=0.51"), (exchange, "exchange=0.51 nan"),
                           ("spin=1", "spin=1\nanisotropy=0.1"), ("spin=1", "spin=1\njz=0.4"),
                           ("f0_A-f0_A", "f0_A-f0_B")]:
        (work / "param").write_text(param.replace(source, target))
        (work / "data").write_text(data)
        result = subprocess.run([args.instantiate, "--sp2k-kondo"], cwd=work, capture_output=True)
        assert result.returncode and not (work / "data").exists(), target
    (work / "param").write_text(param)
    for source, target in [("# sp_groups 1 1", ""), ("# sp_groups 1 1", "# sp_groups 2"), ("f 1 0", "f 0 0"),
                           ("rf0_A\n1 -1 1 0 1", "rf0_A\n1 -1 0 1 1")]:
        assert source in data
        (work / "data").write_text(data.replace(source, target))
        result = subprocess.run([args.nrg], cwd=work, capture_output=True)
        assert result.returncode, target


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--instantiate", type=Path, required=True)
    parser.add_argument("--nrg", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for complex_data in (False, True):
            probes(args, root, complex_data)
            probes(args, root, complex_data, axial=True)
        malformed(args, root / "real")
        controls(args, root)
        partitions(args, root)


if __name__ == "__main__":
    main()
