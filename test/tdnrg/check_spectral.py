#!/usr/bin/env python3
"""TDNRG spectral function after a quench, A(omega, t) at the reference time t = t2 > 0 (docs/docs/tdnrg-spectral-tests.md).

Usage: check_spectral.py NRG NRGINIT INSTANTIATE WORKDIR

The final run (tdnrg_spec) writes the binned weights of
    G(omega, t) = sum_m sum_{(a,b,c) not KKK} rho^{i->f}_ca(m) e^{-i(E_c-E_a)t} [d_ab d^dag_bc/(omega-E_b+E_a+i eta)
                                                                               + d^dag_ab d_bc/(omega-E_c+E_b+i eta)].
A(omega, t) with Lorentzian broadening eta is compared with dense exact diagonalization (test/scientific/ed_siam.py),
which evaluates the same expression with all eigenstates of H_f:
1. exact: QS, short chain without truncation, eps_d and U quench, at t = 0, 1, 7.3, 50 and the long-time limit;
2. cut: hoppings beyond f_2 set to zero, truncation only after the cut (the discarded states are exact eigenstates,
   so the approximations of TDNRG are exact): tests the kept-discarded and forward terms of rho^{i->f} and the
   restriction (a,b,c) not KKK;
3. QSZ: a field B switched off, both spin components against ED;
4. complex: U1 with options=COMPLEX, the field rotated from x to the y-z plane (complex weights), two bath sites;
5. U=0: the anticommutator {d(t'), d^dag} is a c-number, so A(omega, t) is independent of t and equals the
   final-state equilibrium spectral function;
6. truncated: the sum rule (integral of A over omega) is 1 at t = 0, also with truncation (completeness of the
   Anders-Schiller basis), while at t > 0 it holds only within the TDNRG approximation (the kept states of shell m
   evolve with their shell-m energies); without a quench A(omega, 0) equals the equilibrium FDM spectral function;
   QS and QSZ give the same A(omega, t).
Needs NumPy (exit 77 without it).
"""

import os
import shutil
import sys

try:
    import numpy as np
except ImportError:
    print("numpy not available: skipped")
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "scientific"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tdnrg"))
import check_quench as cq  # noqa: E402
from ed_siam import creation_operator, dense_hamiltonian, dense_quench_spectral, flat_band_model  # noqa: E402
from tdnrgavg import read_spec, spec_lorentzian, spec_weights  # noqa: E402

TIMES = (0.0, 1.0, 7.3, 50.0, np.inf)
OMEGA = np.linspace(-1.5, 1.5, 31)
ETA = 0.05
SPEC = "tdnrg_spec_bins=1000000\ntdnrg_bins=10000000\n"


def main():
    nrg, nrginit, instantiate, work = (os.path.abspath(a) for a in sys.argv[1:5])
    tools = (nrg, nrginit, instantiate)
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    failures = []

    def check(condition, message):
        print(("ok   " if condition else "FAIL ") + message)
        if not condition:
            failures.append(message)

    def cells(root, name):
        return read_spec(os.path.join(root, "f", f"tdnrg_spec_{name}.bin"))

    base = dict(D=1.0, Lambda=2.0, z=1.0, bath_sites=3)
    d_up, d_down = (creation_operator(base["bath_sites"] + 1, k).T for k in (0, 1))

    def hamiltonian(p, field=(0.0, 0.0, 0.0)):
        return dense_hamiltonian(flat_band_model(dict(base, epsilon_d=p["eps"], U=p["U"], Gamma=p["Gamma"])), field)

    def compare(label, c, H_i, H_f, d, T=0.05, tol=1e-8, d2=None, total=1.0):
        ed = dense_quench_spectral(H_i, H_f, T, d, TIMES, OMEGA, ETA, d2)
        dev = max(np.max(np.abs(spec_lorentzian(c, OMEGA, t, ETA) - ed[i])) for i, t in enumerate(TIMES))
        rule = max(abs(spec_weights(c, t)[1].sum() - total) for t in TIMES)
        change = np.max(np.abs(ed[1:] - ed[0]))
        check(dev < tol and rule < 1e-12, f"{label}: max |A - ED| = {dev:.1e} (A changes by {change:.3f} with t), "
                                          f"max |sum rule - {total:g}| = {rule:.1e}")
        return change

    exact = dict(Lambda=2.0, Nmax=2, keep=100000, keepenergy=-1, keepmin=0, T=0.05, ops="A_d n_d")
    H_i, H_f = hamiltonian(cq.INITIAL), hamiltonian(cq.FINAL)

    # 1. Untruncated short chain.
    root = cq.quench_case(tools, work, "exact", exact, cq.FINAL, "tdnrg_spec=A_d-A_d\n" + SPEC)
    change = compare("exact QS", cells(root, "A_d-A_d"), H_i, H_f, d_up)
    check(change > 1e-2, f"exact QS: the quench changes A(omega, t) (by {change:.3f})")

    # 2. Cut chain: truncation only where the discarded states are exact eigenstates.
    cut = dict(exact, Nmax=7, keep=120)
    root = cq.quench_case(tools, work, "cut", cut, cq.FINAL, "tdnrg_spec=A_d-A_d\n" + SPEC, prepare=lambda d: cq.cut_chain(d, 2))
    kept = [l for l in open(os.path.join(root, "i", "log")) if l.startswith("Kept:")]
    check(sum("ratio=1" not in l for l in kept) >= 3, f"cut: {sum('ratio=1' not in l for l in kept)} truncated shells")
    compare("cut QS", cells(root, "A_d-A_d"), H_i, H_f, d_up)

    # 3. QSZ: field switched off.
    field_i, field_f = dict(cq.INITIAL, B=0.05), dict(cq.FINAL, B=0.0)
    root = cq.quench_case(tools, work, "qsz", dict(exact, symtype="QSZ", variant="MAGFIELDEPS"), field_f,
                          "tdnrg_spec=A_d-A_d-u A_d-A_d-d\n" + SPEC, initial=field_i)
    H_iB = hamiltonian(field_i, (0.0, 0.0, 0.05))
    up = compare("QSZ field quench, spin up", cells(root, "A_d-A_d-u"), H_iB, H_f, d_up)
    down = compare("QSZ field quench, spin down", cells(root, "A_d-A_d-d"), H_iB, H_f, d_down)
    diff = np.max(np.abs(spec_lorentzian(cells(root, "A_d-A_d-u"), OMEGA, 1.0, ETA) -
                         spec_lorentzian(cells(root, "A_d-A_d-d"), OMEGA, 1.0, ETA)))
    check(diff > 1e-3, f"QSZ: the spin components differ after the field quench (by {diff:.3f} at t=1)")

    # 4. Complex: field rotated from x to the y-z plane (U1, options=COMPLEX).
    field_i = dict(U=0.7, delta=0.05, Gamma=0.08, Bx=0.3, By=0, Bz=0)  # MAGFIELDXYZ: eps_d = delta - U/2 = -0.3
    field_f = dict(U=0.7, delta=0.05, Gamma=0.08, Bx=0, By=0.4, Bz=0.1)
    # Without spin symmetry the number of distinct poles grows quickly: two bath sites (Fock space of dimension 64).
    small = dict(exact, Nmax=1)
    common = cq.COMMON.format(**dict(dict(symtype="U1", variant="MAGFIELDXYZ", ops="A_d_u A_d_d", band="flat", tri="old"),
                                     **{k: v for k, v in small.items() if k != "ops"})) + "options=COMPLEX\n"
    root = cq.direct_case(tools, work, "complex", common, field_i, field_f,
                          "tdnrg_spec=A_d_u-A_d_u A_d_d-A_d_d A_d_u-A_d_d\n" + SPEC)
    m = flat_band_model(dict(base, bath_sites=2, epsilon_d=-0.3, U=0.7, Gamma=0.08))
    H_ic, H_fc = dense_hamiltonian(m, (0.3, 0, 0)), dense_hamiltonian(m, (0, 0.4, 0.1))
    c_up, c_down = (creation_operator(3, k).T for k in (0, 1))
    compare("complex, spin up", cells(root, "A_d_u-A_d_u"), H_ic, H_fc, c_up)
    compare("complex, spin down", cells(root, "A_d_d-A_d_d"), H_ic, H_fc, c_down)
    compare("complex, <{d_up, d_down^dag}>", cells(root, "A_d_u-A_d_d"), H_ic, H_fc, c_up, d2=c_down, total=0.0)
    c = cells(root, "A_d_u-A_d_u")
    check(np.max(np.abs(c[:, 3])) > 1e-3 and np.max(np.abs(c[:, 5])) > 1e-3,
          f"complex: imaginary parts of the weights present (max |as| {np.max(np.abs(c[:, 3])):.3f}, |bc| {np.max(np.abs(c[:, 5])):.3f})")

    # 5. U = 0: A(omega, t) does not depend on t.
    rlm_i, rlm_f = dict(cq.INITIAL, U=0.0), dict(cq.FINAL, U=0.0)
    root = cq.quench_case(tools, work, "rlm", exact, rlm_f, "tdnrg_spec=A_d-A_d\n" + SPEC, initial=rlm_i)
    c = cells(root, "A_d-A_d")
    compare("U=0", c, hamiltonian(rlm_i), hamiltonian(rlm_f), d_up)
    a0 = spec_lorentzian(c, OMEGA, 0.0, ETA)
    spread = max(np.max(np.abs(spec_lorentzian(c, OMEGA, t, ETA) - a0)) for t in TIMES[1:])
    check(spread < 1e-8, f"U=0: A(omega, t) independent of t (max change {spread:.1e})")

    # 6. Truncation.
    truncated = dict(Lambda=3.0, Nmax=14, keep=100000, keepenergy=6.0, keepmin=20, T=1e-4, ops="A_d n_d")
    times = np.concatenate(([0.0], np.logspace(0, 6, 25), [np.inf]))
    rules = {}
    for name, final in (("quench", cq.FINAL), ("noquench", cq.INITIAL)):
        root = cq.quench_case(tools, work, f"truncated_{name}", truncated, final,
                              "tdnrg_spec=A_d-A_d\nspecd=A_d-A_d\nfdm=true\nsavebins=true\nbroaden=false\n")
        c = cells(root, "A_d-A_d")
        rule = np.array([spec_weights(c, t)[1].sum() - 1 for t in times])
        rules[name] = rule
        check(abs(rule[0]) < 1e-10, f"truncated {name}: sum rule at t=0, deviation {rule[0]:.1e}")
        print(f"     truncated {name}: max |sum rule - 1| for t > 0: {np.max(np.abs(rule[1:])):.2e} (t -> inf: {rule[-1]:.2e})")
    # Without a quench, A(omega, 0) is the equilibrium FDM spectral function (the FDM bins are on a grid of 1000 bins per
    # decade, hence the tolerance); Lorentzian width proportional to |omega|.
    raw = np.fromfile(os.path.join(work, "truncated_noquench", "f", "spec_FDM_dens_A_d-A_d.bin")).reshape(-1, 2)
    omega = np.array([-0.5, -0.1, -0.01, -1e-3, 1e-3, 0.01, 0.1, 0.5])
    eta = 0.3 * np.abs(omega)
    fdm = np.array([np.sum(raw[:, 1] * e / np.pi / ((w - raw[:, 0]) ** 2 + e ** 2)) for w, e in zip(omega, eta)])
    c = cells(os.path.join(work, "truncated_noquench"), "A_d-A_d")
    a = np.array([spec_lorentzian(c, [w], 0.0, e)[0] for w, e in zip(omega, eta)])
    dev = np.max(np.abs(a - fdm) / fdm)
    check(dev < 3e-4, f"truncated, no quench: A(omega, 0) = FDM within the binning of the FDM spectrum ({dev:.1e})")
    # QS and QSZ.
    root = cq.quench_case(tools, work, "truncated_qsz", dict(truncated, symtype="QSZ", variant="MAGFIELDEPS"),
                          dict(cq.FINAL, B=0.0), "tdnrg_spec=A_d-A_d-u\n", initial=dict(cq.INITIAL, B=0.0))
    cz = cells(root, "A_d-A_d-u")
    cs = cells(os.path.join(work, "truncated_quench"), "A_d-A_d")
    dev = max(np.max(np.abs(spec_lorentzian(cz, OMEGA, t, ETA) - spec_lorentzian(cs, OMEGA, t, ETA))) for t in TIMES)
    check(dev < 1e-8, f"truncated: QSZ = QS (max |A_QSZ - A_QS| = {dev:.1e})")
    np.savetxt(os.path.join(work, "sum_rule.dat"), np.column_stack((times, rules["quench"], rules["noquench"])),
               header="t sum_rule-1(quench) sum_rule-1(no quench)")

    print("tdnrg spectral:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
