#!/usr/bin/env python3
"""End-to-end TDNRG checks (docs/docs/tdnrg.md).

Usage: check_quench.py NRG NRGINIT INSTANTIATE WORKDIR

A QS SIAM template (variant=EPS) is instantiated for the initial and final Hamiltonians. The
initial run (tdnrg=initial) keeps its checkpoints; the final run (tdnrg=final) computes O(t).

1. exact: a short chain without truncation. The NRG approximation is then exact, so n_d(t) and
   n_d_ud(t) must equal dense exact diagonalization (test/scientific/ed_siam.py) up to the
   frequency binning, which is made negligible with tdnrg_bins.
2. truncated: a longer chain with keepenergy truncation. The trace of the projected initial
   density matrix is 1 and O(0) equals the full-density-matrix expectation value of the initial
   run (customfdm), both exact identities that hold for any truncation.
3. no quench: H_f = H_i with truncation; O(t) is constant.
4. cut chain: the hoppings beyond f_3 are set to zero and states are discarded only at the
   shells after the cut. The discarded states are then exact eigenstates, so TDNRG with
   truncation (kept-discarded terms, discarded weights of earlier shells, forward terms) must
   reproduce the exact diagonalization of the four-site chain.
5. QSZ: a field B switched off (template variant=MAGFIELDEPS), against exact diagonalization
   without truncation, and the exact identities with truncation.
6. bath quenches: the hybridization Gamma changes, or the Wilson chain of the final run differs
   (band=manual tables with the hoppings beyond f_1 removed), against exact diagonalization without truncation, and
   the exact identities for a Gamma quench with truncation.
7. direct nrginit++ (no template; nrginit++ writes seed.vec when tdnrg is set): the real QS case 1, and a
   complex calculation (symtype=U1, options=COMPLEX) in which the local field is turned from x to the
   y-z plane, so that the impurity spin precesses (sine terms); against dense exact diagonalization
   without truncation, with truncation only after a cut of the chain (as in case 4, which tests the
   kept-discarded, discarded-weight and forward terms in complex arithmetic), and the exact
   identities with truncation.
Also checks that tdnrg=initial needs a checkpoint directory and that a final run with a mismatched
initial seed, other energy scales of the shells (here another z), or another model is rejected.
Needs NumPy (exit 77 without it).
"""

import dataclasses
import os
import re
import shutil
import subprocess
import sys

try:
    import numpy as np
except ImportError:
    print("numpy not available: skipped")
    sys.exit(77)

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scientific"))
from ed_siam import dense_hamiltonian, dense_impurity_operators, dense_quench, flat_band_model, quench  # noqa: E402

COMMON = """symtype={symtype}
model=SIAM
variant={variant}
Ninit=0
band={band}
bandrescale=1.0
discretization=Z
Lambda={Lambda}
z=1.0
Nmax={Nmax}
tri={tri}
keep={keep}
keepenergy={keepenergy}
keepmin={keepmin}
ops={ops}
T={T}
"""
INITIAL = dict(eps=-0.17, U=0.7, Gamma=0.08)
FINAL = dict(eps=0.05, U=0.3, Gamma=0.08)


def write_param(path, common, extra, lines=""):
    with open(path, "w") as f:
        f.write("[param]\n" + common + lines + "\n[extra]\n")
        f.write("".join(f"{k}={v}\n" for k, v in extra.items()))


def run(cmd, cwd, expect_ok=True):
    result = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if expect_ok and result.returncode != 0:
        print(result.stdout[-3000:])
        raise RuntimeError(f"{cmd[0]} failed in {cwd}")
    return result


FNV_OFFSET, FNV_PRIME = 14695981039346656037, 1099511628211


def fnv1a(data):
    h = FNV_OFFSET
    for byte in data:
        h = ((h ^ byte) * FNV_PRIME) & 0xFFFFFFFFFFFFFFFF
    return h


def cut_chain(directory, sites):
    """Set xi_n = 0 for n >= sites in data, and update the data fingerprint in seed.vec."""
    path = os.path.join(directory, "data")
    lines = open(path).read().split("\n")
    k = lines.index("z")
    for n in range(sites, int(lines[k + 1]) + 1):
        lines[k + 2 + n] = "0"
    text = "\n".join(lines)
    open(path, "w").write(text)
    seed = os.path.join(directory, "seed.vec")
    vec = [f"data {fnv1a(text.encode())}" if l.startswith("data ") else l for l in open(seed).read().split("\n")]
    open(seed, "w").write("\n".join(vec))


def quench_case(tools, work, name, settings, final, final_lines="", prepare=None, initial=INITIAL, inputs=None):
    nrg, nrginit, instantiate = tools
    root = os.path.join(work, name)
    for sub in ("bundle", "i", "f"):
        os.makedirs(os.path.join(root, sub))
        if inputs:
            inputs(sub, os.path.join(root, sub))
    common = COMMON.format(**dict(dict(symtype="QS", variant="EPS", ops="n_d n_d_ud", band="flat", tri="old"), **settings))
    write_param(os.path.join(root, "bundle", "param"), common, initial, "options=GENERATE_TEMPLATE\n")
    run([nrginit], os.path.join(root, "bundle"))
    write_param(os.path.join(root, "i", "param"), common, initial,
                "tdnrg=initial\nresume=true\nfdmexpv=true\nfdmexpvn=0\nprec_custom=17\n")
    write_param(os.path.join(root, "f", "param"), common, final, "tdnrg=final\ntdnrg_initial=../i/ckpt\n" + final_lines)
    for sub in ("i", "f"):
        run([instantiate, "--template-dir", "../bundle", "--seed-vectors"], os.path.join(root, sub))
        if prepare:
            prepare(os.path.join(root, sub))
    log = run([nrg, "--checkpoint-dir", "ckpt"], os.path.join(root, "i")).stdout
    with open(os.path.join(root, "i", "log"), "w") as f:
        f.write(log)
    run([nrg], os.path.join(root, "f"))
    return root


def direct_case(tools, work, name, common, initial, final, final_lines="", prepare=None):
    """Initial and final runs prepared directly by nrginit++ (which writes seed.vec since tdnrg is set)."""
    nrg, nrginit, _ = tools
    root = os.path.join(work, name)
    for sub in ("i", "f"):
        os.makedirs(os.path.join(root, sub))
    write_param(os.path.join(root, "i", "param"), common, initial, "tdnrg=initial\nresume=true\nfdmexpv=true\nfdmexpvn=0\nprec_custom=17\n")
    write_param(os.path.join(root, "f", "param"), common, final, "tdnrg=final\ntdnrg_initial=../i/ckpt\n" + final_lines)
    for sub in ("i", "f"):
        run([nrginit], os.path.join(root, sub))
        if prepare:
            prepare(os.path.join(root, sub))
    log = run([nrg, "--checkpoint-dir", "ckpt"], os.path.join(root, "i")).stdout
    with open(os.path.join(root, "i", "log"), "w") as f:
        f.write(log)
    run([nrg], os.path.join(root, "f"))
    return root


def read_tdnrg(root, name):
    path = os.path.join(root, "f", f"tdnrg_{name}.dat")
    header = open(path).readline().split()
    data = np.loadtxt(path)
    static = float(header[header.index("part") + 1].rstrip(","))
    trace = float(header[-1])
    return data, static, trace


def read_customfdm(root):
    lines = [l for l in open(os.path.join(root, "i", "customfdm")) if l.strip()]
    names = lines[1].lstrip("#").split()  # the first header line numbers the columns
    values = [float(x) for x in lines[-1].split()]
    return dict(zip(names, values))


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

    # 1. Untruncated short chain against exact diagonalization.
    exact = dict(Lambda=2.0, Nmax=3, keep=100000, keepenergy=-1, keepmin=0, T=0.05)
    root = quench_case(tools, work, "exact", exact, FINAL, "tdnrg_bins=10000000\n")
    base = dict(D=1.0, Lambda=2.0, z=1.0, bath_sites=exact["Nmax"] + 1, B=0.0)
    model = lambda p: flat_band_model(dict(base, epsilon_d=p["eps"], U=p["U"], Gamma=p["Gamma"]))
    reference = quench(model(INITIAL), model(FINAL), exact["T"])
    for name in ("n_d", "n_d_ud"):
        data, static, trace = read_tdnrg(root, name)
        ed = reference.expectation(name, data[:, 0])
        check(abs(trace - 1) < 1e-12, f"exact: trace of rho^(i->f) = {trace:.15f}")
        check(abs(data[0, 1] - ed[0]) < 1e-12, f"exact {name}: O(0) = {data[0, 1]:.15f}, ED {ed[0]:.15f}")
        check(abs(static - reference.long_time(name)) < 1e-12, f"exact {name}: long-time part = ED")
        deviation = np.max(np.abs(data[:, 1] - ed))
        check(deviation < 1e-8, f"exact {name}: max |O(t) - ED| = {deviation:.2e} for t <= {data[-1, 0]:.3g}")
        check(np.ptp(ed) > 1e-2, f"exact {name}: the quench changes O(t) by {np.ptp(ed):.3f}")

    # Same template basis, different Hamiltonian: the final seed cannot stand
    # in for the seed associated with the initial density matrices.
    initial_seed = os.path.join(root, "i", "ckpt", "seed.vec")
    saved_seed = open(initial_seed, "rb").read()
    try:
        shutil.copyfile(os.path.join(root, "f", "seed.vec"), initial_seed)
        done = os.path.join(root, "f", "DONE")
        if os.path.exists(done):
            os.unlink(done)
        result = run([nrg], os.path.join(root, "f"), expect_ok=False)
        check(result.returncode != 0 and "Initial seed.vec does not belong" in result.stdout and not os.path.exists(done),
              "ordinary TDNRG rejects a substituted initial seed with the same basis")
    finally:
        with open(initial_seed, "wb") as f:
            f.write(saved_seed)

    # 2. Truncation: exact identities.
    truncated = dict(Lambda=3.0, Nmax=14, keep=200, keepenergy=5.0, keepmin=20, T=1e-4)
    root = quench_case(tools, work, "truncated", truncated, FINAL)
    fdm = read_customfdm(root)
    for name in ("n_d", "n_d_ud"):
        data, static, trace = read_tdnrg(root, name)
        check(abs(trace - 1) < 1e-10, f"truncated: trace of rho^(i->f) = {trace:.15f}")
        check(abs(data[0, 1] - fdm[name]) < 1e-10,
              f"truncated {name}: O(0) = {data[0, 1]:.15f}, initial FDM {fdm[name]:.15f}")
        check(abs(static - data[0, 1]) > 1e-3, f"truncated {name}: relaxes from {data[0, 1]:.4f} to {static:.4f}")
        parts = np.max(np.abs(data[:, 2] + data[:, 3] - data[:, 1]))
        check(parts < 1e-12 and np.ptp(data[:, 2]) > 1e-4,
              f"truncated {name}: O = O_KD + O_DD ({parts:.1e}), O_KD varies by {np.ptp(data[:, 2]):.2e}")
    checker = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tdnrg", "diagnostics", "check_run.py")
    result = run([sys.executable, checker, os.path.join(root, "f")], work, expect_ok=False)
    check(result.returncode == 0 and "FAIL" not in result.stdout, "tdnrg/diagnostics/check_run.py accepts the run")
    corrupted = os.path.join(root, "f_corrupted")  # a corrupted trace must be reported
    shutil.copytree(os.path.join(root, "f"), corrupted)
    path = os.path.join(corrupted, "tdnrg_n_d.dat")
    text = re.sub(r"trace of rho \S+", "trace of rho 2.0", open(path).read(), count=1)
    with open(path, "w") as f:
        f.write(text)
    result = run([sys.executable, checker, corrupted], work, expect_ok=False)
    check(result.returncode == 1 and "FAIL" in result.stdout, "check_run.py reports a wrong trace")

    # Damping (tdnrg_alpha) in the solver agrees with tdnrgavg.py --alpha on the same weights, keeps O(0) and the static part.
    damped = os.path.join(root, "f_damped")
    shutil.copytree(os.path.join(root, "f"), damped)
    with open(os.path.join(damped, "param")) as f:
        text = f.read().replace("tdnrg=final\n", "tdnrg=final\ntdnrg_alpha=0.5\n")
    with open(os.path.join(damped, "param"), "w") as f:
        f.write(text)
    run([nrg], damped)
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tdnrg"))
    from tdnrgavg import evaluate, read_bins
    for name in ("n_d", "n_d_ud"):
        data, static, trace = read_tdnrg(root, name)
        ddata = np.loadtxt(os.path.join(damped, f"tdnrg_{name}.dat"))
        omega, weight, scale, sine = read_bins(os.path.join(damped, f"tdnrg_{name}.bin"))
        avg = evaluate(omega, weight, ddata[:, 0], 0.0, scale, 0.5, sine)
        check(abs(ddata[0, 1] - data[0, 1]) < 1e-14 and np.max(np.abs(ddata[:, 1] - avg)) < 1e-9 and
              abs(ddata[-1, 1] - static) < abs(data[-1, 1] - static) + 1e-12,
              f"damped {name}: O(0) kept, solver = tdnrgavg ({np.max(np.abs(ddata[:, 1] - avg)):.1e}), "
              f"|O(t_max) - static| {abs(data[-1, 1] - static):.1e} -> {abs(ddata[-1, 1] - static):.1e}")

    # 3. No quench: O(t) is constant.
    root = quench_case(tools, work, "noquench", truncated, INITIAL)
    for name in ("n_d", "n_d_ud"):
        data, static, trace = read_tdnrg(root, name)
        spread = np.max(np.abs(data[:, 1] - data[0, 1]))
        check(spread < 1e-10 and abs(static - data[0, 1]) < 1e-10, f"no quench {name}: max |O(t) - O(0)| = {spread:.2e}")
        # Without a quench the projected density matrix has no kept-discarded elements.
        check(np.max(np.abs(data[:, 2])) < 1e-12, f"no quench {name}: O_KD = 0 ({np.max(np.abs(data[:, 2])):.1e})")

    # 4. Cut chain: truncation only where the discarded states are exact eigenstates.
    cut = dict(Lambda=2.0, Nmax=8, keep=500, keepenergy=-1, keepmin=0, T=0.05)
    root = quench_case(tools, work, "cut", cut, FINAL, "tdnrg_bins=10000000\n", prepare=lambda d: cut_chain(d, 3))
    kept = [l for l in open(os.path.join(root, "i", "log")) if l.startswith("Kept:")]
    check(all("ratio=1" in l for l in kept[:3]) and sum("ratio=1" not in l for l in kept) >= 3,
          f"cut: no truncation before the cut, {sum('ratio=1' not in l for l in kept)} truncated shells after it")
    for name in ("n_d", "n_d_ud"):
        data, static, trace = read_tdnrg(root, name)
        ed = reference.expectation(name, data[:, 0])  # the four-site chain of case 1
        deviation = np.max(np.abs(data[:, 1] - ed))
        check(abs(trace - 1) < 1e-10 and deviation < 1e-8, f"cut {name}: max |O(t) - ED| = {deviation:.2e}")

    # 5. QSZ: a field switched off, B = 0.05 -> 0 (with a change of eps), against exact diagonalization.
    qsz = dict(exact, symtype="QSZ", variant="MAGFIELDEPS", ops="n_d n_d_ud SZd")
    field_i, field_f = dict(INITIAL, B=0.05), dict(FINAL, B=0.0)
    root = quench_case(tools, work, "qsz", qsz, field_f, "tdnrg_bins=10000000\n", initial=field_i)
    model_b = lambda p: flat_band_model(dict(base, epsilon_d=p["eps"], U=p["U"], Gamma=p["Gamma"], B=p["B"]))
    ref_b = quench(model_b(field_i), model_b(field_f), exact["T"])
    for name in ("n_d", "n_d_ud", "SZd"):
        data, static, trace = read_tdnrg(root, name)
        if name == "SZd":
            ed = 0.5 * (ref_b.expectation("n_d_up", data[:, 0]) - ref_b.expectation("n_d_down", data[:, 0]))
        else:
            ed = ref_b.expectation(name, data[:, 0])
        deviation = np.max(np.abs(data[:, 1] - ed))
        check(abs(trace - 1) < 1e-12 and deviation < 1e-8 and np.ptp(ed) > 1e-3,
              f"QSZ field quench {name}: max |O(t) - ED| = {deviation:.2e}, O changes by {np.ptp(ed):.3f}")
    # With truncation: the exact identities.
    root = quench_case(tools, work, "qsz_truncated", dict(truncated, symtype="QSZ", variant="MAGFIELDEPS", ops="n_d n_d_ud SZd"),
                       field_f, initial=field_i)
    fdm = read_customfdm(root)
    for name in ("n_d", "SZd"):
        data, static, trace = read_tdnrg(root, name)
        check(abs(trace - 1) < 1e-10 and abs(data[0, 1] - fdm[name]) < 1e-10,
              f"QSZ truncated {name}: trace - 1 = {trace - 1:.1e}, O(0) - FDM = {data[0, 1] - fdm[name]:.1e}")

    # 6. Bath quenches.
    gamma_f = dict(FINAL, Gamma=0.02)
    root = quench_case(tools, work, "gamma", exact, gamma_f, "tdnrg_bins=10000000\n")
    reference = quench(model(INITIAL), model(gamma_f), exact["T"])
    for name in ("n_d", "n_d_ud"):
        data, static, trace = read_tdnrg(root, name)
        deviation = np.max(np.abs(data[:, 1] - reference.expectation(name, data[:, 0])))
        check(abs(trace - 1) < 1e-12 and deviation < 1e-8, f"Gamma quench {name}: max |O(t) - ED| = {deviation:.2e}")
    full = model(INITIAL)
    cut_model = dataclasses.replace(full, t=(full.t[0],) + (0.0,) * (len(full.t) - 1))

    def tables(sub, directory):  # band=manual: the final chain is cut beyond f_1
        hoppings = (cut_model if sub == "f" else full).t + (0.0,)
        for name, values in (("xi", hoppings), ("zeta", (0.0,) * len(hoppings)), ("theta", (2.0,))):
            with open(os.path.join(directory, f"{name}.dat"), "w") as f:
                f.write("".join(f"{v!r}\n" for v in values))

    root = quench_case(tools, work, "chain", dict(exact, band="manual", tri="manual"), INITIAL, "tdnrg_bins=10000000\n",
                       inputs=tables)
    reference = quench(full, cut_model, exact["T"])
    for name in ("n_d", "n_d_ud"):
        data, static, trace = read_tdnrg(root, name)
        ed = reference.expectation(name, data[:, 0])
        deviation = np.max(np.abs(data[:, 1] - ed))
        check(abs(trace - 1) < 1e-12 and deviation < 1e-8 and np.ptp(ed) > 1e-3,
              f"chain quench {name}: max |O(t) - ED| = {deviation:.2e}, O changes by {np.ptp(ed):.3f}")
    root = quench_case(tools, work, "gamma_truncated", truncated, gamma_f)
    fdm = read_customfdm(root)
    for name in ("n_d", "n_d_ud"):
        data, static, trace = read_tdnrg(root, name)
        check(abs(trace - 1) < 1e-10 and abs(data[0, 1] - fdm[name]) < 1e-10,
              f"Gamma quench truncated {name}: trace - 1 = {trace - 1:.1e}, O(0) - FDM = {data[0, 1] - fdm[name]:.1e}")

    # 7. Direct nrginit++ seeds: real QS, and complex U1 with a rotated field.
    common = COMMON.format(**dict(dict(symtype="QS", variant="EPS", ops="n_d n_d_ud", band="flat", tri="old"), **exact))
    root = direct_case(tools, work, "direct", common, INITIAL, FINAL, "tdnrg_bins=10000000\n")
    reference = quench(model(INITIAL), model(FINAL), exact["T"])
    for name in ("n_d", "n_d_ud"):
        data, static, trace = read_tdnrg(root, name)
        deviation = np.max(np.abs(data[:, 1] - reference.expectation(name, data[:, 0])))
        check(abs(trace - 1) < 1e-12 and deviation < 1e-8, f"direct QS {name}: max |O(t) - ED| = {deviation:.2e}")
    spin_ops = ("SXd", "SYd", "SZd", "n_d")
    field_i = dict(U=0.7, delta=0.05, Gamma=0.08, Bx=0.3, By=0, Bz=0)  # MAGFIELDXYZ: eps_d = delta - U/2 = -0.3
    field_f = dict(U=0.7, delta=0.05, Gamma=0.08, Bx=0, By=0.4, Bz=0.1)
    settings = dict(symtype="U1", variant="MAGFIELDXYZ", ops=" ".join(spin_ops), band="flat", tri="old")
    common = COMMON.format(**dict(settings, **exact)) + "options=COMPLEX\n"
    root = direct_case(tools, work, "complex", common, field_i, field_f, "tdnrg_bins=10000000\n")
    m = flat_band_model(dict(base, epsilon_d=-0.3, U=0.7, Gamma=0.08))
    H_i, H_f = dense_hamiltonian(m, (0.3, 0, 0)), dense_hamiltonian(m, (0, 0.4, 0.1))
    ops = dense_impurity_operators(base["bath_sites"])
    # Cutting the longer chain beyond f_3 leaves the same impurity dynamics on a different time grid.
    reference = dense_quench(H_i, H_f, exact["T"], {name: ops[name] for name in spin_ops})
    for name in spin_ops:
        data, static, trace = read_tdnrg(root, name)
        ed = reference.expectation(name, data[:, 0])
        deviation = np.max(np.abs(data[:, 1] - ed))
        check(abs(trace - 1) < 1e-12 and deviation < 1e-8, f"complex {name}: max |O(t) - ED| = {deviation:.2e}, O changes by {np.ptp(ed):.3f}")
    sine = np.loadtxt(os.path.join(root, "f", "tdnrg_SZd.bin"), ndmin=2)[:, 3]
    check(np.max(np.abs(sine)) > 1e-3, f"complex: sine weights present (max {np.max(np.abs(sine)):.3f})")
    # Complex with truncation after a cut of the chain beyond f_3 (U1: 4^5 states before the cut, all kept).
    common = COMMON.format(**dict(settings, **dict(cut, keep=1100))) + "options=COMPLEX\n"
    root = direct_case(tools, work, "complex_cut", common, field_i, field_f, "tdnrg_bins=10000000\n", prepare=lambda d: cut_chain(d, 3))
    kept = [l for l in open(os.path.join(root, "i", "log")) if l.startswith("Kept:")]
    check(all("ratio=1" in l for l in kept[:3]) and sum("ratio=1" not in l for l in kept) >= 3,
          f"complex cut: no truncation before the cut, {sum('ratio=1' not in l for l in kept)} truncated shells after it")
    for name in spin_ops:
        data, static, trace = read_tdnrg(root, name)
        deviation = np.max(np.abs(data[:, 1] - reference.expectation(name, data[:, 0])))
        check(abs(trace - 1) < 1e-10 and deviation < 1e-8, f"complex cut {name}: max |O(t) - ED| = {deviation:.2e}")
    common = COMMON.format(**dict(settings, **truncated)) + "options=COMPLEX\n"
    root = direct_case(tools, work, "complex_truncated", common, field_i, field_f)
    fdm = read_customfdm(root)
    for name in ("SXd", "n_d"):
        data, static, trace = read_tdnrg(root, name)
        check(abs(trace - 1) < 1e-10 and abs(data[0, 1] - fdm[name]) < 1e-10,
              f"complex truncated {name}: trace - 1 = {trace - 1:.1e}, O(0) - FDM = {data[0, 1] - fdm[name]:.1e}")

    # tdnrg=initial without a persistent checkpoint directory is rejected.
    result = run([nrg], os.path.join(work, "exact", "i"), expect_ok=False)
    check(result.returncode != 0 and "checkpoint" in result.stdout, "tdnrg=initial requires --checkpoint-dir")

    # A final run with a different z (other energy scales of the shells) is rejected.
    other_z = os.path.join(work, "other_z")
    shutil.copytree(os.path.join(work, "direct", "f"), other_z)
    param = open(os.path.join(other_z, "param")).read().replace("z=1.0\n", "z=0.5\n").replace("../i/ckpt", "../direct/i/ckpt")
    open(os.path.join(other_z, "param"), "w").write(param)
    run([nrginit], other_z)
    result = run([nrg], other_z, expect_ok=False)
    check(result.returncode != 0 and "same Lambda, z" in result.stdout, "tdnrg=final with another z is rejected")

    # A final run with another model (a copy of the built-in SIAM under another name) is rejected.
    other_model = os.path.join(work, "other_model")
    shutil.copytree(os.path.join(work, "direct", "f"), other_model)
    shutil.copy(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "nrginit++", "models", "siam.m"),
                os.path.join(other_model, "mysiam.m"))
    param = open(os.path.join(other_model, "param")).read().replace("model=SIAM\n", "model=mysiam.m\n")
    open(os.path.join(other_model, "param"), "w").write(param.replace("../i/ckpt", "../direct/i/ckpt"))
    run([nrginit], other_model)
    result = run([nrg], other_model, expect_ok=False)
    check(result.returncode != 0 and "different bases" in result.stdout, "tdnrg=final with another model is rejected")

    print("tdnrg quench:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
