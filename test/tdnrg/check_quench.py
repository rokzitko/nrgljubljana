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
Also checks that tdnrg=initial needs a checkpoint directory. Needs NumPy (exit 77 without it).
"""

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
from ed_siam import flat_band_model, quench  # noqa: E402

COMMON = """symtype=QS
model=SIAM
variant=EPS
Ninit=0
band=flat
bandrescale=1.0
discretization=Z
Lambda={Lambda}
z=1.0
Nmax={Nmax}
tri=old
keep={keep}
keepenergy={keepenergy}
keepmin={keepmin}
ops=n_d n_d_ud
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


def quench_case(tools, work, name, settings, final, final_lines="", prepare=None):
    nrg, nrginit, instantiate = tools
    root = os.path.join(work, name)
    for sub in ("bundle", "i", "f"):
        os.makedirs(os.path.join(root, sub))
    common = COMMON.format(**settings)
    write_param(os.path.join(root, "bundle", "param"), common, INITIAL, "options=GENERATE_TEMPLATE\n")
    run([nrginit], os.path.join(root, "bundle"))
    write_param(os.path.join(root, "i", "param"), common, INITIAL,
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
        omega, weight, scale = read_bins(os.path.join(damped, f"tdnrg_{name}.bin"))
        avg = evaluate(omega, weight, ddata[:, 0], 0.0, scale, 0.5)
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

    # tdnrg=initial without a persistent checkpoint directory is rejected.
    result = run([nrg], os.path.join(work, "exact", "i"), expect_ok=False)
    check(result.returncode != 0 and "checkpoint" in result.stdout, "tdnrg=initial requires --checkpoint-dir")

    print("tdnrg quench:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
