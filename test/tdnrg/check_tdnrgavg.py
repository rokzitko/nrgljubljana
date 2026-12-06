#!/usr/bin/env python3
"""Check tdnrg/tdnrgavg.py on synthetic binned weights.

Usage: check_tdnrgavg.py WORKDIR
  - without smoothing, the result is the mean over the runs of sum W cos(omega t);
  - the log-Gaussian smoothing preserves O(0), agrees with direct numerical integration of the
    kernel, and damps the oscillating part at long times;
  - the spread column is the standard deviation over the runs;
  - the damping --alpha acts per shell and leaves the static part;
  - sine weights (fourth column, complex calculations) give sum V sin(omega t), also smoothed and damped.
Needs NumPy (exit 77 without it).
"""

import os
import shutil
import subprocess
import sys

try:
    import numpy as np
except ImportError:
    print("numpy not available: skipped")
    sys.exit(77)

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tdnrg", "tdnrgavg.py")
RUNS = {"z1": [(0.0, 0.1), (0.5, 0.2), (2.0, 0.3)], "z2": [(0.0, 0.2), (0.7, -0.1), (3e-3, 0.05)]}


def direct(terms, t, b=0.0, f=np.cos):
    if b == 0:
        return sum(w * f(om * t) for om, w in terms)
    integrate = getattr(np, "trapezoid", None) or np.trapz
    total = 0.0
    for om, w in terms:
        if om == 0:
            total += w
            continue
        # Resolve the phase: at most 0.05 rad between nodes over |x| <= 7b (kernel < 1e-21 beyond).
        n = int(max(20001, 14 * b * om * t * np.exp(7 * b) / 0.05))
        x = np.linspace(-7 * b, 7 * b, n)
        kernel = np.exp(-b * b / 4) / (b * np.sqrt(np.pi)) * np.exp(-(x / b) ** 2 + x)
        total += w * integrate(kernel * f(om * np.exp(x) * t), x)
    return total


def run(work, extra):
    out = os.path.join(work, "avg.dat")
    subprocess.run([sys.executable, SCRIPT, "--out", out, "--tmin", "0.1", "--tmax", "1e4", "--ppd", "5", *extra,
                    *[os.path.join(work, z) for z in RUNS]], check=True, stdout=subprocess.DEVNULL)
    return np.loadtxt(out)


def main():
    work = os.path.abspath(sys.argv[1])
    shutil.rmtree(work, ignore_errors=True)
    for z, terms in RUNS.items():
        os.makedirs(os.path.join(work, z))
        with open(os.path.join(work, z, "tdnrg_n_d.bin"), "w") as f:
            f.write("# |omega| weight\n" + "".join(f"{om:.10e} {w:.16e}\n" for om, w in terms))
    failures = []

    def check(cond, msg):
        print(("ok   " if cond else "FAIL ") + msg)
        if not cond:
            failures.append(msg)

    plain = run(work, ["--spread"])
    t = plain[:, 0]
    each = np.array([[direct(RUNS[z], tt) for tt in t] for z in RUNS])
    # The times are printed with 10 digits, which limits the comparison at large omega*t.
    check(np.max(np.abs(plain[:, 1] - each.mean(axis=0))) < 1e-7, "average of the runs without smoothing")
    check(np.max(np.abs(plain[:, 2] - each.std(axis=0))) < 1e-6, "spread = standard deviation over the runs")
    b = 0.4
    smooth = run(work, ["--broaden", str(b)])
    check(abs(smooth[0, 1] - plain[0, 1]) < 1e-14, "smoothing preserves O(0)")
    ref = np.array([np.mean([direct(RUNS[z], tt, b) for z in RUNS]) for tt in t])
    check(np.max(np.abs(smooth[:, 1] - ref)) < 1e-6, f"smoothing agrees with direct integration "
          f"(max dev {np.max(np.abs(smooth[:, 1] - ref)):.1e})")
    late = t > 1e3
    osc_plain = np.max(np.abs(plain[late, 1] - plain[late, 1].mean()))
    osc_smooth = np.max(np.abs(smooth[late, 1] - smooth[late, 1].mean()))
    check(osc_smooth < 0.2 * osc_plain, f"smoothing damps the fast oscillations at long times ({osc_smooth:.1e} vs {osc_plain:.1e})")
    # Damping exp(-alpha omega_m t) per shell; the static part is not damped. Files with a third column (omega_m).
    shells = {"z1": [(0.0, 0.1, 0.0), (0.5, 0.2, 1.0), (2.0, 0.3, 1.0), (3e-3, -0.05, 0.01)]}
    os.makedirs(os.path.join(work, "damped"))
    with open(os.path.join(work, "damped", "tdnrg_n_d.bin"), "w") as f:
        f.write("# |omega| weight omega_m\n" + "".join(f"{om:.10e} {w:.16e} {sc:.10e}\n" for om, w, sc in shells["z1"]))
    alpha = 0.7
    out = os.path.join(work, "damped.dat")
    subprocess.run([sys.executable, SCRIPT, "--out", out, "--tmin", "0.1", "--tmax", "1e4", "--ppd", "5", "--alpha", str(alpha),
                    os.path.join(work, "damped")], check=True, stdout=subprocess.DEVNULL)
    damped = np.loadtxt(out)
    ref = np.array([sum(w * np.cos(om * tt) * (1 if om == 0 else np.exp(-alpha * sc * tt)) for om, w, sc in shells["z1"])
                    for tt in damped[:, 0]])
    check(np.max(np.abs(damped[:, 1] - ref)) < 1e-7, "damping exp(-alpha omega_m t) per shell")
    check(abs(damped[-1, 1] - 0.1) < 1e-6, "the damped result tends to the static part")
    r = subprocess.run([sys.executable, SCRIPT, "--out", out, "--alpha", "0.5", os.path.join(work, "z1")],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    check(r.returncode != 0 and "shell scales" in r.stdout, "damping is refused for files without shell scales")
    # Sine weights: rows |omega| W omega_m V.
    rows = [(0.0, 0.1, 0.0, 0.0), (0.5, 0.2, 1.0, -0.15), (2.0, 0.0, 1.0, 0.3), (3e-3, -0.05, 0.01, 0.02)]
    os.makedirs(os.path.join(work, "sine"))
    with open(os.path.join(work, "sine", "tdnrg_n_d.bin"), "w") as f:
        f.write("# |omega| weight omega_m sine_weight\n" + "".join(f"{om:.10e} {w:.16e} {sc:.10e} {v:.16e}\n" for om, w, sc, v in rows))
    for extra, label in (([], "plain"), (["--broaden", str(b)], "smoothed"), (["--alpha", str(alpha)], "damped")):
        subprocess.run([sys.executable, SCRIPT, "--out", out, "--tmin", "0.1", "--tmax", "1e4", "--ppd", "5", *extra,
                        os.path.join(work, "sine")], check=True, stdout=subprocess.DEVNULL)
        res = np.loadtxt(out)
        bb = b if label == "smoothed" else 0.0
        damp = lambda sc, tt: np.exp(-alpha * sc * tt) if label == "damped" and sc > 0 else 1.0
        ref = np.array([sum(damp(sc, tt) * (direct([(om, w)], tt, bb) + (direct([(om, v)], tt, bb, np.sin) if om > 0 else 0.0))
                            for om, w, sc, v in rows) for tt in res[:, 0]])
        check(np.max(np.abs(res[:, 1] - ref)) < 1e-6, f"sine weights, {label} (max dev {np.max(np.abs(res[:, 1] - ref)):.1e})")
    print("tdnrgavg:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
