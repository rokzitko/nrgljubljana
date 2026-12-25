#!/usr/bin/env python3
"""Check tdnrg/tdnrgavg.py on synthetic binned weights.

Usage: check_tdnrgavg.py WORKDIR
  - without smoothing, the result is the mean over the runs of sum W cos(omega t);
  - the log-Gaussian smoothing preserves O(0), agrees with direct numerical integration of the
    kernel, and damps the oscillating part at long times;
  - the spread column is the standard deviation over the runs;
  - the damping --alpha acts per shell and leaves the static part;
  - sine weights (fourth column, complex calculations) give sum V sin(omega t), also smoothed and damped;
  - signed work lines give the mean amplitude, its squared modulus and the mean echo separately;
  - spectral functions after a quench (--spec): the Hilbert transform against a Lorentzian, the log-Gaussian
    broadening of the delta and principal-value parts against direct integration of the kernel (also for a weight
    at |x| = 1e-18, where a naive Hilbert transform loses all precision), the relative-width Lorentzians, and the
    command line with z-averaging.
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
integrate = getattr(np, "trapezoid", None) or np.trapz


def direct(terms, t, b=0.0, f=np.cos):
    if b == 0:
        return sum(w * f(om * t) for om, w in terms)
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

    # Opposite constant shifts: each echo is 1, but the amplitude of the averaged distribution is cos(0.5 t).
    for z, shift in zip(RUNS, (-0.5, 0.5)):
        np.savetxt(os.path.join(work, z, "tdnrg_work.bin"), [[shift, 1.0]])
    lines = run(work, ["--work"])
    check(np.array_equal(lines, [[-0.5, 0.5], [0.5, 0.5]]), "--work preserves the sign and total probability")
    t, re, im, coherent, mean_echo = run(work, ["--echo"]).T
    check(np.max(np.abs(re - np.cos(0.5 * t))) < 1e-12 and np.max(np.abs(im)) < 1e-12
          and np.max(np.abs(coherent - re**2)) < 1e-12 and np.max(np.abs(mean_echo - 1)) < 1e-12,
          "--echo distinguishes |mean G|^2 from mean |G|^2")
    # Unequal line counts and a nonzero imaginary part distinguish averaging runs from averaging lines.
    z1, z2 = (os.path.join(work, z) for z in RUNS)
    np.savetxt(os.path.join(z2, "tdnrg_work.bin"), [[0, 0.25], [0.5, 0.75]])
    check(np.array_equal(run(work, ["--work"]), [[-0.5, 0.5], [0, 0.125], [0.5, 0.375]]), "--work weights each run equally")
    subprocess.run([sys.executable, SCRIPT, "--echo", "--out", out, z1, z2, "--times", "0", str(np.pi)],
                   check=True, stdout=subprocess.DEVNULL)
    check(np.allclose(np.loadtxt(out), [[0, 1, 0, 1, 1], [np.pi, 0.125, 0.125, 0.03125, 0.8125]], rtol=0, atol=1e-14),
          "--echo uses exp(-i W t) at explicit times")
    # All three W values round to -1. The second twist's edge lies between the first
    # twist's two lines. Their individual echoes and the coherent average differ.
    gap = 2.**-57
    for z, rows in ((z1, [(0., 2 * gap, 0.5), (0., 0., 0.5)]), (z2, [(gap, 0., 1.)])):
        with open(os.path.join(z, "tdnrg_work.bin"), "w") as f:
            for lo, x, p in rows:
                f.write(f"# W_parts -1 {lo} {x}\n-1 {p}\n")
    times = np.array([np.pi / (2 * gap), np.pi / gap])
    subprocess.run([sys.executable, SCRIPT, "--echo", "--out", out, z1, z2, "--times", *map(str, times)],
                   check=True, stdout=subprocess.DEVNULL)
    _, re, im, coherent, mean_echo = np.loadtxt(out).T
    np.testing.assert_allclose(re + 1j * im, [-0.5j * np.exp(1j * times[0]), 0.], atol=1e-14, rtol=0)
    np.testing.assert_allclose([coherent, mean_echo], [[0.25, 0.], [0.5, 1.]], atol=1e-14, rtol=0)
    check(np.array_equal(run(work, ["--work"])[:, 1], [0.25, 0.5, 0.25]), "--work resolves lines closer than one ulp")
    with open(os.path.join(work, "avg.dat")) as f:
        offsets = [sum(map(float, s.split()[3:])) for s in f if s.startswith("# W_parts")]
    check(offsets == [0., gap, 2 * gap], "--work preserves the split energies")
    # Distinct leading doubles just across a rounding boundary can have nearly identical phases.
    half = np.nextafter(2.**-53, 0.)
    for z, hi, lo in ((z1, 1., half), (z2, np.nextafter(1., 2.), -half)):
        with open(os.path.join(z, "tdnrg_work.bin"), "w") as f:
            f.write(f"# W_parts {hi} {lo} 0\n{hi} 1\n")
    t = 1.5 * 2**55
    subprocess.run([sys.executable, SCRIPT, "--echo", "--out", out, z1, z2, "--times", str(t)],
                   check=True, stdout=subprocess.DEVNULL)
    _, re, im, coherent, _ = np.loadtxt(out)
    np.testing.assert_allclose(re + 1j * im, np.exp(-1j * t) * np.exp(-6j), atol=1e-14, rtol=0)
    check(abs(coherent - 1.) < 1e-14, "--echo retains the rounding residual of the ground-state phase")
    np.savetxt(os.path.join(z2, "tdnrg_work.bin"), [[0, -0.5], [0.5, 1.5]])
    for opts, expected in ((["--work", z2], "nonnegative"), (["--echo", z1, "--times", "inf"], "finite times"),
                           (["--echo", z1, "--alpha", "1"], "undamped")):
        r = subprocess.run([sys.executable, SCRIPT, "--out", out, *opts], capture_output=True, text=True)
        check(r.returncode != 0 and expected in r.stderr, f"reject invalid work data or options: {expected}")

    sys.path.insert(0, os.path.dirname(SCRIPT))
    from tdnrgavg import read_work
    path = os.path.join(z2, "tdnrg_work.bin")
    for comment in ("# W_parts 1 0\n", "# W_parts 1 0 nan\n", "# W_parts 2 0 0\n", "# W_parts 1 0 0\n" * 2):
        with open(path, "w") as f:
            f.write(comment + "1 1\n")
        with np.testing.assert_raises_regex(ValueError, "W_parts"):
            read_work(path, split=True)

    # Spectral functions after a quench.
    from tdnrgavg import hilbert, spec_broadened, spec_lorentzian, spec_weights
    eta = 0.3
    g = np.linspace(-200, 200, 400001)
    w = np.array([-1.0, -0.1, 0.0, 0.05, 0.7, 3.0])
    dev = np.max(np.abs(hilbert(g, eta / np.pi / (g ** 2 + eta ** 2), w) - w / (np.pi * (w ** 2 + eta ** 2))))
    check(dev < 2e-6, f"Hilbert transform of a Lorentzian ({dev:.1e})")
    b = 0.4
    # cells x, Omega, ac, as, bs, bc: a(t) = ac cos + as sin, b(t) = bs sin + bc cos
    cells = np.array([[0.1, 0.0, 0.6, 0.0, 0.0, 0.0], [-0.02, 2e-3, 0.3, 0.05, 0.2, -0.04],
                      [3e-3, 1e-2, 0.1, 0.0, -0.15, 0.0], [1e-18, 0.0, 0.0, 0.0, 0.0, 0.2]])

    def kernel(om, x):
        out = np.zeros_like(om)
        m = np.sign(om) == np.sign(x)
        out[m] = np.exp(-b * b / 4) / (b * np.sqrt(np.pi) * abs(x)) * np.exp(-(np.log(om[m] / x) / b) ** 2)
        return out

    def reference(wv, t):
        """Direct integration: sum a(t) K(wv; x) + (1/pi) b(t) P int K(w'; x)/(wv - w') dw'."""
        x, a, bw = spec_weights(cells, t)
        total = 0.0
        for xi, ai, bi in zip(x, a, bw):
            total += ai * kernel(np.array([wv]), xi)[0]
            if bi == 0:
                continue
            if abs(xi) < 1e-12:  # far from the kernel: P int K/(wv - w') = 1/wv
                total += bi / (np.pi * wv)
                continue
            lo, hi = sorted([xi * np.exp(-8 * b), xi * np.exp(8 * b)])
            om = np.linspace(lo, hi, 2000001)
            k, kw = kernel(om, xi), kernel(np.array([wv]), xi)[0]
            d = wv - om
            with np.errstate(all="ignore"):
                q = np.where(d == 0, 0.0, (k - kw) / d)
            total += bi * (integrate(q, om) + kw * np.log(abs((wv - lo) / (wv - hi)))) / np.pi
        return total

    test = np.array([-0.05, -0.02, 1e-3, 0.01, 0.1, 0.5])
    for t in (0.0, 70.0, np.inf):
        mine = spec_broadened(cells, test, t, b)
        ref = np.array([reference(wv, t) for wv in test])
        dev = np.max(np.abs(mine - ref) / (1 + np.abs(ref)))
        check(dev < 2e-3, f"--spec broadening at t={t:g} against direct integration (max relative deviation {dev:.1e})")
    x, a, bw = spec_weights(cells, 70.0)
    wl = np.array([-0.03, 0.002, 0.2])
    width = 0.1 * np.abs(x)
    width[width == 0] = 0.1 * np.abs(x[x != 0]).min()
    ref = np.array([np.sum((a * width + bw * (wv - x)) / ((wv - x) ** 2 + width ** 2)) / np.pi for wv in wl])
    check(np.max(np.abs(spec_lorentzian(cells, wl, 70.0, 0.1, relative=True) - ref)) < 1e-12, "--spec Lorentzians of width eta|x|")
    for k, half in enumerate((cells[:2], cells[2:])):
        os.makedirs(os.path.join(work, f"spec{k}"), exist_ok=True)
        np.savetxt(os.path.join(work, f"spec{k}", "tdnrg_spec_A_d-A_d.bin"), half, header="x Omega ac as bs bc")
    out = os.path.join(work, "spec.dat")
    subprocess.run([sys.executable, SCRIPT, "--spec", "A_d-A_d", "--times", "0", "70", "inf", "--broaden", str(b),
                    "--wmin", "1e-3", "--wmax", "0.5", "--ppd", "2", "--out", out, os.path.join(work, "spec0"),
                    os.path.join(work, "spec1")], check=True, stdout=subprocess.DEVNULL)
    res = np.loadtxt(out)
    ref = np.array([[reference(wv, t) / 2 for t in (0.0, 70.0, np.inf)] for wv in res[:, 0]])
    dev = np.max(np.abs(res[:, 1:] - ref) / (1 + np.abs(ref)))
    check(dev < 2e-3, f"--spec command line, average of two runs (max relative deviation {dev:.1e})")
    for option in (["--alpha", "1"], ["--spread"]):
        r = subprocess.run([sys.executable, SCRIPT, os.path.join(work, "spec0"), "--spec", "A_d-A_d", "--times", "0", "--broaden", str(b),
                            "--out", out] + option, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        check(r.returncode != 0 and "--spec does not support --alpha and --spread" in r.stderr, f"--spec refuses {option[0]}")
    print("tdnrgavg:", "FAILED" if failures else "OK")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
