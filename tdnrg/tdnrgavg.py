#!/usr/bin/env python3
"""Average TDNRG results over z and evaluate O(t), optionally with log-Gaussian smoothing.

Usage:
  tdnrgavg.py [options] DIR1 [DIR2 ...]

Each DIR is the directory of a tdnrg=final or tdnrg=local run (one twist z) containing tdnrg_<op>.bin. The
z-averaged result is

  O(t) = (1/N_z) sum_z sum_bins [W cos(omega t) + V sin(omega t)],

evaluated from the binned weights of all runs. With --broaden b, each frequency is replaced by
the normalized log-Gaussian distribution

  P(omega'; omega) = exp(-b^2/4) / (b sqrt(pi) omega) exp(-[ln(omega'/omega)/b]^2),

as for NRG spectral functions, so that O(t) = sum W integral P(omega') cos(omega' t) d omega' (and likewise
for the sine weights V, which are nonzero only in complex calculations).
The weights are unchanged, so O(0) is preserved. The smoothing damps the oscillation of a
frequency omega for t >~ 1/(b omega): it removes the discrete, log-periodic structure of the
Wilson chains at long times, at the price of a systematic error of order b in the time scales.

With --alpha a, the oscillating terms of shell m are in addition damped by exp(-a omega_m t), with omega_m the
energy scale of the shell [Anders and Schiller, PRB 74, 245113 (2006), Eq. (42)]; the solver parameter
tdnrg_alpha applies the same damping to tdnrg_<op>.dat. The damping imitates the continuum of the bath, but it
also damps physical oscillations: it should be used only where they are absent.

Output: columns t, O(t); with --spread also the standard deviation of O(t) over the runs.
With --work, combine the signed work lines of tdnrg_work.bin, dividing their probabilities by N_z.
With --echo, evaluate G(t) = sum p exp(-i W t) from these files. Report both |mean G|^2 and mean |G|^2.
Needs only NumPy.
"""

import argparse
import math
import os
import sys

import numpy as np


def read_bins(path):
    """|omega|, cosine weights, the energy scale omega_m of the shell of each row (None for files without it), and
    the sine weights (None for files without them, i.e. from real calculations of older solver versions).

    abs() also accepts bins with a slightly negative mean frequency, written by solver versions that weighted the
    mean by the signed weights; those files have no sine weights, and cos is even."""
    if os.path.basename(path) == "tdnrg_work.bin":
        with open(path) as f:
            if f.readline().startswith("# TDNRG work "):
                raise ValueError(f"{path} contains signed work lines: use --work or --echo")
    data = np.loadtxt(path, comments="#", ndmin=2)
    scale = data[:, 2] if data.shape[1] > 2 else None
    sine = data[:, 3] if data.shape[1] > 3 else None
    return np.abs(data[:, 0]), data[:, 1], scale, sine


def cutoff(b):
    """omega*t beyond which the smoothed cosine, integral P(omega') cos(omega' t), is below ~1e-8."""
    return max(40.0 / b, 100.0)


def taper_start(b):
    """omega'*t (broadened frequency) where the taper starts: the kernel of a frequency omega extends to
    about omega e^{4b}, so the kernels of all frequencies with omega t < cutoff(b) are untouched."""
    return cutoff(b) * np.exp(4 * b)


def broaden(omega, weight, b):
    """Spread the weights over a fine logarithmic grid with the normalized log-Gaussian kernel.

    The grid spacing in ln(omega) keeps the phase step below 0.3 rad up to omega'*t = 2 taper_start(b), so
    that the cosine sum over the grid does not alias. Each weight is first distributed to the two neighboring
    grid points (linear in ln omega, which keeps its mean ln omega), then the histogram is convolved with the
    discrete kernel, normalized to one, by FFT: sum(weight) is conserved up to rounding."""
    delta = min(b / 20, 0.3 / (2 * taper_start(b)))  # phase step omega' t delta below 0.3 rad where the taper is open
    lo, hi = np.log(omega.min()) - 7 * b, np.log(omega.max()) + 7 * b
    n = int(np.ceil((hi - lo) / delta)) + 2
    pos = (np.log(omega) - lo) / delta
    i0 = np.floor(pos).astype(np.int64)
    f = pos - i0
    hist = np.bincount(i0, weight * (1 - f), n) + np.bincount(i0 + 1, weight * f, n)
    half = int(np.ceil(7 * b / delta))
    x = delta * np.arange(-half, half + 1)
    kernel = np.exp(-(x / b) ** 2 + x)
    kernel /= kernel.sum()
    size = 1 << int(np.ceil(np.log2(n + 2 * half + 1)))
    out = np.fft.irfft(np.fft.rfft(hist, size) * np.fft.rfft(kernel, size), size)[half:half + n]
    grid = lo + delta * np.arange(n)
    return np.exp(grid), out


def evaluate(omega, weight, times, b=0.0, scale=None, alpha=0.0, sine=None):
    """O(t) = sum [weight cos(omega t) + sine sin(omega t)] exp(-alpha omega_m t); with b > 0 the weights are first
    log-Gaussian broadened.

    The damping exp(-alpha omega_m t) of the terms of shell m [Anders and Schiller, PRB 74, 245113 (2006),
    Eq. (42)] needs the shell scales omega_m (scale); the static part is not damped. The rows of each shell are
    broadened separately, so that the damping applies to the broadened weights of that shell.

    For the broadened weights, grid frequencies with omega' t > taper_start(b) are switched off
    smoothly (a cosine taper in ln(omega' t) up to twice that). Only kernels of frequencies with
    omega t > cutoff(b), where the smoothed cosine is negligible, are affected, while the finite
    grid would alias there. A smooth taper, unlike a sharp cut, leaves no oscillatory residual."""
    if alpha > 0:
        if scale is None:
            raise ValueError("damping needs the shell scales: tdnrg_<op>.bin from a solver that writes three columns")
        times = np.asarray(times, dtype=float)
        static = omega == 0
        out = np.full(len(times), weight[static].sum())
        for value in np.unique(scale[~static]):
            group = (~static) & (scale == value)
            out += np.exp(-alpha * value * times) * evaluate(omega[group], weight[group], times, b,
                                                             sine=None if sine is None else sine[group])
        return out
    static = omega == 0
    out = np.full(len(times), weight[static].sum())
    out += oscillating(omega[~static], weight[~static], times, b, np.cos)
    if sine is not None and np.any(sine[~static] != 0):
        out += oscillating(omega[~static], sine[~static], times, b, np.sin)
    return out


def oscillating(om, w, times, b, f):
    """sum w f(omega t) for f = cos or sin, with the broadening and taper of evaluate()."""
    out = np.zeros(len(times))
    if len(om) == 0:
        return out
    ymax = np.inf
    if b > 0:
        om, w = broaden(om, w, b)
        ymax = taper_start(b)
    for k, t in enumerate(times):
        y = om * t
        if np.isinf(ymax):
            out[k] += np.dot(w, f(y))
            continue
        taper = np.ones_like(y)
        mid = (y > ymax) & (y < 2 * ymax)
        taper[mid] = 0.5 * (1 + np.cos(np.pi * np.log(y[mid] / ymax) / np.log(2)))
        taper[y >= 2 * ymax] = 0.0
        out[k] += np.dot(w * taper, f(y))
    return out


# Spectral functions after the quench (tdnrg_spec, docs/docs/tdnrg.md). The solver writes cells (x, |Omega|, ac, as, bs,
# bc) of A(omega, t) = sum [a(t) delta(omega - x) + b(t) P/(pi (omega - x))] with a(t) = ac cos(Omega t) + as sin(Omega t)
# and b(t) = bs sin(Omega t) + bc cos(Omega t).

def read_spec(path):
    """Cells of tdnrg_spec_<name>.bin as an array with columns x, Omega, ac, as, bs, bc."""
    return np.loadtxt(path, comments="#", ndmin=2)


def equilibrium_cells(path):
    """Cells (Omega = 0) from the binned equilibrium spectrum spec_<algo>_dens_<name>.bin of nrg (savebins=true, real
    binary pairs energy, weight), for broadening with the same functions as A(omega, t)."""
    raw = np.fromfile(path).reshape(-1, 2)
    raw = raw[raw[:, 1] != 0]
    out = np.zeros((len(raw), 6))
    out[:, 0], out[:, 2] = raw[:, 0], raw[:, 1]
    return out


def spec_weights(cells, t):
    """x, a(t), b(t) of the cells at time t; t = inf keeps the cells with Omega = 0 (the long-time limit)."""
    x, om, ac, as_, bs, bc = cells.T
    if np.isinf(t):
        static = om == 0
        return x[static], ac[static], bc[static]
    c, s = np.cos(om * t), np.sin(om * t)
    return x, ac * c + as_ * s, bs * s + bc * c


def spec_lorentzian(cells, omega, t, eta, relative=False):
    """A(omega, t) with every pole broadened by a Lorentzian of width eta: -Im G(omega + i eta, t)/pi.

    With relative=True the width of the pole at x is eta |x| (Nghiem and Costi, PRB 101, 075118 (2020), Sec. IV B,
    with eta = eta_0 = 1/N_z); poles at x = 0 then get the width eta times the smallest nonzero |x|."""
    x, a, b = spec_weights(cells, t)
    if relative:
        width = eta * np.abs(x)
        width[width == 0] = eta * np.abs(x[x != 0]).min()
    else:
        width = np.full(len(x), float(eta))
    out = np.empty(len(omega))
    for i, w in enumerate(np.asarray(omega, dtype=float)):
        d = w - x
        out[i] = np.sum((a * width + b * d) / (d ** 2 + width ** 2)) / np.pi
    return out


def log_gaussian_density(x, w, b, omega0=None):
    """Fine grid and density of the weights w at x, each spread with the normalized log-Gaussian kernel of width b
    (Gaussian of width omega0 for x = 0). Returns (grid, density), the grid sorted over both signs.

    The weights are distributed on a grid uniform in ln|omega| (spacing b/20) for each sign and convolved with the
    discrete kernel (as broaden()); the density is the grid weight over omega delta. The two signs meet at +-omega_lo,
    7b below the smallest |x|; weight at x = 0 is added as a Gaussian on that inner region."""
    x, w = np.asarray(x, float), np.asarray(w, float)
    zero = x == 0
    nz = ~zero
    delta = b / 20
    lo = np.log(np.abs(x[nz]).min()) - 7 * b
    hi = np.log(np.abs(x[nz]).max()) + 7 * b
    n = int(np.ceil((hi - lo) / delta)) + 2
    half = int(np.ceil(7 * b / delta))
    k = delta * np.arange(-half, half + 1)
    kernel = np.exp(-(k / b) ** 2 + k)
    kernel /= kernel.sum()
    size = 1 << int(np.ceil(np.log2(n + 2 * half + 1)))
    grid = np.exp(lo + delta * np.arange(n))
    parts = []
    for sign in (-1.0, 1.0):
        sel = nz & (np.sign(x) == sign)
        pos = (np.log(np.abs(x[sel])) - lo) / delta
        i0 = np.floor(pos).astype(np.int64)
        f = pos - i0
        hist = np.bincount(i0, w[sel] * (1 - f), n) + np.bincount(i0 + 1, w[sel] * f, n)
        out = np.fft.irfft(np.fft.rfft(hist, size) * np.fft.rfft(kernel, size), size)[half:half + n]
        parts.append(out / (grid * delta))
    omega = np.concatenate((-grid[::-1], grid))
    density = np.concatenate((parts[0][::-1], parts[1]))
    if np.any(zero):
        width = omega0 or grid[0]
        inner = np.linspace(-grid[0], grid[0], 41)[1:-1]
        omega = np.concatenate((-grid[::-1], inner, grid))
        density = np.concatenate((parts[0][::-1], np.zeros(len(inner)), parts[1]))
        density += w[zero].sum() * np.exp(-(omega / width) ** 2) / (width * np.sqrt(np.pi))
    return omega, density


def hilbert(grid, f, omega):
    """(1/pi) P integral f(omega')/(omega - omega') d omega' for f piecewise linear on the sorted grid and zero outside.

    Exact for the piecewise-linear f. The segment [omega_k, omega_{k+1}] (slope s_k, length Delta_k) contributes
        f_k L_k + s_k (omega - omega_k) (L_k - r_k),   r_k = Delta_k/(omega - omega_k),   L_k = ln|(omega - omega_k)/(omega - omega_{k+1})|,
    which equals f_lin(omega) L_k - s_k Delta_k. L_k = -ln(1 - r_k) is evaluated with log1p for |r_k| < 1/2, and for
    |r_k| < 1e-3, L_k - r_k = r_k^2/2 + r_k^3/3 + r_k^4/4 is summed as a series: the direct form f_lin(omega) L_k - s_k Delta_k cancels catastrophically on logarithmic grids that reach
    |omega| ~ 1e-20, where the slopes are huge. An omega on a grid node is moved by a relative 1e-13 (H is continuous)."""
    grid = np.asarray(grid, float)
    f = np.asarray(f, float)
    left, right = grid[:-1], grid[1:]
    delta = right - left
    slope = np.diff(f) / delta
    out = np.empty(len(omega))
    for i, w in enumerate(np.asarray(omega, float)):
        if np.any(grid == w):
            w = w + 1e-13 * max(abs(w), np.min(np.abs(delta)))
        d0 = w - left
        r = delta / d0
        L = np.log(np.abs(d0 / (w - right)))
        moderate = np.abs(r) < 0.5
        L[moderate] = -np.log1p(-r[moderate])  # L = -ln(1 - r), accurate also for |r| << 1
        g = L - r
        small = np.abs(r) < 1e-3
        rs = r[small]
        g[small] = rs * rs * (0.5 + rs * (1 / 3 + rs * 0.25))
        out[i] = np.sum(f[:-1] * L + slope * d0 * g) / np.pi
    return out


def spec_broadened(cells, omega, t, b, omega0=None):
    """A(omega, t) with log-Gaussian broadening b: the delta part broadened, plus the Hilbert transform of the broadened
    principal-value weights (the same kernel, so that the broadened G(omega, t) stays analytic)."""
    x, a, bw = spec_weights(cells, t)
    keep = (a != 0) | (bw != 0)
    x, a, bw = x[keep], a[keep], bw[keep]
    grid, da = log_gaussian_density(x, a, b, omega0)
    out = np.interp(omega, grid, da)
    if np.any(bw != 0):
        grid, db = log_gaussian_density(x, bw, b, omega0)
        out = out + hilbert(grid, db, omega)
    return out


def spec_main(args, times):
    omega = np.logspace(np.log10(args.wmin), np.log10(args.wmax), int(np.ceil(np.log10(args.wmax / args.wmin) * args.ppd)) + 1)
    omega = np.concatenate((-omega[::-1], omega))
    cells = []
    for d in args.dirs:
        path = os.path.join(d, f"tdnrg_spec_{args.spec}.bin")
        if not os.path.isfile(path):
            sys.exit(f"tdnrgavg: missing {path}")
        c = read_spec(path)
        c[:, 2:] /= len(args.dirs)
        cells.append(c)
    cells = np.concatenate(cells)
    out = args.out or f"tdnrg_spec_{args.spec}-avg.dat"
    with open(out, "w") as f:
        f.write(f"# TDNRG spectral function after the quench, z-average of {len(args.dirs)} runs, {args.spec}, "
                + ("Lorentzian of width eta|x|, eta" if args.lorentz else "log-Gaussian broadening b") + f"={args.broaden:g}\n")
        f.write("# integral A(omega,t) d omega: " + " ".join(f"t={t:g}:{spec_weights(cells, t)[1].sum():.12g}" for t in times) + "\n")
        f.write("# omega " + " ".join(f"A(t={t:g})" for t in times) + "\n")
        if args.lorentz:
            columns = [spec_lorentzian(cells, omega, t, args.broaden, relative=True) for t in times]
        else:
            columns = [spec_broadened(cells, omega, t, args.broaden) for t in times]
        for i, w in enumerate(omega):
            f.write(f"{w:.10e} " + " ".join(f"{col[i]:.10e}" for col in columns) + "\n")
    print(f"tdnrgavg: {len(args.dirs)} runs, {len(times)} times, written {out}")
    return 0


def read_work(path, *, split=False):
    """Signed work and probability mass. With split=True also return (origin, residual, distance) for each phase."""
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != 2 or not np.isfinite(data).all() or np.any(data[:, 1] < 0) or abs(data[:, 1].sum() - 1) > 1e-8:
        raise ValueError(f"{path}: expected finite W and nonnegative probabilities summing to one")
    if not split:
        return data.T
    work, p = data.T
    # A W_parts comment gives the full precision of the following line near Delta E0.
    # Lines near zero and older two-column files use W directly.
    parts = np.zeros((len(work), 3))
    parts[:, 2] = work
    row = 0
    pending = False
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith("# W_parts"):
                fields = line.split()
                if pending or row >= len(work) or len(fields) != 5:
                    raise ValueError(f"{path}: malformed W_parts comment")
                parts[row] = list(map(float, fields[2:]))
                if not np.isfinite(parts[row]).all() or abs(math.fsum(parts[row]) - work[row]) > math.ulp(work[row]):
                    raise ValueError(f"{path}: W_parts disagrees with work at row {row + 1}")
                pending = True
            elif line and not line.startswith("#"):
                row += 1
                pending = False
    return work, p, parts


def _origin_phase(hi, lo, times):
    """Keep the product rounding error too: for large t it can be many radians."""
    if hi == lo == 0:
        return 1.
    angle = hi * times
    if hasattr(math, "fma"):
        error = [math.fma(hi, t, -a) for t, a in zip(times, angle)]
    else:  # Python < 3.13: only one product per origin and time needs the exact residual.
        from fractions import Fraction
        energy = Fraction(float(hi))
        error = [float(energy * Fraction(float(t)) - Fraction(float(a))) for t, a in zip(times, angle)]
    return np.exp(-1j * angle) * np.exp(-1j * (lo * times + error))


def loschmidt(work, probability, times, parts=None):
    """Thermal Loschmidt amplitude, with hbar = 1. Keep the phase of each energy origin when averaging twists."""
    if parts is None:
        return np.array([np.sum(probability * np.exp(-1j * t * work)) for t in times])
    times = np.asarray(times, dtype=float)
    result = np.zeros(len(times), dtype=complex)
    for hi, lo in np.unique(parts[:, :2], axis=0):
        mask = (parts[:, 0] == hi) & (parts[:, 1] == lo)
        phase = _origin_phase(hi, lo, times)
        result += phase * loschmidt(parts[mask, 2], probability[mask], times)
    return result


def work_main(args, times):
    runs = []
    for d in args.dirs:
        path = os.path.join(d, "tdnrg_work.bin")
        if not os.path.isfile(path):
            sys.exit(f"tdnrgavg: missing {path}")
        try:
            runs.append(read_work(path, split=True))
        except ValueError as exc:
            sys.exit(f"tdnrgavg: {exc}")
    if args.work:
        out = args.out or "tdnrg_work-avg.dat"
        work, p, parts = (np.concatenate(column) for column in zip(*runs))
        # Two distinct distances from the edge can round to the same signed work.
        residual = [math.fsum((*terms, -w)) for terms, w in zip(parts, work)]
        order = np.lexsort((parts[:, 2], residual, work))
        with open(out, "w") as f:
            f.write(f"# TDNRG z-average of {len(runs)} runs\n# W probability\n")
            for i in order:
                hi, lo, x = parts[i]
                if hi or lo:
                    f.write(f"# W_parts {hi:.16e} {lo:.16e} {x:.16e}\n")
                f.write(f"{work[i]:.16e} {p[i] / len(runs):.16e}\n")
    else:
        out = args.out or "tdnrg_echo-avg.dat"
        amplitudes = np.array([loschmidt(w, p, times, parts) for w, p, parts in runs])
        G = amplitudes.mean(axis=0)
        data = np.column_stack((times, G.real, G.imag, np.abs(G)**2, (np.abs(amplitudes)**2).mean(axis=0)))
        columns = "t Re_mean_G Im_mean_G |mean_G|^2 mean_L"
        np.savetxt(out, data, fmt="%.16e", header=f"TDNRG z-average of {len(runs)} runs\n{columns}")
    print(f"tdnrgavg: {len(runs)} runs, written {out}")
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dirs", nargs="+", help="tdnrg=final or tdnrg=local run directories, one per z")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--op", default="n_d", help="operator name (tdnrg_<op>.bin); default n_d")
    mode.add_argument("--spec", default=None, help="spectral function tdnrg_spec_<name>.bin instead of O(t)")
    mode.add_argument("--work", action="store_true", help="average the signed work distributions")
    mode.add_argument("--echo", action="store_true", help="Loschmidt amplitude and echo from the work distributions")
    p.add_argument("--tmin", type=float, default=0.1)
    p.add_argument("--tmax", type=float, default=1e5)
    p.add_argument("--ppd", type=int, default=20, help="times per decade")
    p.add_argument("--broaden", type=float, default=0.0, help="log-Gaussian width b (0: none)")
    p.add_argument("--alpha", type=float, default=0.0, help="damping exp(-alpha omega_m t) of shell m (0: none)")
    p.add_argument("--spread", action="store_true", help="add the standard deviation over the runs")
    p.add_argument("--out", default=None, help="output file (default: tdnrg_<op>, tdnrg_spec_<name>, tdnrg_work or tdnrg_echo with -avg.dat)")
    p.add_argument("--times", type=float, nargs="+", default=None, help="times for --echo or --spec (inf: long-time limit for --spec)")
    p.add_argument("--lorentz", action="store_true", help="--spec: Lorentzians of width broaden*|x| instead of log-Gaussians")
    p.add_argument("--wmin", type=float, default=1e-8, help="smallest |omega| of the spectral function")
    p.add_argument("--wmax", type=float, default=2.0, help="largest |omega| of the spectral function")
    args = p.parse_args(argv)
    if args.spec:
        if not args.times or args.broaden <= 0 or not 0 < args.wmin < args.wmax:
            p.error("--spec needs --times, --broaden > 0 and 0 < wmin < wmax")
        if args.alpha or args.spread:
            p.error("--spec does not support --alpha and --spread")
        return spec_main(args, args.times)
    if args.work or args.echo:
        if args.broaden or args.alpha or args.spread or args.lorentz:
            p.error("--work and --echo use undamped probabilities and do not support --broaden, --alpha, --spread or --lorentz")
        if args.work:
            if args.times:
                p.error("--times needs --echo or --spec")
            return work_main(args, None)
        if args.times:
            if not np.all(np.isfinite(args.times)):
                p.error("--echo needs finite times")
            return work_main(args, args.times)
    if args.tmin <= 0 or args.tmax <= args.tmin or args.ppd < 1 or args.broaden < 0 or args.alpha < 0:
        p.error("need 0 < tmin < tmax, ppd >= 1, broaden >= 0, alpha >= 0")
    n = int(np.ceil(np.log10(args.tmax / args.tmin) * args.ppd)) + 1
    times = np.concatenate(([0.0], np.logspace(np.log10(args.tmin), np.log10(args.tmax), n)))
    if args.echo:
        return work_main(args, times)
    curves = []
    for d in args.dirs:
        path = os.path.join(d, f"tdnrg_{args.op}.bin")
        if not os.path.isfile(path):
            sys.exit(f"tdnrgavg: missing {path}")
        omega, weight, scale, sine = read_bins(path)
        curves.append(evaluate(omega, weight, times, args.broaden, scale, args.alpha, sine))
    curves = np.array(curves)
    avg = curves.mean(axis=0)
    out = args.out or f"tdnrg_{args.op}-avg.dat"
    with open(out, "w") as f:
        f.write(f"# TDNRG z-average of {len(args.dirs)} runs, op={args.op}, broaden={args.broaden:g}, alpha={args.alpha:g}\n")
        f.write("# t O(t)" + (" std_over_runs" if args.spread else "") + "\n")
        for k, t in enumerate(times):
            f.write(f"{t:.10e} {avg[k]:.16e}" + (f" {curves[:, k].std():.6e}" if args.spread else "") + "\n")
    print(f"tdnrgavg: {len(args.dirs)} runs, O(0)={avg[0]:.12g}, written {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
