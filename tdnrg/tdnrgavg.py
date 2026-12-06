#!/usr/bin/env python3
"""Average TDNRG results over z and evaluate O(t), optionally with log-Gaussian smoothing.

Usage:
  tdnrgavg.py [options] DIR1 [DIR2 ...]

Each DIR is the directory of a tdnrg=final run (one twist z) containing tdnrg_<op>.bin. The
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
Needs only NumPy.
"""

import argparse
import os
import sys

import numpy as np


def read_bins(path):
    """|omega|, cosine weights, the energy scale omega_m of the shell of each row (None for files without it), and
    the sine weights (None for files without them, i.e. from real calculations of older solver versions).

    abs() also accepts bins with a slightly negative mean frequency, written by solver versions that weighted the
    mean by the signed weights; those files have no sine weights, and cos is even."""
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


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("dirs", nargs="+", help="tdnrg=final run directories, one per z")
    p.add_argument("--op", default="n_d", help="operator name (tdnrg_<op>.bin); default n_d")
    p.add_argument("--tmin", type=float, default=0.1)
    p.add_argument("--tmax", type=float, default=1e5)
    p.add_argument("--ppd", type=int, default=20, help="times per decade")
    p.add_argument("--broaden", type=float, default=0.0, help="log-Gaussian width b (0: none)")
    p.add_argument("--alpha", type=float, default=0.0, help="damping exp(-alpha omega_m t) of shell m (0: none)")
    p.add_argument("--spread", action="store_true", help="add the standard deviation over the runs")
    p.add_argument("--out", default=None, help="output file (default: tdnrg_<op>-avg.dat)")
    args = p.parse_args(argv)
    if args.tmin <= 0 or args.tmax <= args.tmin or args.ppd < 1 or args.broaden < 0 or args.alpha < 0:
        p.error("need 0 < tmin < tmax, ppd >= 1, broaden >= 0, alpha >= 0")
    n = int(np.ceil(np.log10(args.tmax / args.tmin) * args.ppd)) + 1
    times = np.concatenate(([0.0], np.logspace(np.log10(args.tmin), np.log10(args.tmax), n)))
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
