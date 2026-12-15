#!/usr/bin/env python3
"""chaincheck: reconstruct the hybridization density from Wilson chains and compare it with the input.

Usage:
  chaincheck.py [--flat | --dos FILE] [options] DATA [DATA ...]

DATA are calculation directories or files, one per twist parameter z, preferably z = 1/Nz, 2/Nz, ..., 1:
  - "data" written by nrginit++ with a Wilson chain ('z' block: onsite energies zeta_n and hoppings xi_n);
  - "data" written with tri=cpp, which holds the star representation ('T' block: energies and amplitudes); the chain
    is then built inside nrg, and this checks the discretization only;
  - "flow.json" written by nrg with dumpflow>0, which records the chain used in the calculation.
A directory stands for its flow.json if present, otherwise for its data file. A chain is diagonalized: the weights
w_k = |<f_0|k>|^2 at the eigenvalues eps_k give the spectral function of the first site f_0, i.e. the hybridization
density normalized to unit weight, rho(w) = Gamma(w) / int Gamma. A star gives eps_k and w_k directly.
The discrete spectra are broadened with the log-Gaussian kernel

  K(w, eps) = theta(w eps) exp(-b^2/4) / (sqrt(pi) b |eps|) exp(-(ln(w/eps)/b)^2),

averaged over the chains, and compared with the input density broadened by the same kernel. Broadening both sides
removes the broadening bias, so the remaining difference measures the discretization (finite Nz), the
tridiagonalization, the chain truncation and, for tabulated input, the tabulation and normalization of the bath.

The comparison window is ratio_min*omega_low <= |w| <= wmax, with omega_low the last hopping of a chain (the lowest
energy of a star).
The exit code is 0 if the largest relative deviation in the window is below --tol, 1 otherwise.
See diagnostics/chain_quality/README.md.
"""
import argparse
import json
import math
import os
import sys

import numpy as np


def data_block(path, lines, letter):
    """Tables of a block of a data file (each: max index, then the values), or None if the block is absent."""
    try:
        i = lines.index(letter) + 1
    except ValueError:
        return None
    tables = []
    while i < len(lines) and lines[i] and not lines[i][0].isalpha():
        nmax = int(lines[i])
        try:
            tables.append(np.array([float(v) for v in lines[i + 1:i + 2 + nmax]]))
        except ValueError:
            raise SystemExit(f"{path}: non-real coefficients are not supported")
        i += nmax + 2
    return tables


def load(path, table):
    """(eps, weights, omega_low, kind, Lambda estimate) of the f_0 spectrum for one z."""
    if os.path.isdir(path):
        path = os.path.join(path, "flow.json") if os.path.exists(os.path.join(path, "flow.json")) else os.path.join(path, "data")
    if path.endswith(".json"):
        chain = json.load(open(path)).get("chain", {})
        if "xi" not in chain:
            raise SystemExit(f"{path}: no Wilson chain recorded (matrix chains are not supported)")
        if any(isinstance(v, list) for t in chain["xi"] + chain.get("zeta", []) for v in t):
            raise SystemExit(f"{path}: complex chain coefficients are not supported")
        xis = [np.array(t, float) for t in chain["xi"]]
        zetas = [np.array(t, float) for t in chain.get("zeta", [[0.0] * (len(t) + 1) for t in chain["xi"]])]
        return from_chain(path, xis, zetas, table)
    with open(path) as f:
        lines = [l.strip() for l in f]
    z = data_block(path, lines, "z")
    if z is not None and len(z) % 2 == 0 and len(z) > 0 and len(z[0]) > 1:
        h = len(z) // 2
        return from_chain(path, z[:h], z[h:], table)
    T = data_block(path, lines, "T")
    if T is not None and len(T) % 4 == 0 and len(T) > 0:
        n = len(T) // 4
        if table >= n:
            raise SystemExit(f"{path}: table {table} requested, {n} present")
        ep, em, up, um = T[table], T[n + table], T[2 * n + table], T[3 * n + table]
        eps = np.concatenate([ep, -em])
        w = np.concatenate([up, um]) ** 2
        if not (np.all(np.isfinite(eps)) and np.all(np.isfinite(w))):
            raise SystemExit(f"{path}: non-finite star coefficients")
        r = np.sort(np.abs(ep[ep > 0]))[::-1]
        Lam = float(np.median(r[5:-1] / r[6:])) if len(r) > 8 else float("nan")
        return eps, w, float(np.min(np.abs(eps[eps != 0]))), "star", Lam
    raise SystemExit(f"{path}: neither a Wilson chain ('z' block) nor a star ('T' block); matrix chains are not supported")


def from_chain(path, xis, zetas, table):
    if table >= len(xis):
        raise SystemExit(f"{path}: table {table} requested, {len(xis)} present")
    xi, zeta = xis[table], zetas[table]
    if not (np.all(np.isfinite(xi)) and np.all(np.isfinite(zeta))):
        raise SystemExit(f"{path}: non-finite chain coefficients")
    L = min(len(zeta), len(xi) + 1)
    if L < 3:
        raise SystemExit(f"{path}: chain with {L} sites is too short")
    hop = xi[:L - 1]
    if np.any(hop <= 0):
        bad = int(np.argmax(hop <= 0))
        print(f"{path}: WARNING: hopping xi[{bad}]={hop[bad]:.3e} is not positive (loss of precision in the "
              "tridiagonalization?)")
    eps, w = star(xi, zeta)
    return eps, w, abs(hop[-1]), "chain", float((hop[-1] / hop[-2]) ** -2)


def star(xi, zeta):
    """Eigenvalues and first-site weights of the chain with onsite energies zeta[0..L-1] and hoppings xi[0..L-2]."""
    L = min(len(zeta), len(xi) + 1)
    H = np.diag(zeta[:L]) + np.diag(xi[:L - 1], 1) + np.diag(xi[:L - 1], -1)
    e, v = np.linalg.eigh(H)
    return e, v[0, :] ** 2


def kernel(w, eps, b):
    """Log-Gaussian kernel K(w, eps) for arrays w (rows) and eps (columns); zero for opposite signs."""
    w = np.asarray(w)[:, None]
    eps = np.asarray(eps)[None, :]
    same = w * eps > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.where(same, np.log(np.abs(w) / np.abs(eps)), 0.0)
        K = np.exp(-b * b / 4) / (math.sqrt(math.pi) * b * np.abs(eps)) * np.exp(-(x / b) ** 2)
    return np.where(same, K, 0.0)


def broaden_discrete(w, eps, weights, b):
    keep = np.abs(eps) > 0
    return kernel(w, eps[keep], b) @ weights[keep]


def broaden_continuous(w, rho, b, emin, emax, elow, points_per_decade=200):
    """Broadened continuous density rho(e) on the support [emin, emax], by quadrature on a logarithmic grid per sign
    reaching down to |e| = elow (the kernel of width b in ln|e| makes lower energies irrelevant in the window)."""
    out = np.zeros(len(w))
    for sign, lo, hi in ((1, max(emin, 0), emax), (-1, max(-emax, 0), -emin)):
        if hi <= 0:
            continue
        lo = max(lo, elow)
        if lo >= hi:
            continue
        points = max(400, int(points_per_decade * math.log10(hi / lo)))
        u = np.linspace(math.log(lo), math.log(hi), points)
        e = sign * np.exp(u)
        f = rho(e) * np.exp(u)  # de = e du
        quad = np.full(points, u[1] - u[0])
        quad[[0, -1]] *= 0.5
        out += kernel(w, e, b) @ (f * quad)
    return out


def reference_density(args):
    """Normalized input density rho(e), its support, and its integral before normalization."""
    if args.flat:
        D = args.bandrescale
        return (lambda e: np.where(np.abs(e) <= D, 1 / (2 * D), 0.0)), -D, D, 2 * D
    t = np.loadtxt(args.dos, comments="#")
    t = t[np.argsort(t[:, 0])]
    e, g = t[:, 0], t[:, 1]
    if np.any(g < 0):
        raise SystemExit(f"{args.dos}: negative density")
    norm = np.trapezoid(g, e) if hasattr(np, "trapezoid") else np.trapz(g, e)
    return (lambda x: np.interp(x, e, g, left=0.0, right=0.0) / norm), e[0], e[-1], norm


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter)
    ref = ap.add_mutually_exclusive_group(required=True)
    ref.add_argument("--flat", action="store_true", help="flat band of half width --bandrescale")
    ref.add_argument("--dos", metavar="FILE", help="tabulated density (two columns: energy, Gamma), e.g. Delta.dat")
    ap.add_argument("--bandrescale", type=float, default=1.0, help="half bandwidth of the flat band (default 1)")
    ap.add_argument("--table", type=int, default=0, help="chain table: channel, then spin block (default 0)")
    ap.add_argument("--b", type=float, default=None, help="log-Gaussian width (default: max(0.15, 1.2 ln(Lambda)/Nz))")
    ap.add_argument("--Lambda", type=float, default=None, help="Lambda for the default b (default: from the chain)")
    ap.add_argument("--wmax", type=float, default=None, help="upper end of the window (default: half the band edge)")
    ap.add_argument("--ratio-min", type=float, default=30.0, help="lower end of the window in units of the last hopping")
    ap.add_argument("--tol", type=float, default=0.05, help="tolerated relative deviation (default 0.05)")
    ap.add_argument("--points", type=int, default=400, help="number of output energies per sign")
    ap.add_argument("--out", default="chaincheck.dat", help="output table (default chaincheck.dat)")
    ap.add_argument("--plot", metavar="PNG", help="also plot the comparison")
    ap.add_argument("data", nargs="+", help="data files or directories, one per z")
    args = ap.parse_args(argv)

    spectra, low, lambdas, kinds = [], [], [], set()
    for d in args.data:
        eps, wt, lo, kind, Lam = load(d, args.table)
        spectra.append((eps, wt))
        low.append(lo)
        lambdas.append(Lam)
        kinds.add(kind)
    Nz = len(spectra)
    Lambda = args.Lambda or float(np.nanmedian(lambdas))
    b = args.b if args.b is not None else max(0.15, 1.2 * math.log(Lambda) / Nz)
    rho, emin, emax, norm = reference_density(args)
    edge = max(abs(emin), abs(emax))
    wmax = args.wmax if args.wmax is not None else 0.5 * edge
    wmin = args.ratio_min * max(low)
    if wmin >= wmax:
        raise SystemExit(f"empty window: {wmin:.3e} >= {wmax:.3e} (chains too short?)")

    pos = np.geomspace(wmin, wmax, args.points)
    w = np.concatenate([-pos[::-1], pos])
    chain = sum(broaden_discrete(w, e, wt, b) for e, wt in spectra) / Nz
    reference = broaden_continuous(w, rho, b, emin, emax, wmin * math.exp(-8 * b))
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(reference > 0, chain / reference - 1, np.nan)
    sel = np.isfinite(rel) & (reference > 1e-3 * reference.max())
    if not sel.any():
        raise SystemExit("the input density vanishes in the window")
    imax = int(np.nanargmax(np.where(sel, np.abs(rel), np.nan)))
    worst = abs(rel[imax])

    with open(args.out, "w") as F:
        F.write(f"# chaincheck ({'/'.join(sorted(kinds))}): Nz={Nz} table={args.table} b={b:.6g} Lambda={Lambda:.6g} window={wmin:.6e}..{wmax:.6e}\n")
        F.write(f"# reference: {'flat band, half width ' + str(args.bandrescale) if args.flat else args.dos} "
                f"(integral {norm:.10g} before normalization)\n")
        F.write("# omega rho_chain rho_input rel_dev\n")
        for x, c, r, d in zip(w, chain, reference, rel):
            F.write(f"{x:.10e} {c:.10e} {r:.10e} {d:.6e}\n")
    print(f"chaincheck ({'/'.join(sorted(kinds))}): Nz={Nz}, b={b:.3g}, Lambda={Lambda:.4g}, window {wmin:.3e} <= |omega| <= {wmax:.3e}")
    print(f"  weight of the input density: {norm:.6g}")
    print(f"  largest relative deviation {worst:.3e} at omega={w[imax]:.4e} "
          f"({'within' if worst <= args.tol else 'EXCEEDS'} tol={args.tol:g}); table in {args.out}")

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.4, 5.2), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
        for s, ls in ((1, "-"), (-1, "--")):
            m = np.sign(w) == s
            lab = "ω>0" if s > 0 else "ω<0"
            a1.plot(np.abs(w[m]), reference[m], color="#666666", lw=2, ls=ls, label=f"input, {lab}")
            a1.plot(np.abs(w[m]), chain[m], color="#257de0", lw=1.2, ls=ls, label=f"chains, {lab}")
            a2.plot(np.abs(w[m]), rel[m], color="#257de0", lw=1.2, ls=ls)
        a1.set_xscale("log")
        a1.set_ylabel("broadened ρ(ω)")
        a1.legend(frameon=False, fontsize=8)
        a1.set_title(f"Nz={Nz}, b={b:.2g}", fontsize=9)
        a2.axhspan(-args.tol, args.tol, color="#00b894", alpha=0.15, lw=0)
        a2.set_ylabel("relative deviation")
        a2.set_xlabel("|ω|")
        fig.tight_layout()
        fig.savefig(args.plot, dpi=150)
    return 0 if worst <= args.tol else 1


if __name__ == "__main__":
    sys.exit(main())
