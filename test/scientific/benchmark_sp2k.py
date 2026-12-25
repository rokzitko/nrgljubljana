#!/usr/bin/env python3
"""Compare overscreened SP2KSU2 impurity entropies with boundary CFT."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import math
import os
from pathlib import Path
import re
import time

import numpy as np

from validate_spin1_kondo import bath_correction, run_command, shell_scale, wilson_hopping


# k: (Lambda, keepenergy). Each calculation adds all k channels at once.
SETTINGS = {2: (4, 8), 3: (4, 8), 4: (5, 7), 5: (7, 6.5), 6: (8, 6.5)}
SITES = 64
BETA = 1.25
KEEP = 2000
WINDOW = 8


def grids(k):
    if k == 1:  # Free and fully screened scattering controls.
        return {"main": (4, 8), **{f"cut{e}": (4, e) for e in (10, 12, 16, 20, 24, 28)}}
    lam, cutoff = SETTINGS[k]
    return {"main": (lam, cutoff), "cut": (lam, cutoff-1), "mesh": (lam+1, cutoff)}


def grid_settings(k, grid):
    if grid == "high":
        lam, cutoff = SETTINGS[k]
        return lam, cutoff+1
    return grids(k)[grid]


def parameters(k, m, grid, *, nmax=SITES-1, extra="", symtype="SP2KSU2", jz=0.4, jperp=0.4, fixeps="1e-10", safeguard="1e-8"):
    """Input for given couplings J_0 of the discretized Hamiltonian, where J_0 = A_Lambda J for discretization=Y."""
    lam, cutoff = grid_settings(k, grid)
    return f"""[param]
symtype={symtype}
band=flat
bandrescale=1
Lambda={lam}
z=1
discretization=Y
Nmax={nmax}
calc0=true
betabar={BETA}
keep={KEEP}
keepenergy={cutoff}
fixeps={fixeps}
safeguard={safeguard}
width_td=26
prec_td=17
diag={'dsyevd' if m else 'dsyev'}
diag_mode=serial
dumpgroups=false
{extra}
[extra]
channels={k}
spin={m}/2
jz={jz/bath_correction(lam)}
jperp={jperp/bath_correction(lam)}
"""


def solve(args, case, *, nmax=SITES-1, extra="", bath_only=False):
    k, m, grid = case
    directory = args.work_root / f"k{k}-{grid}" / ("bath" if bath_only else f"2S{m}")
    param = parameters(k, m, grid, nmax=nmax, extra=extra)
    if not args.analyze:
        start = time.monotonic()
        directory.mkdir(parents=True)
        (directory / "param").write_text(param)
        init = [args.build / "tools/instantiate", "--sp2k-kondo"]
        run_command([*init, "--bath-only"] if bath_only else init, directory, "init.log")
        run_command([args.build / "c++/nrg"], directory, "run.log")
        print(f"k={k} 2S={m} {grid}: {time.monotonic()-start:.1f} s", flush=True)
    if (directory / "param").read_text() != param or not (directory / "DONE").is_file():
        raise ValueError(f"{directory}: wrong inputs or incomplete run")
    log = (directory / "run.log").read_text()
    kept = [int(n) for n in re.findall(r"\bnrkept=(\d+)", log)]
    if len(kept) != nmax or max(kept) >= KEEP or "WARNING:" in log:
        raise ValueError(f"{directory}: check iterations, multiplet cap or solver warnings")
    return directory, kept


def calculate(args, case):
    k, m, grid = case
    directory, kept = solve(args, case, bath_only=m == 0)
    path = directory / "td"
    header, = [line.split()[1:] for line in path.read_text().splitlines() if line.split()[:2] == ["#", "T"]]
    td = np.loadtxt(path)
    if td.shape != (SITES, len(header)) or not np.isfinite(td).all():
        raise ValueError(f"{path}: invalid thermodynamics")
    lam, _ = grids(k)[grid]
    expected = [shell_scale(n, lam)/BETA for n in range(SITES)]
    np.testing.assert_allclose(td[:, 0], expected, rtol=1e-13, atol=0, err_msg=str(path))
    return td[:, 0], td[:, header.index("S")], max(kept)


def free_entropy(k, lam, n, temperature):
    """Untruncated open chain: energies ±s for each nonzero singular value s."""
    hoppings = [wilson_hopping(i, lam) for i in range(n)]
    h = np.diag(hoppings, 1) + np.diag(hoppings, -1)
    # Separate the sublattices to avoid subtracting O(1) eigenvalues to
    # resolve exponentially small energies. Odd lengths have one zero mode.
    x = np.linalg.svd(h[::2, 1::2], compute_uv=False) / temperature
    w = np.exp(-x)
    return 2*k * (2*np.sum(np.log1p(w) + x*w/(1+w)) + (n % 2 == 0)*math.log(2))


def analyze(root, runs):
    entropies = {}
    bath_error = {}
    with (root / "shells.tsv").open("w") as out:
        print("k\t2S\tgrid\tN\tT\tS_full\tS_bath\tS_imp\tS_free", file=out)
        for k in SETTINGS:
            for grid, (lam, _) in grids(k).items():
                t, bath, _ = runs[k, 0, grid]
                free = np.array([free_entropy(k, lam, n, temp) for n, temp in enumerate(t)])
                np.testing.assert_allclose(bath[:2], free[:2], rtol=0, atol=1e-11)
                bath_error[k, grid] = bath - free
                for m in range(1, k):
                    temp, full, _ = runs[k, m, grid]
                    np.testing.assert_array_equal(temp, t)
                    imp = full - bath
                    entropies[k, m, grid] = imp
                    for n in range(SITES):
                        print(k, m, grid, n, t[n], full[n], bath[n], imp[n], free[n], sep="\t", file=out)
    return entropies, bath_error


def report(path, runs, entropies, bath_error):
    def plateau(s):
        return np.mean(s[-WINDOW:])

    def spin(m):
        return str(Fraction(m, 2))

    rows, pairs, settings = [], [], []
    errors, relative, differences, drifts = [], [], [], []
    for k, (lam, cutoff) in SETTINGS.items():
        theta = math.pi/(k+2)
        t = runs[k, 0, "main"][0]
        kept = max(runs[k, m, "main"][2] for m in range(k))
        bath = bath_error[k, "main"][-WINDOW:]
        settings.append(f"| {k} | {lam} | {cutoff} | {kept} | {t[-WINDOW]:.2e} | {t[-1]:.2e} | "
                        f"{np.mean(bath):+.2e} | {max(abs(bath)):.2e} |")
        for m in range(1, k):
            s = entropies[k, m, "main"]
            value = plateau(s)
            exact = math.log(math.sin((m+1)*theta)/math.sin(theta))
            error = value - exact
            errors.append(abs(error))
            relative.append(abs(error)/exact)
            drift = abs(value - np.mean(s[-2*WINDOW:-WINDOW]))
            drifts.append(drift)
            cut = plateau(entropies[k, m, "cut"]) - value
            mesh = plateau(entropies[k, m, "mesh"]) - value
            even, odd = (np.mean(s[-WINDOW+i::2]) for i in (0, 1))
            rows.append(f"| {k} | {spin(m)} | {exact:.7f} | {value:.7f} | {error:+.2e} | "
                        f"{even:.5f} | {odd:.5f} | {drift:.1e} | {cut:+.2e} | {mesh:+.2e} |")
            if 2*m < k:
                diff = [abs(plateau(entropies[k, m, g]) - plateau(entropies[k, k-m, g])) for g in grids(k)]
                differences.append(diff[0])
                pairs.append(f"| {k} | {spin(m)} | {spin(k-m)} | {diff[0]:.2e} | {diff[1]:.2e} | {diff[2]:.2e} |")

    path.write_text(rf"""# Residual entropy of the overscreened multichannel Kondo model

For the {len(rows)} overscreened models with $2\le k\le 6$, the largest absolute
deviation of the parity-averaged impurity entropy from boundary CFT is
**{max(errors):.3g}** in units of $k_B$ (largest relative deviation **{100*max(relative):.2f}%**).
The largest difference within the {len(pairs)} complementary pairs is **{max(differences):.2e}**.
These numbers refer to the main grid below.

For an isotropic impurity with $0<2S<k$, [boundary CFT](https://arxiv.org/abs/cond-mat/9512099)
predicts, with $\theta=\pi/(k+2)$,

$$
\frac{{S_{{\rm imp}}(0)}}{{k_B}}=\ln\frac{{\sin[(2S+1)\theta]}}{{\sin\theta}},
\qquad \mathcal S^{{(1)}}_S=\frac{{\cos[(2S+1)\theta]}}{{\cos\theta}}.
$$

Under $S\mapsto k/2-S$ the angle in the numerators changes to its supplement.
The entropy is invariant and the single-particle scattering amplitude changes
sign. The three self-complementary spins have $S=k/4$ and zero predicted
amplitude. The [scattering benchmark](SP2K_SCATTERING.md) tests these predictions
on the same grids.

## Low-temperature plateaus

At each shell $N$ (site zero is the seed), subtract the `td` entropy of the
matching `--bath-only` calculation from the interacting `td` entropy.
The NRG estimate is the mean over shells {SITES-WINDOW}–{SITES-1}, with equal weight
on the two parities. The even and odd columns show their means separately.
Individual shell differences can be negative, especially at large $\Lambda$.

| $k$ | $S$ | CFT | NRG | NRG − CFT | Even | Odd | Drift | Cutoff change | Mesh change |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(rows)}

Drift is the absolute change from the preceding {WINDOW} shells. The largest drift is
{max(drifts):.2e}. The last two columns give signed shifts from separate reruns
with `keepenergy` reduced by one or $\Lambda$ increased by one. Both reruns
include their own bath calculations. These sensitivities diagnose systematic
errors; they are neither statistical uncertainties nor bounds on the continuum
limit. In particular a stationary two-cycle can retain a discretization bias.

## Complementary spins

Absolute differences of the two independently computed plateau means on each
grid. The common bath cancels, so agreement here is insensitive to a common
bath error.

| $k$ | $S$ | $k/2-S$ | Main | Lower cutoff | Coarser mesh |
| ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(pairs)}

## Parameters and free-bath check

The `SP2KSU2` runs use a half-filled flat band of half-width one, $J_z=J_\perp=0.4$
in the [discretized Hamiltonian](README.md#exchange-constants-in-the-sp2k-reports),
zero field and anisotropies, Yoshida discretization at $z=1$, `betabar={BETA}`,
`Nmax={SITES-1}` and `keep={KEEP}` multiplets. The main-grid peak is the maximum kept
over all spins, the bath and all iterations. Temperatures delimit the averaging window.

| $k$ | $\Lambda$ | `keepenergy` | Peak kept | $T_{{{SITES-WINDOW}}}$ | $T_{{{SITES-1}}}$ | Mean bath error | Max. abs. bath error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(settings)}

Bath errors compare the truncated bath entropy with an independent, untruncated
free-fermion calculation on the same finite Wilson chain over the same window.
The even-to-odd hopping block has singular values $s_j$; the one-particle levels
are $\pm s_j$ plus one zero mode for odd length, each with degeneracy $2k$.
Each level contributes $\ln(1+e^{{-x}})+x/(1+e^x)$ per species, with
$x=\lvert\epsilon\rvert/T_N$. The benchmark uses the NRG bath for subtraction.

## Reproduction

From the repository root with a Release build including `SYM_MORE` and the
[scientific Python dependencies](README.md#running-tests), choose a new run directory:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k.py --build build --work-root build/sp2k-entropy
```

The [driver](benchmark_sp2k.py) runs {len(runs)} calculations and preserves inputs,
logs, `td`, the shell differences in `shells.tsv` and `SP2K_ENTROPY.md` under
the run directory. `--analyze` regenerates the derived files from completed runs.
`--jobs` sets the number of concurrent runs (default one). A six-channel bath
can require over 6 GiB. The bath uses `dsyev` for its highly degenerate spectrum;
the interacting runs use `dsyevd`.
""")
    print(f"{len(rows)} models: max relative error {100*max(relative):.3f}%; "
          f"{len(pairs)} complementary pairs: max difference {max(differences):.3g}. {path}")


def sweep_options(description, higher_cutoff=False):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--build", type=Path, default=Path("build"))
    parser.add_argument("--work-root", type=Path, required=True, help="new directory for inputs, logs and results")
    parser.add_argument("--jobs", type=int, default=1, help="concurrent single-threaded solver processes")
    parser.add_argument("--analyze", action="store_true", help="reprocess an existing complete set of runs")
    if higher_cutoff:
        parser.add_argument("--higher-cutoff", action="store_true",
                            help="also raise keepenergy by one in separate runs")
    args = parser.parse_args()
    args.build = args.build.resolve()
    if not args.analyze:
        args.work_root.mkdir(parents=True)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[var] = "1"
    os.environ["LC_ALL"] = "C"
    return args


def sweep(description, calculate_case, cases, *, high_cases=None):
    args = sweep_options(description, bool(high_cases))
    if high_cases and args.higher_cutoff:
        cases = cases + high_cases
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        runs = dict(zip(cases, pool.map(lambda case: calculate_case(args, case), cases), strict=True))
    return args.work_root, runs


def main():
    cases = [(k, m, grid) for k in reversed(SETTINGS) for grid in grids(k) for m in range(k)]
    root, runs = sweep(__doc__, calculate, cases)
    entropies, bath_error = analyze(root, runs)
    report(root / "SP2K_ENTROPY.md", runs, entropies, bath_error)


if __name__ == "__main__":
    main()
