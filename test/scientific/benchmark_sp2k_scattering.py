#!/usr/bin/env python3
"""Compare single-electron scattering in the overscreened SP2KSU2 models with boundary CFT."""

from collections import defaultdict
from fractions import Fraction
import math
import re

import numpy as np

from benchmark_sp2k import KEEP, SETTINGS, SITES, WINDOW, grid_settings, grids, solve, sweep
from sp2k_normalization import cft_amplitude, normalization_report
from sp2k_scaling import log_density, scaling_report
from validate_spin1_kondo import dimension, fermion_transitions, shell_scale, thermal_fermions, wilson_hopping


GTP = 0.4
ALTERNATE = 0.5
CONTROLS = [(1, 0, "main"), (1, 1, "main"), (5, 0, "main")]


def calculate(args, case, *, nmax=SITES):
    # The last shell needs no chain-end matrix, so run one extra iteration.
    return solve(args, case, nmax=nmax, extra=f"""dump_f=true
dumpannotated={KEEP}
dumpprecision=17
ops=f0 T_imp
specgt=f0-f0 T_imp-T_imp
gtp={GTP}
prec_xy=17
""")


def end_transitions(k, spectrum, block, kept, states, *, multiplicity=None, axial=False):
    """Energies in shell units; chain-end weights for one spin and channel."""
    sectors = defaultdict(list)
    for line in spectrum.splitlines()[:kept]:
        energy, *labels = line.split()
        sectors[tuple(map(int, labels))].append(float(energy))
    energies = {s: np.array(e) for s, e in sectors.items()}
    dims = {s: multiplicity(s) if multiplicity else s[0]*dimension(s[1:]) for s in sectors}
    levels = np.concatenate(list(energies.values()))
    mult = np.concatenate([np.full(len(e), dims[s]) for s, e in energies.items()])
    if levels.size != kept or mult.sum() != states:
        raise ValueError("Incomplete kept spectrum or inconsistent multiplet dimensions")
    weights = {}
    for bra, ket, matrix in re.findall(r"^----\(([-\d ]+)\) \(([-\d ]+)\)----\n(.*?)\n\n", block, re.M | re.S):
        i, j = (tuple(map(int, s.split())) for s in (bra, ket))
        if (i, j) in weights:
            raise ValueError("Duplicate chain-end matrix")
        values = np.fromstring(matrix, sep=" ").reshape(len(energies[i]), len(energies[j]))
        # The axial tensor already selects the +1/2 spin component.
        weights[i, j] = dims[i]/((2 if axial else 4)*k) * values**2
    if not weights or len(weights) != block.count("----("):
        raise ValueError("Incomplete chain-end dump")
    transitions = []
    for (i, j), w in weights.items():
        if axial and i[0] != j[0]+1:
            raise ValueError("Invalid axial chain-end spin transfer")
        if not axial and not np.allclose(w, weights[j, i].T, rtol=1e-9, atol=1e-10):
            raise ValueError("Inconsistent particle-hole partner weights")
        a, b = np.broadcast_arrays(energies[i][:, None], energies[j])
        transitions.append(np.array([a, b, w]).reshape(3, -1))
    return levels, mult, np.hstack(transitions)


def reconstruct(directory, k, lam, factors, *, group=0, multiplicity=None, axial=False):
    """Thermal averages of the f0 and exchange-vertex spectra from the open end."""
    log = (directory / "run.log").read_text()
    blocks = [part.split("<f> dump,", 1)[0] for part in log.split(f"<f> dump, i={group} j=0\n")[1:]]
    counts = re.findall(r"\bnrkept=(\d+) nrkeptmult=(\d+)", log)
    spectra = (directory / "annotated.dat").read_text().strip().split("\n\n")
    # Neither the seed nor the final shell has a recalculated chain end.
    result = []
    for n, (spectrum, block, count) in enumerate(zip(spectra[1:-1], blocks, counts[:-1], strict=True), 1):
        levels, mult, (a, b, w) = end_transitions(k, spectrum, block, *map(int, count), multiplicity=multiplicity, axial=axial)
        scale = shell_scale(n, lam)
        omega = (a-b)*scale
        # p = <f_i^dagger>/<f_N^dagger>, q = t_i p_{i+1}, starting at i=N.
        p, q = np.ones_like(omega), np.zeros_like(omega)
        for i in reversed(range(n)):
            t = wilson_hopping(i, lam)
            p, q = (omega*p-q)/t, t*p
        vertex = omega*p-q
        strengths = np.array([p**2, vertex**2]) * w
        averages = []
        for g in factors:
            z = mult @ np.exp(-levels/g)
            thermal = 1/(scale*g*z*(np.exp(a/g)+np.exp(b/g)))
            averages.append(strengths @ thermal)
        result.append(averages)
    values = np.array(result)
    if not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError(f"{directory}: invalid reconstructed spectral density")
    return values


def analyze(root, runs):
    results = {}
    with (root / "scattering.tsv").open("w") as out:
        print("k\t2S\tgrid\tN\tT\tX\tY\tX_alt\tY_alt\tX_propagated\tY_propagated", file=out)
        for (k, m, grid), (directory, _) in runs.items():
            lam, _ = grid_settings(k, grid)
            rho = log_density(lam)
            normalization = np.array([1/rho, math.pi**2*rho])
            temperatures = [GTP*shell_scale(n, lam) for n in range(SITES+1)]
            reference = thermal_fermions(*fermion_transitions(k, 1, 0.4, m/2, lam), temperatures[0])
            direct = []
            for i, op in enumerate(("f0", "T_imp")):
                path = directory / f"gt_GT_dens_{op}-{op}.dat"
                t, response = np.loadtxt(path)[::-1].T
                np.testing.assert_allclose(t, temperatures, rtol=1e-13, atol=0, err_msg=str(path))
                if not np.isfinite(response).all() or np.any(response < 0):
                    raise ValueError(f"{path}: invalid thermal average")
                np.testing.assert_allclose(response[0], reference[i], rtol=0, atol=3e-11, err_msg=str(path))
                direct.append(response[1:-1])
            propagated = np.column_stack(direct)*normalization
            edge = reconstruct(directory, k, lam, (GTP, ALTERNATE))*normalization
            # At the first extension only the final projection has acted.
            np.testing.assert_allclose(edge[0, 0], propagated[0], rtol=0, atol=3e-10, err_msg=str(directory))
            rows = np.column_stack((edge[:, 0], edge[:, 1], propagated))
            results[k, m, grid] = rows
            for n, (t, row) in enumerate(zip(temperatures[1:-1], rows, strict=True), 1):
                print(k, m, grid, n, t, *row, sep="\t", file=out)
    return results


def report(path, results):
    def spin(m):
        return str(Fraction(m, 2))

    def estimate(k, m, grid="main"):
        return 1-2*results[k, m, grid][-WINDOW:, 1].mean()

    rows, pairs, diagnostics, controls = [], [], [], []
    errors, residuals, zeros, drifts, shifts = [], [], [], [], []
    signs = 0
    for k in SETTINGS:
        for m in range(1, k):
            exact = cft_amplitude(k, m)
            value = estimate(k, m)
            data = results[k, m, "main"]
            x, y, _, alt, xp, yp = data[-WINDOW:].mean(axis=0)
            even, odd = (1-2*data[-WINDOW+i::2, 1].mean() for i in (0, 1))
            drift = abs(value - (1-2*data[-2*WINDOW:-WINDOW, 1].mean()))
            cut = estimate(k, m, "cut") - value
            mesh = estimate(k, m, "mesh") - value
            errors.append(abs(value-exact))
            drifts.append(drift)
            shifts.append((abs(cut), abs(mesh), abs(2*(y-alt))))
            if exact:
                signs += int(exact*value > 0)
            else:
                zeros.append(abs(value))
            rows.append(f"| {k} | {spin(m)} | {exact:+.6f} | {value:+.6f} | {value-exact:+.2e} | "
                        f"{drift:.1e} | {cut:+.2e} | {mesh:+.2e} | {2*(y-alt):+.2e} |")
            diagnostics.append(f"| {k} | {spin(m)} | {even:+.5f} | {odd:+.5f} | {x+y-1:+.2e} | "
                               f"{1-2*yp:+.5f} | {xp+yp-1:+.2e} |")
            if 2*m < k:
                sums = [estimate(k, m, g) + estimate(k, k-m, g) for g in grids(k)]
                residuals.append(abs(sums[0]))
                pairs.append(f"| {k} | {spin(m)} | {spin(k-m)} | {sums[0]:+.2e} | {sums[1]:+.2e} | {sums[2]:+.2e} |")
    for k, m, grid in CONTROLS:
        x, y, _, _, xp, yp = results[k, m, grid][-WINDOW:].mean(axis=0)
        controls.append(f"| {k} | {spin(m)} | {1 if not m else -1:+d} | {1-2*y:+.6f} | {x+y-1:+.2e} | "
                        f"{1-2*yp:+.6f} | {xp+yp-1:+.2e} |")

    max_cut, max_mesh, max_temp = np.max(shifts, axis=0)
    path.write_text(rf"""# Single-electron scattering in the overscreened Kondo model

The benchmark compares the zero-energy single-electron scattering amplitude
with boundary CFT for the 15 overscreened models and the grids of the
[entropy benchmark](SP2K_ENTROPY.md). The T-matrix spectral density is
reconstructed from matrix elements at the open end of the Wilson chain.

On the main grid the estimate has the predicted sign for **{signs}/{len(rows)-len(zeros)}** nonzero
amplitudes. The largest absolute deviation from CFT over all {len(rows)} models is
**{max(errors):.3g}**. The largest absolute sum of the amplitudes of a complementary
pair, which should vanish, is **{max(residuals):.3g}**. The three amplitudes predicted to
be zero have magnitudes at most **{max(zeros):.3g}**.

At particle-hole symmetry and zero field the zero-energy single-electron
amplitude is real. For $0<2S<k$, [boundary CFT](https://arxiv.org/abs/cond-mat/9512099)
predicts

$$
\mathcal S^{{(1)}}_S=\frac{{\cos[(2S+1)\theta]}}{{\cos\theta}},
\qquad \theta=\frac{{\pi}}{{k+2}}.
$$

Complementary spins $S$ and $k/2-S$ have opposite amplitudes. For $S=k/4$ the
amplitude vanishes; the T-matrix spectral density remains finite.
The [scaling report](SP2K_SCALING.md) tests the leading correction to
scattering and compares the multiplet spectra of the two spins.

## Scattering amplitudes

The estimate is $1-2\overline Y$, where $Y$ is the dimensionless thermally
averaged T-matrix spectral density [defined below](#normalization-and-reconstruction)
and $\overline Y$ its mean over shells {SITES-WINDOW}–{SITES-1}, with equal weight on even and odd
shells. No complementary spin, exact amplitude or fitted normalization enters
the estimate.

| $k$ | $S$ | CFT | NRG | NRG − CFT | Drift | Cutoff change | Mesh change | Temperature change |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(rows)}

Drift is the absolute change from shells {SITES-2*WINDOW}–{SITES-WINDOW-1} (maximum {max(drifts):.2e}). The last
three columns are signed shifts when `keepenergy` is reduced by one, $\Lambda$
is increased by one, or the ratio of temperature to shell scale is changed
from {GTP} to {ALTERNATE}. The first two use separate NRG runs; the third uses the same
transitions with different thermal weights. The largest absolute shifts are
{max_cut:.3g}, {max_mesh:.3g} and {max_temp:.3g}, respectively. They exceed the drift, so a
stationary value on late shells does not establish continuum accuracy.
The [normalization comparison](SP2K_NORMALIZATION.md) uses the electron
and vertex weights together and includes a higher-cutoff check.

### Complementary pairs

Each entry is the sum of two independently estimated amplitudes, expected
to vanish.

| $k$ | $S$ | $k/2-S$ | Main | Lower cutoff | Coarser mesh |
| ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(pairs)}

## Normalization and reconstruction

For one channel and spin, let $f_0^\dagger$ create an electron on site zero and
let $F^\dagger=[H_{{\rm K}},f_0^\dagger]$ be the exchange vertex, which includes
the factor $J/2$. At zero field the static spin term in the equation of motion
vanishes, and $\mathcal T^R=G^R_{{FF^\dagger}}$.
Writing $A=-\operatorname{{Im}}G^R/\pi$, define the electron weight $X$ and the
vertex weight $Y$,

$$
X=\frac{{\langle A_{{f_0}}\rangle_T}}{{\rho_\Lambda}},\qquad
Y=\pi^2\rho_\Lambda\langle A_F\rangle_T,\qquad
\rho_\Lambda=\frac{{\Lambda-1}}{{(\Lambda+1)\ln\Lambda}}.
$$

Here $\langle A\rangle_T$ integrates the spectrum against the negative
derivative of the Fermi function. For a flat band of half-width one, each
positive Yoshida interval has weight $(1-\Lambda^{{-1}})\Lambda^{{-j}}/2$
at energy $(1+\Lambda^{{-1}})\Lambda^{{-j}}/2$ for $j=0,1,\ldots$.
Dividing the weight by the energy and by the logarithmic spacing $\ln\Lambda$
gives $\rho_\Lambda$, the log-averaged density of states per spin and channel.
It equals $1/(2A_\Lambda)$, with the
[correction](README.md#exchange-constants-in-the-sp2k-reports) $A_\Lambda$ of
the exchange constant, and tends to $1/2$ as $\Lambda\to1$. This prescription approximates
the low-energy continuum. There $\mathcal S^{{(1)}}=1-2\pi i\rho\mathcal T^R(0)$ and
$G^R_{{f_0}}=g+g^2\mathcal T^R$ with $g(0)=-i\pi\rho$, so $X+Y\to1$.

For a transition $b\to a$ between kept states of the open chain ending
at site $N$, let $\omega=E_a-E_b$ in physical units. Start with $p_N=1$,
$p_{{N+1}}=0$ and use the analytic Wilson hoppings $t_i$ to work back to
site zero:

$$
t_{{i-1}}p_{{i-1}}=\omega p_i-t_i p_{{i+1}},\quad i=N,\ldots,1,
\qquad q=\omega p_0-t_0p_1.
$$

For an untruncated chain the equations of motion give the transition
matrix elements of $f_0^\dagger$ and $F^\dagger$ as $p_0$ and $q$ times
that of $f_N^\dagger$, respectively. For each reduced matrix element
$M_{{ab}}$ of this last operator, the thermal sum uses

$$
\frac{{d_a\lvert M_{{ab}}\rvert^2}}{{4k\thinspace T Z
(\exp(E_a/T)+\exp(E_b/T))}}
$$

times $p_0^2$ or $q^2$. The bra multiplicity is $d_a$ and
$Z=\sum_b d_b\exp(-E_b/T)$. The factor $4k$ resolves the spin and Nambu
components. Energies are relative to the shell ground state.

After truncation the recursion is only an estimate, because the projected
operators need not obey the equations of motion. It uses the chain-end operator
calculated on each shell and avoids the repeated projection of the two
site-zero operators. It is intended for thermally weighted low-energy
transitions; backward recursion can amplify errors at high frequencies. For
every run, the script checks both thermal averages of the seed against an
independent exact diagonalization (ED) in Fock space and compares the
reconstructed with the directly propagated weights at the first extension of
the chain. The [operator tests](validate_spin1_kondo_operators.py)
also compare both procedures with ED on short untruncated chains.

## Truncation diagnostics

The even and odd columns give $1-2Y$ averaged over each parity separately. The
residual is $\overline X+\overline Y-1$. The last two columns give the
amplitude and residual from the operators `T_imp` and `f0` propagated through
all shells (`specgt`). Large residuals and amplitudes outside $[-1,1]$
indicate that those late-shell values cannot be interpreted as physical
zero-energy amplitudes.

| $k$ | $S$ | Even | Odd | Residual | Propagated amplitude | Propagated residual |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(diagnostics)}

The free chain ($S=0$) and the fully screened one-channel model
($S=1/2$) test the two limiting amplitudes. For the free chain $F=0$,
so the propagated amplitude is exactly one even if the electron weight drifts.
The fully screened estimate overshoots the unitary limit by 0.0052; the
values are not clipped.

| $k$ | $S$ | Limit | NRG | Residual | Propagated amplitude | Propagated residual |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(controls)}

## Reproduction

Use the [entropy benchmark settings](SP2K_ENTROPY.md#parameters-and-free-bath-check)
for $k=2,\ldots,6$, and $\Lambda=4$, `keepenergy=8` for $k=1$.
The temperature in the thermal averages is
$T_N={GTP}(1+\Lambda^{{-1}})\Lambda^{{(1-N)/2}}/2$ (`gtp=0.4`).
The seed is site zero. `Nmax={SITES}` adds one extra shell because the solver
calculates the chain-end matrix only when another iteration follows.

From the repository root with a Release build including `SYM_MORE` and the
[scientific Python dependencies](README.md#running-tests), choose a new directory:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k_scattering.py --build build --work-root build/sp2k-scattering
```

The [script](benchmark_sp2k_scattering.py) runs {len(results)} calculations by default,
including the three controls. It keeps the input files, logs with `dump_f=true`,
`annotated.dat` and transport data. `--analyze` regenerates this report, the
[scaling report](SP2K_SCALING.md) and their TSV files in the run directory from
completed runs. `scattering.tsv` gives $X,Y$ for each shell at both temperature
ratios, 0.4 and 0.5, and the propagated values at 0.4. `--jobs` sets the number
of concurrent runs (default one). Add `--higher-cutoff` to both generation and
analysis to include the normalization comparison.
""")
    print(f"{len(rows)} models: max absolute error {max(errors):.3g}; "
          f"{len(pairs)} complementary pairs: max absolute sum {max(residuals):.3g}. {path}")


if __name__ == "__main__":
    cases = [(k, m, grid) for k in reversed(SETTINGS) for grid in grids(k) for m in range(1, k)] + CONTROLS
    # Interleave channel counts to spread the cost of the largest runs across jobs.
    high = [(k, m, "high") for m in range(1, max(SETTINGS)) for k in reversed(SETTINGS) if m < k]
    root, runs = sweep(__doc__, calculate, cases, high_cases=high)
    results = analyze(root, runs)
    report(root / "SP2K_SCATTERING.md", {case: results[case] for case in cases})
    scaling_report(root, runs, results)
    if len(results) > len(cases):
        normalization_report(root, results, GTP, ALTERNATE)
