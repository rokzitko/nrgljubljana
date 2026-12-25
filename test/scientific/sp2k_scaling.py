"""Late-shell scaling and complementary-spin checks for benchmark_sp2k_scattering.py."""

from fractions import Fraction
import math

import numpy as np

from benchmark_sp2k import SETTINGS, SITES, WINDOW, grids
from validate_spin1_kondo import wilson_hopping


START = SITES - 2*WINDOW


def log_density(lam):
    return (lam-1)/((lam+1)*math.log(lam))


def shift_factor(lam):
    """Convert the previous shell's electron weight to vertex units at fixed omega / T."""
    t = [wilson_hopping(i, lam) for i in range(SITES+1)]
    r = t[0]*math.prod(t[i]*t[i+2]/t[i+1]**2 for i in range(0, SITES, 2))
    return math.sqrt(lam)*(math.pi*log_density(lam)*r)**2


def exponents(values, lam, *, differences=True):
    """Fit even and odd shells separately, with the input starting on an even shell."""
    return log_slopes(np.asarray(values).reshape(-1, 2), lam, differences=differences)


def log_slopes(y, lam, *, differences=True):
    """Each column is a flow with successive temperatures in the ratio 1/Lambda."""
    if len(y) < (4 if differences else 3) or not np.isfinite(y).all():
        raise ValueError("Insufficient or invalid data for a logarithmic slope")
    if differences:
        # A reversal within a parity is inconsistent with a single leading power.
        dy = np.diff(y, axis=0)
        if np.any(np.sign(dy) != np.sign(dy[0])):
            raise ValueError("Nonmonotonic same-parity flow in scaling window")
        y = abs(dy)
    if np.any(y <= 0):
        raise ValueError("Unresolved data for a logarithmic slope")
    log_t = -np.arange(len(y))*math.log(lam)
    log_y = np.log(y)
    slope, offset = np.polyfit(log_t, log_y, 1)
    residual = np.max(abs(log_y - log_t[:, None]*slope - offset))
    return slope, residual


def kept_flow(directory, kept):
    """Match repeated copies by increasing excitation energy within each irrep."""
    blocks = (directory / "annotated.dat").read_text().strip().split("\n\n")
    if len(blocks) != SITES+1 or len(kept) != SITES:
        raise ValueError(f"{directory}: unexpected number of shells")
    flow = {}
    for n in range(START-1, SITES):
        lines = blocks[n].splitlines()[:kept[n-1]]  # kept[0] is the first extension
        levels = sorted((tuple(map(int, labels)), float(e)) for e, *labels in map(str.split, lines))
        if not levels or len(levels) != kept[n-1]:
            raise ValueError(f"{directory}: incomplete spectrum at shell {n}")
        labels, energies = zip(*levels)
        flow[n] = labels, np.array(energies)
    return flow


def compare_flows(root, runs, results):
    gaps = {}
    with (root / "scaling.tsv").open("w") as out:
        print("k\t2S\tgrid\tN\tkept\tmax_gap_difference\tshift_factor\tY_minus_shifted_X", file=out)
        for k in SETTINGS:
            for grid, (lam, _) in grids(k).items():
                factor = shift_factor(lam)
                flows = {m: kept_flow(*runs[k, m, grid]) for m in range(1, k)}
                for m, flow in flows.items():
                    # The reconstructed rows start at N=1. Compare both directions.
                    y = results[k, m, grid][:, 1]
                    x = results[k, k-m, grid][:, 0]
                    errors = []
                    for n in range(START, SITES):
                        labels, energies = flow[n]
                        other_labels, other = flows[k-m][n-1]
                        if labels != other_labels:
                            raise ValueError(f"k={k} 2S={m} {grid}: different multiplet content at {n} vs {n-1}")
                        gap = np.max(abs(energies-other))
                        delta = y[n-1] - factor*x[n-2]
                        errors.append((gap, abs(delta)))
                        print(k, m, grid, n, len(labels), gap, factor, delta, sep="\t", file=out)
                    gaps[k, m, grid] = np.array(errors)
    return gaps


def scaling_report(root, runs, results):
    gaps = compare_flows(root, runs, results)
    rows, checks, controls, grids_table = [], [], [], []
    slopes, shifts, worst = {}, {}, {}
    for (k, m, grid), errors in gaps.items():
        lam, _ = grids(k)[grid]
        data = results[k, m, grid]
        x, y, _, alt = data[START-1:, :4].T
        fit, residual = exponents(y, lam)
        earlier, _ = exponents(data[START-WINDOW-1:-WINDOW, 1], lam)
        slopes[k, m, grid] = fit.mean()
        shifts[k, m, grid] = max(abs(fit-earlier))
        if grid == "main":
            levels, _ = exponents(errors[:, 0], lam, differences=False)
            electron, _ = exponents(x, lam)
            reweighted, _ = exponents(alt, lam)
            partner = results[k, k-m, grid][:, 0]
            same = max(abs(y[-2:] - shift_factor(lam)*partner[-2:]))
            raw = max(abs(y[-2:] - partner[-3:-1]))
            checks.append((np.ptp(fit), residual, max(abs(fit-electron)), max(abs(fit-reweighted)),
                           max(abs(fit-levels)), same, raw))
            exact = 2/(k+2)
            rows.append(f"| {k} | {Fraction(m, 2)} | {exact:.6f} | {fit[0]:.6f} | {fit[1]:.6f} | "
                        f"{100*abs(fit.mean()/exact-1):.3g}% | {levels.mean():.6f} | "
                        f"{max(errors[-2:, 0]):.2e} | {max(errors[-2:, 1]):.2e} |")

    for grid in ("main", "cut", "mesh"):
        cases = [(k, m, g) for k, m, g in slopes if g == grid]
        worst[grid] = max(abs(slopes[k, m, g]*(k+2)/2-1) for k, m, g in cases)
        pair = max(abs(slopes[k, m, g]-slopes[k, k-m, g]) for k, m, g in cases if 2*m < k)
        shift = max(shifts[key] for key in cases)
        maxima = np.max([gaps[key] for key in cases], axis=0)
        first, last = maxima[:2].max(axis=0), maxima[-2:].max(axis=0)
        grids_table.append(f"| {grid} | {100*worst[grid]:.3f}% | {pair:.2e} | {shift:.2e} | {first[0]:.2e} | "
                           f"{last[0]:.2e} | {first[1]:.2e} | {last[1]:.2e} |")

    cut_case = max((key for key in shifts if key[2] == "cut"), key=shifts.get)
    cut_kept = runs[cut_case][1]
    start = START-WINDOW
    lam, _ = grids(1)["main"]
    for n in (16, 32):
        x, y = results[1, 1, "main"][n-1:n+WINDOW-1, :2].T
        px, _ = exponents(x, lam)
        py, _ = exponents(y, lam)
        controls.append(f"| {n}–{n+WINDOW-1} | {px[0]:.4f} | {px[1]:.4f} | {py[0]:.4f} | {py[1]:.4f} |")

    parity, residual, electron, reweighted, levels, same, raw = np.max(checks, axis=0)
    path = root / "SP2K_SCALING.md"
    path.write_text(rf"""# Approach to the overscreened Kondo fixed point

The exponent of the leading correction to scaling is extracted from the shell
dependence of the scattering weights in the
[scattering benchmark](SP2K_SCATTERING.md) and compared with the boundary CFT
value $\Delta=2/(k+2)$. For all {len(rows)} overscreened models with $2\le k\le 6$ they
agree within **{100*worst['main']:.3f}%** on the main grid.

Complementary spins $S$ and $S'=k/2-S$ approach the same rescaled multiplet
spectrum **one Wilson site apart**. The exponent of the remaining difference
between their spectra agrees with the exponent from scattering on either parity
within {levels:.2e}.

## Extracting the exponent

The leading irrelevant boundary operator has dimension $1+\Delta$. To first
order in its coupling, the correction to the dimensionless T-matrix scales as
$T^\Delta$ at fixed $\omega/T$. The thermal average, an integral against the
negative derivative of the Fermi function, preserves the power. See
[Affleck and Ludwig, Phys. Rev. B 48, 7297 (1993)](https://doi.org/10.1103/PhysRevB.48.7297)
and [Affleck, Sec. VI](https://arxiv.org/abs/cond-mat/9512099), Eqs. (238) and (260)–(261).

Let $X_N$ and $Y_N$ be the [electron and vertex weights](SP2K_SCATTERING.md#normalization-and-reconstruction)
on shell $N$. Allow a different plateau and coefficient for each parity
$p=N\bmod 2$:

$$
Y_N=Y_{{\star,p}}+a_p T_N^\Delta+\cdots,\qquad
Y_{{N+2}}-Y_N=a_p(\Lambda^{{-\Delta}}-1)T_N^\Delta+\cdots.
$$

Since $T_{{N+2}}=T_N/\Lambda$, the slope of $\ln\lvert Y_{{N+2}}-Y_N\rvert$
against $\ln T_N$ gives the exponent without assuming the CFT plateau or a
Kondo scale. Fit by unweighted least squares over shells {START}–{SITES-1}
({(SITES-START)//2-1} differences per parity). The relative error is the absolute deviation of the
mean of the two slopes from $\Delta$. The last three columns use the comparison
of complementary spins below: the exponent from the level differences
$\delta_N$, and the maxima of $\delta_N$ and of the weight difference $R_N$ over
shells 62 and 63.

| $k$ | $S$ | CFT | Even | Odd | Relative error | From levels | $\delta$ | $R$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(rows)}

The largest even–odd slope difference is {parity:.2e}, and the largest
absolute fit residual in log units is {residual:.2e}. On either parity the
exponent changes by at most {electron:.2e} when using $X$ instead of $Y$
and by at most {reweighted:.2e} when the temperature is 0.5 instead of 0.4 times the
shell scale. These checks use the same main-grid runs.

## Complementary spins and shell parity

In the $\mathrm{{SU}}(2)_k$ fusion rules, $S\otimes(k/2)=k/2-S$.
Fusion with $k/2$ exchanges the free-fermion boundary conditions by a
$\pi/2$ phase shift (Affleck, Eq. (155)). On the half-filled Wilson chain
this suggests comparing opposite parities. For $S=k/4$ this compares
adjacent shells of the same model.

For each shell $N$ match **every kept multiplet** to its counterpart at
$(S',N-1)$ by total spin and all $k$ symplectic Dynkin labels, sorting
repeated copies by energy. The number of multiplets in each subspace agrees
throughout the fit window on all three grids. Let $\delta_N$ be the maximum
absolute difference of the matched excitation energies, each in units of its
own shell scale. The column "From levels" fits $\ln\delta_N$ directly against
$\ln T_N$ on each parity and averages the slopes. This check uses energies
alone, with no fermion matrix elements, but shares the truncated Hamiltonians
with the scattering weights.

The reconstructed weights can be compared in the same way. At fixed
transition energy in shell units, shifting the chain by one site exchanges
the electron and vertex factors in the backward recursion. In the tail
$\sqrt{{\Lambda}}t_{{i+1}}/t_i\to1$, so the shifted recursion has the same
coefficients there. Closer to the impurity $\omega/t_i\to0$, leaving
$p_i=-t_{{i+1}}p_{{i+2}}/t_i$. Comparing the odd sites of the longer chain
with the even sites of the shorter one gives a factor
$t_{{2j}}t_{{2j+2}}/t_{{2j+1}}^2$ per step. Thus the vertex factor
$q\simeq-t_0p_1$ on the longer chain corresponds to $-r_\Lambda p_0$
on the shorter one, where

$$
r_\Lambda=t_0\prod_{{j=0}}^\infty
\frac{{t_{{2j}}t_{{2j+2}}}}{{t_{{2j+1}}^2}},\qquad
C_\Lambda=\sqrt{{\Lambda}}(\pi\rho_\Lambda r_\Lambda)^2,\qquad
R_N=\lvert Y_N(S)-C_\Lambda X_{{N-1}}(S')\rvert .
$$

The factor $\sqrt{{\Lambda}}=T_{{N-1}}/T_N$ comes from the thermal kernel;
$\rho_\Lambda$ is the log-averaged density of states in the scattering
benchmark. The product uses {SITES//2} factors. If the dimensionless chain-end
transition weights also coincide at the fixed point, $R_N$ should tend to zero.
Comparing at the same $N$ instead gives a maximum residual of {same:.3g}
on the final two main-grid shells. Shifting by one site but setting
$C_\Lambda=1$ gives {raw:.2e}. The
[scattering amplitudes](SP2K_SCATTERING.md#scattering-amplitudes) use $Y_N$
without this shift.

## Sensitivity and scope

The table gives maxima over all 15 models on each [grid](SP2K_ENTROPY.md#parameters-and-free-bath-check):
`cut` reduces `keepenergy` by one and `mesh` increases $\Lambda$ by one. The
pair difference compares the parity-averaged exponents of the six distinct
complementary pairs. The window shift is the largest absolute change on either
parity when fitting shells {START-WINDOW}–{SITES-WINDOW-1} instead of {START}–{SITES-1}.

| Grid | Relative exponent error | Pair difference | Window shift | $\delta$ at {START}–{START+1} | $\delta$ at {SITES-2}–{SITES-1} | $R$ at {START}–{START+1} | $R$ at {SITES-2}–{SITES-1} |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(grids_table)}

The largest window shift on the lower-cutoff grid occurs at $k={cut_case[0]}$,
$S={Fraction(cut_case[1], 2)}$, where the solver keeps {cut_kept[start-1]} multiplets at shell {start}, the start of the
earlier window, and {cut_kept[start+1]} at shell {start+2}.

The exponents describe the approach to an NRG fixed point at finite cutoff.
The fully screened $k=1$, $S=1/2$ control shows the difference
from continuum transport. Its continuum scattering correction is quadratic
in $T$ (Affleck, Eq. (263)), yet the same shell analysis gives these exponents:

| Shells | $X$ even | $X$ odd | $Y$ even | $Y$ odd |
| --- | ---: | ---: | ---: | ---: |
{chr(10).join(controls)}

The set of kept multiplets changes between the two windows. Only the
electron weight in the earlier window shows the quadratic power.
The vertex weight has a near-linear shell correction even there. A stable
shell slope alone cannot identify a continuum transport exponent.
The [fully screened benchmark](SP2K_SCREENED.md) isolates this linear term
on an untruncated resonant level and tests its cancellation in the Kondo model.

## Reproduction

Run the [scattering benchmark](SP2K_SCATTERING.md#reproduction), or reprocess
its completed runs from the repository root:

```sh
python3 -B test/scientific/benchmark_sp2k_scattering.py --analyze --work-root build/sp2k-scattering
```

The [analysis](sp2k_scaling.py) uses the shell weights in `scattering.tsv`
and the kept part of `annotated.dat` for each run. It writes `SP2K_SCALING.md`
and `scaling.tsv`, with the multiplet count, $\delta_N$ (`max_gap_difference`),
$C_\Lambda$ (`shift_factor`) and the signed difference
$Y_N(S)-C_\Lambda X_{{N-1}}(S')$.
""")
    print(f"{len(rows)} models: max relative exponent error {100*worst['main']:.3f}%. {path}")
