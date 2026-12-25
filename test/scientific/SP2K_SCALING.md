# Approach to the overscreened Kondo fixed point

The exponent of the leading correction to scaling is extracted from the shell
dependence of the scattering weights in the
[scattering benchmark](SP2K_SCATTERING.md) and compared with the boundary CFT
value $\Delta=2/(k+2)$. For all 15 overscreened models with $2\le k\le 6$ they
agree within **0.348%** on the main grid.

Complementary spins $S$ and $S'=k/2-S$ approach the same rescaled multiplet
spectrum **one Wilson site apart**. The exponent of the remaining difference
between their spectra agrees with the exponent from scattering on either parity
within 2.17e-06.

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
Y_N=Y_{\star,p}+a_p T_N^\Delta+\cdots,\qquad
Y_{N+2}-Y_N=a_p(\Lambda^{-\Delta}-1)T_N^\Delta+\cdots.
$$

Since $T_{N+2}=T_N/\Lambda$, the slope of $\ln\lvert Y_{N+2}-Y_N\rvert$
against $\ln T_N$ gives the exponent without assuming the CFT plateau or a
Kondo scale. Fit by unweighted least squares over shells 48–63
(7 differences per parity). The relative error is the absolute deviation of the
mean of the two slopes from $\Delta$. The last three columns use the comparison
of complementary spins below: the exponent from the level differences
$\delta_N$, and the maxima of $\delta_N$ and of the weight difference $R_N$ over
shells 62 and 63.

| $k$ | $S$ | CFT | Even | Odd | Relative error | From levels | $\delta$ | $R$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1/2 | 0.500000 | 0.500000 | 0.500000 | 4.14e-05% | 0.500000 | 4.56e-08 | 2.88e-09 |
| 3 | 1/2 | 0.400000 | 0.399966 | 0.399967 | 0.00833% | 0.399967 | 1.35e-06 | 9.08e-08 |
| 3 | 1 | 0.400000 | 0.399967 | 0.399968 | 0.00816% | 0.399967 | 1.03e-06 | 9.91e-08 |
| 4 | 1/2 | 0.333333 | 0.333295 | 0.333295 | 0.0114% | 0.333297 | 1.38e-06 | 8.66e-08 |
| 4 | 1 | 0.333333 | 0.333299 | 0.333299 | 0.0103% | 0.333299 | 1.66e-06 | 1.32e-07 |
| 4 | 3/2 | 0.333333 | 0.333296 | 0.333297 | 0.011% | 0.333296 | 1.05e-06 | 9.23e-08 |
| 5 | 1/2 | 0.285714 | 0.285712 | 0.285712 | 0.00074% | 0.285713 | 6.04e-07 | 3.27e-08 |
| 5 | 1 | 0.285714 | 0.285321 | 0.285320 | 0.138% | 0.285321 | 9.10e-07 | 5.77e-08 |
| 5 | 3/2 | 0.285714 | 0.285321 | 0.285321 | 0.138% | 0.285321 | 6.88e-07 | 5.45e-08 |
| 5 | 2 | 0.285714 | 0.285713 | 0.285713 | 0.000458% | 0.285713 | 4.51e-07 | 3.03e-08 |
| 6 | 1/2 | 0.250000 | 0.249367 | 0.249367 | 0.253% | 0.249368 | 1.25e-06 | 6.45e-08 |
| 6 | 1 | 0.250000 | 0.249131 | 0.249131 | 0.348% | 0.249131 | 1.36e-06 | 1.27e-07 |
| 6 | 3/2 | 0.250000 | 0.249344 | 0.249344 | 0.262% | 0.249344 | 1.70e-06 | 1.52e-07 |
| 6 | 2 | 0.250000 | 0.249132 | 0.249132 | 0.347% | 0.249131 | 1.33e-06 | 1.14e-07 |
| 6 | 5/2 | 0.250000 | 0.249368 | 0.249368 | 0.253% | 0.249367 | 9.33e-07 | 5.66e-08 |

The largest even–odd slope difference is 1.62e-06, and the largest
absolute fit residual in log units is 2.91e-06. On either parity the
exponent changes by at most 9.18e-07 when using $X$ instead of $Y$
and by at most 7.87e-07 when the temperature is 0.5 instead of 0.4 times the
shell scale. These checks use the same main-grid runs.

## Complementary spins and shell parity

In the $\mathrm{SU}(2)_k$ fusion rules, $S\otimes(k/2)=k/2-S$.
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
$\sqrt{\Lambda}t_{i+1}/t_i\to1$, so the shifted recursion has the same
coefficients there. Closer to the impurity $\omega/t_i\to0$, leaving
$p_i=-t_{i+1}p_{i+2}/t_i$. Comparing the odd sites of the longer chain
with the even sites of the shorter one gives a factor
$t_{2j}t_{2j+2}/t_{2j+1}^2$ per step. Thus the vertex factor
$q\simeq-t_0p_1$ on the longer chain corresponds to $-r_\Lambda p_0$
on the shorter one, where

$$
r_\Lambda=t_0\prod_{j=0}^\infty
\frac{t_{2j}t_{2j+2}}{t_{2j+1}^2},\qquad
C_\Lambda=\sqrt{\Lambda}(\pi\rho_\Lambda r_\Lambda)^2,\qquad
R_N=\lvert Y_N(S)-C_\Lambda X_{N-1}(S')\rvert .
$$

The factor $\sqrt{\Lambda}=T_{N-1}/T_N$ comes from the thermal kernel;
$\rho_\Lambda$ is the log-averaged density of states in the scattering
benchmark. The product uses 32 factors. If the dimensionless chain-end
transition weights also coincide at the fixed point, $R_N$ should tend to zero.
Comparing at the same $N$ instead gives a maximum residual of 0.149
on the final two main-grid shells. Shifting by one site but setting
$C_\Lambda=1$ gives 5.55e-04. The
[scattering amplitudes](SP2K_SCATTERING.md#scattering-amplitudes) use $Y_N$
without this shift.

## Sensitivity and scope

The table gives maxima over all 15 models on each [grid](SP2K_ENTROPY.md#parameters-and-free-bath-check):
`cut` reduces `keepenergy` by one and `mesh` increases $\Lambda$ by one. The
pair difference compares the parity-averaged exponents of the six distinct
complementary pairs. The window shift is the largest absolute change on either
parity when fitting shells 40–55 instead of 48–63.

| Grid | Relative exponent error | Pair difference | Window shift | $\delta$ at 48–49 | $\delta$ at 62–63 | $R$ at 48–49 | $R$ at 62–63 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| main | 0.348% | 1.69e-06 | 8.16e-06 | 7.08e-05 | 1.70e-06 | 5.74e-06 | 1.52e-07 |
| cut | 1.198% | 1.71e-06 | 1.83e-02 | 7.09e-05 | 1.63e-06 | 7.17e-06 | 1.67e-07 |
| mesh | 0.604% | 8.55e-07 | 3.74e-06 | 3.40e-05 | 7.38e-07 | 3.08e-06 | 6.69e-08 |

The largest window shift on the lower-cutoff grid occurs at $k=4$,
$S=1$, where the solver keeps 141 multiplets at shell 40, the start of the
earlier window, and 142 at shell 42.

The exponents describe the approach to an NRG fixed point at finite cutoff.
The fully screened $k=1$, $S=1/2$ control shows the difference
from continuum transport. Its continuum scattering correction is quadratic
in $T$ (Affleck, Eq. (263)), yet the same shell analysis gives these exponents:

| Shells | $X$ even | $X$ odd | $Y$ even | $Y$ odd |
| --- | ---: | ---: | ---: | ---: |
| 16–23 | 1.9998 | 1.9998 | 0.9870 | 1.0052 |
| 32–39 | 0.9962 | 0.9961 | 0.9996 | 0.9996 |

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
$Y_N(S)-C_\Lambda X_{N-1}(S')$.
