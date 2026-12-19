# Discrete IFG self-energies in NRG Ljubljana

## Aim

Form the self-energy separately for every Wilson discretization twist $z$, before broadening and before averaging over twists. Measure how much this improves cancellation of correlated errors. Keep the existing processing order available as a control. Use one numerical implementation for the installed C++ library, `nrg-selfenergy`, DMFT Jamova and the NRG examples in Struktura.

The starting point is [Zacinskis et al., Sec. III and Appendix B.3](https://arxiv.org/html/2605.04974v1) (Appendix C.3 in [v2](https://arxiv.org/html/2605.04974v2)). For $n$ physical orbitals use the operators $d_i$ and $q_i=[d_i,H_{\mathrm{int}}]$, in that order. Write $\zeta$ for complex frequency and $H_z$ for the static Hartree–Fock matrix. At each twist,

$$
\widetilde G_z(\zeta)=
\begin{pmatrix}G_z&F_z^R\cr F_z^L&I_z\end{pmatrix}
=\sum_j\frac{W_{zj}}{\zeta-\epsilon_{zj}},
\qquad
\Sigma_z=H_z+I_z-F_z^L G_z^{-1}F_z^R.
$$

The target output is a list of self-energy poles and matrix residues. Average the measures with their twist weights, broaden the dynamical part, reconstruct its real part by Kramers–Kronig (KK), and add the averaged static term once. Retain the individual measures for direct complex-frequency evaluation. For normalized scalar inputs with the correct mixed moments, averaging the correlators first adds $\overline{H_z^2}-\overline{H_z}^2$ to the coefficient of $1/\zeta$ in the self-energy.

## Implementation and validation

1. **Establish the FDM benchmark.** Generate finite-chain SIAM calculations with `A_d-A_d`, `self_d-A_d`, `A_d-self_d`, `self_d-self_d`, the Hartree expectation, `savebins=true` and `fdmmats=true`. Include $U=0$, the atomic limit, symmetric and asymmetric interacting cases, and deliberate truncation. For each twist record the spectral moments, Hermiticity defect, negative weights and minimum eigenvalues of the augmented residues. Compare direct Matsubara data with sums over saved bins. Preserve raw spectra separately.
2. **Consolidate the continuous estimators.** Extend the installed workflow library, using `nrgljubljana::numerics` for loading, broadening and KK. Provide a thin CLI, in-memory and directory inputs, separate static and dynamical outputs, and per-twist diagnostics. Preserve the existing thermal convolution, interpolation, normalization, reciprocity and clipping conventions in compatibility paths. Migrate the scalar and matrix Jamova calculations and the Struktura NRG demos to this common implementation.
3. **Implement scalar pole extraction.** Merge exactly coincident input energies. Write the two rows of the scalar augmented residue as $(g_j,r_j)$ and $(l_j,i_j)$. For $g_j>0$ the residue remaining at an input pole is $i_j-l_jr_j/g_j$. Retain the independent composite weight for a vanishing electron row. At each zero $x$ of $G$ add the residue $-F^L(x)F^R(x)/G'(x)$. For positive electron weights the zeros interlace the distinct electron poles. Use safeguarded root finding, local energy offsets and accurate summation. Test nearly coincident poles, degeneracies, tiny weights, the physical pole at zero, and exact cancellations. Keep a direct complex-frequency estimator as an independent check.
4. **Generalize to matrices.** Eliminate physical orbitals successively by scalar Schur complements. Update the remaining residue blocks at input poles and insert rank-one residues at interlacing zeros. Check against a dense reference: factor the augmented residues, stack their factors as $(A,B)$, and restrict the diagonal pole Hamiltonian to the orthogonal complement of the columns of $A$. Test complex amplitudes, rank-deficient residues, changes of basis and elimination order, and interacting multiorbital examples. Measure runtime and memory before optimizing.
5. **Investigate causal spectral accumulation and binning.** Compare conventional FDM, an explicitly experimental positive construction described below, and exact finite-system references. Increase `bins` and vary `discard_immediately` and `discard_trim` independently. Test joint accumulation with common energy assignments and consistent retention of all matrix entries. Distinguish the saved logarithmically split, trimmed measures from original transitions. Check the effect of binning against direct Matsubara sums. Assess agreement with full-excitation dynamics on a short projected chain using identical retained spaces.
6. **Compare in DMFT.** First postprocess identical saved twists at a fixed bath. Then compare self-consistency at matched Hamiltonian, filling, mesh, mixing and stopping criteria. Record convergence histories, occupation, causality before any correction, moments, reconstructed Green functions, scattering rates and quasiparticle weights. Preserve restart and replay semantics. Compare the low-energy analysis against [Fig. 1(b) and the published data](https://zenodo.org/records/22829586) with the appropriate semicircular bath and normalization. Keep production defaults until validated.

## Causality experiment

The positivity guarantee requires Hermitian positive-semidefinite augmented residues. Conventional FDM can violate both conditions in the kept–discarded sectors even when the integrated electron spectral weight is exactly one. A zero of $G$ off the real axis need not be cancelled by the mixed correlators. Report these defects and reject invalid inputs in strict discrete IFG. Provide raw direct evaluations for diagnosis. Do not silently clip residues, identify the two mixed correlators, discard physical low-energy poles, or switch the processing order.

For a fixed discarded state let $A$ collect transition amplitudes in the kept subspace, $P_k$ project onto kept state $k$, and $\rho$ be the reduced density matrix. Investigate the replacement

$$
A^\dagger P_k\rho A
\quad\longrightarrow\quad
A^\dagger\sqrt{\rho}\thinspace P_k\sqrt{\rho}\thinspace A
$$

and the corresponding contraction on the other side. The modified weights are Gram matrices. Summing over $k$ gives the same zeroth moment; the energy-resolved dynamics changes when $\rho$ does not commute with the shell Hamiltonian. Use the positive Hermitian square root and the same contraction for real and Matsubara data. Apply only on explicit request. Check the commuting limit, thermal sum rules, higher moments and equation-of-motion residuals. Compare with [Yang and Tong's full-excitation approach](https://arxiv.org/abs/2006.16488) and exact diagonalization. Positivity alone is insufficient evidence of improved accuracy.

## Comparison matrix

Exercise every cell below. Record mathematically inapplicable combinations explicitly. For the two prescriptions defined on continuous spectral densities there is no unique operation on delta functions. A ratio of individual bin weights loses the poles at zeros of $G$.

| Estimator | Discrete per twist | Discrete averaged | Continuous per twist | Continuous averaged |
| --- | --- | --- | --- | --- |
| `fg` ($F^L G^{-1}$) | Compare | Compare | Compare | Compare |
| `fg-right` ($G^{-1}F^R$) | Compare | Compare | Compare | Compare |
| `ifg` (full Schur complement) | Compare | Compare | Compare | Compare |
| `ifg-im` (imaginary parts, then KK) | Inapplicable | Inapplicable | Compare | Compare |
| `ifg-crossover` (frequency-dependent blend, then KK) | Inapplicable | Inapplicable | Compare | Compare |

1. `discrete-per-z`: extract poles separately, average measures, broaden, KK.
2. `discrete-averaged`: average the augmented measures, extract poles, broaden, KK.
3. `continuous-per-z`: broaden and reconstruct each twist, estimate, average self-energies.
4. `continuous-averaged`: average correlators, broaden, reconstruct, estimate.

Compare all applicable pairs on common inputs and frequency grids. Separate estimator, averaging, broadening and dynamical errors. Scan $N_z$, $\Lambda$, truncation, bin resolution, kernel and width; record parameters, failures, timings and per-twist outliers. Check the peak-frequency crossover kernel for normalization, vary the low-frequency cutoff in estimates of $Z$ and the fitting interval for the scattering coefficient, and report finite-size and continuum comparisons separately. Adaptive widths for newly generated poles require their own twist sensitivities.

## Numerical results

The [workflow API and CLI](docs/docs/solver-workflow.md#self-energy-extraction)
implement all 16 applicable combinations. The [scientific tests](test/scientific/README.md#discrete-self-energy)
give the commands, including the optional sweeps. The results below are for
double precision on macOS arm64 with Accelerate, one BLAS thread, and the QS
templates. Each twist has equal weight. Quoted mesh damping is the **raw**
value of $-\mathrm{Im}\thinspace\Sigma$ at the first positive frequency.
No extrapolation to zero frequency or zero temperature is implied.

The flat-band sweep produced 280 records: 215 successful calculations,
48 inapplicable combinations and 17 rejected inputs or singular estimates.
The largest absolute difference between a successful discrete expansion
and its own rational estimator on the same saved bins was
$2.44\times10^{-15}$ or less on the Matsubara grid. The fixed-bath DMFT
comparison below is separate.

### Pole extraction and finite chains

The atomic test gives $1+1/\zeta$ for $U=2$ at half filling. Independent
complex one-, two- and three-orbital projections, including basis rotations,
agree with the extracted poles and with direct evaluation. The two-orbital
interacting atom also passes the independent Dyson test with the saved-bin
tolerance $2\times10^{-7}$. In the free SIAM all four IFG orders give zero.

A sensitive case is $G=\zeta/(\zeta^2-1)+g/\zeta$,
$F^L=F^R=\sqrt{g}/\zeta$, $I=1/\zeta$. The two zeros are
$\pm\sqrt{g/(1+g)}$ and each carries weight $1/[2(1+g)]$.
Evaluating the shifted background by direct subtraction can lose both
weights. The root finder separates the background at the pole from its
change with displacement and checks the diagonal zeroth moments after
each IFG elimination. The regression includes $g=10^{-200}$.

For the short-chain reference take $D=1$, $U=0.7$, $\epsilon_d=-0.17$,
flat $\Gamma=0.08$, $\Lambda=3$, $T=0.05$, and three bath sites
(`Nmax=2`, dimension 256). Use the actual finite-star hybridization and
chain coefficients. The independent shell calculation reproduces all
four direct solver correlators at the first 16 positive Matsubara
frequencies to within $6.6\times10^{-14}$. Accumulating each entire
residue with common logarithmic bin assignments reproduces the four
independently saved spectra with both cuts zero. Greater plus lesser
also agrees bin by bin.

With `keep=8`, compare each contraction with the full Lehmann dynamics
of the **same projected** Wilson Hamiltonian. The table gives maximum
absolute differences over the four correlators and Matsubara frequencies,
over the dynamical IFG values, and over the first moments of the four
unbinned correlators, respectively.

| Twist | FDM contraction | Correlators | IFG | First moment |
| --- | --- | ---: | ---: | ---: |
| 0.5 | Conventional | 0.11070 | 0.04409 | 0.08601 |
| 0.5 | Square root | 0.09264 | 0.04001 | 0.08811 |
| 1 | Conventional | 0.06975 | 0.03281 | 0.05781 |
| 1 | Square root | 0.08813 | 0.03266 | 0.06098 |

The square root makes the residues positive up to rounding. It reduces
the IFG error slightly at both twists, while the first-moment error grows.
The discarded states in the first shell contribute $2.09\times10^{-9}$
to the mixed zeroth moment at $z=1$; `customfdm` measures the kept space.
The projected dynamics here uses the original impurity operators. Projection
also changes the equations of motion, so its IFG value need not equal a
Dyson estimate using the bare chain.

### What cancellation survives broadening?

Use the mean of the two exact finite-chain self-energies at $z=0.5,1$
as a common reference. On the untruncated chain the two equations of motion
and Dyson's equation agree with IFG to within $2\times10^{-14}$ on the
Matsubara grid. The RMS error of the discrete IFG expansion evaluated
directly at these 16 frequencies is $1.11\times10^{-6}$ per twist
(averaging the answers) versus $2.56\times10^{-4}$ when pooling the
correlators first. FG and right FG give $9.75\times10^{-7}$ versus
$1.49\times10^{-4}$. The small errors of the per-twist results include
the logarithmic splitting of the Lehmann weights.

The table gives RMS errors against the same untruncated reference **after**
broadening. Reconstruct the Matsubara values by trapezoidal integration
of $-\mathrm{Im}\thinspace\Sigma/\pi$ divided by $i\omega_n-\omega$,
adding the static term. Use the 96-point mesh and peak kernel specified
below, with the short-chain temperature $T=0.05$. The first four rows use
untruncated data; the last four use `keep=8` and square-root FDM. The two
FG prescriptions coincide in these tests.

| Input and estimator | Discrete per twist | Discrete averaged | Continuous per twist | Continuous averaged |
| --- | ---: | ---: | ---: | ---: |
| Exact, `fg` and `fg-right` | 0.000591 | 0.000668 | 0.001493 | 0.001692 |
| Exact, `ifg` | 0.000591 | 0.000581 | 0.001216 | 0.000655 |
| Exact, `ifg-im` | — | — | 0.06252 | 0.06135 |
| Exact, `ifg-crossover` | — | — | 0.00877 | 0.00785 |
| Truncated, `fg` and `fg-right` | 0.01567 | 0.01556 | 0.01607 | 0.01675 |
| Truncated, `ifg` | 0.01484 | 0.01491 | 0.01459 | 0.01534 |
| Truncated, `ifg-im` | — | — | 0.05636 | 0.05511 |
| Truncated, `ifg-crossover` | — | — | 0.01860 | 0.01880 |

On doubling the mesh the first IFG row becomes 0.000824, 0.000877,
0.000879 and 0.000890. Thus a ranking based on the coarser integral
depends on quadrature. With truncation the corresponding errors are
0.01487, 0.01494, 0.01490 and 0.01493. Against full-excitation IFG for
the projected chain they are 0.01261, 0.01235, 0.01250 and 0.01231.
Even **before** broadening, the two discrete IFG errors with truncation
are 0.01470 and 0.01478 against ED, or 0.01310 and 0.01285 against the
projected reference. The difference between orders is small compared
with the error in the dynamics.

### Truncation, binning and averaging

For the longer flat-band test use the same impurity, `Nmax=7`, `keep=80`,
$T=0.01$, `bins=150`, and $z=0.5,1$. Conventional FDM at $z=1$ gives a
zeroth-moment error of only $1.22\times10^{-15}$, yet the negative electron
weights sum to $-0.001877$ and the sum of absolute differences of the two
mixed weights is 0.01232. Both defects vanish with the experimental
contraction. The maximum direct Matsubara Dyson residual grows from
0.00433 to 0.00545. At particle-hole symmetry ($\epsilon_d=-0.35$)
it grows from 0.00622 to 0.00751.

There is a direct causality violation in the conventional asymmetric
`standard/2` data. At $\epsilon=-0.7244359600749899$, the electron
weight is positive, $g=0.00749121$, but $i-lr/g=-6.90942\times10^{-6}$.
At $\epsilon+10^{-8}i$ the raw IFG imaginary part is **positive**, 690.942,
compared with $-3771.47$ for square-root FDM (`sqrt/4`).

The same conventional bins also give a zero of $G$ at
$0.395403107067024+0.001662429728898i$. The IFG residue there is
$0.00351310+0.00801903i$. To check the zero without analytic continuation
from the real axis, sum the poles in `standard/2` at
$c=0.395403107067+0.001662429729i$. With $R=10^{-8}$ and
$d_j=\lvert c-\epsilon_j\rvert$, all poles lie outside the disk. On its
boundary the constant plus the nonlinear terms in the Taylor expansion
of $G$ are bounded by

$$
\lvert G(c)\rvert+R^2\sum_j\frac{\lvert g_j\rvert}{d_j^2(d_j-R)}
<1.44\times10^{-11},
\qquad R\lvert G'(c)\rvert>10^{-6}.
$$

Thus the linear term dominates, and Rouché's theorem gives one zero in
the disk. Both mixed correlators have magnitude above 0.9 at the center
and vary by less than $1.4\times10^{-6}$ inside, using the bound
$R\sum_j\lvert l_j\rvert/[d_j(d_j-R)]$ and its right counterpart.
The zero therefore produces an uncancelled upper-half-plane pole.
These checks use the saved double-precision bins, summed at 50 decimal
digits. A causal real-pole expansion cannot represent this input exactly.

The two conventional truncated cases fail all six applicable discrete
calculations each. Even with square-root FDM, setting just one of
`discard_immediately` and `discard_trim` to $10^{-16}$ in the asymmetric
case breaks positivity in both discrete IFG orders. The remaining
rejection occurs for continuous per-twist `ifg-im`: the Gaussian kernel
with width 0.025 gives a zero denominator on twist 2. These failures are
recorded alongside successful calculations. For example, with conventional
FDM the continuous averaged FG and right FG give peak positive imaginary
parts of 0.00428 and 0.00474, respectively. Their mixed correlators differ.

For square-root FDM the excess IFG pole mass from averaging first is
$9.61334733\times10^{-7}$, equal to the variance of the measured
Hartree shifts to the digits shown. At 50, 150 and 600 bins per decade
the maximum per-twist difference between the pole expansion and IFG from
the solver's direct Matsubara data falls from $3.51\times10^{-5}$ through
$4.39\times10^{-6}$ to $2.80\times10^{-7}$. This tests binning separately
from the algebra on the saved measure.

The following damping values use 48 logarithmic frequencies per sign
from $10^{-4}$ to 4, peak-frequency crossover at $\omega_0=T$, width
$\alpha=0.3$ and no final thermal pass. The crossover estimator uses
$c=3T$, $w=3$. The two FG estimates coincide for these real Gram residues.

| Square-root FDM | Discrete per twist | Discrete averaged | Continuous per twist | Continuous averaged |
| --- | ---: | ---: | ---: | ---: |
| `fg` | 0.03710 | 0.05697 | 0.06054 | 0.06944 |
| `fg-right` | 0.03710 | 0.05697 | 0.06054 | 0.06944 |
| `ifg` | 0.03662 | 0.05643 | 0.04391 | 0.05358 |
| `ifg-im` | — | — | 0.004976 | 0.006257 |
| `ifg-crossover` | — | — | 0.004976 | 0.006257 |

The mean IFG pole mass before broadening is 0.12012. The trapezoidal area of
the broadened per-twist IFG density changes from 0.12114 to 0.12037 on
doubling the mesh. The corresponding damping changes by less than
$10^{-6}$; continuous per-twist damping changes to 0.04401.
The imaginary-only estimator gives areas of 0.03154 and 0.03423, while
the crossover gives 0.11912 and 0.12037. Small low-energy damping alone
is a poor accuracy criterion.

For discrete per-twist IFG, changing $N_z$ from 1 to 2 to 4 gives
0.04757, 0.03662 and 0.03342. At two twists widths 0.15 and 0.5 give
0.04859 and 0.02859. Moving the crossover to the output frequency at
the same $\omega_0$ gives 0.06463. Raising `keep` to 160 gives 0.03750;
also changing to $\Lambda=2$ and `Nmax=10` gives 0.01415. These short
chains remain sensitive to the Wilson energy scales.

In the 280-record sweep the postprocessors took 375 seconds in total
with peak resident memory of 19.1 MiB. The three-worker run on the
96-point asymmetric mesh took 0.48, 0.46, 2.99 and 1.60 seconds for
IFG in column order. Peak resident memory was 14.3, 13.9, 13.1 and
12.9 MiB. On the doubled mesh the times were 1.08, 1.03, 7.73 and
3.92 seconds. These are elapsed times of the CLI including I/O and
reconstruction, excluding the solver. Other tests ran concurrently
during part of this sweep. Discrete IFG uses one KK
transform for this real scalar example, versus four per set of continuous
correlators. The root search is quadratic in the distinct pole count;
these timings need not extrapolate to a finer binning or more orbitals.

### Semicircular SIAM

The [published archive](https://zenodo.org/records/22829586) supplies
14,165 poles with positive residues for $U=2$, $D=1$, $\Gamma(\omega)=\sqrt{1-\omega^2}/2$,
$\epsilon_d=-1$, $\Lambda=1.7$. Apply the same analysis to those poles
and to our four twists with `Nmax=48`, `bins=150`, `emin=1e-11`,
`xmax=12` and $T=2\times10^{-5}$. The tabulated bath has 4096 nonzero
frequency knots. The local calculation uses the experimental contraction;
the conventional per-twist extraction failed the residue checks at all
three truncations. The paper uses 5,000 multiplets and exploits both
charge and spin SU(2). Our QS implementation uses charge U(1) and spin
SU(2), so the retained multiplet counts are not directly comparable.

For poles $(\epsilon_j,w_j)$ evaluate

$$
Z_\lambda = \left(1+\sum_j\frac{w_j}{\epsilon_j^2+\lambda^2}\right)^{-1},
\qquad
R(\sigma)=\pi\sum_j w_j\frac{\exp[-\epsilon_j^2/(2\sigma^2)]}{\sqrt{2\pi}\sigma}.
$$

Use all poles for $Z_\lambda$. Only for the Gaussian fit, omit terms
with both absolute energy and weight at most $10^{-14}$, following the
archive script. Fit $R(\sigma)=C\sigma^2+3C'\sigma^4$ in log space
with bisquare reweighting, using eleven nested open intervals with
lower limits from $10^{-3}$ to $10^{-2.5}$ and upper limit $10^{-2}$.
The table gives the median over accepted windows and the range across
**all** windows. The ranges measure sensitivity to the fitting interval.
The archive's renormalized perturbation theory values are $C=4.98662$
and $Z=0.368324$.

| Poles | $C$ | Window range | $Z_{10^{-5}}$ | $Z_{10^{-4}}$ | $Z_{10^{-3}}$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Published | 4.976 | 4.957–5.010 | 0.36504 | 0.36989 | 0.37098 |
| 160, per twist | 40.350 | 26.377–63.722 | 0.02393 | 0.15689 | 0.35216 |
| 160, pooled | 30.650 | 20.308–48.009 | 0.03260 | 0.18994 | 0.36657 |
| 400, per twist | 7.263 | 6.069–9.340 | 0.20843 | 0.35624 | 0.38417 |
| 400, pooled | 5.244 | 4.963–5.824 | 0.31878 | 0.37878 | 0.38669 |
| 800, per twist | 5.457 | 5.144–6.106 | 0.30885 | 0.37168 | 0.38002 |
| 800, pooled | 5.034 | 4.904–5.287 | 0.34582 | 0.37656 | 0.38054 |

At `keep=800` the individual $C$ estimates in twist order
$0.25,0.5,0.75,1$ are 7.278, 5.090, 4.756 and 4.742. At `keep=400`
the first twist gave 13.138. All twists are retained. The per-twist
average has unit mass at every truncation, yet the mass below
$10^{-5}$ in absolute energy at `keep=800` is $4.29\times10^{-11}$
versus $2.13\times10^{-12}$ for the published poles. This explains
the sensitivity of $Z_\lambda$ to small cutoffs. The fit has no finite
temperature intercept; the local $C$ is an effective coefficient in
the stated windows. Omitting only the first twist as a sensitivity check
would give $C=4.863$ at `keep=800`. That twist accounts for 88% of the
weight below $10^{-5}$.

The difference between extraction orders can be isolated exactly. At a
common complex frequency define $a_z=F_z^L/G_z$, $b_z=F_z^R/G_z$,
$a=\overline{F^L}/\overline G$ and $b=\overline{F^R}/\overline G$.
Expanding the product gives the scalar identity

$$
\Sigma_{\mathrm{pooled}}-\overline{\Sigma_z}
=\overline{G_z(a_z-a)(b_z-b)}.
$$

There is no complex conjugation. Even when all Hartree shifts coincide,
the right side need not vanish at low frequencies. At `keep=800` it gives
$3.472\times10^{-6}i$ at $i\pi T$ and agrees with the difference of the
two pole expansions to within $3.3\times10^{-16}$ across the 16 frequencies.
Pooling reduces the mass below $10^{-5}$ to $1.64\times10^{-11}$. At
$\sigma=10^{-3}$, $R(\sigma)/\sigma^2$ decreases from 10.90 to 7.34,
compared with 5.33 for the published poles. Since $Z_\lambda$ weights
this region strongly, the reduction also raises $Z_{10^{-4}}$ and
moves it farther from the reference. At $\lambda=10^{-7}$ the per-twist
and pooled values fall to 0.0740 and 0.1321, respectively. Neither is
a controlled extrapolation to $T=0$.

### DMFT

The scalar comparison uses the Jamova `tests/ifg.py` reduced Bethe
fixture: $D=1$, $U=1$, target filling 1, initial $\mu=0.5$, $T=0.01$,
$\Lambda=2$, two twists, `keep=192`, `keepenergy=8`, `Nmax=22`,
`bins=80`, linear mixing 0.5 and `broaden_ratio=1.22`. The semicircular
DOS is tabulated on a uniform grid and normalized per spin. Use the
peak-frequency kernel, $\alpha=0.3$, and a final thermal width $0.2T$.
The first USED bath has 130 frequencies, the smallest positive one
being $1.18859\times10^{-4}$. On these identical square-root FDM data
all 16 applicable combinations ran. The CLI and the final Jamova runs
gave identical real and raw imaginary IFG values at all 130 points for
every order.

| Fixed-bath damping | Discrete per twist | Discrete averaged | Continuous per twist | Continuous averaged |
| --- | ---: | ---: | ---: | ---: |
| `fg` | −0.027780 | −0.027605 | −0.118182 | −0.114659 |
| `fg-right` | −0.027780 | −0.027605 | −0.118182 | −0.114659 |
| `ifg` | 0.002560 | 0.002555 | 0.020176 | 0.019742 |
| `ifg-im` | — | — | 0.000445 | 0.000445 |
| `ifg-crossover` | — | — | 0.000445 | 0.000445 |

Both FG variants violate causality in every order. On feeding them back
with the usual lattice floor, all eight runs failed the unchanged weight
gate (0.9567–0.9599 versus $1\pm0.005$). Both continuous IFG variants
reached iteration 2. The integrated damping divided by $\pi$ was
0.0845–0.0855 for `ifg-im` and 0.2516 for `ifg-crossover`, compared
with the half-filled IFG moment 0.25.

The IFG histories below use the same mesh refinement policy and stopping
conditions (`conveps=1e-8`, `convwindow=2`, `maxiter=4`). Feedback changes
the baths and hence the later meshes. The first four rows use square-root
FDM; the control uses conventional FDM and both mixed correlators.
$Z_{\rm mesh}$ denotes the inverse of one minus the central secant slope
of the real self-energy. The last two columns give the final successive
lattice spectral difference and the lattice–impurity Dyson discrepancy.

| Order | Damping, iterations 1–4 | Final filling | $Z_{\rm mesh}$ | `DIFFS_C` | `DIFFS_LatLoc` |
| --- | --- | ---: | ---: | ---: | ---: |
| Discrete per twist | 0.002560, 0.000312, 0.000692, 0.000998 | 0.999997 | 0.785 | 0.00832 | 0.01838 |
| Discrete averaged | 0.002555, 0.000304, 0.000711, 0.000979 | 0.999996 | 0.783 | 0.00798 | 0.01826 |
| Continuous per twist | 0.020176, 0.004885, 0.005894, 0.003181 | 1.006606 | 0.938 | 0.01661 | 0.02129 |
| Continuous averaged | 0.019742, 0.004683, 0.006102, 0.003699 | 1.006875 | 0.940 | 0.01701 | 0.02084 |
| Conventional, continuous averaged | 0.019333, 0.003636, 0.003705, 0.001241 | 0.999931 | 0.870 | 0.01239 | 0.01989 |

**None converged.** Repeating both discrete runs with the final root
finder changed the reported damping by at most $4.4\times10^{-19}$ over
the four iterations. The filling, $Z_{\rm mesh}$ and both spectral
differences were unchanged. At iteration 4 the conventional control had a maximum
positive imaginary part of $9.87\times10^{-5}$; the other four had none.
The difference between discrete and continuous extraction dominates
the effect of twist averaging on the initial bath.

For the two-orbital test use Struktura's `examples/jamova-matrix/prepare.py`
with `pam-isotropic --pilot` (template and destination as positional
arguments), `--sigma-order discrete-per-z --fdm-sqrt`, then set `keep=80`,
`keepmin=1`, `Nmax=5` and `bins=60` in `[param]`. The 72-point, one-twist
pilot at $T=0.02$ tests matrix extraction, reciprocity, lattice completion
and managed restart. After two iterations the filling is 1.6320 for a
target of 1.5, the bath residual is 0.6274 and the Dyson spectral residual
is 0.1529. This tests the interface well away from convergence. Withholding
one mixed spectrum prevents resume in both scalar and matrix runs.
The CLI reproduced both raw self-energy matrices to $3.4\times10^{-16}$.
For the second iteration the IFG, FG and right FG matrix pole expansions
agree with direct rational evaluation to $2.5\times10^{-15}$ or better
at 20 imaginary frequencies.
Independent integration with Struktura's `check_pam_lattice.py` reproduces
the reported bath and direct spectral residuals to $10^{-13}$ in both
iterations. `check_impurity.py --equal-time` finds unit electron moments
to $2.1\times10^{-15}$, but first-moment errors as large as 0.1263 and
0.1115, respectively. The small pilot has substantial dynamical errors.

### Assessment

The discrete algebra passes independent checks on admissible inputs.
Per-twist extraction preserves each twist's moment and can substantially
change the low-frequency damping. The semicircular test favors pooling for
$C$ at the largest local truncation and per-twist extraction for
$Z_{10^{-4}}$. Neither result establishes a general accuracy advantage.
Keep `fdm_sqrt` experimental and the existing production choices in place.
The downstream runs used isolated macOS compatibility builds; release
qualification on Jamova's supported Linux x86-64 platform remains open.
