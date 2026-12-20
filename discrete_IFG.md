# Discrete FG and IFG: pole extraction and validation

**Discrete IFG preserves causality for positive semidefinite joint
residues.** It also lets us measure the low-energy damping without
mixing frequencies in a nonlinear estimator. In the flat-band SIAM,
extracting IFG before Gaussian convolution gave a Fermi-liquid coefficient
within about 2% of the fixed-point estimate. Convolving the correlators
first nearly tripled the apparent slope.

The [recommendations by observable](docs/docs/siam-self-energy.md#recommendations-by-observable)
cover the FDM contraction, estimator, broadening and twist averaging.
Conventional FG gave the smaller Matsubara error at $T=10^{-3}D$.
For the [low-temperature curvature](docs/docs/siam-fermi-liquid.md)
use square-root FDM and `discrete-per-z` IFG. Pooling had little effect
on that coefficient in the flat-band test, but changed both $C$ and $Z$
in the [semicircular SIAM](#semicircular-siam). None of the short
[DMFT comparisons](#dmft) reached convergence.

See the [workflow guide](docs/docs/solver-workflow.md#self-energy-extraction)
for commands and the [scientific tests](test/scientific/README.md#discrete-self-energy)
for reproduction. The results below use double precision, macOS arm64,
Accelerate, one BLAS thread, QS templates and equal twist weights.

## What pole extraction preserves

The initial flat-band sweep gave 215 successes in 280 records. For every
successful discrete calculation, the pole expansion agreed with direct
evaluation on the **same bins** within $2.44\times10^{-15}$ on the
Matsubara grid. Of the remaining records, 48 combined a discrete order
with a prescription requiring continuous densities and 17 failed
residue or denominator checks.

Following [Zacinskis et al., Sec. III and Appendix B.3](https://arxiv.org/html/2605.04974v1)
(Appendix C.3 in [v2](https://arxiv.org/html/2605.04974v2)), order the
$n$ electron operators $d_i$ before the $n$ commutators
$q_i=[d_i,H_{\mathrm{int}}]$. At complex frequency $\zeta$ and twist $z$,
with static Hartree–Fock matrix $H_z$,

$$
\widetilde G_z(\zeta)=
\begin{pmatrix}G_z&F_z^R\cr F_z^L&I_z\end{pmatrix}
=\sum_j\frac{W_{zj}}{\zeta-\epsilon_{zj}},
\qquad
\Sigma_z=H_z+I_z-F_z^L G_z^{-1}F_z^R.
$$

After merging exactly coincident energies, a scalar residue with rows
$(g,r)$ and $(l,i)$ contributes $i-lr/g$ at the original energy for
$g>0$. An empty electron row and column leave $i$ intact. The zeros
$x$ of $G$ interlace its positive-weight poles and contribute
$-F^L(x)F^R(x)/G'(x)$. Both contributions are nonnegative for Hermitian
positive semidefinite residues. Dividing bin weights would miss the
second contribution entirely. Matrix IFG applies successive scalar
Schur complements to the electron orbitals.

The atomic test gives $1+1/\zeta$ for $U=2$ at half filling. Independent
complex one-, two- and three-orbital projections, including basis rotations,
agree with the extracted poles and with direct evaluation. The two-orbital
interacting atom also passes the independent Dyson test with the saved-bin
tolerance $2\times10^{-7}$. In the free SIAM all four IFG orders give zero.

A sensitive case is $G=\zeta/(\zeta^2-1)+g/\zeta$,
$F^L=F^R=\sqrt{g}/\zeta$, $I=1/\zeta$. The two zeros are
$\pm\sqrt{g/(1+g)}$ and each carries weight $1/[2(1+g)]$.
Evaluating the shifted background by direct subtraction can lose both
weights. The [root finder](tools/solver_workflow/poles.cc) works in
offsets from the nearer endpoint, separates the background from its
change with displacement and uses a local quadratic step near a weak
pole. Farther away it uses the full Newton derivative. The
[regressions](tools/solver_workflow/tests/self_energy.cc) include
$g=10^{-200}$ and a four-pole case with a zero near mid-gap.

## Finite-chain dynamics

For the short-chain reference take $D=1$, $U=0.7$, $\epsilon_d=-0.17$,
flat $\Gamma=0.08$, $\Lambda=3$, $T=0.05$, and three bath sites
(`Nmax=2`, dimension 256). Use the actual finite-star hybridization and
chain coefficients. The independent shell calculation reproduces all
four direct solver correlators at the first 16 positive Matsubara
frequencies to within $6.6\times10^{-14}$. Accumulating each entire
residue with common logarithmic bin assignments reproduces the four
independently saved spectra with both cuts zero. Greater plus lesser
also agrees bin by bin.

With `keep=8`, the reference is the [full Lehmann dynamics](https://arxiv.org/abs/2006.16488)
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

### Real-frequency line shape

**Extract and average the self-energies before smoothing** to reproduce
the mean finite-chain spectrum. For the two untruncated chains this
gave 0.27% integrated error for IFG at Gaussian width $\eta=T$.
The other three IFG orders gave 19.6–22.0%.

The reference $R_{\rm ED}$ is the mean of the two exact Dyson damping
curves $-\mathrm{Im}\thinspace\Sigma^R_z$ convolved with
$K_\eta(\omega)=\exp[-(\omega/\eta)^2]/(\sqrt{\pi}\eta)$.
The table gives the integrated absolute error relative to the reference
weight, $\int\lvert R-R_{\rm ED}\rvert\thinspace d\omega/\int R_{\rm ED}\thinspace d\omega$,
in percent on $[-1,1]$.
All comparisons use the same untruncated reference at the indicated
resolution. The NRG inputs have 150 bins per decade.

| Input | $\eta/T$ | Estimator | Discrete per twist | Discrete pooled | Continuous per twist | Continuous pooled |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Untruncated | 1 | IFG | 0.27 | 19.63 | 20.03 | 22.01 |
| Untruncated | 1 | FG | 0.28 | 15.23 | 19.46 | 18.62 |
| Untruncated | 2 | IFG | 0.047 | 6.56 | 7.24 | 11.13 |
| `keep=8` | 1 | IFG | 48.01 | 47.33 | 53.04 | 51.05 |
| `keep=8` | 1 | FG | 53.59 | 55.95 | 58.66 | 57.92 |
| `keep=8` | 2 | IFG | 33.61 | 30.42 | 35.02 | 32.33 |

With `keep=8` and square-root FDM, truncation dominates and pooling
slightly improves IFG. Even without truncation, continuous per-twist
FG gives negative damping at some frequencies for $\eta=T$.
This tests the shape of a finite spectrum at specified resolution;
it cannot select a width for a continuum bath.

The [full comparison](docs/docs/data/siam/finite-chain.dat) includes
$\eta=4T$, `ifg-im` and `ifg-crossover` ($c=3T$, $w=3$).
We evaluate the ED convolution
on $\mathrm{Im}\thinspace\zeta=\eta$, checking Dyson against $F^L/G$,
and use the analytic Gaussian transform for the continuous estimators.
Doubling the integration grid from 2,048 to 4,096 intervals changed every
relative error by less than 0.002 percentage points.

### Matsubara comparison after broadening

**Per-twist extraction works particularly well on untruncated chains.**
Against the mean exact self-energy at $z=0.5,1$, the 16-frequency
Matsubara RMS error from binned IFG is $1.11\times10^{-6}$ for the
mean of the two estimates and $2.56\times10^{-4}$ for pooled inputs.
Both FG orientations give $9.75\times10^{-7}$ and $1.49\times10^{-4}$.
Before binning, the equations of motion and Dyson inversion agree
with IFG within $2\times10^{-14}$.

With `keep=8` and square-root FDM the corresponding IFG errors are
0.01470 and 0.01478. Truncation now dominates. The table shows the
same comparison **after** broadening and trapezoidal integration back
to the Matsubara axis (96-point peak kernel below, $T=0.05$).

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

Doubling the mesh changes the first IFG row to 0.000824, 0.000877,
0.000879 and 0.000890, reversing the ordering of the first two
columns. The truncated IFG errors range from 0.01487 to 0.01494, or
0.01231 to 0.01261 against full-excitation IFG on the projected chain.

## An upper-half-plane pole

**Conventional FDM can give a self-energy that has no real-pole
representation.** For the same impurity with `Nmax=7`, `keep=80`,
$T=0.01$, `bins=150` and $z=1$, the electron zeroth-moment error is
only $1.22\times10^{-15}$. Yet negative electron weights sum to
$-0.001877$ and the absolute differences of the mixed weights to 0.01232.

In the `standard/2` bins at $\epsilon=-0.7244359600749899$, the electron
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

### Effect of the density contraction and trimming

For transition amplitudes $A$ to a fixed discarded state, a kept-state
projector $P_k$ and reduced density matrix $\rho$, the experimental
`fdm_sqrt=true` contraction replaces

$$
A^\dagger P_k\rho A
\quad\longrightarrow\quad
A^\dagger\sqrt{\rho}\thinspace P_k\sqrt{\rho}\thinspace A .
$$

These Gram matrices preserve the sum over $k$. They change the
energy-resolved dynamics when $P_k$ and $\rho$ do not commute. Both
spectral defects above disappear, while the maximum Matsubara Dyson
residual grows from 0.00433 to 0.00545 (0.00622 to 0.00751 at
$\epsilon_d=-0.35$).

The 17 rejections in the sweep have three causes:

- Conventional truncated FDM failed all six discrete combinations at
  both impurity levels. Broadening could still give positive imaginary
  parts, reaching 0.00428 for pooled FG and 0.00474 for right FG.
- Setting either `discard_immediately` or `discard_trim` alone to
  $10^{-16}$ broke positivity in both square-root IFG orders in the
  asymmetric case. Keep both thresholds at zero.
- Continuous per-twist `ifg-im` encountered a zero denominator for a
  Gaussian of width 0.025 on twist 2.

## Binning, averaging and resolution

For the asymmetric case at $z=0.5,1$, 50, 150 and 600 bins per decade
give maximum per-twist differences of $3.51\times10^{-5}$,
$4.39\times10^{-6}$ and $2.80\times10^{-7}$ between square-root IFG
pole sums and direct solver Matsubara data. With normalized electron
weight and correct mixed moments, pooling adds
$\overline{H_z^2}-\overline{H_z}^2$ to the IFG mass, here
$9.61334733\times10^{-7}$.

Here and in the DMFT tables, damping means the **raw**
$-\mathrm{Im}\thinspace\Sigma$ at the first positive mesh point.
This test uses 48 logarithmic frequencies per sign from $10^{-4}$ to 4,
peak-frequency crossover at $\omega_0=T$, $\alpha=0.3$ and no final
thermal pass. The crossover estimator uses $c=3T$, $w=3$.

| Square-root FDM | Discrete per twist | Discrete averaged | Continuous per twist | Continuous averaged |
| --- | ---: | ---: | ---: | ---: |
| `fg`, `fg-right` | 0.03710 | 0.05697 | 0.06054 | 0.06944 |
| `ifg` | 0.03662 | 0.05643 | 0.04391 | 0.05358 |
| `ifg-im` | — | — | 0.004976 | 0.006257 |
| `ifg-crossover` | — | — | 0.004976 | 0.006257 |

- **Mass.** Doubling the mesh brings the integrated discrete per-twist
  IFG density from 0.12114 to 0.12037 (pole mass 0.12012). `ifg-im`
  gives 0.03154 and 0.03423; `ifg-crossover` gives 0.11912 and 0.12037.
- **Resolution.** Discrete per-twist IFG damping is 0.04757, 0.03662
  and 0.03342 for one, two and four twists. At two twists, widths
  0.15 and 0.5 give 0.04859 and 0.02859. Using the output-frequency
  crossover at width 0.3 gives 0.06463. Raising `keep` to 160 gives
  0.03750; also changing to $\Lambda=2$ and `Nmax=10` gives 0.01415.
- **Cost.** The 280-record sweep took 375 s of postprocessing with
  peak memory 19.1 MiB. With three workers the four IFG orders above
  took 0.48, 0.46, 2.99 and 1.60 s in column order, including I/O.
  Other tests ran concurrently during part of the sweep. Discrete IFG
  uses one Kramers–Kronig transform here, continuous IFG four per set of
  correlators. The root search scales quadratically in the pole count.

## Semicircular SIAM

**The preferred order depends on the observable.** At `keep=800`
pooling brought the fitted $C$ closer to the published value, while
per-twist extraction gave a closer $Z_{10^{-4}}$.
This comparison uses a different bath and a fit constrained to zero
intercept. The resulting $C$ is an effective coefficient over the
specified windows at finite temperature.

The [published archive](https://zenodo.org/records/22829586) supplies
14,165 poles with positive residues for $U=2$, $D=1$, $\Gamma(\omega)=\sqrt{1-\omega^2}/2$,
$\epsilon_d=-1$, $\Lambda=1.7$. Apply the same analysis to those poles
and to our four twists with `Nmax=48`, `bins=150`, `emin=1e-11`,
`xmax=12` and $T=2\times10^{-5}$. The tabulated bath has 4096 nonzero
frequency knots. The local calculation uses the experimental contraction;
the conventional per-twist extraction failed the residue checks at all
three truncations. The [published SIAM calculations](https://arxiv.org/html/2605.04974v2#S4.SS2)
use zero temperature, up to 4,000 multiplets and both charge and spin
SU(2). Our QS implementation uses charge U(1) and spin SU(2), so the
retained multiplet counts are not directly comparable.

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
the sensitivity of $Z_\lambda$ to small cutoffs. Omitting the first twist
would give $C=4.863$ at `keep=800`. That twist accounts for 88% of
the weight below $10^{-5}$.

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

**Direct Matsubara check.** At `keep=800` the
[one- and three-frequency estimates](docs/docs/siam-fermi-liquid.md#quasiparticle-weight)
from unbinned square-root IFG are $Z_0=0.36679$ and $Z_{012}=0.38019$.
Pooling gives 0.37438 and 0.38025, respectively. For FG the mean
$-\mathrm{Im}\thinspace\Sigma(i\pi T)$ is negative at all three
truncations with either contraction. The [individual comparisons](docs/docs/data/siam-fl/quasiparticles.dat)
include both orders and the number of twists with the wrong sign.

## DMFT

**Jamova and `nrg-selfenergy` agreed at all 130 points for all four
full IFG orders on the same initial bath.** All 16 applicable
estimator/order combinations ran on these square-root FDM inputs.
Both FG orientations gave negative damping in every order. The
explicit raw output is essential for this check because the lattice
step applies a floor.

The scalar comparison uses the Jamova `tests/ifg.py` reduced Bethe
fixture: $D=1$, $U=1$, target filling 1, initial $\mu=0.5$, $T=0.01$,
$\Lambda=2$, two twists, `keep=192`, `keepenergy=8`, `Nmax=22`,
`bins=80`, linear mixing 0.5 and `broaden_ratio=1.22`. The semicircular
DOS is tabulated on a uniform grid and normalized per spin. Use the
peak-frequency kernel, $\alpha=0.3$, and a final thermal width $0.2T$.
The first USED bath has 130 frequencies, the smallest positive one
being $1.18859\times10^{-4}$.

| Fixed-bath damping | Discrete per twist | Discrete averaged | Continuous per twist | Continuous averaged |
| --- | ---: | ---: | ---: | ---: |
| `fg`, `fg-right` | −0.027780 | −0.027605 | −0.118182 | −0.114659 |
| `ifg` | 0.002560 | 0.002555 | 0.020176 | 0.019742 |
| `ifg-im` | — | — | 0.000445 | 0.000445 |
| `ifg-crossover` | — | — | 0.000445 | 0.000445 |

With feedback all eight FG runs failed the spectral weight check
(0.9567–0.9599 versus $1\pm0.005$). Both continuous IFG variants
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

None converged in four iterations. At iteration 4 the conventional
control had a maximum positive imaginary part of $9.87\times10^{-5}$;
the four square-root runs had none.

### Two-orbital pilot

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

The downstream runs used isolated macOS compatibility builds; release
qualification on Jamova's supported Linux x86-64 platform remains open.
