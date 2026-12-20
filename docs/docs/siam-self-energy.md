# Choosing a self-energy estimator

**Use FG for the first few Matsubara points** in the [flat-band Anderson
model](#physical-problem) at $T=10^{-3}D$. With conventional full-density-matrix
(FDM) dynamics, the eight-frequency RMS distance from continuum CT-HYB
was $9.35\times10^{-5}D$ for FG and $2.94\times10^{-4}D$ for IFG.
FG also came closer on identical Wilson chains.

**Use full IFG for causal poles, the leading moment and Fermi-liquid
curvature.** With square-root FDM, `discrete-per-z` IFG gave a damping
curvature within about 2% of the low-temperature fixed-point estimate.
The absolute damping at zero frequency remains uncertain.

## Recommendations by observable

The eight-frequency tests of $\Sigma$ and $G$ use $T=10^{-3}D$
($1.9T_K^\chi$). The tests of the damping curvature $C$, low-temperature
real part and quasiparticle weight $Z$ reach $10^{-6}D$ ($0.0019T_K^\chi$).
The mean column shows what to average over twists. For $\Sigma_z$,
form the estimator at each twist and use the mean self-energy for
fits, $Z$ and the continuum Dyson reconstruction.

| Target | FDM | Estimate | Broaden | Mean | Check |
| --- | --- | --- | --- | --- | --- |
| [$\Sigma(i\omega_m)$, 8 points](#accuracy-on-the-matsubara-axis) | Conventional | FG | No | $\Sigma_z$ | Right FG |
| [$C$ on the real axis](siam-fermi-liquid.md#measuring-the-two-slopes) | Square root | Full IFG | Last | $\Sigma_z$ | Fit intercept |
| [$C$ from Matsubara](siam-fermi-liquid.md#direct-matsubara-estimates) | Either | Full IFG | No | $\Sigma_z$ | Three points |
| [Low-$T$ $\mathrm{Re}\thinspace\Sigma(i\pi T)$](siam-fermi-liquid.md) | Conventional | FG | No | $\Sigma_z$ | Energy levels |
| [$Z$, three points](siam-fermi-liquid.md#quasiparticle-weight) | Either | FG | No | $\Sigma_z$ | Sign and IFG |
| [$Z$ from $i\pi T$ alone](siam-fermi-liquid.md#quasiparticle-weight) | Either | Full IFG | No | $\Sigma_z$ | Cutoff and $T$ |
| [Causal poles](#moments-and-causality) | Square root | Full IFG | No | $\Sigma_z$ | Positivity |
| [Leading moment](#moments-and-causality) | Either | Full IFG | No | $S_{1,z}$ | Charge $n_z$ |
| [$G(i\pi T)$ or $G(\beta/2)$](#static-observables-and-imaginary-time) | Conventional | Direct $G$ | No | $G_z$ | FG + Dyson |
| [$G(i\omega_m)$, 8 points](#accuracy-on-the-matsubara-axis) | Conventional | FG + Dyson | No | $\Sigma_z$ | Direct $G$ |
| [Static averages](#static-observables-and-imaginary-time) | Either | FDM trace | No | Values | Cutoff |
| [Spectrum (default)](#processing-order) | Conventional | Full IFG | First | Inputs | Sign, width |

For continuum $G$ at `keepenergy=10`, direct measurement leads at
$i\pi T$ by only 1.2 Monte Carlo standard errors. FG plus Dyson leads
over eight frequencies by 1.4. For charge and double occupancy, take
the trace even when using a reconstructed $G$ for spectroscopy.

### Four independent choices

1. **FDM contraction.** Conventional (`fdm_sqrt=false`, default) gave
   smaller Matsubara errors at $T=10^{-3}D$. The experimental
   [square root](parameter-reference.md#spectral-binning-patching-and-formatting)
   (`fdm_sqrt=true`) makes the joint spectral weights positive semidefinite
   before trimming. Changing it requires a solver run. For poles, keep
   `discard_immediately=0` and `discard_trim=0` and run `--diagnostics`.
2. **Estimator.** [FG](#the-self-energy-trick) uses one mixed correlator:
   $F^L/G$ (`fg`) or $F^R/G$ (`fg-right`). Full `ifg` uses both, the
   composite correlator and the Hartree term. It preserves the leading moment and gives
   nonnegative pole weights on admissible inputs. FG can give signed
   weights on the same input. Reserve `ifg-im` and `ifg-crossover`
   for comparisons: these continuous scalar prescriptions
   [lose weight](#why-the-imaginary-part-prescriptions-lose-weight).
3. **Broadening.** On the imaginary axis use [direct `fdmmats=true`
   data](solver-workflow.md#matsubara-frequencies); `--probes` evaluates
   saved bins instead. Both bypass pole extraction and broadening. On the
   real axis `discrete` extracts poles and broadens last; `continuous`
   broadens the correlators first. For $C$, use the same Gaussian
   widths at both temperatures.
4. **Twist averaging.** Start with `per-z` to average the individual
   self-energies. Compare with `averaged`, which pools the
   correlators before estimation. The [difference](#processing-order)
   depends on the bath and observable.

**For a new bath**, [save all four correlators](solver-workflow.md#correlators-and-solver-settings)
as bins and direct Matsubara values. This lets you change estimator,
width and averaging order without rerunning NRG. Check the sign of
$-\mathrm{Im}\thinspace\Sigma$ at each twist before any clipping.
A negative value beyond roundoff on the real axis or at a positive
Matsubara frequency rules out a causal scalar self-energy. A positive
value alone cannot establish causality.

For spectra, `nrg-selfenergy` defaults to `ifg` with `continuous-averaged`.
At fixed width on the same admissible inputs, compare `continuous-per-z`
with the default to test pooling and with `discrete-per-z` to test
broadening order. Comparing the latter with `discrete-averaged` tests
pooling before pole extraction. Vary width and truncation separately.
These tests leave open the
[absolute zero-frequency rate](siam-fermi-liquid.md#how-reliable-is-the-absolute-rate)
and the preferred order for [converged DMFT](https://github.com/rokzitko/nrgljubljana/blob/master/discrete_IFG.md#dmft).

[Workflow examples](solver-workflow.md#self-energy-extraction) cover all
four orders, complex frequencies and matrix inputs.

## Physical problem

We use the spin-degenerate single-impurity Anderson model (SIAM) with
half-bandwidth $D=1$, $k_B=1$, $\mu=0$, $U=0.1$ and
$\epsilon_d=\delta-U/2=-0.045$ ($\delta=0.005$). The hybridization width
per spin is $\Gamma=0.01$ inside the band and zero outside. For
$\mathrm{Im}\thinspace\zeta>0$,

$$
H_{\rm imp}=\epsilon_d(n_\uparrow+n_\downarrow)+U n_\uparrow n_\downarrow,
\qquad
\Delta(\zeta)=\frac{\Gamma}{\pi}\log\frac{\zeta+1}{\zeta-1}.
$$

Both benchmarks use `QS` symmetry, Z discretization, $\Lambda=2$,
eight equally weighted twists $z=j/8$ ($j=1,\ldots,8$), `keep=10000`
and `keepenergy=10` unless specified. The energy cutoff controls
truncation. Here $T=0.001$, $\beta=1000$ and $T/T_K^\chi\simeq1.9$.
The [low-temperature benchmark](siam-fermi-liquid.md) reaches
$T/T_K^\chi\simeq0.0019$. The estimator comparisons apply to these
parameters and observables.

## The self-energy trick

Measure the interaction commutator $q=[d_\sigma,H_{\rm int}]=U n_{-\sigma}d_\sigma$
alongside the electron $d_\sigma$. The ordered Green functions of
$(d_\sigma,q)$ and the two estimators are

$$
M=\begin{pmatrix}G&F^R\cr F^L&I\end{pmatrix},
\qquad
\Sigma_{\rm FG}=\frac{F^L}{G},
\qquad
\Sigma_{\rm IFG}=H+I-\frac{F^L F^R}{G}.
$$

Here $H=Un/2$ is the measured Hartree term. The charge $n$ includes
both spins; $G$ and $\Sigma$ refer to one spin. In the exact scalar
problem $F^L=F^R=G\Sigma$. FG obtains $\Sigma$ from one mixed correlator
without subtracting two inverse propagators. [Full IFG](https://arxiv.org/abs/2202.04063)
uses both orientations and the composite correlator $I$. Compute
$\Sigma_z$ at each twist and use the known continuum bath to reconstruct

$$
G_{\rm rec}(\zeta)=
\frac{1}{\zeta-\epsilon_d-\Delta(\zeta)-\overline{\Sigma_z(\zeta)}} .
$$

This restores the continuum hybridization while retaining the interaction
self-energy from NRG. For a comparison on identical baths, use each
chain's own $\Delta_z$ and $\Sigma_z$ in the denominator, then average
the resulting $G_z$.

## Accuracy on the Matsubara axis

We solved the continuum and each of the eight Wilson chains by
continuous-time hybridization expansion (CT-HYB). The reference uses
the segment solver CTSEG and Dyson inversion of its mean $G$.
For $X=G,\Sigma$ we compare the mean complex responses at
$\omega_m=(2m+1)\pi T$:

$$
R_X=\sqrt{\frac{1}{8}\sum_{m=0}^7
\lvert X(i\omega_m)-X_{\rm CT}(i\omega_m)\rvert^2}.
$$

These are **unbroadened** results. The columns compare with the continuum
(cont) and with the mean of the eight matched Wilson chains (chain).
Parentheses give one Monte Carlo standard error
in the last digits. The distances include reference noise, with RMS
$3.24\times10^{-5}$ for the continuum Dyson self-energy.

| FDM | Estimator | $10^4 R_\Sigma^{\rm cont}$ | $R_G^{\rm cont}$ | $10^4 R_\Sigma^{\rm chain}$ | $R_G^{\rm chain}$ |
| --- | --- | ---: | ---: | ---: | ---: |
| Conventional | FG | 0.935(146) | 0.052(12) | 1.20(16) | 0.067(10) |
| Conventional | Right FG | 0.941(145) | 0.052(12) | 1.20(16) | 0.067(10) |
| Conventional | IFG | 2.94(18) | 0.117(11) | 3.40(17) | 0.1341(98) |
| Conventional | Direct $G$ / Dyson | 3.52(15) | 0.0764(59) | 3.12(14) | 0.0629(44) |
| Square root | FG, either side | 1.19(15) | 0.065(12) | 1.47(16) | 0.080(10) |
| Square root | IFG | 3.64(18) | 0.143(11) | 4.11(17) | 0.1596(97) |
| Square root | Direct $G$ / Dyson | 4.25(15) | 0.0897(56) | 3.86(14) | 0.0766(43) |

The direct rows average measured $G_z$ and, separately, its Dyson
inverse $\zeta-\epsilon_d-\Delta_z-1/G_z$. For conventional FDM, the
paired difference $10^4(R_{\Sigma,\rm IFG}-R_{\Sigma,\rm FG})$ is
$2.005\pm0.115$ against the continuum. Nearly all of FG's advantage
comes from the imaginary part. The real-part RMS distances are
$3.63\times10^{-5}$ for FG and $3.64\times10^{-5}$ for IFG.

![NRG minus continuum CTSEG for both components of the self-energy and Green function at the first eight frequencies](images/siam/matsubara.png)

The grey bands show one standard error of the reference. At $i\pi T$,
CTSEG gives $-\mathrm{Im}\thinspace\Sigma=0.023654(45)$, compared
with 0.023470 for conventional FG and 0.023304 for IFG. Both give
too large a magnitude of the reconstructed $G$. The relative errors
are 0.22% for direct $G$, 0.51% for FG and 0.97% for IFG. The absolute
error for FG exceeds the direct error by only $0.079\pm0.065$.
Across eight frequencies FG improves the continuum $R_G$ by
$0.0245\pm0.0171$; the matched central values slightly favor direct $G$.

## Moments and causality

**IFG gets the leading moment from equal-time quantities.** With
$A_X=-\mathrm{Im}\thinspace X^R/\pi$ and
$M_j^X=\int\omega^j A_X(\omega)\thinspace d\omega$, the zeroth moments
of $G,F^R,F^L,I$ are $1,H,H,UH$. In the expansion
$\Sigma=H+S_1/\zeta+\cdots$ this gives

$$
S_{1,\rm IFG}=H(U-H),\qquad S_{1,\rm FG}=M_1^{F^L}-H M_1^G .
$$

For a causal self-energy $S_1$ is the total spectral weight. IFG gives
the exact identity at the measured charge, 0.00249909 averaged over
twists. The raw FG values are 0.00252215 (conventional) and 0.00252902
(square root). FG depends on the accuracy of the excitation energies.

**A correct moment can coexist with invalid poles.** All conventional
runs had negative electron bins, despite unit electron weight.
At cutoff 10 the mean magnitude of the negative weight was 0.000600.
All six discrete combinations of FG, right FG and IFG with per-twist
or pooled inputs failed the residue checks. Direct Matsubara evaluation
remained possible. A [short-chain example](https://github.com/rokzitko/nrgljubljana/blob/master/discrete_IFG.md#an-upper-half-plane-pole)
even has an uncancelled IFG pole in the upper half plane.

The [experimental square-root contraction](parameter-reference.md#spectral-binning-patching-and-formatting)
preserved the trace and produced positive semidefinite joint residues
to roundoff. All six extractions succeeded. Full IFG gave nonnegative
weights; FG retained a mean negative weight of magnitude
$4.43\times10^{-5}$ per twist. Switching to square-root FDM increased
the unbroadened continuum $10^4 R_\Sigma$ for FG by $0.256\pm0.011$.
Use it when the spectral representation matters, and check its effect
on the observable.

## Processing order

**Extracting before broadening changes the line shape near zero.**
With square-root FDM, forming IFG on each twist before broadening gave
$-\mathrm{Im}\thinspace\Sigma^R/T=8.82$ averaged over the two points
nearest zero. Broadening the correlators first gave 13.28. For FG the
corresponding values were 8.87 and 16.33.

![Effect of broadening before or after extraction on the low-frequency damping for FG and IFG](images/siam/damping.png)

The first Matsubara damping of a causal self-energy is a Lorentzian
average of the real-axis damping with half-width $\pi T$. The CT-HYB
data cannot distinguish the zero-frequency intercepts in this plot.

The peak-frequency kernel uses $\alpha=0.2$, $\omega_0=T$ and no final
thermal convolution. Increasing $\alpha$ from 0.1 to 0.3 lowers the
near-zero IFG damping in units of $T$ from 9.31 to 8.32 for `discrete-per-z`
and raises it from 13.08 to 13.53 for `continuous-per-z`.

Integrating the spectra back to the Matsubara axis gives the following
$10^4R_\Sigma$ against continuum CTSEG for square-root FDM. Extra digits
show the effect of pooling. The crossover uses $c=3T$, $w=3$.

| Order | FG, either side | Full IFG | `ifg-im` | `ifg-crossover` |
| --- | ---: | ---: | ---: | ---: |
| `discrete-per-z` | 1.8012 | 4.8910 | — | — |
| `discrete-averaged` | 1.8006 | 4.8903 | — | — |
| `continuous-per-z` | 1.4367 | 4.8549 | 254.63 | 21.47 |
| `continuous-averaged` | 1.4361 | 4.8542 | 248.62 | 20.73 |

- **Averaging.** Pooling the four correlators before forming IFG
  shifts the raw Matsubara result by at most $1.27\times10^{-7}$ here.
  On the real axis the shift in continuous IFG damping reaches 0.000203.
  In a [semicircular bath](https://github.com/rokzitko/nrgljubljana/blob/master/discrete_IFG.md#semicircular-siam)
  pooling improved the fitted curvature but worsened the regularized $Z$
  at $\lambda=10^{-4}D$ and `keep=800`.
- **Line shape.** On two [untruncated short chains](https://github.com/rokzitko/nrgljubljana/blob/master/discrete_IFG.md#real-frequency-line-shape),
  `discrete-per-z` IFG reproduced the Gaussian-smoothed damping from exact
  diagonalization with 0.27% integrated error at width $T$. Pooling first
  gave 19.6%. With severe truncation both errors exceeded 47%.
- **Width.** With conventional FDM and per-twist FG, broadening first
  gives $10^4R_\Sigma=0.760,1.329,2.635$ for $\alpha=0.1,0.2,0.3$
  at $\omega_0=T$. At 0.1 the first damping overshoots CTSEG and
  the apparent RMS gain over raw FG is only $0.175\pm0.177$.
  Reducing $\omega_0$ to $T/4$ nearly eliminates the gain.
- **Curvature.** At much lower $T$, broadening first adds a term
  proportional to the Gaussian variance. For that measurement,
  [extract first](siam-fermi-liquid.md#why-broadening-first-changes-the-slope).

### Why the imaginary-part prescriptions lose weight

`ifg-im` forms $A_I-A_{F^L}A_{F^R}/A_G$ from continuous densities.
For $F^L=F^R=F$, write $G=g'+ig''$, $F=f'+if''$. The omitted term is
nonnegative wherever $g''<0$:

$$
\pi(A_{\rm IFG}-A_{\rm IFG,im})
=\frac{-g''}{\lvert G\rvert^2}
\left(f'-\frac{f''}{g''}g'\right)^2 .
$$

In the per-twist example above only **32.6%** of the full mass remains.
`ifg-crossover` uses the full IFG density for $\lvert\omega\rvert>3c$
and `ifg-im` for $\lvert\omega\rvert<c/3$. At $c=3T$ it recovers
0.00247872 of 0.00249909, yet the first Matsubara damping falls from
0.023440 to 0.019082.
At the CLI default $c=0.01=10T$ it falls to 0.012988; `ifg-im` gives
0.005908. Both prescriptions require continuous scalar densities and
fail at a zero denominator.

## Detailed comparisons

### Separating bath and solver errors

For each chain CTSEG uses the actual bath energies $e_a$ and normalized
eigenvectors $u_a$ from the NRG input:
$\Delta_z(\zeta)=V^2\sum_a\lvert u_a(0)\rvert^2/(\zeta-e_a)$,
$V^2=2\Gamma/\pi$. The baths have 40–42 sites including site zero.
For any observable $X$,

$$
\overline{X_{\rm NRG}}-X_{\rm cont}
=\overline{X_{\rm NRG}-X_{\rm chain}}
+\left(\overline{X_{\rm chain}}-X_{\rm cont}\right).
$$

For $\mathrm{Im}\thinspace\Sigma(i\pi T)$ the two terms in units of
$10^{-4}$ are $2.29\pm0.39$ and $-0.44\pm0.60$ for conventional FG.
For IFG the first term rises to $3.94\pm0.39$. The discrepancy persists
on identical baths. Across eight frequencies the chain and continuum
CTSEG self-energies differ by RMS $5.60\times10^{-5}$, close to the
combined RMS noise of $4.54\times10^{-5}$.

The equations of motion explain the difference between estimators.
Set $B_z=\zeta-\epsilon_d-\Delta_z$, $r_d=B_zG-1-F^L$ and
$r_q=B_zF^R-H-I$. Then

$$
\Sigma_{\rm Dyson}-\Sigma_{\rm FG}=r_d/G,\qquad
\Sigma_{\rm IFG}-F^R/G=r_d F^R/G-r_q .
$$

At the first frequency the two terms on the right, averaged over
twists for conventional FDM in units of $10^{-4}$, are
$-3.150+1.683i$ and $3.525-0.041i$. The real parts largely cancel;
the surviving imaginary part reduces the IFG damping. The two FG
orientations differ by at most $1.43\times10^{-6}$ in the mean.

### Static observables and imaginary time

| Observable | Continuum CTSEG | Chain CTSEG | NRG |
| --- | ---: | ---: | ---: |
| $n$ | 0.981027(21) | 0.981015(24) | 0.9809573 |
| $P_2=\langle n_\uparrow n_\downarrow\rangle$ | 0.065078(15) | 0.065043(16) | 0.0650977 |
| $E_{\rm hyb}$ | −0.0443140(66) | −0.0443134(68) | −0.0443372 |
| $G(\beta/2)$ | −0.033300(66) | −0.033305(54) | −0.0332962 |

NRG uses the trace for static quantities and the conventional electron
spectrum for the midpoint. The other diagonal probabilities are
$P_0=1-n+P_2$ and $P_\sigma=n/2-P_2$. The hybridization energy includes
both spins and hopping directions: $V$ times `hop0` in NRG and
$-2\langle k\rangle/\beta$ from the CT-HYB expansion order $k$.
The unbroadened continuum Dyson reconstructions give $P_2=0.064519$
for conventional FG and 0.065534 for IFG via

$$
UP_2=\frac{H}{2}+2T\sum_{m\geq0}\mathrm{Re}\thinspace
[\Sigma(i\omega_m)G(i\omega_m)] .
$$

![Hybridization energy and double occupancy versus twist, including the independent repeat at twist seven](images/siam/baths.png)

The chain mean of $E_{\rm hyb}$ differs from the continuum by only
$(0.6\pm9.5)\times10^{-6}$ despite a span of 0.00043 across twists.
At $z=7/8$ the initial $P_2=0.064899(40)$ was 4.05 standard errors
below the NRG trace. A separate repeat gave 0.065018(32), 1.34 standard
errors below it. We selected this twist after seeing the results and
excluded the repeat from all eight-bath means.

### Truncation and numerical resolution

Raising the cutoff improved both estimators with either contraction.
The four error columns give $10^4 R_\Sigma$ against continuum CTSEG
without broadening, first for conventional FDM and then for square-root
FDM (sqrt). The maximum number of kept multiplets spans the indicated
range over twists and excludes the final shell. The last column gives
the mean magnitude of the negative electron weight for conventional FDM.

| Cutoff | Max. kept | FG | IFG | FG, sqrt | IFG, sqrt | Negative |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 849–1,232 | 1.16(13) | 3.52(19) | 1.47(14) | 4.43(19) | 0.002121 |
| 10 | 1,618–2,407 | 0.935(146) | 2.94(18) | 1.19(15) | 3.64(18) | 0.000600 |
| 12 | 3,060–4,545 | 0.584(114) | 1.63(18) | 0.667(119) | 1.89(18) | 0.000229 |

At every cutoff and for both contractions, FG had the smaller central
$R_\Sigma$ on each of the eight chains. Other errors need separate
checks: $M_2^G$ exceeded $\epsilon_d^2+(2\epsilon_d+U)H+V^2$ by
1.77%, 1.09% and 1.73% in the three conventional runs.

At cutoff 10:

- **Binning.** With 600 bins per decade down to $10^{-10}$ and no
  trimming, the largest absolute change in FG or IFG from direct
  Matsubara data was $4.81\times10^{-8}$. Successful pole sums matched
  evaluation on the same bins within $1.6\times10^{-15}$.
- **Broadening.** We used 2,048 midpoints uniform in $s$ with
  $\omega=\omega_0\sinh s$ on $-8\leq\omega\leq8$ and interleaved
  principal-value grids. At $\omega_0=T$ and $\alpha=0.2$, doubling
  the grid or extending the window to $[-12,12]$ changed the Matsubara
  estimates by less than $5\times10^{-13}$.
- **Frequency sums.** For unbroadened reconstructions we used the direct
  values at the first eight frequencies, the bins above them and analytic
  tails. Doubling the summation limit from $2^{17}$ to $2^{18}$ frequencies
  and refining the interpolation changed integrated quantities by less
  than $2\times10^{-12}$.

### Monte Carlo reference

TRIQS 4.0.2 with CTSEG 4.0.1 and the general CT-HYB solver 4.0.1 used
416 independent replicas (220.8 million measurement cycles), plus
48 CTSEG replicas for the separate repeat. The segment representation
is exact for this density-density interaction. The largest difference
between solvers in any component of $G$ or Dyson $\Sigma$ was 1.82
combined standard errors for the continuum and 1.69 for the chain mean.

We invert the ensemble mean $G$ or take the ratio of the means of $F$
and $G$. A delete-one-replica jackknife repeats the nonlinear operations
and distance calculations, preserving correlations. For chain means
we add independent within-bath variance contributions. Errors exclude
twist variation and NRG truncation. Using measured CTSEG $F/G$ as the
continuum reference gives $10^4R_\Sigma=0.91(13)$ for conventional FG
and 2.85(14) for IFG.

## Data and reproduction

[Calculation and plotting instructions](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/README.md#eight-twist-siam-and-ct-hyb)
cover the 48 NRG runs, Monte Carlo samples and numerical checks.
The tables give [local observables](data/siam/local.dat),
[individual Matsubara points](data/siam/matsubara.dat),
[cutoffs and matched baths](data/siam/cutoff.dat) and
[all estimators, orders and widths](data/siam/processing.dat).
