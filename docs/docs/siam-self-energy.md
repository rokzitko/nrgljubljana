# Choosing a self-energy estimator

**For a real-frequency spectrum, start with full IFG.** On the Matsubara
axis, use the unbroadened correlators directly, with FG for
$\Sigma(i\omega_m)$. The [table](#recommendations-by-observable) lists
the choice for other observables. It rests on benchmarks for one
[flat-band Anderson impurity](#physical-problem) at two temperatures.

FG and IFG are the two [estimators](#the-self-energy-trick) of the
self-energy $\Sigma$, named after the correlators they contain:

- **FG** is the ratio $F^L/G$ of a mixed correlator and the electron
  Green function $G$. *Right FG* is $F^R/G$.
- **IFG** is $H+I-F^LF^R/G$, with the static Hartree–Fock term $H$, the
  composite correlator $I$ and both mixed correlators. *Full* IFG
  evaluates it with complex correlators, unlike the prescriptions
  [`ifg-im` and `ifg-crossover`](#why-the-imaginary-part-prescriptions-lose-weight).

*Damping* means $-\mathrm{Im}\thinspace\Sigma$, *twist* the parameter $z$
of the discretization mesh, and *cutoff* the parameter `keepenergy`, the
energy up to which multiplets are kept, in units of the shell scale.

## Recommendations by observable

By default, [`nrg-selfenergy`](solver-workflow.md#self-energy-extraction)
averages the full-density-matrix (FDM) spectra of each operator pair over
the twists, broadens them and evaluates full IFG (`ifg`, `continuous-averaged`).

For each twist, [save the unbroadened spectra](solver-workflow.md#correlators-and-solver-settings)
and the static Hartree–Fock term.
You can then compare estimators and vary the broadening width and
averaging order without rerunning NRG. For Matsubara calculations,
also save the [direct solver values](solver-workflow.md#matsubara-frequencies).

The table summarizes the benchmarks with conventional FDM. The
eight-frequency tests use $T=10^{-3}D$ ($1.9T_K^\chi$). The tests of the
Fermi-liquid [curvature $C$](siam-fermi-liquid.md) of the damping, of the
real part and of the quasiparticle weight $Z$ reach $10^{-6}D$
($0.0019T_K^\chi$). On the Matsubara axis, form the estimator at each
twist and average the self-energies before fitting.

| Observable | Procedure | Cross-check |
| --- | --- | --- |
| [Real-axis spectrum](solver-workflow.md#real-frequencies-and-poles) | Full IFG on averaged, broadened correlators (default) | Damping sign and width dependence |
| [Static averages](#static-observables-and-imaginary-time) | Take the FDM trace | Cutoff dependence |
| [Leading self-energy moment](#moments-and-causality) | Average the full IFG moments $S_{1,z}$ | Charge at each twist |
| [$\Sigma(i\omega_m)$, eight points](#accuracy-on-the-matsubara-axis) | FG | Right FG |
| [$G(i\pi T)$ or $G(\beta/2)$](#static-observables-and-imaginary-time) | Measure $G$ directly | FG and Dyson |
| [Continuum $G(i\omega_m)$, eight points](#accuracy-on-the-matsubara-axis) | Insert mean FG self-energy in Dyson's equation | Direct $G$ |
| [$C$ on the Matsubara axis](siam-fermi-liquid.md#direct-matsubara-estimates) | Use three frequencies with full IFG | Thermal slope |
| [Low-$T$ $\mathrm{Re}\thinspace\Sigma(i\pi T)$](siam-fermi-liquid.md#direct-matsubara-estimates) | FG | Fixed-point spectrum |
| [$Z$ from three points](siam-fermi-liquid.md#quasiparticle-weight) | Fit FG with a free offset | Damping sign and IFG |
| [$Z$ from $i\pi T$ alone](siam-fermi-liquid.md#quasiparticle-weight) | Full IFG | Cutoff and temperature dependence |

For $\Sigma(i\omega_m)$ at $T=10^{-3}D$ and cutoff 10, the RMS distance
of unbroadened FG from continuum quantum Monte Carlo (CT-HYB) over the
first eight frequencies was $9.35\times10^{-5}D$, compared with
$2.94\times10^{-4}D$ for IFG. The rows for $G(i\pi T)$ and for
$G(i\omega_m)$ at eight points are less certain: there the recommended
procedure is better by only 1.2 and 1.4 Monte Carlo standard errors.

### Four independent choices

1. **Estimator.** Full IFG (`ifg`) preserves the leading moment. FG
   (`fg`, `fg-right`) needs $G$ and one mixed correlator. Reserve `ifg-im`
   and `ifg-crossover` for comparisons: both can
   [lose weight](#why-the-imaginary-part-prescriptions-lose-weight).
2. **Broadening.** On the real axis `continuous` broadens the correlators
   first; `discrete` extracts poles and broadens last. On the imaginary
   axis use [direct `fdmmats=true` data](solver-workflow.md#matsubara-frequencies)
   or evaluate the saved bins with `--probes`. Both bypass pole extraction
   and broadening.
3. **Twist averaging.** `averaged` pools the correlators: it averages
   them over the twists before estimation. `per-z` averages the individual
   self-energies. The [difference](#processing-order) depends on the bath
   and observable.
4. **FDM contraction.** Conventional FDM can give [signed residues](#moments-and-causality)
   after truncation, even when the integrated electron weight is one.
   Changing the contraction for [pole extraction](#pole-extraction-and-subgap-spectroscopy)
   requires a new solver run.

Check the sign of $-\mathrm{Im}\thinspace\Sigma$ at each twist before
any clipping. A negative value beyond roundoff on the real axis or at
a positive Matsubara frequency rules out a causal scalar self-energy.
A positive value alone cannot establish causality.

To isolate the effect of pooling, compare `continuous-per-z` with
`continuous-averaged` at fixed width on the same data. To isolate
broadening order, compare `continuous-per-z` with `discrete-per-z`
on inputs that pass the [discrete checks](solver-workflow.md#discrete-input-checks).
Vary width and truncation separately. The [DMFT tests](discrete-ifg.md#dmft)
did not reach self-consistency and cannot select an order for a converged bath.
The [workflow guide](solver-workflow.md#self-energy-extraction) covers
all four orders, complex frequencies and matrix inputs.

### Pole extraction and subgap spectroscopy

For a causal pole expansion, use full IFG with a Hermitian static
term and positive semidefinite joint residues. FG can give signed
weights on the same input. The experimental [square-root FDM contraction](fdm-sqrt.md)
(`fdm_sqrt=true`) gives positive semidefinite residues in exact arithmetic
before trimming.

> **Warning: square-root FDM can create spurious peaks.** It preserves
> integrated weights but redistributes them in frequency. Even a causal
> self-energy can contain a [spurious pole](fdm-sqrt.md#a-spurious-pole-in-the-self-energy).

- **Self-energy poles.** Keep `discard_immediately=0` and `discard_trim=0`.
  Check the bins with `nrg-selfenergy --diagnostics` and [extract full IFG
  at each twist](solver-workflow.md#discrete-pole-expansion) before
  broadening (`discrete-per-z`). Check weak poles against an independent
  self-energy calculation at several cutoffs and twists.
- **Real-axis curvature.** Convolve the IFG poles at the same Gaussian
  widths at both temperatures and [fit a free intercept](siam-fermi-liquid.md#measuring-the-two-slopes).
  With square-root FDM the extrapolated curvature was within about 2%
  of the fixed-point estimate. The [absolute damping](siam-fermi-liquid.md#how-reliable-is-the-absolute-rate)
  varied nonmonotonically with the cutoff.
- **Weak or subgap electron lines.** Compare both contractions at several
  cutoffs and twists. Check unbroadened energies against the excitation
  spectrum and compare integrated weights. In
  [noninteracting gapped tests](fdm-sqrt.md#subgap-spectroscopy) both
  contractions gave comparable bound states and square-root FDM gave less
  weight away from them. Accuracy at an interacting singlet–doublet
  crossing remains untested.

The recommendations for static averages, the leading IFG moment,
Matsubara curvature and $Z$ apply to either contraction in these tests.

## Physical problem

The benchmarks use the spin-degenerate single-impurity Anderson model
(SIAM) with half-bandwidth $D=1$, $k_B=1$, $\mu=0$, $U=0.1$ and
$\epsilon_d=\delta-U/2=-0.045$ ($\delta=0.005$). The hybridization width
per spin is $\Gamma=0.01$ inside the band and zero outside. For
$\mathrm{Im}\thinspace\zeta>0$,

$$
H_{\rm imp}=\epsilon_d(n_\uparrow+n_\downarrow)+U n_\uparrow n_\downarrow,
\qquad
\Delta(\zeta)=\frac{\Gamma}{\pi}\log\frac{\zeta+1}{\zeta-1}.
$$

The calculations use `QS` symmetry, Z discretization, $\Lambda=2$,
eight equally weighted twists $z=j/8$ ($j=1,\ldots,8$), `keep=10000`
and `keepenergy=10` unless specified. The energy cutoff controls
truncation. On this page $T=0.001$, $\beta=1000$ and $T/T_K^\chi\simeq1.9$,
where $T_K^\chi=1/(4\chi_{\rm imp})$ follows from the
[low-temperature susceptibility](siam-fermi-liquid.md#reference-from-the-fixed-point).
The estimator comparisons apply to these parameters and observables.

## The self-energy trick

The electron operators and their interaction commutators define a
[joint Green function](solver-workflow.md#correlators-and-solver-settings).
In a multiorbital calculation its blocks $G$, $F^R$, $F^L$ and $I$ are
matrices in the orbital indices.

For one spin of the SIAM, measure the interaction commutator
$q=[d_\sigma,H_{\rm int}]=U n_{-\sigma}d_\sigma$ alongside the electron
$d_\sigma$. The ordered Green functions of $(d_\sigma,q)$ and the two
scalar estimators are

$$
M=\begin{pmatrix}G&F^R\cr F^L&I\end{pmatrix},
\qquad
\Sigma_{\rm FG}=\frac{F^L}{G},
\qquad
\Sigma_{\rm IFG}=H+I-\frac{F^L F^R}{G}.
$$

Here $H=Un/2$ is the measured Hartree term. The charge $n$ includes
both spins; $G$ and $\Sigma$ refer to one spin. In the exact scalar
problem $F^L=F^R=G\Sigma$ and $I=\Sigma-H+G\Sigma^2$, so both estimators
equal $\Sigma$ ([Kugler](https://arxiv.org/abs/2202.04063)). Truncation
[violates these identities](#separating-bath-and-solver-errors) and the
estimators differ. Unlike Dyson's equation, neither subtracts two inverse
propagators. Compute $\Sigma_z$ at each twist and use the known continuum
bath to reconstruct

$$
G_{\rm rec}(\zeta)=
\frac{1}{\zeta-\epsilon_d-\Delta(\zeta)-\overline{\Sigma_z(\zeta)}} .
$$

This combines the continuum hybridization with the interaction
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

These are unbroadened results. The columns compare with the continuum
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

The gray bands show one standard error of the reference. At $i\pi T$,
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
remained possible. In a [short-chain example](discrete-ifg.md#an-upper-half-plane-pole)
IFG has an uncanceled pole in the upper half plane.

At this cutoff, square-root FDM gave positive semidefinite joint
residues to roundoff. All six extractions succeeded. Full IFG gave
nonnegative weights; the mean magnitude of the negative FG weight was
$4.43\times10^{-5}$ per twist. The square root [redistributed 2.40%](fdm-sqrt.md#production-convergence)
of the electron weight, 40 times the negative weight in conventional FDM.
It increased the unbroadened continuum $10^4 R_\Sigma$ for FG by
$0.256\pm0.011$.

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

- **Averaging.** Pooling before forming IFG shifts the unbroadened
  Matsubara result by at most $1.27\times10^{-7}$ here.
  On the real axis the shift in continuous IFG damping reaches 0.000203.
  In a [semicircular bath](discrete-ifg.md#semicircular-siam)
  pooling improved the fitted curvature but worsened the regularized $Z$
  at $\lambda=10^{-4}D$ and `keep=800`.
- **Line shape.** On two [untruncated short chains](discrete-ifg.md#real-frequency-line-shape)
  `discrete-per-z` IFG reproduced the exact damping, smoothed with a
  Gaussian of width $T$, with 0.27% integrated error; pooling first gave
  19.6%. With severe truncation both errors exceeded 47%.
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

In the `continuous-per-z` example above only 32.6% of the full spectral
weight 0.00249909 remains.
`ifg-crossover` uses the full IFG density for $\lvert\omega\rvert>3c$
and `ifg-im` for $\lvert\omega\rvert<c/3$. At $c=3T$ it recovers a
weight of 0.00247872, yet the first Matsubara damping falls from
0.023440 to 0.019082.
At the default $c=0.01=10T$ of `nrg-selfenergy` it falls to 0.012988;
`ifg-im` gives 0.005908. Both prescriptions require continuous scalar
densities and fail at a zero denominator.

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

NRG uses the FDM trace for static quantities and the conventional electron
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
At $z=7/8$, CTSEG gave $P_2=0.064899(40)$, 4.05 standard errors below
the NRG trace. An independent repeat gave 0.065018(32), 1.34 standard
errors below it. This twist was selected for its large discrepancy, so
the repeat is excluded from all eight-bath means.

### Truncation and numerical resolution

Raising the cutoff improved both estimators with either contraction.
The four error columns give $10^4 R_\Sigma$ against continuum CTSEG
without broadening, first for conventional FDM and then for square-root
FDM (sqrt). The maximum number of kept multiplets spans the indicated
range over twists and excludes the final shell. The
[negative electron weight](fdm-sqrt.md#production-convergence) of
conventional FDM also decreases with the cutoff.

| Cutoff | Max. kept | FG | IFG | FG, sqrt | IFG, sqrt |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 849–1,232 | 1.16(13) | 3.52(19) | 1.47(14) | 4.43(19) |
| 10 | 1,618–2,407 | 0.935(146) | 2.94(18) | 1.19(15) | 3.64(18) |
| 12 | 3,060–4,545 | 0.584(114) | 1.63(18) | 0.667(119) | 1.89(18) |

On each of the eight chains at all three cutoffs, FG gave a smaller
$R_\Sigma$ than IFG with either contraction. For a fixed estimator,
conventional FDM gave the [smaller error](fdm-sqrt.md#production-convergence)
in every comparison. The second moment $M_2^G$ of conventional FDM
exceeded the sum rule $\epsilon_d^2+(2\epsilon_d+U)H+V^2$ by 1.77%, 1.09%
and 1.73% at cutoffs 8, 10 and 12.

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
