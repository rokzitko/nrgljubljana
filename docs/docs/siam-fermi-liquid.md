# Fermi-liquid damping of the Anderson impurity

**Fit the damping with a free intercept and check the absolute rate
separately.** In the Fermi-liquid regime the same coefficient $C$, the
*curvature*, controls the frequency and temperature dependence of the
damping:

$$
R(\omega,T)=-\mathrm{Im}\thinspace\Sigma^R(\omega,T)
=C[\omega^2+(\pi T)^2]+o(\omega^2+T^2).
$$

For the [flat-band Anderson impurity](siam-self-energy.md#physical-problem),
the [fixed-point spectrum](#reference-from-the-fixed-point) gives
$C\simeq1.11\times10^4/D$ from excitation energies alone. Check this
estimate in one of two ways:

- **On the Matsubara axis**, use full IFG at the
  [first three frequencies](#direct-matsubara-estimates). With conventional
  FDM at `keepenergy=10`, extrapolation to zero temperature gives
  $1.08\times10^4/D$ without broadening.
- **On the real axis**, measure the slopes in $\omega^2$ and $T^2$
  independently. Form the self-energy at each twist $z$ before Gaussian
  broadening and use the same widths at both temperatures. The [IFG pole calculation](#measuring-the-two-slopes)
  gives $C\simeq1.09\times10^4/D$. Broadening the correlators first
  [nearly tripled the fitted slope](#why-broadening-first-changes-the-slope).

All estimates share the Wilson discretization, so the continuum error
remains unknown. FG is the ratio of two correlators and IFG the improved
estimator with all four, see [their definitions](siam-self-energy.md#the-self-energy-trick)
and the [recommendations by observable](siam-self-energy.md#recommendations-by-observable).
*Cutoff* denotes the parameter `keepenergy`.

## Measuring the two slopes

Set $D=1$. The impurity has $U=0.1$, $\epsilon_d=-0.045$ and
$\Gamma=0.01$ per spin. We use `QS`, Z discretization, $\Lambda=2$,
$z=j/8$ for $j=1,\ldots,8$, and `keep=10000`. The two temperatures
are $T_1=10^{-6}$ and $T_2=3T_1$. The bath-subtracted susceptibility
[gives](#reference-from-the-fixed-point) $T_K^\chi\simeq5.33\times10^{-4}$
at cutoff 10, so $T_1/T_K^\chi\simeq0.0019$.

Discrete IFG requires positive semidefinite joint residues. Conventional
FDM gave [negative electron weights](fdm-sqrt.md#production-convergence)
at every twist in this benchmark, so both pole estimators use square-root FDM.

> **Warning: experimental [square-root FDM](fdm-sqrt.md) can create
> spurious low-energy peaks.** Check peak positions and weights at several
> cutoffs and twists. A stable slope can coexist with a large error in
> the [absolute damping](#how-reliable-is-the-absolute-rate).

1. **Extract at each twist.** Set `fdm_sqrt=true`, `discard_immediately=0`
   and `discard_trim=0` in the solver. Check the joint residues of the
   [four ordered correlators](siam-self-energy.md#the-self-energy-trick)
   and [save the poles](solver-workflow.md#discrete-pole-expansion)
   with `ifg` and `discrete-per-z`. This gives
   $\Sigma_{\rm IFG}=Un/2+I-F^L F^R/G$. Compare $\Sigma_{\rm FG}=F^L/G$
   on the same input.
2. **Average the damping over frequency.** For poles $e_i$ with
   residues $w_i$, the normalized Gaussian
   $K_\eta(\omega)=\exp[-(\omega/\eta)^2]/(\sqrt{\pi}\eta)$ gives
   $R_\eta(T)=(\sqrt{\pi}/\eta)\sum_i w_i\exp[-(e_i/\eta)^2]$.
   Its variance is $v=\eta^2/2$. Average the eight twists equally.
3. **Hold the physical widths fixed across temperatures.** At each
   $\eta$, take the thermal difference and extrapolate to zero temperature:

$$
C_T(\eta)=\frac{R_\eta(3T_1)-R_\eta(T_1)}{8(\pi T_1)^2},
\qquad
R_\eta^{(0)}=\frac{9R_\eta(T_1)-R_\eta(3T_1)}{8}.
$$

Here $C_T$ is the thermal slope. The frequency slope $C_\omega(0)$ at
zero temperature follows from a least-squares fit
$R_\eta^{(0)}=A+C_\omega(0)v+Bv^2$ over
$\eta/T_1=16,20,\ldots,48$. These widths exceed both temperatures
but stay well below the renormalized resonance width $Z\Gamma\simeq668T_1$,
where $Z$ is the quasiparticle weight.
The free intercept absorbs residual damping; the quadratic term
allows for an $\omega^4$ correction.
The thermal difference cancels any temperature-independent offset.
Scaling $\eta$ with the running temperature would mix the two slopes.
Two temperatures alone cannot test higher powers of $T$.

### Comparison with the fixed point

The extrapolated IFG frequency slope is 1.8% below the fixed-point
estimate at `keepenergy=10` and 2.3% below it at 12. For FG the
deviations are −11.9% and +14.5%. The table gives both slopes in $1/D$,
with $C_T$ measured at fixed Gaussian width $32T_1$.

| `keepenergy` | Fixed point | IFG $C_\omega(0)$ | IFG $C_T$ | FG $C_\omega(0)$ | FG $C_T$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 11,080 | 10,877 | 10,866 | 9,764 | 32,884 |
| 12 | 11,080 | 10,823 | 11,106 | 12,687 | −51,408 |

The [cutoff-8 calculation](data/fdm/slopes.dat) at $T_1$ alone gives
$C_\omega(T_1)=10{,}608/D$ for IFG.

![Damping versus Gaussian variance at the coldest temperature, and the frequency slopes for six fit intervals](images/siam/fl-frequency.png)

The figure shows **finite-temperature** fits at $T_1$. The dotted line
on the left is $C_{\rm fp}[(\pi T_1)^2+v]$ with the fixed-point value
$C_{\rm fp}$ of $C$. The right panel shows how weakly the IFG slope
depends on the interval used for the fit.

| Cutoff | Estimator | $C_\omega(3T_1)$ | $C_\omega(T_1)$ | $C_\omega(0)$ | Six intervals at $T=0$ |
| ---: | --- | ---: | ---: | ---: | ---: |
| 10 | IFG | 10,932 | 10,883 | 10,877 | 10,873–10,885 |
| 12 | IFG | 10,912 | 10,833 | 10,823 | 10,809–10,858 |
| 10 | FG | 11,083 | 9,910 | 9,764 | 8,535–10,400 |
| 12 | FG | 12,740 | 12,693 | 12,687 | 11,545–15,238 |

Pooling the correlators before discrete extraction changes the main
IFG slope at $T_1$ by less than one unit. Individual twist slopes span
10,827–10,949 at cutoff 10 and 10,755–10,895 at 12. The IFG thermal
slope varies from 10,715 to 10,866 and from 10,801 to 11,390,
respectively, at widths $16,24,32,48$ times $T_1$. At cutoff 10 and
$\eta=32T_1$, raising $T_2$ from $3T_1$ to $30T_1$ lowers the IFG
thermal slope from 10,866 to 9,946. These variations exclude systematic
errors common to all fits.

## How reliable is the absolute rate?

The fixed-point prediction at $\omega=0$, $T=T_1$ is only
$1.09\times10^{-7}$. At the resolution $\eta=T_1$ of the table it is
$C_{\rm fp}[(\pi T_1)^2+T_1^2/2]=1.149\times10^{-7}$.

| Cutoff | IFG $R_{T_1}(T_1)$ | FG $R_{T_1}(T_1)$ | Twists with negative FG damping |
| ---: | ---: | ---: | ---: |
| 8 | $1.201\times10^{-7}$ | — | — |
| 10 | $1.920\times10^{-7}$ | $2.401\times10^{-5}$ | 1 of 8 |
| 12 | $1.300\times10^{-7}$ | $-9.036\times10^{-6}$ | 7 of 8 |

The IFG rates exceed the prediction by 4.5%, 67% and 13% at cutoffs
8, 10 and 12, respectively. At cutoff 8 we computed the narrow average
only for IFG. Dividing a single narrow average by $(\pi T)^2+\eta^2/2$
amplifies small residual rates at low $T$. At cutoff 10 with $\eta=T$
the apparent IFG coefficient rises from 10,597 to 11,550 to 18,519 as
$T$ falls from $10T_1$ to $3T_1$ to $T_1$.

The sign advantage of IFG follows from the joint correlator matrix
$M$ of $(d_\sigma,U n_{-\sigma}d_\sigma)$. For
$u=(-F^R/G,1)^{\rm T}$, $Mu=(0,\Sigma_{\rm IFG}-Un/2)^{\rm T}$.
Positive semidefinite residues thus give

$$
-\mathrm{Im}\thinspace\Sigma_{\rm IFG}
=u^\dagger\frac{M^\dagger-M}{2i}u\geq0
\qquad (\mathrm{Im}\thinspace\zeta>0).
$$

FG lacks this constraint.

## Why broadening first changes the slope

With the same square-root FDM data at $T_1$, applying IFG after Gaussian
convolution gives an apparent $C_\omega$ of 30,399 at cutoff 10 and
29,476 at 12. FG gives 31,142 and 32,542. The bias is present even
for smooth exact correlators.

Let brackets denote the convolution at zero. In the exact scalar problem,
$F^L=F^R=G\Sigma$ and $I=\Sigma-Un/2+G\Sigma^2$. Forming IFG after
convolution gives

$$
\langle\Sigma\rangle+\langle G\Sigma^2\rangle
-\frac{\langle G\Sigma\rangle^2}{\langle G\rangle}.
$$

To first order in $v$, the extra term is $G(0)\Sigma'(0)^2v$.
Expanding FG gives $\Sigma'(0)G'(0)v/G(0)$. At $T=0$, put
$g=-\mathrm{Im}\thinspace G^R(0)$, $s=1-1/Z$ and
$\Delta'(0)=2\Gamma/\pi$. The extra damping slopes are

$$
\delta C_{\rm IFG}=g s^2,\qquad
\delta C_{\rm FG}=g(-s)[1/Z-\Delta'(0)].
$$

The fixed-point parameters give 19,481 and 20,867, respectively.
This accounts for the scale of the bias. Extracting first avoids
these terms.

## Direct Matsubara estimates

**Use three frequencies to check for a residual offset.** With
$x=\pi T$, $\nu_m=(2m+1)x$ and $D_m=-\mathrm{Im}\thinspace\Sigma(i\nu_m,T)$,
the low-energy expansion to quadratic order is
$D_m=(1/Z-1)\nu_m+C(x^2-\nu_m^2)$. The quadratic contribution vanishes
at the first Matsubara frequency. Two or three points give

$$
C_{01}=\frac{3D_0-D_1}{8x^2},\qquad
C_{02}=\frac{5D_0-D_2}{24x^2},\qquad
C_{012}=\frac{2D_1-D_0-D_2}{8x^2}.
$$

A common offset $b$ shifts $C_{01}$ by $b/(4x^2)$.
$C_{012}=3C_{02}-2C_{01}$ cancels both constant and linear terms
at the cost of sampling a higher frequency.

![Two- and three-frequency estimates across six temperatures for conventional and square-root FDM at cutoff 10](images/siam/fl-matsubara.png)

In the direct solver values at $T_1$ the free offset removes most of
the FG discrepancy. IFG varies less with the cutoff.

| Cutoff | FDM | FG $C_{01}$ | IFG $C_{01}$ | FG $C_{012}$ | IFG $C_{012}$ |
| ---: | --- | ---: | ---: | ---: | ---: |
| 10 | Conventional | 442,468 | 12,047 | 10,502 | 10,422 |
| 12 | Conventional | −245,449 | 11,025 | 12,195 | 10,445 |
| 10 | Square root | 616,340 | 12,767 | 10,228 | 10,472 |
| 12 | Square root | −218,030 | 11,162 | 12,780 | 10,418 |

At fixed indices a cubic correction in $D_m$ gives a term linear in
$T$ in $C_{012}$. Extrapolating with $[3C_{012}(T_1)-C_{012}(3T_1)]/2$
gives 10,790 for conventional IFG at cutoff 10 and 10,868 and 10,811
for square-root IFG at cutoffs 10 and 12. An independent thermal check
at the common frequency $i3\pi T_1$ uses
$[D_0(3T_1)-D_1(T_1)]/[8(\pi T_1)^2]$. It gives 10,307, 10,424 and
10,839 in the same order, without broadening or analytic continuation.

**For the real part, use conventional FDM with FG.** At cutoff 10,
this gives $\mathrm{Re}\thinspace\Sigma(i\pi T_1)=0.04532626D$,
compared with $0.04535311D$ for IFG. The fixed-point estimate at zero
frequency and temperature is $0.04532577D$. At cutoff 12 the respective
deviations are $-0.35\times10^{-6}D$ and $+17.4\times10^{-6}D$.

### Quasiparticle weight

**Compare the first point with a three-point fit.** Average $\Sigma_z$
over twists first. With an additive offset $b$ in $D_m$, the first point
gives $1/Z_0=1/Z+b/x$ to quadratic order. Fitting a constant, linear
and quadratic term instead gives the second estimate below:

$$
Z_0=\left(1+\frac{D_0}{x}\right)^{-1},\qquad
Z_{012}=\left(1+\frac{3D_1-2D_0-D_2}{2x}\right)^{-1}.
$$

At $T_1$ the excitation energies give $Z=0.066823$ and $0.066822$
at cutoffs 10 and 12. The three-point FG estimate agrees within 0.6%
for both contractions. IFG is less sensitive to the fit.

| Cutoff | FDM | FG $Z_0$ | FG $Z_{012}$ | IFG $Z_0$ | IFG $Z_{012}$ |
| ---: | --- | ---: | ---: | ---: | ---: |
| 10 | Conventional | 0.04908 | 0.06690 | 0.06757 | 0.06766 |
| 12 | Conventional | 0.08585 | 0.06718 | 0.06751 | 0.06755 |
| 10 | Square root | 0.04430 | 0.06687 | 0.06772 | 0.06786 |
| 12 | Square root | 0.08345 | 0.06719 | 0.06767 | 0.06771 |

Check that $5\pi T$ is inside the Fermi-liquid regime. At $T=30T_1$,
conventional FG already gives $Z_{012}=0.07341$ at cutoff 10.
Also inspect the sign of each $D_m$. In the
[semicircular SIAM](discrete-ifg.md#semicircular-siam),
conventional FG gives a plausible $Z_{012}=0.383$ at `keep=800`
although $D_0<0$ on three of four twists and in the mean.
Removing a fitted offset cannot restore causality.

## Reference from the fixed point

The [renormalized Anderson model](https://arxiv.org/abs/cond-mat/0312484)
relates the one- and two-particle excitation energies to the
[scattering coefficient](https://arxiv.org/html/2605.04974v2). On
even shell $N$ let $E_{Q,2S+1}$ denote the lowest excitation energy
in that sector above the neutral singlet, in physical units. Evaluate
the continued fraction $\Delta_N$ for the actual bath sites $0,\ldots,N$
with $V^2=2\Gamma/\pi$. Fitting
$y-\tilde\epsilon_d-Z\Delta_N(y)=0$ at the particle energy $p=E_{1,2}$
and negative hole energy $-h=-E_{-1,2}$ gives

$$
Z=\frac{p+h}{\Delta_N(p)-\Delta_N(-h)},\qquad
\tilde\epsilon_d=p-Z\Delta_N(p).
$$

With $a_p=[1-Z\Delta_N'(p)]^{-1}$ and $a_h=[1-Z\Delta_N'(-h)]^{-1}$,
the leading two-body shifts give three residual interactions:

$$
\tilde U_{pp}=\frac{E_{2,1}-2p}{a_p^2},\qquad
\tilde U_{hh}=\frac{E_{-2,1}-2h}{a_h^2},\qquad
\tilde U_{ph}=\frac{p+h-E_{0,3}}{a_pa_h}.
$$

For each interaction, shell and twist the physical self-energy has
leading coefficient

$$
C_{\rm fp}=\frac{\pi}{2Z}\tilde U^2\tilde\rho(0)^3,\qquad
\tilde\rho(0)=\frac{Z\Gamma}{\pi[\tilde\epsilon_d^2+(Z\Gamma)^2]} .
$$

Equal weighting on shells 44, 46 and 48 gives 11,080.32 at cutoff 10
and 11,080.18 at 12. At cutoff 10, $Z=0.066823$,
$\tilde\epsilon_d=2.177\times10^{-5}$ and $\tilde U=0.002092$.
The three channel means are 11,079.8, 11,080.7 and 11,080.4. Shifting
the window to 40–44 or 48–52 changes the overall mean by less than one.
Later shells are more sensitive to subtraction of nearly equal energies.
The static self-energy follows from $\tilde\epsilon_d/Z-\epsilon_d$.

For $T_K^\chi=1/(4\chi_{\rm imp})$ we subtract the decoupled bath
$T\chi_{\rm bath}=\tfrac12\sum_i f(e_i)[1-f(e_i)]$ at each shell
($g\mu_B=1$) and average $\chi_{\rm imp}$ over twists and
$10^{-5}\le T_{\rm shell}<3\times10^{-5}$. The cutoff-12 result is
$5.31\times10^{-4}$.

### Resolution checks

- At $T_1$ the chains have 60–62 bath sites (`Tmin_ratio=0.001`).
  Adding seven sites at $z=1/2,1$ changes the main square-root
  $C_\omega$ and $C_{01}$ by less than 0.00002 at cutoff 10.
- We keep 1,200 bins per decade down to $10^{-7}T$ without trimming.
  At $T_1$ the shift in $C_{01}$ from binning is below 5 for FG and
  0.043 for IFG at every twist. Doubling the bin density at $z=1/2,1$
  changes the fitted $C_\omega$ by less than 0.13 for FG and 0.04 for
  IFG across all six intervals.
- For efficiency we shift the Gaussian integral to
  $\mathrm{Im}\thinspace\omega=1.25\eta$ and integrate to $\pm7\eta$
  in steps of $0.2\eta$. The positive electron measure keeps zeros of
  $G$ off this contour and out of the intervening upper half plane.
  At $z=1$, cutoff 10, six widths from $0.5T_1$ to $64T_1$ agree with
  explicit `nrg-selfenergy --save-poles` sums within $10^{-15}$.

## Continuum CT-HYB

Continuum CT-HYB resolves the finite-temperature $C_{01}$ at $\beta=4000$.
At $\beta=10000$ the uncertainty reaches about 40%. None of the runs
determines the limiting coefficient. The table compares CTSEG with
conventional NRG IFG at the same temperature and `keepenergy=10`.

| $\beta$ | CTSEG Dyson | CTSEG $F/G$ | NRG IFG |
| ---: | ---: | ---: | ---: |
| 4,000 | $2046\pm50$ | $2042\pm38$ | 2,115 |
| 10,000 | $4577\pm1785$ | $4335\pm1821$ | 4,314 |
| 30,000 | $2005\pm28601$ | $-1355\pm25237$ | 7,323 |

At $\beta=4000$ the two CTSEG estimators agree, but the Dyson
$C_{01}$ and $C_{02}$ differ by $465\pm60$. The higher frequencies
already sample departures from quadratic behavior. At $\beta=30000$
the error in $3D_0-D_1$ is $2.51\times10^{-3}$, nearly four times the
NRG signal. The zero-field spin imbalance at this temperature was
$0.312\pm0.039$ with 24 updates per cycle and $-0.034\pm0.076$ with 96.

**Sampling.** TRIQS 4.0.2 with CTSEG 4.0.1 uses the continuous finite
band and spin-averaged ensemble means for Dyson and $F/G$. The 44 runs
give **22 independent streams**: the default generator maps adjacent
even and odd seeds to the same `seed | 1`. We delete both bath grids
together in each jackknife sample and keep the 24- and 96-update
ensembles separate. Each row above uses four streams with 96 updates
per cycle. The standard errors are themselves uncertain and exclude
equilibration bias.

**Equilibration.** At $\beta=100000$ increasing warm-up from 12,000 to
80,000 cycles brought the mean order from 933 to 2,266, close to the
expected 2,270. The spin occupations remained 0.217 and 0.765. We
excluded both single-stream trials. At $T_1$ the expected difference
$8C_{\rm fp}(\pi T_1)^2$ is only $8.75\times10^{-7}$; we did not
attempt CT-HYB there.

**Energy units.** To avoid determinant underflow while keeping all
TRIQS checks enabled, we multiply energies by $s=32$, divide $\beta$
by $s$ and scale $\Delta(\tau)$ by $s^2$ at fixed $\tau/\beta$.
At order $k$ the determinant gains $s^{2k}$, canceled by the measure
of the $2k$ times. Divide the measured $F(\tau)$ by $s$ to return to the
original units; $G(\tau)$ is unchanged. At $\beta=4000$ a same-seed run reproduced
every measured array exactly after conversion.

## Numerical data

[Calculation and plotting instructions](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/README.md#low-temperature-fermi-liquid-coefficient)
cover the 140 NRG runs, CT-HYB and controls. Average rows $j=1,\ldots,8$
for per-twist results. Where present, $j=0$ denotes pooling first.

| Quantity | Cutoff 10 | Cutoff 12 |
| --- | --- | --- |
| Fixed-point parameters and coefficients | [levels](data/siam-fl/levels.dat) | [levels](data/siam-fl/e12/levels.dat) |
| Bath-subtracted susceptibility | [shells](data/siam-fl/susceptibility.dat) | [shells](data/siam-fl/e12/susceptibility.dat) |
| Static, Matsubara and narrow averages | [damping](data/siam-fl/damping.dat) | [damping](data/siam-fl/e12/damping.dat) |
| Gaussian averages at $T_1$ | [widths](data/siam-fl/widths.dat) | [widths](data/siam-fl/e12/widths.dat) |
| Six fit intervals at $T_1$ | [fits](data/siam-fl/fits.dat) | [fits](data/siam-fl/e12/fits.dat) |
| Temperature differences at fixed width | [thermal](data/siam-fl/thermal.dat) | [thermal](data/siam-fl/e12/thermal.dat) |
| Frequency slopes at $T_2$ and extrapolated to zero | [slopes](data/siam-fl/extrapolated.dat) | [slopes](data/siam-fl/e12/extrapolated.dat) |

Additional controls: [longer chains](data/siam-fl/length.dat),
[double bin density](data/siam-fl/bins.dat) and
[matched NRG data](data/siam-fl/matched/damping.dat) at $\beta=30000$.
The [quasiparticle estimates](data/siam-fl/quasiparticles.dat) compare
both twist averages for the flat and semicircular bands.
In widths and fits, `extract` means extraction before convolution;
`offset` is the intercept divided by $(\pi T)^2$. Thermal and extrapolated
tables use extraction first, with widths in units of $T_1$. In damping,
`gauss` uses $\eta=T$ (`half` and `two` rescale it), `peak` uses
$\alpha=0.2$, $\omega_0=T$ (`peak_quarter` uses $T/4$), `schur_gauss`
uses imaginary parts alone and `bin_C01` is the absolute binning shift.
`nan` denotes an inapplicable or unevaluated entry.

[CT-HYB estimates](data/siam-fl/cthyb.dat) include both grids, paired
differences and the combined sample. `difference` means $F/G$ minus
Dyson, `spread` means $C_{01}-C_{02}$ and `spin` means
$n_\downarrow-n_\uparrow$. See the [individual samples](data/siam-fl/samples.dat)
and [single-stream checks](data/siam-fl/pilots.dat) for the inputs.
