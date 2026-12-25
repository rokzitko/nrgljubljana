# Single-ion crossover of the five-channel spin-one Kondo model

The benchmark measures how the crossover temperature $T_D^*$ depends on a
single-ion anisotropy $D$ in

$$
H=H_{\rm band}+J\mathbf S\cdot\sum_{a=1}^5\mathbf s_a+D S_z^2,
$$

with $J=0.4$ in the [discretized Hamiltonian](README.md#exchange-constants-in-the-sp2k-reports)
and zero field. Energies and temperatures are in units of the half-bandwidth of
the flat band. The channels are equivalent, so the bath keeps its full
$\mathrm{Sp}(10)$ symmetry for either sign of $D$.

At the overscreened fixed point the traceless part of $S_z^2$ is a
[spin-two field of dimension $6/7$](SP2K_BOUNDARY.md#scaling-dimensions).
Its RG eigenvalue is $1/7$, predicting $T_D^*\propto |D|^7$ at fixed exchange
and sufficiently small $|D|$. The impurity entropy for five magnitudes of $D$
at `keepenergy=4.5` gives the powers **7.096** for $D>0$ and **6.850** for
$D<0$; at 5.5 the powers change by at most 0.05. The scale is measured from
flows at finite $D$ without fixing the exponent or matching a projected matrix
element.

## Measuring the crossover

The runs use `SP2KSZ`, with the symmetry
$\mathrm{U}(1)_{S_z}\times\mathrm{Sp}(10)$, Yoshida discretization with
$\Lambda=7$, $z=1$, sites 0–80, `strategy=kept`, `keep=6000`,
`safeguard=0.003`, `safeguardmax=2000` and `fixeps=1e-10`. Subtract a
five-channel `--bath-only` run at the same cutoff `keepenergy` and shell temperature
$T_N=D_N/1.25$, where $D_N=(1+\Lambda^{-1})\Lambda^{(1-N)/2}/2$. The impurity
runs use `dsyevr` with `diagratio=0.02`: all eigenvalues enter the
thermodynamic functions, although only a part of the eigenvectors is calculated.
$\langle S_z^{\rm tot}\rangle$ must vanish and tests spin reversal.

Two observables probe different parts of the flow:

1. **Onset.** On odd shells, take the lowest $\mathrm{Sp}(10)$ singlet at
   each $M=-1,0,1$. Use the first crossing of
   $\operatorname{sgn}(D)[(E_{1}+E_{-1})/2-E_0]/D_N=0.02$,
   interpolating the logarithm of the splitting in the logarithm of the shell
   scale. This probes the splitting of the ground-state triplet of the
   isotropic model, well before the thermodynamic crossover.
2. **Entropy.** Let $S_N(D)$ be the bath-subtracted entropy. Average the
   two shell parities at a common temperature using
   $\bar S_N(D)=[S_{N-1}(D)+2S_N(D)+S_{N+1}(D)]/4$, i.e. with linear
   interpolation of the neighboring parity in $\ln T$.
   Normalize the departure $\bar S_N(0)-\bar S_N(D)$ by the difference
   between the infrared entropies at zero and finite anisotropy. For the
   latter use the largest **fitted** magnitude of the same sign. Each infrared
   entropy is the mean over the final eight interior sites, and must differ
   from the mean over the preceding eight by less than 5% of the entropy drop.
   Define $T_{50}$ by a normalized departure of 0.5. Interpolate separately on
   odd and even sites in $\ln T$ and take the geometric mean. Use $T_{25}$ and
   $T_{75}$ to test dependence on the threshold.

## Crossover temperatures at cutoff 4.5

The low-temperature flows differ for the two signs: the parity-averaged
impurity entropy at $|D|=0.0002$ goes from 0.80093 at isotropy to zero for
positive $D$ and 0.68992 for negative $D$, close to $\ln 2=0.69315$. These
limits are consistent with an easy-plane singlet and an easy-axis doublet. At
the smallest negative $D$, the final eight-site mean is 0.69449 and still
differs by 0.00659 from the preceding window; it is not used as the
infrared reference. The largest $|\langle S_z^{\rm tot}\rangle|$ at this
cutoff is below $1.3\times10^{-14}$.

| $\lvert D\rvert$ | Triplet onset, $D>0$ | Triplet onset, $D<0$ | $T_{50}$, $D>0$ | $T_{50}$, $D<0$ |
| ---: | ---: | ---: | ---: | ---: |
| 0.0000125 | 2.997e-13 | 2.761e-13 | 1.705e-24 | 3.525e-24 |
| 0.000025 | 6.217e-11 | 5.274e-11 | 3.359e-22 | 5.731e-22 |
| 0.00005 | 6.241e-9 | 5.245e-9 | 3.119e-20 | 5.868e-20 |
| 0.0001 | 8.741e-7 | 7.198e-7 | 4.530e-18 | 6.043e-18 |
| 0.0002 | 5.131e-5 | 4.570e-5 | 7.044e-16 | 7.010e-16 |

The fits of $\ln T$ against $\ln |D|$, separate for each sign and with a free
intercept, give the powers below. The onset and entropy scales differ by up to
eleven orders of magnitude. Even for a relevant perturbation, a small splitting
of a triplet does not imply a thermodynamic crossover at that temperature.

| Sign | Triplet onset power | $T_{25}$ power | $T_{50}$ power | $T_{75}$ power | $T_{50}$ power omitting largest $\lvert D\rvert$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| $D>0$ | 6.848 | 7.112 | 7.096 | 7.095 | 7.056 |
| $D<0$ | 6.834 | 6.906 | 6.850 | 6.888 | 6.881 |

The maximum absolute log residual of the midpoint fit is 0.256 for $D>0$
and 0.184 for $D<0$. At $|D|=0.0002$, $T_{25}/T_{75}$ is about 16 for
positive $D$ but about 896 for negative $D$: similar midpoint temperatures
do not imply the same crossover shape.

### Cutoff control

Compare the fits on the **same three** magnitudes, 0.0000125, 0.00005 and
0.0002. Raising `keepenergy` from 4.5 to 5.5 changes the $T_{50}$ power
by at most 0.05, while the individual $T_{50}$ rise by 51–76%. The powers support a near-seventh-power crossover; the data do
not fix its absolute prefactor to comparable precision or establish
different asymptotic exponents for the two signs.

| Sign | Cutoff | Triplet onset power | $T_{50}$ power | $T_{50}$ at $\lvert D\rvert=0.0002$ | Infrared $S_{\rm imp}$ at $\lvert D\rvert=0.0002$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| $D>0$ | 4.5 | 6.838 | 7.155 | 7.04e-16 | 0.00000 |
| $D>0$ | 5.5 | 6.704 | 7.107 | 1.07e-15 | 0.00000 |
| $D<0$ | 4.5 | 6.826 | 6.892 | 7.01e-16 | 0.68992 |
| $D<0$ | 5.5 | 6.698 | 6.857 | 1.12e-15 | 0.69414 |

### Check in the three-plus-two basis

At $D=\pm0.0002$ and cutoff 4.5, repeat sites 0–40 with `SP2KGSZ`,
`groups=3 2` and $J_A=J_B=0.4$. At each $M$, compare the two sorted spectra
with each energy weighted by its bath-irrep dimension. The numbers of physical
states agree at every truncation. For example, on site 2 both signs keep 61,312 physical states in 316
$\mathrm{Sp}(10)$ multiplets or 1444 $\mathrm{Sp}(6)\times\mathrm{Sp}(4)$
multiplets. The comparison extends past $T_{50}$ for both signs.

| $D$ | Physical states kept at site 40 | Maximum level difference (shell units) | Maximum absolute difference in $S$, $T\chi_z$, $C$ or $\langle S_z^{\rm tot}\rangle$ |
| ---: | ---: | ---: | ---: |
| +0.0002 | 21,506 | 8.16e-11 | 4.08e-11 |
| −0.0002 | 29,062 | 4.27e-12 | 4.14e-13 |

Both `dsyevr` runs completed without eigensolver warnings. They took 22.7
and 23.8 minutes, respectively, running concurrently on an Apple M1 Max.

## Comparison with channel anisotropy

At $|D|=0.00036$, outside the fit, direct calculations give
$T_{50}=6.830\times10^{-14}$ for positive $D$ and $3.833\times10^{-14}$ for
negative $D$. These are factors of 1.58 and 0.94 times the respective
five-point extrapolations. Raising the cutoff to 5.5 gives
$8.969\times10^{-14}$ and $5.373\times10^{-14}$, shifts of 31% and 40%.
At both cutoffs the odd-shell ground states on
site 79 are $\mathrm{Sp}(10)$ singlets: one state at $M=0$ for $D>0$,
and two states at $M=\pm1$ for $D<0$.

For [channel anisotropy](SP2K_GROUPS.md) alone, $\delta J=J_A-J_B$ at $D=0$, the
**same** entropy interpolation and subtraction, with the infrared entropies
measured at zero exchange of the weaker group, give $4.951\times10^{-14}$ at
$\delta J=+0.0002$ and $4.361\times10^{-14}$ at $\delta J=-0.0002$. For all
four combinations of signs at these magnitudes, the crossover temperatures of
the two perturbations acting separately therefore agree within a factor of 1.57
at cutoff 4.5. These combinations are candidate mixed points; the separate
calculations do not locate a phase boundary.

## Reproduction

From the repository root, use a Release build with `SYM_MORE=ON`, Python
3.10 or later, NumPy and h5py:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k_single_ion.py --build build --work-root build/single-ion --jobs 2 --grouped 0.0002 --check-magnitude 0.00036
python3 -B test/scientific/benchmark_sp2k_single_ion.py --build build --work-root build/single-ion-cut --jobs 2 --cutoff 5.5 --magnitudes 1.25e-5 5e-5 2e-4 --check-magnitude 0.00036
```

The [script](benchmark_sp2k_single_ion.py) keeps inputs and raw outputs
in separate directories. Repeat with `--analyze` to regenerate `flow.tsv`
(entropy, uniform susceptibility, signed triplet splitting and total
magnetization), `crossings.tsv` (onset, entropy temperatures and
infrared drift) and `fits.tsv` (powers, log prefactors, residuals and
fit-window check). To apply the same entropy criterion to the channel anisotropy,
append `--channel-root build/groups` to the cutoff-4.5 command, using
the [channel benchmark](SP2K_GROUPS.md#reproduction) for that directory.
