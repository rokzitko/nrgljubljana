# Channel anisotropy in the spin-one Kondo model: three plus two

The benchmark measures how the crossover temperature $T^*$ of the five-channel
spin-one Kondo model depends on an exchange imbalance $\delta J=J_A-J_B$
between three equivalent channels (A) and two equivalent channels (B).
The channels have identical half-filled flat bands of half-width one; field and
single-ion anisotropy are zero. Write $E_g=\mathbf S\cdot\mathbf s_g$, with the
site-zero spin densities summed within each group. The mean exchange is fixed
to 0.4 in the [discretized Hamiltonian](README.md#exchange-constants-in-the-sp2k-reports):

$$
J_A=0.4+2\delta J/5,\qquad J_B=0.4-3\delta J/5,\qquad
H_{\rm K}=0.4(E_A+E_B)+\sqrt{6/5}\thinspace\delta J A_{32},
\qquad A_{32}=\frac{2E_A-3E_B}{\sqrt{30}}.
$$

The [channel field](SP2K_BOUNDARY.md#channel-anisotropy-and-composite-pairing)
has dimension $x=5/7$ at the five-channel fixed point. Its coupling grows
as the energy scale to the power $x-1$, so boundary CFT predicts
$T^*\propto|\delta J|^{7/2}$ in the continuum for small $|\delta J|$ at fixed
bath density. The scattering crossover at five values of $|\delta J|$, fitted
with independent powers and prefactors for the two signs, gives the powers
**3.505** for $J_A>J_B$ and **3.500** for $J_A<J_B$. The former flows to the
three-channel overscreened fixed point, the latter to the exactly screened
two-channel fixed point.

The [grouped solver](../../docs/docs/howto-multichannel.md#groups-of-equivalent-channels),
`SP2KGSU2`, uses $\mathrm{SU}(2)_{\rm spin}\times\mathrm{Sp}(6)\times\mathrm{Sp}(4)$.
Unless stated otherwise, the runs use the Yoshida mesh with $\Lambda=7$, $z=1$,
`keep=2000` and `strategy=kept`. The "cutoff" in the tables is `keepenergy`,
and $D_N=(1+\Lambda^{-1})\Lambda^{(1-N)/2}/2$ is the scale of shell $N$.

## Restoration of Sp(10)

The product shell has 20 reduced multiplets. Coupling it to spin one gives
49 multiplets, or 3072 states, on site zero. Each step adds all five channels
of a site before truncation. For $J_A=J_B$ the product-group and `SP2KSU2`
calculations must agree after restoring the physical degeneracies. In particular,

$$
\mathbf{10}\to(6,1)\oplus(1,4),\qquad
\mathbf{44}\to(14,1)\oplus(1,5)\oplus(6,4)\oplus(1,1).
$$

The last singlet is `Channel_imp` in `SP2KGSU2`. Compare it with one
component of the 44-dimensional `Channel_imp` tensor in `SP2KSU2`.
For every ordered pair of kept energy levels, sum the squared
reduced matrix elements over all multiplets and orthogonal embeddings,
weighted by the bra multiplicity divided by 1 or 44, respectively.
This comparison is invariant under rotations within degenerate levels.
Before the comparison, subtract from the scalar operator its mean over the kept
states times the identity. This mean vanishes by symmetry; even a constant offset of
$6.3\times10^{-16}$ matters when the physical matrix elements decay.
The weight error is the largest absolute difference divided by the
largest reference weight on the same shell, maximized over shells.

| `keepenergy` | Sites | Max. level error in shell units | Weight error | Max. splitting coefficient error in physical units |
| ---: | ---: | ---: | ---: | ---: |
| 4.5 | 0–46 | 1.22e-13 | 4.05e-13 | 1.78e-15 |
| 5.5 | 0–13 | 9.55e-14 | 2.18e-13 | 2.88e-15 |

At 5.5 the reference is the `cut` grid of the independent
[boundary calculation](SP2K_BOUNDARY.md#scaling-dimensions).
At 4.5 the maximum differences in entropy and $T\chi_z$ are
$3.4\times10^{-14}$ and $5.0\times10^{-14}$. The two group scattering
amplitudes agree within $3.7\times10^{-15}$.

## Linear splitting

Track the lowest multiplet in the fundamental irrep of Sp(10), with spin 1 on
even sites and spin 1/2 on odd sites. Let $R_N$ be the diagonal reduced matrix element of the
Sp(10) channel tensor in this multiplet. In the chosen phase convention
the component on the fundamental is proportional to
$-\operatorname{diag}(2 I_6,-3 I_4)/\sqrt{30}$. Its squared trace norm
is 2 before Clebsch–Gordan normalization, which requires $10/44$.
Multiplying the difference of the two eigenvalues by $\sqrt{6/5}$
therefore gives

$$
\Delta_N=\frac{E_{(6,1)}-E_{(1,4)}}{D_N},\qquad
\left.\frac{\partial\Delta_N}{\partial\delta J}\right|_{\rm fixed\ projectors}
=-\sqrt{5/44}\thinspace R_N/D_N.
$$

The last column of the restoration table compares the two symmetry bases
**before** division by $D_N$. The following check instead regenerates and
diagonalizes the grouped chain at $\delta J=\pm10^{-5}$ and forms a central
difference at `keepenergy=5.5`, `safeguard=0.0004`. The numbers of kept
multiplets for each set of quantum numbers agree with those at equal exchange
through site 13.

| Site | Fixed-projector slope | Recomputed slope | Relative change |
| ---: | ---: | ---: | ---: |
| 0 | +0.496078 | +0.496078 | <1e-9 |
| 1 | −0.764197 | −0.764197 | <1e-9 |
| 2 | +0.658065 | +0.658974 | +0.14% |
| 6 | +1.818828 | +1.731483 | −4.80% |
| 12 | +9.768940 | +8.823543 | −9.68% |
| 13 | −16.736420 | −15.101766 | −9.77% |

The first two shells have no prior truncation. Thereafter the derivative
of a projected Hamiltonian $P H P$ also contains $(\partial P)H P$
and $P H(\partial P)$: the kept subspace changes even at constant
rank. The propagated operator measures only $P(\partial H)P$ at each
projection. At site 13 the difference is −14.10% at cutoff 4.5 with
step $10^{-4}$. At cutoff 5.5 the scattering runs with step $10^{-4}$
give a slope of −15.10172 there, within 0.00005 of the result for
$10^{-5}$. The projected tensor gives the sign and normalization,
but its repeated projection biases an estimate of the crossover scale.

A separate discontinuity occurs if the truncation divides a weakly split
Sp(10) multiplet. At cutoff 4.5, `safeguard=1e-8` kept 262 rather
than 269 grouped multiplets at site 1 for $\delta J=+10^{-4}$.
The site-2 central slope was then 70% above the tensor prediction.
With `safeguard=0.003` the numbers of multiplets for both signs agree through
site 13 and the site-2 difference is +1.29%. `safeguard` keeps
nearby levels together; `fixeps=1e-10` controls energy clustering.

## Crossover observables

The runs use sites 0–46, `keepenergy=4.5` and `safeguard=0.003`. Subtract a
five-channel `SP2KSU2` free bath at $T_{\rm td}=D_N/1.25$ for entropy
and $T\chi_{\rm imp}$ (uniform susceptibility). For scattering, reconstruct
the [open-chain electron and vertex weights](SP2K_SCATTERING.md#normalization-and-reconstruction)
on sites 1–45, with $d_{\rm bra}/(4k_g)$ for a single spin and channel
in group $g$ of $k_g$ channels. Use $\mathcal S_g=1-2Y_g$ at the different
temperature $T_{\rm gt}=0.4D_N$ of the same shell. The thermal
amplitudes estimate the zero-energy scattering amplitudes in the infrared.

Define $T^*$ by the first crossing of the contrast
$\operatorname{sgn}(\delta J)(\mathcal S_B-\mathcal S_A)=0.5$ on cooling.
Interpolate in $\ln T$ separately for each parity and take the geometric
mean of the crossing temperatures. For comparison, use the contrasts 0.25 and
0.75, the entropy midpoint between the plateaus at equal exchange and with
exchange in only one group on each parity, and $|\Delta_N|=0.02$ (log-log
interpolation in $D_N$). The last criterion marks the perturbative onset of the
splitting, at a different scale from the scattering crossover.

### Fitted scales

| $\lvert\delta J\rvert$ | $T^*$ for $J_A>J_B$ | $T^*$ for $J_A<J_B$ |
| ---: | ---: | ---: |
| 0.0001 | 1.706e-13 | 2.607e-13 |
| 0.0002 | 1.940e-12 | 2.985e-12 |
| 0.0004 | 2.309e-11 | 3.539e-11 |
| 0.0008 | 2.625e-10 | 3.810e-10 |
| 0.0016 | 2.770e-09 | 4.278e-09 |

Fit the logarithm of each scale against $\ln|\delta J|$ by least squares.
The numerical powers depend weakly on the threshold and fit window.

| Stronger group | Splitting | Contrast 0.25 | Contrast 0.5 | Contrast 0.75 | Entropy midpoint |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 3.5114 | 3.4979 | 3.5054 | 3.5016 | 3.5079 |
| B | 3.5112 | 3.4969 | 3.5000 | 3.5001 | 3.5033 |

In units of the half-bandwidth, the fitted contrast-0.5 laws are
$T^{\ast}=18.20|\delta J|^{3.5054}$ (A) and $T^{\ast}=26.51|\delta J|^{3.5000}$ (B).
The prefactors depend on the definition of the scale. The odd/even powers are
3.515/3.496 (A) and 3.516/3.484 (B). Omitting the largest perturbation gives
3.534 and 3.511. The maximum absolute log residuals of the five-point fits are
0.039 and 0.043. These variations measure the sensitivity to the analysis
on a single coarse mesh; they are not statistical error bars.

As a check in the regime of weak splitting, fit the central difference
at $|\delta J|=10^{-4}$ to $D_N^{-y}$ on sites 11–23. The even and odd
estimates are $y=0.2865$ and 0.2850, close to $2/7$. By contrast, the
fixed-projector matrix element on the last eight sites of each parity
gives $x\simeq0.69774$, hence $1/(1-x)\simeq3.31$. At cutoff 5.5 the
[boundary tensor](SP2K_BOUNDARY.md#scaling-dimensions) gives 3.40.

For $|\delta J|=10^{-4}$ at cutoff 4.5, the tensor predicts
$|\Delta_N|=0.02$ at
$D_N=6.73\times10^{-10}$ (even) and $1.54\times10^{-9}$ (odd).
The direct runs give $2.30\times10^{-10}$ and $5.72\times10^{-10}$
for $\delta J>0$, and $2.50\times10^{-10}$ and $5.77\times10^{-10}$
for $\delta J<0$. The prefactor of the crossover scale must therefore be
measured directly.

### Cutoff dependence

Repeat the scattering calculation at `keepenergy=5.5` for
$|\delta J|=0.0001,0.0004,0.0016$, keeping `safeguard=0.003`. Compare
the powers on **the same three points** at both cutoffs:

| Stronger group | `keepenergy` | Contrast 0.25 | Contrast 0.5 | Contrast 0.75 |
| --- | ---: | ---: | ---: | ---: |
| A | 4.5 | 3.4976 | 3.4967 | 3.4980 |
| A | 5.5 | 3.4948 | 3.4946 | 3.4960 |
| B | 4.5 | 3.4965 | 3.5006 | 3.4998 |
| B | 5.5 | 3.4956 | 3.4999 | 3.4995 |

Raising the cutoff lowers $T^*$ by 4.4–7.3% for $\delta J>0$ and 5.5–7.0%
for $\delta J<0$. The change in either contrast-0.5 power is below 0.003.
The data support the predicted exponent more precisely than they
determine an absolute crossover temperature.

### Collapse and infrared limits

Use the fitted contrast-0.5 power law for each sign, with no individual
temperature shifts or vertical rescaling. Interpolate each parity onto
101 equally spaced points in $-6\le\ln(T/T^*)\le4$. The table gives
the rms of the pointwise population standard deviations across the
five curves, averaging the variance over both parities and the grid.

| Stronger group | $S_{\rm imp}$ | $T\chi_{\rm imp}$ | $\mathcal S_A$ | $\mathcal S_B$ |
| --- | ---: | ---: | ---: | ---: |
| A | 0.00308 | 0.000152 | 0.00357 | 0.00356 |
| B | 0.00704 | 0.000193 | 0.00544 | 0.00827 |

The parity-averaged $T\chi_{\rm imp}$ varies by only about 0.0006 over this
window, so its small spread is a weak test. The entropy and scattering
amplitudes resolve the crossover more clearly.

Even–odd oscillations are large: at equality the last two entropy values
on sites 44 and 45 are 1.212 and 0.390. The following infrared estimates
average sites 38–45 with equal weights. The controls with exchange in only one
group include all five bands, with the other exchange set to zero.

| Run | $S_{\rm imp}$ | $T\chi_{\rm imp}$ | $\mathcal S_A$ | $\mathcal S_B$ |
| --- | ---: | ---: | ---: | ---: |
| Equal exchange | 0.80093 | 0.00045 | +0.25374 | +0.25374 |
| $\delta J=+0.0001$ | 0.48554 | 0.00031 | −0.36790 | +0.99923 |
| $\delta J=+0.0016$ | 0.48314 | 0.00048 | −0.37465 | +1.00000 |
| $J_A=0.4$, $J_B=0$ | 0.48317 | 0.00048 | −0.37476 | +1.00000 |
| $\delta J=-0.0001$ | 0.01550 | 0.00076 | +0.99999 | −0.99587 |
| $\delta J=-0.0016$ | 0.02163 | 0.00124 | +1.00000 | −0.99565 |
| $J_A=0$, $J_B=0.4$ | 0.02164 | 0.00124 | +1.00000 | −0.99565 |

For comparison, the continuum [entropy](SP2K_ENTROPY.md) and
[scattering](SP2K_SCATTERING.md) predictions for
$(S_{\rm imp},\mathcal S_A,\mathcal S_B)$ are $(0.80959,0.24698,0.24698)$
at equality, $(0.48121,-0.38197,1)$ for $\delta J>0$ and $(0,1,-1)$ for
$\delta J<0$. All three have $T\chi_{\rm imp}\to0$. The residual
entropy near 0.022 for $\delta J<0$ is also present in the exactly
screened control. The largest absolute eight-site mean of $X_g+Y_g-1$
is 0.0091. At cutoff 5.5 and $|\delta J|=0.0016$ the amplitudes
$(\mathcal S_A,\mathcal S_B)$ are $(-0.38126,1.00000)$ for $\delta J>0$ and
$(1.00000,-1.00047)$ for $\delta J<0$. The small overshoot of the unitary limit
shows the accuracy of the finite-mesh estimator.

### Computational cost

At equal exchange and cutoff 4.5, site 2 keeps 61,312 physical states:
82 Sp(10) multiplets or 405 product-group multiplets. The next step
diagonalizes 5517 or 65,112 reduced states, respectively, distributed
across symmetry blocks. The physical dimension before truncation is
62,783,488 in both bases. At cutoff 5.5 the product-group calculation
keeps 728 multiplets on site 2, representing 119,064 physical states.

On macOS arm64 with Accelerate, the ten runs at nonzero $\delta J$ and
cutoff 4.5 took 128–276 s each with `dsyevd`, including the two
chain-end dumps. Solver-reported peak memory was 484–559 MB per run.
Four calculations ran concurrently. At cutoff 5.5 the six simultaneous
runs took 782–839 s each and reported peaks of 1554–1725 MB. The machine
also ran other calculations at the time. The grouped runs at equal exchange and
with exchange in only one group use `dsyevr` with `diagratio=0.02`: all
eigenvalues still enter the thermodynamic functions. The free bath uses `dsyev`.

## Fixed-spin-projection control

`SP2KGSZ` uses $\mathrm{U}(1)_{S_z}\times\mathrm{Sp}(6)\times\mathrm{Sp}(4)$
and permits $D S_z^2$ at unequal $J_A,J_B$. At $D=0$, a kept level
of total spin $J$ with labels $(2J+1,R_A,R_B)$ must occur once in each axial
sector $(2M+1,R_A,R_B)$ for $M=-J,\ldots,J$. Compare the sorted energies
within each such sector on every shell, the number of kept physical
states, the entropy, $T\chi_z$ and heat capacity of the full shell, and both
scattering amplitudes. The bath subtraction is common to the two calculations. For
the axial open chain ends the stored component has $\Delta S_z=+1/2$;
its trace factor is $\dim R_A\dim R_B/(2k_g)$.

The matched runs use `keep=6000`, `safeguardmax=2000` and the same
`keepenergy` and `safeguard` as the SU(2) reference: `keep=2000` would already
limit the axial run at cutoff 5.5. At cutoff 4.5,
$\delta J=+0.0016$, shell 2 keeps 405 SU(2) multiplets or 1444
axial multiplets, both representing 61,312 physical states. On shells
0–6 the largest difference of kept energies is $4.2\times10^{-14}$ in
shell units. The maximum absolute differences in entropy, $T\chi_z$ and
heat capacity are $2.4\times10^{-14}$, $4.1\times10^{-14}$ and
$9.3\times10^{-14}$. On shells 1–5 both scattering amplitudes agree
within $1.2\times10^{-14}$.

With the same positive $\delta J$ and full diagonalization, the numbers of kept
physical states and the projected sectors match through shell 24. The maximum
energy difference is $2.31\times10^{-12}$ in shell units; entropy,
$T\chi_z$ and heat capacity agree within $5.2\times10^{-13}$. The largest
scattering differences on shells 1–23 are $8.7\times10^{-13}$ for A and
$1.01\times10^{-12}$ for B. The axial contrast crosses 0.5 at
$3.299\times10^{-9}$ on odd shells and $2.326\times10^{-9}$ on even shells.
Their geometric mean, $T^*=2.77016412\times10^{-9}$ in half-bandwidth
units, agrees with the direct SU(2) run to $1.2\times10^{-11}$ relative.
The kept levels of this SU(2) run also agree with the corresponding shells
of the run to site 46 within $4.7\times10^{-14}$.

At cutoff 5.5 and $\delta J=-0.0016$, shell 2 keeps 728 SU(2) or
2376 axial multiplets, representing 119,064 physical states. Through
shell 3, the numbers of physical states and the projected sectors match; all
kept energies agree within $2.9\times10^{-14}$ in shell units. The maximum
thermodynamic difference is $1.0\times10^{-13}$, and the two group
scattering amplitudes agree within $4.5\times10^{-15}$ on shells 1–2.

The table gives the wall time of the solver and the peak resident memory (RSS)
of the process on an Apple M1 Max (64 GiB, Release build, Accelerate). The
SU(2) and axial runs of a pair were sequential; other calculations overlapped.
The thread entries are requested limits: even with a limit of one, process CPU
time was about three times wall time. `dsyevr` first computes all eigenvalues and then the eigenvectors requested by
`diagratio=0.02`. The memory figures include temporary LAPACK workspace.

| Cutoff | $\delta J$ | Last shell | Solver (BLAS thread limit) | SU(2) time | Axial time | SU(2) peak RSS | Axial peak RSS |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 4.5 | +0.0016 | 6 | `dsyevr` (1) | 11.3 s | 281 s | 117 MiB | 419 MiB |
| 4.5 | +0.0016 | 24 | `dsyevd` (4) | 44.1 s | 710 s | 542 MiB | 4639 MiB |
| 5.5 | −0.0016 | 3 | `dsyevr` (1) | 23.7 s | 1014 s | 192 MiB | 958 MiB |

At cutoff 4.5 a single axial run through this crossover is feasible:
about 12 minutes and 4.53 GiB peak RSS, or 16 times the SU(2) wall time
and 8.6 times its memory. The largest Hamiltonian block grows from
1153 to 3451 states, and 692 of the 710 axial seconds go to building
and diagonalizing the Hamiltonian blocks. At cutoff 5.5 the largest
axial block already has 5677 states at shell 3; that shell alone takes
688 s with `dsyevr`. At this cutoff the agreement is established only on short
chains, and the cost through the crossover was measured only at 4.5. Finite $D$
can change which states meet the energy cutoff.

For an independent check at $D=0.13$, $J_A=0.41$, $J_B=0.26$ and
$\Lambda=10$, the [Fock-space test](validate_sp2k_groups.py) compares
all 3072 site-zero energies, the two group electron and vertex integrals
at site zero, and all 3072 two-site energies with one electron in each
channel, resolved by total $S_z$. For two one-channel groups it also
compares longitudinal and fermion responses through one extension at
both signs of $D$ with a local field.

## Reproduction

Use a Release build with `SYM_MORE=ON`, Python 3.10 or later, NumPy and
h5py. From the repository root, using fresh work directories:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k_groups.py --build build --work-root build/groups
python3 -B test/scientific/benchmark_sp2k_groups.py --build build --work-root build/groups-cut --cutoff 5.5 --control
python3 -B test/scientific/benchmark_sp2k_boundary.py --build build --work-root build/boundary
python3 -B test/scientific/benchmark_sp2k_groups.py --build build --work-root build/groups-linear --cutoff 5.5 --safeguard 0.0004 --boundary build/boundary/k5-cut/2S2
```

The last command can reuse an existing `k5-cut/2S2` directory. Add
`--jobs N` for $N$ concurrent calculations, each with single-threaded BLAS.
The [script](benchmark_sp2k_groups.py) keeps the input and raw
output of each run. Append `--analyze` with the same options to regenerate
`flow.tsv`, `crossings.tsv` and `collapse.tsv`, or `control.tsv` and
`linear.tsv` for the two checks. Parity 0 is even. `flow.tsv` includes
the normalization residuals $X_g+Y_g-1$ and the signed splitting in
shell units. For the independent short-chain tests, configure with
`TEST_SCIENTIFIC=ON` and run `ctest --test-dir build -R '^scientific_sp2k_groups$' --output-on-failure`.

The [axial script](benchmark_sp2kg_axial.py) runs a direct SU(2) control
followed by the axial calculation. Peak RSS is measured with `/usr/bin/time`
(macOS `-l`, or GNU time on Linux when installed); solver timing excludes
initialization. Use new directories, or add `--analyze` with the original settings:

```sh
python3 -B test/scientific/benchmark_sp2kg_axial.py --build build --work-root build/axial-45 --partial
python3 -B test/scientific/benchmark_sp2kg_axial.py --build build --work-root build/axial-55 --cutoff 5.5 --delta -0.0016 --last 3 --partial
python3 -B test/scientific/benchmark_sp2kg_axial.py --build build --work-root build/axial-crossover --last 24 --threads 4
```
