# Single-electron scattering in the overscreened Kondo model

The benchmark compares the zero-energy single-electron scattering amplitude
with boundary CFT for the 15 overscreened models and the grids of the
[entropy benchmark](SP2K_ENTROPY.md). The T-matrix spectral density is
reconstructed from matrix elements at the open end of the Wilson chain.

On the main grid the estimate has the predicted sign for **12/12** nonzero
amplitudes. The largest absolute deviation from CFT over all 15 models is
**0.00194**. The largest absolute sum of the amplitudes of a complementary
pair, which should vanish, is **0.00175**. The three amplitudes predicted to
be zero have magnitudes at most **0.000964**.

At particle-hole symmetry and zero field the zero-energy single-electron
amplitude is real. For $0<2S<k$, [boundary CFT](https://arxiv.org/abs/cond-mat/9512099)
predicts

$$
\mathcal S^{(1)}_S=\frac{\cos[(2S+1)\theta]}{\cos\theta},
\qquad \theta=\frac{\pi}{k+2}.
$$

Complementary spins $S$ and $k/2-S$ have opposite amplitudes. For $S=k/4$ the
amplitude vanishes; the T-matrix spectral density remains finite.
The [scaling report](SP2K_SCALING.md) tests the leading correction to
scattering and compares the multiplet spectra of the two spins.

## Scattering amplitudes

The estimate is $1-2\overline Y$, where $Y$ is the dimensionless thermally
averaged T-matrix spectral density [defined below](#normalization-and-reconstruction)
and $\overline Y$ its mean over shells 56–63, with equal weight on even and odd
shells. No complementary spin, exact amplitude or fitted normalization enters
the estimate.

| $k$ | $S$ | CFT | NRG | NRG − CFT | Drift | Cutoff change | Mesh change | Temperature change |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1/2 | +0.000000 | -0.000793 | -7.93e-04 | 1.2e-07 | +5.18e-06 | +3.13e-04 | +6.74e-04 |
| 3 | 1/2 | +0.381966 | +0.382363 | +3.97e-04 | 1.7e-06 | +3.31e-05 | -2.88e-05 | -2.12e-04 |
| 3 | 1 | -0.381966 | -0.383906 | -1.94e-03 | 1.7e-06 | +2.08e-05 | +5.25e-04 | +1.82e-03 |
| 4 | 1/2 | +0.577350 | +0.577919 | +5.68e-04 | 1.4e-06 | +2.09e-04 | -1.25e-05 | +1.28e-04 |
| 4 | 1 | +0.000000 | -0.000122 | -1.22e-04 | 2.2e-06 | +3.38e-04 | +5.26e-05 | +1.50e-03 |
| 4 | 3/2 | -0.577350 | -0.579206 | -1.86e-03 | 1.5e-06 | +3.89e-04 | +6.09e-04 | +3.43e-03 |
| 5 | 1/2 | +0.692021 | +0.692781 | +7.60e-04 | 5.5e-07 | +8.56e-04 | +2.75e-04 | +2.15e-03 |
| 5 | 1 | +0.246980 | +0.247711 | +7.31e-04 | 1.1e-06 | +1.15e-03 | +2.45e-04 | +3.24e-03 |
| 5 | 3/2 | -0.246980 | -0.247165 | -1.85e-04 | 1.1e-06 | +1.18e-03 | -2.45e-04 | +4.38e-03 |
| 5 | 2 | -0.692021 | -0.692372 | -3.51e-04 | 5.9e-07 | +3.86e-03 | -9.57e-04 | +9.28e-03 |
| 6 | 1/2 | +0.765367 | +0.766249 | +8.82e-04 | 7.8e-07 | +8.72e-04 | +1.85e-04 | +3.46e-03 |
| 6 | 1 | +0.414214 | +0.415613 | +1.40e-03 | 1.7e-06 | +2.43e-04 | +3.02e-04 | +5.46e-03 |
| 6 | 3/2 | +0.000000 | +0.000964 | +9.64e-04 | 2.3e-06 | +3.65e-03 | +2.07e-04 | +6.77e-03 |
| 6 | 2 | -0.414214 | -0.414056 | +1.57e-04 | 1.9e-06 | +5.07e-03 | -4.45e-04 | +8.92e-03 |
| 6 | 5/2 | -0.765367 | -0.764498 | +8.69e-04 | 9.6e-07 | +9.95e-03 | -1.84e-03 | +1.97e-02 |

Drift is the absolute change from shells 48–55 (maximum 2.26e-06). The last
three columns are signed shifts when `keepenergy` is reduced by one, $\Lambda$
is increased by one, or the ratio of temperature to shell scale is changed
from 0.4 to 0.5. The first two use separate NRG runs; the third uses the same
transitions with different thermal weights. The largest absolute shifts are
0.00995, 0.00184 and 0.0197, respectively. They exceed the drift, so a
stationary value on late shells does not establish continuum accuracy.
The [normalization comparison](SP2K_NORMALIZATION.md) uses the electron
and vertex weights together and includes a higher-cutoff check.

### Complementary pairs

Each entry is the sum of two independently estimated amplitudes, expected
to vanish.

| $k$ | $S$ | $k/2-S$ | Main | Lower cutoff | Coarser mesh |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1/2 | 1 | -1.54e-03 | -1.49e-03 | -1.05e-03 |
| 4 | 1/2 | 3/2 | -1.29e-03 | -6.90e-04 | -6.91e-04 |
| 5 | 1/2 | 2 | +4.09e-04 | +5.12e-03 | -2.74e-04 |
| 5 | 1 | 3/2 | +5.46e-04 | +2.87e-03 | +5.47e-04 |
| 6 | 1/2 | 5/2 | +1.75e-03 | +1.26e-02 | +9.76e-05 |
| 6 | 1 | 2 | +1.56e-03 | +6.87e-03 | +1.41e-03 |

## Normalization and reconstruction

For one channel and spin, let $f_0^\dagger$ create an electron on site zero and
let $F^\dagger=[H_{\rm K},f_0^\dagger]$ be the exchange vertex, which includes
the factor $J/2$. At zero field the static spin term in the equation of motion
vanishes, and $\mathcal T^R=G^R_{FF^\dagger}$.
Writing $A=-\operatorname{Im}G^R/\pi$, define the electron weight $X$ and the
vertex weight $Y$,

$$
X=\frac{\langle A_{f_0}\rangle_T}{\rho_\Lambda},\qquad
Y=\pi^2\rho_\Lambda\langle A_F\rangle_T,\qquad
\rho_\Lambda=\frac{\Lambda-1}{(\Lambda+1)\ln\Lambda}.
$$

Here $\langle A\rangle_T$ integrates the spectrum against the negative
derivative of the Fermi function. For a flat band of half-width one, each
positive Yoshida interval has weight $(1-\Lambda^{-1})\Lambda^{-j}/2$
at energy $(1+\Lambda^{-1})\Lambda^{-j}/2$ for $j=0,1,\ldots$.
Dividing the weight by the energy and by the logarithmic spacing $\ln\Lambda$
gives $\rho_\Lambda$, the log-averaged density of states per spin and channel.
It equals $1/(2A_\Lambda)$, with the
[correction](README.md#exchange-constants-in-the-sp2k-reports) $A_\Lambda$ of
the exchange constant, and tends to $1/2$ as $\Lambda\to1$. This prescription approximates
the low-energy continuum. There $\mathcal S^{(1)}=1-2\pi i\rho\mathcal T^R(0)$ and
$G^R_{f_0}=g+g^2\mathcal T^R$ with $g(0)=-i\pi\rho$, so $X+Y\to1$.

For a transition $b\to a$ between kept states of the open chain ending
at site $N$, let $\omega=E_a-E_b$ in physical units. Start with $p_N=1$,
$p_{N+1}=0$ and use the analytic Wilson hoppings $t_i$ to work back to
site zero:

$$
t_{i-1}p_{i-1}=\omega p_i-t_i p_{i+1},\quad i=N,\ldots,1,
\qquad q=\omega p_0-t_0p_1.
$$

For an untruncated chain the equations of motion give the transition
matrix elements of $f_0^\dagger$ and $F^\dagger$ as $p_0$ and $q$ times
that of $f_N^\dagger$, respectively. For each reduced matrix element
$M_{ab}$ of this last operator, the thermal sum uses

$$
\frac{d_a\lvert M_{ab}\rvert^2}{4k\thinspace T Z
(\exp(E_a/T)+\exp(E_b/T))}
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
| 2 | 1/2 | +0.07836 | -0.07995 | +7.90e-04 | +0.03364 | -3.36e-02 |
| 3 | 1/2 | +0.41287 | +0.35185 | +7.68e-04 | +0.40465 | -3.07e-02 |
| 3 | 1 | -0.24801 | -0.51980 | +7.70e-04 | -0.33915 | -3.29e-02 |
| 4 | 1/2 | +0.58986 | +0.56598 | +6.14e-04 | +0.56174 | +6.85e-02 |
| 4 | 1 | +0.06102 | -0.06126 | +1.04e-04 | -0.12268 | +1.32e-01 |
| 4 | 3/2 | -0.43066 | -0.72775 | +6.36e-04 | -0.70435 | +7.76e-02 |
| 5 | 1/2 | +0.69770 | +0.68786 | -4.71e-04 | +0.61117 | +8.47e-01 |
| 5 | 1 | +0.27039 | +0.22503 | -4.69e-04 | +0.01160 | +4.79e-01 |
| 5 | 3/2 | -0.19002 | -0.30431 | -3.91e-04 | -0.86335 | +4.46e-01 |
| 5 | 2 | -0.59077 | -0.79397 | -2.53e-04 | -2.08645 | +7.42e-01 |
| 6 | 1/2 | +0.76964 | +0.76285 | -1.41e-03 | +0.64748 | +9.40e-01 |
| 6 | 1 | +0.42799 | +0.40324 | -1.20e-03 | +0.15864 | +7.07e-01 |
| 6 | 3/2 | +0.02984 | -0.02791 | -1.26e-03 | -0.43196 | +4.56e-01 |
| 6 | 2 | -0.36250 | -0.46561 | -9.54e-04 | -1.45175 | +6.48e-01 |
| 6 | 5/2 | -0.68807 | -0.84092 | -9.46e-04 | -2.42206 | +8.88e-01 |

The free chain ($S=0$) and the fully screened one-channel model
($S=1/2$) test the two limiting amplitudes. For the free chain $F=0$,
so the propagated amplitude is exactly one even if the electron weight drifts.
The fully screened estimate overshoots the unitary limit by 0.0052; the
values are not clipped.

| $k$ | $S$ | Limit | NRG | Residual | Propagated amplitude | Propagated residual |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | +1 | +1.000000 | +2.57e-03 | +1.000000 | +1.47e-01 |
| 1 | 1/2 | -1 | -1.005154 | +2.58e-03 | -0.910350 | -4.48e-02 |
| 5 | 0 | +1 | +1.000000 | +1.43e-04 | +1.000000 | +5.79e-01 |

## Reproduction

Use the [entropy benchmark settings](SP2K_ENTROPY.md#parameters-and-free-bath-check)
for $k=2,\ldots,6$, and $\Lambda=4$, `keepenergy=8` for $k=1$.
The temperature in the thermal averages is
$T_N=0.4(1+\Lambda^{-1})\Lambda^{(1-N)/2}/2$ (`gtp=0.4`).
The seed is site zero. `Nmax=64` adds one extra shell because the solver
calculates the chain-end matrix only when another iteration follows.

From the repository root with a Release build including `SYM_MORE` and the
[scientific Python dependencies](README.md#running-tests), choose a new directory:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k_scattering.py --build build --work-root build/sp2k-scattering
```

The [script](benchmark_sp2k_scattering.py) runs 48 calculations by default,
including the three controls. It keeps the input files, logs with `dump_f=true`,
`annotated.dat` and transport data. `--analyze` regenerates this report, the
[scaling report](SP2K_SCALING.md) and their TSV files in the run directory from
completed runs. `scattering.tsv` gives $X,Y$ for each shell at both temperature
ratios, 0.4 and 0.5, and the propagated values at 0.4. `--jobs` sets the number
of concurrent runs (default one). Add `--higher-cutoff` to both generation and
analysis to include the normalization comparison.
