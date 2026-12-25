# Spectral Function After a Quench: Published Results

This page compares the nonequilibrium spectral function $A(\omega,t)$ of
[the formalism](tdnrg.md#spectral-function-after-the-quench) with two
published TDNRG calculations for the Anderson model:

- H. T. M. Nghiem and T. A. Costi, Phys. Rev. Lett. 119, 156601 (2017):
  interaction and level quenches into the Kondo regime;
- I. Weymann, J. von Delft and A. Weichselbaum, Phys. Rev. B 92, 155435
  (2015): the hybridization switched on.

The main results are in the [summary](#summary). Tests against exact diagonalization are on
[a separate page](tdnrg-spectral-tests.md).

The model is the Anderson model with a flat band of half-width
$D=1$ and hybridization $\Gamma$. The Kondo temperature is a crossover scale without a unique
definition, see [the definitions used in this documentation](tools.md#definitions-of-the-kondo-temperature). Each
section uses the formula of the respective paper, so that the times $tT_K$ and frequencies
$\omega/T_K$ can be compared.

The two scripts are in
`tdnrg/use-cases/`. Each writes `summary*.dat` and `figure.png`; the solver
outputs in `run*/` are not kept in git. Each $z$ is reduced to broadened spectra in
its run directory (`reduced.npz`), and its weight file
`tdnrg_spec_<name>.bin` (about 0.2 GB) is then deleted. The $z$ average is
the mean of the reduced spectra, which is exact because $A(\omega,t)$ is
linear in the weights.

## Nghiem and Costi, PRL 119, 156601 (2017)

### Setup

For the symmetric final Hamiltonians, $\varepsilon_d=-U/2$,

$$
T_K=\sqrt{\frac{\Gamma U}{2}}\exp\left[-\frac{\pi U}{8\Gamma}+\frac{\pi\Gamma}{2U}\right].
$$

$\Gamma=10^{-3}$, $T=10^{-12}$ ($T/T_K<10^{-7}$ for both $H^f$), reference
time $t=t_2>0$, and two quenches:

| | Initial $H^i$ | Final $H^f$ | $T_K$ of $H^f$ | $N_z$ | Snapshots $tT_K$ |
|---|---|---|---|---|---|
| A | $\varepsilon_d=-15\Gamma$, $U=30\Gamma$ ($T_K^i=3\times10^{-8}$) | $\varepsilon_d=-6\Gamma$, $U=12\Gamma$ | $2.5\times10^{-5}$ | 32 | $10^{-3}$, 1, $10^3$ |
| B | $\varepsilon_d=-\Gamma$, $U=8\Gamma$ (mixed valence) | $\varepsilon_d=-4\Gamma$, $U=8\Gamma$ | $1.0\times10^{-4}$ | 64 | $10^{-4}$, 1, $10^4$ |

NRG parameters: QS symmetry, $\Lambda=4$, $N_{\max}=42$, $E_{\rm cut}=18$
(`keepenergy`), at most 1200 multiplets. The broadening is log-Gaussian with
$b=0.3$ plus the Hilbert transform of the same kernel for the
principal-value part. The height at the Fermi level is also given with
Lorentzians of width $|x|/N_z$, the scheme of Nghiem, Dang and Costi,
[Phys. Rev. B 101, 115117 (2020)](https://doi.org/10.1103/PhysRevB.101.115117).

Differences from the paper:

- $E_{\rm cut}=18$ instead of 24. At $\Lambda=4$ and $E_{\rm cut}=24$,
  the shells keep 500–1200 multiplets (up to 2800 on shells 4–6), and the
  $n_a^2n_b$ cost of the spectral weights is about 25 minutes per $z$
  with 8 parallel runs. $E_{\rm cut}=18$ takes about 1.5 minutes. The
  whole script then runs in about 40 minutes.
- The height "at $\omega=0$" is evaluated at $|\omega|=0.1\thinspace T_K$ (mean of
  $\pm\omega$), and also at 0.01, 0.03 and $0.3\thinspace T_K$ in `summary_*.dat`.
  At finite $t$, $A(\omega,t)$ is resolved only for
  $\omega\gtrsim1/t$. Below that, spectra at fixed $z$ oscillate strongly
  in $\omega$, and the $z$ average converges slowly; this is visible in
  the figure at $|\omega|\lesssim10^{-2}T_K$.

### Results

![Nghiem and Costi 2017, quenches A and B](images/tdnrg/nghiem_costi_2017.png)

(a, b) Quench A: $\pi\Gamma A(\omega,t)$ for $\omega<0$ and $\omega>0$
at three times and $t\to\infty$, with the equilibrium spectral functions of
$H^i$ (dotted) and $H^f$ (gray). The dashed vertical line marks
$|\varepsilon_d^f|$. (c) $\pi\Gamma A(0.1\thinspace T_K,t)$ against $t$, with
log-Gaussian and Lorentzian broadening. (d–f) The same for quench B.

Numbers from `summary_A.dat` and `summary_B.dat` ($\pi\Gamma A$ at
$|\omega|=0.1\thinspace T_K$, $N_z$-averaged):

| | A | B | Paper |
|---|---|---|---|
| Initial state, equilibrium FDM, $\omega\to0$ | 0.978 | 0.744 | Friedel $\sin^2(\pi n_d/2)$ within 3% |
| Friedel value $\sin^2(\pi n_d/2)$ | 1.000 | 0.761 | |
| Final state, equilibrium FDM | 0.968 | 0.969 | |
| $t\to\infty$, log-Gaussian | 0.807 | 0.785 | |
| $t\to\infty$, Lorentzian $\lvert x\rvert/N_z$ | 0.863 | 0.808 | within 15% of 1 |
| $\max_{t>0}\lvert\int A\thinspace d\omega-1\rvert$ | 0.014 | 0.009 | sum rule to 1% or better |
| $\int A\thinspace d\omega-1$ at $t=0$ | $2\times10^{-15}$ | $2\times10^{-16}$ | exact |

Agreement with the paper:

- **Initial state.** The Friedel sum rule of the initial equilibrium state
  holds to 2.2% in both cases (A: 0.978 against 1; B: 0.744 against 0.761).
- **Hubbard satellites.** They appear at all $t>0$. For A they are at
  $\omega=\pm5.6\Gamma$, as in the
  equilibrium spectral function of $H^f$ on the same $\omega$ grid. For B they are at $-3.6\Gamma$ and $+4.2\Gamma$
  at $tT_K=10^{-4}$, and at $\pm3.6\Gamma$ for $tT_K\ge1$; in equilibrium they are at $\pm3.8\Gamma$. For quench A, the satellite
  of $H^i$ at $15\Gamma$ is gone already at $tT_K=10^{-3}$.
- **Formation of the Kondo resonance.** For quench A, at $tT_K=10^{-3}$
  $\pi\Gamma A$ at $0.1\lesssim|\omega|/T_K\lesssim1$ is about 0.6. By
  $tT_K\approx1$ it has grown to its long-time value. The low-energy
  structure on the scale $T_K$ then sharpens down to energies $\sim1/t$.
- **Quench B.** At $tT_K=10^{-4}$ the satellites are strongly asymmetric
  (heights 0.26 at $\omega<0$ and 0.11 at $\omega>0$). For
  $tT_K\ge1$ they are equal within 0.01. The low-energy spectral function
  exceeds $1/(\pi\Gamma)$ at short times: $\pi\Gamma A(0.1\thinspace T_K,t)$
  reaches 1.03 at $tT_K\approx0.03$ (panel f), and at $tT_K=10^{-4}$,
  $\pi\Gamma A(\omega,t)$ has peaks of up to 1.4 at $2\times10^{-3}\lesssim|\omega|/T_K\lesssim1$, for both signs of $\omega$.
- **Long-time limit.** $\pi\Gamma A(0.1\thinspace T_K,\infty)$ lies below the
  equilibrium value (incomplete thermalization on the Wilson chain). With
  the Lorentzian scheme of the paper it is 0.86 (A), 14% below the unitary
  value, consistent with the paper's statement. For B it is 0.81, 19%
  below. Log-Gaussian broadening gives values lower by 0.06 (A) and 0.02 (B).
- **Sum rule.** It holds to 1.4% (A) and 0.9% (B) for $z$-averaged
  results at all $t>0$, and to 3–4% for $z=1$ alone.

At $tT_K\ge1$, $\pi\Gamma A(0.1\thinspace T_K,t)$ with log-Gaussian broadening still varies between 0.77 and 0.86 (A) and between
0.72 and 0.87 (B), because the $z$ average does not remove the oscillating terms completely. This scatter is
comparable to the difference between the two broadening schemes.

### Running

```
cd tdnrg/use-cases/nghiem_costi_2017_spectral
python3 run.py ../../../build 8        # both quenches, about 40 minutes
python3 run.py ../../../build 8 A      # one quench
```

## Weymann, von Delft and Weichselbaum, PRB 92, 155435 (2015)

### Setup

The hybridization is switched on at $t=0$: $\Gamma=0\to0.01$, with
$U=0.12$ and $\varepsilon_d=-U/3$. The Kondo temperature is
$T_K=\sqrt{\Gamma U/2}\thinspace\exp[\pi\varepsilon_d(\varepsilon_d+U)/2\Gamma U]=3.7\times10^{-4}$. The initial
state is the decoupled impurity, with its spin doublet as the ground state.
The paper used $\Lambda=2$, $N=50$, $M_K=1024$ kept states, and the
ground state as the initial state.

Here: QSZ symmetry (so that `keep` counts states), $\Lambda=2$,
$N_{\max}=50$, `keep=1024`, $T=10^{-9}$, the spin-up spectral function
`A_d-A_d-u`, log-Gaussian broadening $b=0.4$, $z=1$ as in the paper, and
an average over $N_z=8$ values of $z$.

Their long-time spectral function is $A_{\rm diag}$, the spectral function
of the diagonal ensemble in the complete Anders–Schiller basis. The
$t\to\infty$ limit here is Eq. (21) of Nghiem and Costi 2020: the diagonal
elements of $\rho^{i\to f}(m)$ on all states of each shell, plus
coherences between degenerate states. The two constructions treat
the coherences of kept states differently, so the values
need not be identical.

### Results

![Weymann et al. 2015, hybridization quench](images/tdnrg/weymann_2015.png)

(a) $\pi\Gamma A_\uparrow(\omega,t)$ for $\omega>0$ and $z=1$, at
three times and $t\to\infty$, with the ground-state spectral function of
$H^f$ (gray). The dashed line marks the long-time height 0.7 of Weymann et
al. (b) The same averaged over $N_z=8$. (c) $\pi\Gamma A(0.1\thinspace T_K,t)$
against $t$.

From `summary.dat` ($\pi\Gamma A$, mean of $\pm\omega$):

| | $0.01\thinspace T_K$ | $0.03\thinspace T_K$ | $0.1\thinspace T_K$ | $0.3\thinspace T_K$ | Paper, $\omega\to0$ |
|---|---|---|---|---|---|
| Ground state of $H^f$, $N_z=8$ | 0.949 | 0.948 | 0.941 | 0.887 | 0.99 |
| $t\to\infty$, $N_z=8$ | 0.697 | 0.635 | 0.689 | 0.694 | about 0.7 |
| $t\to\infty$, $z=1$ | 0.645 | 0.617 | 0.678 | 0.719 | about 0.7 |

Agreement with the paper:

- **Long-time height.** The long-time Kondo resonance has
  $\pi\Gamma A\approx0.69$ at $0.1\thinspace T_K$. The values at the four probe energies differ by up to 0.06
  for $N_z=8$ and 0.10 for $z=1$. This agrees
  with the value of the paper, about 0.7, against about 0.95 for the ground state of
  the same broadened calculation. According to the paper, the energy injected by the quench
  corresponds to an effective temperature somewhat below $T_K$.
- **Formation time.** For $N_z=8$, $\pi\Gamma A(0.1\thinspace T_K,t)$ rises from 0.42 at
  $tT_K=10^{-3}$ to its long-time value at $tT_K\approx0.3$. It then
  varies between 0.63 and 0.73, with mean 0.68 (for $z=1$ between 0.53 and 0.85, with mean 0.70). The resonance therefore forms on the time scale $1/T_K$, as
  in the paper.
- **Sum rule.** It holds to 3.4% ($N_z=8$) and 5.9% ($z=1$) at
  $t>0$, and is +2.6% at $t\to\infty$. This is larger than for the
  Nghiem–Costi runs at $\Lambda=4$ with $E_{\rm cut}=18$; with 1024 kept
  states at $\Lambda=2$, the truncation is the coarser one.

At $\omega\lesssim10^{-2}T_K$ the long-time spectrum
has unphysical sharp spikes, up to $\pi\Gamma A\approx5$ for $z=1$. The figure
clips them. Runs at fixed $z$ show that they come from the truncation:

- they are unchanged when the initial temperature is lowered from
  $10^{-9}$ to $10^{-10}$, or the chain is extended from 50 to 60 sites;
- with `keep=2048`, $\pi\Gamma A(10^{-3}T_K,\infty)$ drops from 4.8 to 0.9;
- at $|\omega|\gtrsim0.03\thinspace T_K$ the two truncations agree within about
  0.05.

### Running

```
cd tdnrg/use-cases/weymann_2015_gamma_quench
python3 run.py ../../../build 8        # about 30 minutes
```

## Summary

| Result | Paper | Here |
|---|---|---|
| Friedel sum rule of the initial state, Nghiem and Costi (NC) | within 3% | 2.2% (A and B) |
| Sum rule of $A(\omega,t)$ at $t>0$ | 1% or better | 0.9–1.4% (NC, $N_z$-averaged); 3.4% (Weymann, $N_z=8$) |
| Satellites at $\pm\varepsilon_d^f$ for all $t>0$ | yes | yes, within $0.5\Gamma$ of the equilibrium NRG satellites |
| Asymmetric satellites at short $t$ (NC B) | yes | 0.26 against 0.11 at $tT_K=10^{-4}$ |
| Kondo resonance forms for $t\gtrsim1/T_K$ | yes | yes (NC A, Weymann) |
| Long-time $\pi\Gamma A(0)$, NC A | within 15% of 1 | 0.86 (Lorentzian), 0.81 (log-Gaussian) |
| Long-time $\pi\Gamma A(0)$, Weymann | about 0.7 | 0.69 |
