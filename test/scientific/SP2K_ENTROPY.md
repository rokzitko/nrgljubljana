# Residual entropy of the overscreened multichannel Kondo model

The benchmark compares the residual impurity entropy of the isotropic
$k$-channel Kondo model,

$$
H=H_{\rm band}+J\thinspace\mathbf S\cdot\sum_{a=1}^{k}\mathbf s_a,
$$

with the prediction of boundary conformal field theory (CFT) for the 15
overscreened models, $0<2S<k$, with $2\le k\le 6$. Here $\mathbf s_a$ is the
electron spin of channel $a$ on site zero. The bands are
flat and half filled, with half-bandwidth one, and $J=0.4$ in the
[discretized Hamiltonian](README.md#exchange-constants-in-the-sp2k-reports).

On the main grid defined below, the largest absolute deviation of the
parity-averaged entropy from CFT is **0.0126** in units of $k_B$, and the
largest relative deviation is **1.31%**, both at $k=6$, $S=3/2$. The largest
difference within the 6 pairs of complementary spins $S$ and $k/2-S$ is
**1.79e-09**.

[Boundary CFT](https://arxiv.org/abs/cond-mat/9512099) predicts, with
$\theta=\pi/(k+2)$,

$$
\frac{S_{\rm imp}(0)}{k_B}=\ln\frac{\sin[(2S+1)\theta]}{\sin\theta}.
$$

Under $S\mapsto k/2-S$ the angle in the numerator changes to its supplement,
so complementary spins have equal entropies. Their
[single-electron scattering amplitudes](SP2K_SCATTERING.md) are opposite.

## Parameters and free-bath check

The runs use `symtype=SP2KSU2`, i.e. the symmetry
$\mathrm{SU}(2)_{\rm spin}\times\mathrm{Sp}(2k)$, zero field and anisotropies,
Yoshida discretization at $z=1$, `betabar=1.25`, `Nmax=63` and `keep=2000`
multiplets. Shell $N$ contains the sites $0,\ldots,N$. Its energy scale is
$D_N=(1+\Lambda^{-1})\Lambda^{(1-N)/2}/2$ and its temperature $T_N=D_N/1.25$,
in units of the half-bandwidth.

The table gives the main grid. The other two grids reduce `keepenergy` by one
(lower cutoff, `cut`) or increase $\Lambda$ by one (coarser mesh, `mesh`).
The peak is the largest number of kept multiplets over all spins, the bath and
all shells. $T_{56}$ and $T_{63}$ are the temperatures of the first and last
shells in the averages below.

| $k$ | $\Lambda$ | `keepenergy` | Peak kept | $T_{56}$ | $T_{63}$ | Mean bath error | Max. abs. bath error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 8 | 156 | 1.39e-17 | 1.08e-19 | +1.48e-05 | 3.08e-05 |
| 3 | 4 | 8 | 489 | 1.39e-17 | 1.08e-19 | -2.08e-04 | 4.15e-04 |
| 4 | 5 | 7 | 407 | 2.88e-20 | 1.03e-22 | -1.90e-03 | 3.29e-03 |
| 5 | 7 | 6.5 | 270 | 2.63e-24 | 2.90e-27 | -1.84e-03 | 3.46e-03 |
| 6 | 8 | 6.5 | 357 | 6.58e-26 | 4.54e-29 | -2.10e-03 | 4.16e-03 |

Bath errors are deviations of the NRG bath entropy from the exact entropy of
free fermions on the same finite Wilson chain, on shells 56–63 and in units of
$k_B$. The one-particle levels are $\epsilon=\pm s_j$, where $s_j$ are the
singular values of the hopping block between even and odd sites, and one zero
mode if the number of sites is odd, each with degeneracy $2k$.
Each level contributes $\ln(1+e^{-x})+x/(1+e^x)$ per spin and channel, with
$x=\lvert\epsilon\rvert/T_N$. The benchmark subtracts the NRG bath, not the
exact one.

## Low-temperature plateaus

On each shell the impurity entropy is the `td` entropy of the interacting run
minus that of the matching `--bath-only` run. The NRG estimate is the mean
over shells 56–63, with equal weight on the two parities. The even and odd
columns give the means over even and odd $N$. The difference on a single shell
can be negative, especially at large $\Lambda$.

| $k$ | $S$ | CFT | NRG | NRG − CFT | Even | Odd | Drift | Cutoff change | Mesh change |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1/2 | 0.3465736 | 0.3464956 | -7.79e-05 | 0.29999 | 0.39300 | 2.1e-09 | -1.13e-04 | -2.77e-04 |
| 3 | 1/2 | 0.4812118 | 0.4809484 | -2.63e-04 | 0.43790 | 0.52400 | 2.9e-08 | -8.40e-04 | -1.85e-04 |
| 3 | 1 | 0.4812118 | 0.4809484 | -2.63e-04 | 0.38484 | 0.57705 | 3.0e-08 | -8.40e-04 | -1.85e-04 |
| 4 | 1/2 | 0.5493061 | 0.5483353 | -9.71e-04 | 0.56408 | 0.53259 | 3.5e-08 | -3.53e-03 | -4.90e-04 |
| 4 | 1 | 0.6931472 | 0.6918577 | -1.29e-03 | 0.73009 | 0.65362 | 5.9e-08 | -4.05e-03 | -8.24e-04 |
| 4 | 3/2 | 0.5493061 | 0.5483353 | -9.71e-04 | 0.60906 | 0.48761 | 4.3e-08 | -3.53e-03 | -4.90e-04 |
| 5 | 1/2 | 0.5888626 | 0.5880305 | -8.32e-04 | 0.74733 | 0.42873 | 8.4e-08 | -4.92e-03 | +5.67e-03 |
| 5 | 1 | 0.8095869 | 0.8100694 | +4.82e-04 | 1.20294 | 0.41720 | 1.6e-07 | -1.29e-04 | +8.90e-03 |
| 5 | 3/2 | 0.8095869 | 0.8100694 | +4.82e-04 | 1.46241 | 0.15773 | 1.7e-07 | -1.29e-04 | +8.90e-03 |
| 5 | 2 | 0.5888626 | 0.5880305 | -8.32e-04 | 1.47393 | -0.29787 | 9.2e-08 | -4.92e-03 | +5.67e-03 |
| 6 | 1/2 | 0.6139736 | 0.6174776 | +3.50e-03 | 0.81932 | 0.41563 | 1.7e-07 | -8.20e-03 | +7.74e-03 |
| 6 | 1 | 0.8813736 | 0.8918764 | +1.05e-02 | 1.40125 | 0.38250 | 3.6e-07 | +1.88e-06 | +1.31e-02 |
| 6 | 3/2 | 0.9605472 | 0.9731668 | +1.26e-02 | 1.84602 | 0.10031 | 4.6e-07 | -4.98e-03 | +1.55e-02 |
| 6 | 2 | 0.8813736 | 0.8918764 | +1.05e-02 | 2.12821 | -0.34445 | 3.7e-07 | +1.89e-06 | +1.31e-02 |
| 6 | 5/2 | 0.6139736 | 0.6174776 | +3.50e-03 | 2.16134 | -0.92638 | 1.8e-07 | -8.20e-03 | +7.74e-03 |

Drift is the absolute change from the mean over the preceding 8 shells, at
most 4.61e-07. The last two columns give the signed shifts on the `cut` and
`mesh` grids, each with its own bath run. These shifts indicate systematic
errors; they are neither statistical uncertainties nor bounds on the deviation
from the continuum limit. A stationary even–odd cycle can still contain a
discretization error.

## Complementary spins

The table gives the absolute differences between the plateau means from
independent runs for the two spins. The common bath cancels, so the agreement
does not test the accuracy of the bath.

| $k$ | $S$ | $k/2-S$ | Main | Lower cutoff | Coarser mesh |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1/2 | 1 | 7.17e-11 | 1.26e-10 | 1.72e-11 |
| 4 | 1/2 | 3/2 | 9.76e-10 | 1.10e-09 | 4.53e-10 |
| 5 | 1/2 | 2 | 9.61e-10 | 1.77e-09 | 1.59e-10 |
| 5 | 1 | 3/2 | 4.82e-10 | 8.39e-11 | 1.98e-10 |
| 6 | 1/2 | 5/2 | 9.68e-10 | 1.54e-09 | 1.72e-09 |
| 6 | 1 | 2 | 1.79e-09 | 9.12e-09 | 7.03e-10 |

## Reproduction

From the repository root with a Release build including `SYM_MORE` and the
[scientific Python dependencies](README.md#running-tests), choose a new run directory:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k.py --build build --work-root build/sp2k-entropy
```

The [script](benchmark_sp2k.py) runs 60 calculations. The run directory
contains the inputs, logs and `td` of each run, the entropies of every shell in
`shells.tsv`, and `SP2K_ENTROPY.md`. `--analyze` regenerates the last two from
completed runs. `--jobs` sets the number of concurrent runs (default one).
A six-channel bath can require over 6 GiB. The bath uses `dsyev` because its
spectrum is highly degenerate; the interacting runs use `dsyevd`.
