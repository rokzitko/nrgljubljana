# Residual entropy of the overscreened multichannel Kondo model

For the 15 overscreened models with $2\le k\le 6$, the largest absolute
deviation of the parity-averaged impurity entropy from boundary CFT is
**0.0126** in units of $k_B$ (largest relative deviation **1.31%**).
The largest difference within the 6 complementary pairs is **1.79e-09**.
These numbers refer to the main grid below.

For an isotropic impurity with $0<2S<k$, [boundary CFT](https://arxiv.org/abs/cond-mat/9512099)
predicts, with $\theta=\pi/(k+2)$,

$$
\frac{S_{\rm imp}(0)}{k_B}=\ln\frac{\sin[(2S+1)\theta]}{\sin\theta},
\qquad \mathcal S^{(1)}_S=\frac{\cos[(2S+1)\theta]}{\cos\theta}.
$$

Under $S\mapsto k/2-S$ the angle in the numerators changes to its supplement.
The entropy is invariant and the single-particle scattering amplitude changes
sign. The three self-complementary spins have $S=k/4$ and zero predicted
amplitude. The [scattering benchmark](SP2K_SCATTERING.md) tests these predictions
on the same grids.

## Low-temperature plateaus

At each shell $N$ (site zero is the seed), subtract the `td` entropy of the
matching `--bath-only` calculation from the interacting `td` entropy.
The NRG estimate is the mean over shells 56–63, with equal weight
on the two parities. The even and odd columns show their means separately.
Individual shell differences can be negative, especially at large $\Lambda$.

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

Drift is the absolute change from the preceding 8 shells. The largest drift is
4.61e-07. The last two columns give signed shifts from separate reruns
with `keepenergy` reduced by one or $\Lambda$ increased by one. Both reruns
include their own bath calculations. These sensitivities diagnose systematic
errors; they are neither statistical uncertainties nor bounds on the continuum
limit. In particular a stationary two-cycle can retain a discretization bias.

## Complementary spins

Absolute differences of the two independently computed plateau means on each
grid. The common bath cancels, so agreement here is insensitive to a common
bath error.

| $k$ | $S$ | $k/2-S$ | Main | Lower cutoff | Coarser mesh |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1/2 | 1 | 7.17e-11 | 1.26e-10 | 1.72e-11 |
| 4 | 1/2 | 3/2 | 9.76e-10 | 1.10e-09 | 4.53e-10 |
| 5 | 1/2 | 2 | 9.61e-10 | 1.77e-09 | 1.59e-10 |
| 5 | 1 | 3/2 | 4.82e-10 | 8.39e-11 | 1.98e-10 |
| 6 | 1/2 | 5/2 | 9.68e-10 | 1.54e-09 | 1.72e-09 |
| 6 | 1 | 2 | 1.79e-09 | 9.12e-09 | 7.03e-10 |

## Parameters and free-bath check

The `SP2KSU2` runs use a half-filled flat band of half-width one, $J_z=J_\perp=0.4$
in the [discretized Hamiltonian](README.md#exchange-constants-in-the-sp2k-reports),
zero field and anisotropies, Yoshida discretization at $z=1$, `betabar=1.25`,
`Nmax=63` and `keep=2000` multiplets. The main-grid peak is the maximum kept
over all spins, the bath and all iterations. Temperatures delimit the averaging window.

| $k$ | $\Lambda$ | `keepenergy` | Peak kept | $T_{56}$ | $T_{63}$ | Mean bath error | Max. abs. bath error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 8 | 156 | 1.39e-17 | 1.08e-19 | +1.48e-05 | 3.08e-05 |
| 3 | 4 | 8 | 489 | 1.39e-17 | 1.08e-19 | -2.08e-04 | 4.15e-04 |
| 4 | 5 | 7 | 407 | 2.88e-20 | 1.03e-22 | -1.90e-03 | 3.29e-03 |
| 5 | 7 | 6.5 | 270 | 2.63e-24 | 2.90e-27 | -1.84e-03 | 3.46e-03 |
| 6 | 8 | 6.5 | 357 | 6.58e-26 | 4.54e-29 | -2.10e-03 | 4.16e-03 |

Bath errors compare the truncated bath entropy with an independent, untruncated
free-fermion calculation on the same finite Wilson chain over the same window.
The even-to-odd hopping block has singular values $s_j$; the one-particle levels
are $\pm s_j$ plus one zero mode for odd length, each with degeneracy $2k$.
Each level contributes $\ln(1+e^{-x})+x/(1+e^x)$ per species, with
$x=\lvert\epsilon\rvert/T_N$. The benchmark uses the NRG bath for subtraction.

## Reproduction

From the repository root with a Release build including `SYM_MORE` and the
[scientific Python dependencies](README.md#running-tests), choose a new run directory:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k.py --build build --work-root build/sp2k-entropy
```

The [driver](benchmark_sp2k.py) runs 60 calculations and preserves inputs,
logs, `td`, the shell differences in `shells.tsv` and `SP2K_ENTROPY.md` under
the run directory. `--analyze` regenerates the derived files from completed runs.
`--jobs` sets the number of concurrent runs (default one). A six-channel bath
can require over 6 GiB. The bath uses `dsyev` for its highly degenerate spectrum;
the interacting runs use `dsyevd`.
