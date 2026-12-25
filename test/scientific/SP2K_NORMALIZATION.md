# Normalizing overscreened Kondo scattering with free chains

The [scattering benchmark](SP2K_SCATTERING.md#scattering-amplitudes) estimates
the single-electron amplitude of 15 overscreened models from the vertex weight
alone. Here the electron and vertex weights, each divided by its value for a
noninteracting reference chain, are combined in a ratio in which a common scale
error cancels. On the main grid the largest absolute deviation from boundary CFT
changes from **0.00194** for the vertex estimate to **0.000945** for the ratio,
a **51.3%** reduction. The error decreases in 10 of 15 models. For the 12
nonzero amplitudes, the largest relative error of the ratio is 0.229%. Each
estimate uses one impurity spin and two reference chains, independently
of the complementary spin and the CFT prediction.

## Estimator

At particle-hole symmetry the continuum zero-energy identities are
$\mathcal S^{(1)}=2X-1=1-2Y$ and $X+Y=1$, with $X$ and $Y$ the
[electron and vertex weights](SP2K_SCATTERING.md#normalization-and-reconstruction).
On a finite Wilson chain, first average each weight over shells
56–63, giving equal weight to the two parities. Define

$$
x=\frac{\overline X}{X_0},\qquad y=\frac{\overline Y}{Y_{\rm U}},\qquad
\mathcal S_R=\frac{x-y}{x+y}.
$$

$X_0$ is the free electron weight and $Y_{\rm U}$ the vertex weight in the
unitary limit. Each is the mean over an even and an odd shell in the
low-energy limit, at the same $\Lambda$ and temperature ratio $g=T_N/D_N$ as
the interacting run, where $D_N=(1+\Lambda^{-1})\Lambda^{(1-N)/2}/2$.
Dividing by $x+y$ cancels a common multiplicative error. For a target
amplitude $s$ with $\lvert s\rvert<1$, write $x=(1+s)(1+\epsilon_x)/2$
and $y=(1-s)(1+\epsilon_y)/2$. Then

$$
\mathcal S_R-s=\frac{(1-s^2)(\epsilon_x-\epsilon_y)}{2(x+y)}.
$$

The effect of unequal relative errors remains. The column $x+y-1$ provides a
separate check on the overall normalization.

## Amplitudes

The last four columns give signed changes from the main ratio estimate.
The `cut` (lower) and `high` (higher) grids decrease and increase `keepenergy`
by one; `mesh` increases $\Lambda$ by one. The temperature column changes $g$
from 0.4 to 0.5 on the same transitions. The ratio was chosen as the estimator on the other grids;
the `high` runs test this choice. See the
[model and mesh parameters](SP2K_ENTROPY.md#parameters-and-free-bath-check).

| $k$ | $S$ | CFT | Ratio | Ratio − CFT | $x+y-1$ | Lower | Higher | Mesh | Temperature |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1/2 | +0.000000 | +0.000000 | +8.44e-09 | -1.78e-03 | +1.81e-11 | -3.16e-12 | -8.04e-09 | +8.41e-10 |
| 3 | 1/2 | +0.381966 | +0.382839 | +8.73e-04 | -1.80e-03 | +1.64e-05 | +5.79e-09 | -1.82e-04 | -7.09e-04 |
| 3 | 1 | -0.381966 | -0.382839 | -8.73e-04 | -1.80e-03 | -1.64e-05 | -6.17e-09 | +1.82e-04 | +7.09e-04 |
| 4 | 1/2 | +0.577350 | +0.578190 | +8.40e-04 | -1.04e-03 | +8.26e-05 | -3.12e-05 | -1.38e-04 | -6.23e-04 |
| 4 | 1 | +0.000000 | +0.000000 | +2.97e-07 | -1.57e-03 | +8.06e-08 | +1.27e-09 | -2.39e-07 | +1.98e-08 |
| 4 | 3/2 | -0.577350 | -0.578190 | -8.39e-04 | -1.04e-03 | -8.26e-05 | +3.12e-05 | +1.38e-04 | +6.23e-04 |
| 5 | 1/2 | +0.692021 | +0.692718 | +6.97e-04 | -9.84e-04 | +1.32e-04 | -7.35e-05 | +3.79e-04 | +3.96e-04 |
| 5 | 1 | +0.246980 | +0.247506 | +5.26e-04 | -1.05e-03 | +2.74e-04 | -1.19e-04 | +2.45e-04 | +3.72e-04 |
| 5 | 3/2 | -0.246980 | -0.247505 | -5.26e-04 | -1.05e-03 | -2.74e-04 | +1.19e-04 | -2.45e-04 | -3.72e-04 |
| 5 | 2 | -0.692021 | -0.692718 | -6.97e-04 | -9.84e-04 | -1.32e-04 | +7.35e-05 | -3.79e-04 | -3.96e-04 |
| 6 | 1/2 | +0.765367 | +0.766044 | +6.77e-04 | -2.31e-03 | -3.96e-04 | -6.41e-05 | +3.78e-04 | +7.65e-04 |
| 6 | 1 | +0.414214 | +0.415158 | +9.45e-04 | -2.21e-03 | -1.31e-03 | -2.52e-04 | +3.44e-04 | +1.27e-03 |
| 6 | 3/2 | +0.000000 | +0.000000 | +3.28e-07 | -2.40e-03 | -5.50e-08 | -1.28e-08 | -1.81e-07 | +1.95e-08 |
| 6 | 2 | -0.414214 | -0.415158 | -9.44e-04 | -2.21e-03 | +1.31e-03 | +2.52e-04 | -3.44e-04 | -1.27e-03 |
| 6 | 5/2 | -0.765367 | -0.766044 | -6.77e-04 | -2.31e-03 | +3.96e-04 | +6.41e-05 | -3.79e-04 | -7.65e-04 |

## Error and sensitivity

The table gives the maximum absolute errors over all 15 models, followed
by the root-mean-square errors for the vertex and ratio. The vertex and
electron columns use $1-2\overline Y$ and $2\overline X-1$. The plain ratio is
$(\overline X-\overline Y)/(\overline X+\overline Y)$; the difference is
$x-y$. These comparisons separate the effect of the reference chains
from that of dividing by the total weight.

| Grid | $g$ | Vertex | Electron | Plain ratio | Difference | Ratio | RMS vertex | RMS ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| main | 0.4 | 0.00194 | 0.00193 | 0.00119 | 0.00109 | 0.000945 | 0.000968 | 0.000691 |
| main | 0.5 | 0.0205 | 0.0216 | 0.00246 | 0.00858 | 0.00221 | 0.0071 | 0.0011 |
| cut | 0.4 | 0.0108 | 0.0119 | 0.000947 | 0.00562 | 0.000922 | 0.00363 | 0.000652 |
| cut | 0.5 | 0.0599 | 0.0609 | 0.00135 | 0.0263 | 0.0012 | 0.0213 | 0.000622 |
| high | 0.4 | 0.00194 | 0.00194 | 0.000942 | 0.000288 | 0.000873 | 0.000949 | 0.000614 |
| high | 0.5 | 0.00472 | 0.00578 | 0.00202 | 0.00164 | 0.00177 | 0.0018 | 0.000978 |
| mesh | 0.4 | 0.0017 | 0.00229 | 0.0017 | 0.00109 | 0.00129 | 0.000986 | 0.000856 |
| mesh | 0.5 | 0.0159 | 0.0177 | 0.00369 | 0.00751 | 0.00327 | 0.00583 | 0.00179 |

At $g=0.4$ the difference $x-y$ has the smallest maximum error on the `high`
grid, but this error is 20 times larger on the `cut` grid. The error of the
ratio changes by less than 10% between the `cut`, `main` and `high` grids.
Most of the reduction in temperature sensitivity is already present in the
plain ratio: its maximum shift on the main grid is 0.00127 when $g$ changes
from 0.4 to 0.5.

The shifts below are maximum absolute changes from the main grid at $g=0.4$.
For the ratio, the pair and zero columns give the largest absolute sum
over the six complementary pairs and the largest magnitude for the three
self-complementary spins, $S=k/4$. Drift compares shells 56–63 with 48–55.

To check the leading correction to scaling, form the ratio for each consecutive
even–odd pair over shells 48–63. At fixed $g$ their temperatures, $T_N$ and
$T_N/\sqrt{\Lambda}$, both fall by a factor $\Lambda$ from one pair to the next.
Fit the [successive differences](SP2K_SCALING.md#extracting-the-exponent)
to obtain the exponent $p_R$. The final columns give the maximum relative
deviation of $p_R$ from $2/(k+2)$ and the maximum absolute difference from
$p_Y$, the mean of the two parity slopes for the vertex. These exponents
describe the approach to the
[NRG fixed point at finite cutoff](SP2K_SCALING.md#sensitivity-and-scope).

| Grid | $g$ | Vertex shift | Ratio shift | Pair sum | Zeros | Drift | Exponent error | $\lvert p_R-p_Y\rvert$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| main | 0.4 | 0 | 0 | 5.19e-07 | 3.28e-07 | 2.28e-06 | 0.348% | 1.72e-07 |
| main | 0.5 | 0.0197 | 0.00127 | 5.48e-07 | 3.48e-07 | 2.42e-06 | 0.348% | 3.99e-08 |
| cut | 0.4 | 0.00995 | 0.00131 | 4.89e-07 | 3.77e-07 | 2.86e-06 | 1.198% | 8.71e-06 |
| cut | 0.5 | 0.059 | 0.000699 | 5.16e-07 | 4.02e-07 | 3.04e-06 | 1.198% | 2.62e-05 |
| high | 0.4 | 0.00225 | 0.000252 | 5.19e-07 | 3.16e-07 | 2.25e-06 | 0.359% | 1.70e-07 |
| high | 0.5 | 0.00385 | 0.0009 | 5.49e-07 | 3.35e-07 | 2.40e-06 | 0.359% | 4.99e-08 |
| mesh | 0.4 | 0.00184 | 0.000379 | 2.49e-07 | 1.48e-07 | 1.17e-06 | 0.604% | 2.79e-07 |
| mesh | 0.5 | 0.015 | 0.00233 | 2.64e-07 | 1.57e-07 | 1.25e-06 | 0.604% | 1.55e-07 |

The small pair sums are a consistency check, not a measure of accuracy. The
[one-shell shift](SP2K_SCALING.md#complementary-spins-and-shell-parity)
approximately exchanges $x$ and $y$ for complementary spins. That alone
makes the ratios opposite, even if both magnitudes are biased. The accuracy
follows from the individual comparisons with CFT.

## Reference chains and controls

For the free chain use the endpoint spectrum of sites $0,\ldots,N$.
At the unitary limit $\mathcal T(z)=-1/g_0(z)=t_0^2 g_1(z)-z$, where
$g_1$ is the endpoint resolvent of sites $1,\ldots,N$. Only the first
term contributes to the spectrum. In both cases the calculation uses
the exact single-particle energies and endpoint weights of the finite
chain, including the zero mode when present, as in the
[screened control](SP2K_SCREENED.md#resonant-level-reference).

Use the even shell $N=2\lceil 26/\ln\Lambda\rceil$ and the following odd
shell to reach low energies while preserving numerical resolution. The script
checks each parity against the shell $N-2$ and verifies
$Y_{\mathrm{U},p}=C_\Lambda X_{0,1-p}$, both to absolute tolerance $10^{-9}$,
where $p=N\bmod 2$ and $C_\Lambda$ is computed independently from the
Wilson hoppings in the one-shell shift. Thus the ratio can equivalently be written
$(C_\Lambda\overline X-\overline Y)/(C_\Lambda\overline X+\overline Y)$
in the fixed-point limit.

For the three solver controls at $g=0.4$ one weight is nearly zero.
The ratio then approaches $+1$ or $-1$ regardless of a scale error
in the other weight. The total provides a separate check.

| $k$ | $S$ | Vertex | Ratio | $x+y-1$ |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | +1.000000 | +0.9999999994 | -1.91e-06 |
| 1 | 1/2 | -1.005154 | -0.9999999998 | +1.18e-06 |
| 5 | 0 | +1.000000 | +0.9999999952 | -3.22e-04 |

## Reproduction

Use the [scattering benchmark prerequisites](SP2K_SCATTERING.md#reproduction).
From the repository root, choose a new directory:

```sh
python3 -B test/scientific/benchmark_sp2k_scattering.py --build build --work-root build/sp2k-extended --higher-cutoff
```

The script runs 63 calculations, including the 15 higher-cutoff cases.
Use `--analyze --higher-cutoff` with the same work directory to regenerate
the results. The [analysis](sp2k_normalization.py) writes `normalization.tsv`
with the two input means, references and estimators for every spin, grid
and temperature ratio. The drift and exponent columns apply only to
overscreened spins (`nan` for the three controls).
