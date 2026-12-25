# Fully screened Kondo scattering on a Wilson chain

For the one-channel spin-1/2 Kondo model the shells of the Wilson chain show a
[near-linear correction](SP2K_SCALING.md#sensitivity-and-scope) to the T-matrix
where continuum Fermi-liquid theory predicts a quadratic one. The same linear
term occurs for an **untruncated resonant level**, the noninteracting reference
of this benchmark. Combining adjacent shells at equal temperature with weights
computed from the free chain recovers a near-quadratic correction: over shells
16–27 the exponents lie within 0.002 of 2 for the resonant level, and for the
Kondo model at `keepenergy` of 20 or more.

The Kondo runs use $J=0.4$ in the
[discretized Hamiltonian](README.md#exchange-constants-in-the-sp2k-reports).
Both models have particle-hole symmetry, a flat band of half-width one and
$\Lambda=4$. At `keepenergy=28` the Kondo exponents over shells 16–27 are:

| $g$ | Equal weights | Free-chain weights | Last combined $Y$ (shells 38–39) |
| ---: | ---: | ---: | ---: |
| 0.4 | 0.98369 | 1.99937 | 1.0012035 |
| 0.5 | 1.05082 | 2.00004 | 0.9826940 |

Here $g=T/D_N$ is the ratio of the temperature to the scale of the even shell,
and $Y$ the vertex weight, equal to one in the unitary limit. The plateau still
depends on $g$. Recovering the power of the correction does not fix its
continuum coefficient or plateau.

## Matched temperatures and cutoff dependence

The weights $X$ and $Y$ per spin are [defined](SP2K_SCATTERING.md#normalization-and-reconstruction)
in the scattering benchmark. For even $N$ let
$T=g D_N$ with $D_N=(1+\Lambda^{-1})\Lambda^{(1-N)/2}/2$.
The odd shell $N+1$ uses $g\sqrt{\Lambda}$ times its own scale, so its
temperature is identical. Define

$$
P_N(T)=w Y_N(T)+(1-w)Y_{N+1}(T).
$$

The weights of the even shell are $w=0.187733850$ at $g=0.4$ and
$w=0.678989632$ at $g=0.5$. Neither the interacting data nor an assumed
quadratic exponent enters their [calculation](#free-chain-calculation-of-the-weights).

The even, odd and combined columns give the slope of
$\ln\lvert Z_{N+2}(T/\Lambda)-Z_N(T)\rvert$ against
$\ln T$, with $Z_N$ equal to $Y_N$, $Y_{N+1}$ or $P_N$, respectively.
The main window spans shells 16–27 (six pairs, five differences).
The residual is the maximum absolute deviation from the combined fit in
log units. The last two columns repeat that fit on shells 16–23 and 24–31.
A dash marks a zero or sign reversal in the differences.

| Model | $V$ or `keepenergy` | $g$ | Even | Odd | Combined | Residual | 16–23 | 24–31 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Level | 0.05 | 0.4 | 0.99597 | 1.00958 | 1.99930 | 1.2e-03 | 1.99853 | 1.99984 |
| Level | 0.05 | 0.5 | 0.98346 | 1.00462 | 2.00018 | 3.1e-04 | 2.00037 | 1.99970 |
| Level | 0.1 | 0.4 | 0.99900 | 1.00244 | 1.99982 | 3.1e-04 | 1.99963 | 1.99692 |
| Level | 0.1 | 0.5 | 0.99603 | 1.00116 | 2.00005 | 7.4e-05 | 2.00010 | 1.99971 |
| Kondo | 8 | 0.4 | 1.01031 | — | — | — | 1.35437 | — |
| Kondo | 8 | 0.5 | 1.14660 | — | — | — | 1.22877 | — |
| Kondo | 10 | 0.4 | 0.99383 | 1.02358 | 1.46049 | 3.9e-01 | 1.73242 | 1.04718 |
| Kondo | 10 | 0.5 | 0.96280 | 1.01371 | 1.27839 | 3.3e-01 | 1.50418 | 1.03541 |
| Kondo | 12 | 0.4 | 0.99383 | 1.02385 | 1.85235 | 2.2e-01 | 1.97001 | 1.17675 |
| Kondo | 12 | 0.5 | 0.96280 | 1.01452 | 1.62293 | 3.6e-01 | 1.86901 | 1.04111 |
| Kondo | 16 | 0.4 | 0.99381 | 1.02388 | 2.01575 | 9.3e-02 | 1.99811 | 1.85196 |
| Kondo | 16 | 0.5 | 0.96277 | 1.01462 | 1.93919 | 1.3e-01 | 1.99008 | 1.36291 |
| Kondo | 20 | 0.4 | 0.99383 | 1.02387 | 1.99933 | 1.1e-03 | 1.99867 | 1.99866 |
| Kondo | 20 | 0.5 | 0.96280 | 1.01463 | 1.99840 | 3.0e-03 | 1.99985 | 1.94952 |
| Kondo | 24 | 0.4 | 0.99383 | 1.02387 | 1.99937 | 1.1e-03 | 1.99868 | 2.00029 |
| Kondo | 24 | 0.5 | 0.96280 | 1.01463 | 1.99999 | 1.2e-04 | 2.00006 | 1.99913 |
| Kondo | 28 | 0.4 | 0.99383 | 1.02387 | 1.99937 | 1.1e-03 | 1.99868 | 2.00042 |
| Kondo | 28 | 0.5 | 0.96280 | 1.01463 | 2.00004 | 4.8e-05 | 2.00007 | 2.00049 |

The resonant level uses hybridization $V$; the Kondo rows vary `keepenergy`.
The Kondo calculation reconstructs $Y$ from the chain end. The larger ratio of
the temperature to the scale of the odd shell makes the result particularly
sensitive to the range of kept energies. The window 24–31 also probes the
limits of double precision: the smallest combined difference is 6.44e-14
between values of order unity, so its slope is particularly sensitive to
roundoff. The weights here apply to the screened boundary condition; the
overscreened models use separate parity fits.

## Resonant-level reference

Attach a zero-energy orbital $d$ to $f_0$ by hopping $V$. Its scattering
vertex is $Vd^\dagger$. In the continuum, with $\Gamma=\pi V^2/2$,
the free retarded Green function inside the band is
$g_0^R(\omega)=\frac12\ln[(1+\omega)/(1-\omega)]-i\pi/2$.
Expanding $\mathcal T^R=V^2/(\omega-V^2 g_0^R)$ and averaging against
the negative Fermi derivative gives

$$
Y_{\rm cont}=1-\frac{\pi^2}{3}(1-V^2)^2(T/\Gamma)^2+O(T^4).
$$

For the screened Kondo model see [Affleck, Eq. (263)](https://arxiv.org/abs/cond-mat/9512099).
On the finite chain, the level calculation uses the exact one-particle
energies and $d$ weights from the singular values and left singular vectors
of the hopping block between sublattices. A zero mode contributes when the
chain including $d$ has odd length. There is no many-body truncation or
chain-end reconstruction in this reference.

## Free-chain calculation of the weights

Write $u=1/V^2$ and let $B(z)=t_0^2 g_1(z)$, where $g_1$ is the free
endpoint resolvent of sites $1,\ldots,N$. Since $g_0=1/(z-B)$,

$$
\mathcal T(z)=\frac{1}{uz-g_0(z)},\qquad
\mathcal T(z)\big\vert_{u=0}=B-z,\qquad
\partial_u\mathcal T(z)\big\vert_{u=0}=-z(z-B)^2.
$$

This derivative probes the response to an energy-dependent boundary
perturbation. The term $-z B^2$ can give a linear shell correction: at
fixed $z/T$ the finite-chain $B$ has a parity-dependent pole structure,
whereas a constant imaginary continuum $B$ would give no spectral weight
from this term. The term $2z^2 B$ starts at quadratic order, and $-z^3$
has no spectral weight.

For $B(z)=\sum_i b_i/(z-e_i)$ set $K(e)=-f_T'(e)$, $F(e)=eK(e)$.
Partial fractions give the exact thermal derivative at $u=0$:

$$
\frac{A_N(T)}{\pi^2\rho_\Lambda}=2\sum_i b_i e_i^2 K(e_i) -
\sum_{ij}b_i b_j\frac{F(e_i)-F(e_j)}{e_i-e_j},
\qquad A_N=\partial_u Y_N\big\vert_{u=0}.
$$

Here $e_i$ are the one-particle energies on sites $1,\ldots,N$,
$b_i=t_0^2\lvert\psi_i(1)\rvert^2$, and the diagonal quotient is
$F'(e_i)=K(e_i)[1-(e_i/T)\tanh(e_i/(2T))]$. The script checks this
derivative by one-sided finite differences of directly diagonalized
chains at $N=6,7$.

The combination $P_N$ cancels the leading free-chain response if
$w=A_{N+1}/(A_{N+1}-A_N)$ at common $T$ in the large-$N$
limit. The values above use $N=44$; moving to $N=40$ changes them by at
most 3.97e-12. Whether the Kondo model has the same parity dependence is tested
by the variation of `keepenergy` above.

## Reproduction

From the repository root with a Release build including `SYM_MORE` and the
[scientific Python dependencies](README.md#running-tests), choose a new directory:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k_screened.py --build build --work-root build/sp2k-screened
```

The [script](benchmark_sp2k_screened.py) uses the [one-channel scattering
settings](SP2K_SCATTERING.md#reproduction) with `Nmax=40` and the values of
`keepenergy` listed above. `screened.tsv` gives the temperatures, weights, $X$
and $Y$ on both shells and $P_N$ for each pair. `--analyze` regenerates the TSV
file and this report from the saved runs.
