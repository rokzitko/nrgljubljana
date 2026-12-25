#!/usr/bin/env python3
"""Resolve the leading shell correction in the fully screened SP2KSU2 control."""

from functools import partial
import math

import numpy as np

from benchmark_sp2k import grids, sweep
from benchmark_sp2k_scattering import ALTERNATE, GTP, calculate, reconstruct
from sp2k_normalization import end_spectrum, kernel
from sp2k_scaling import log_density, log_slopes
from validate_spin1_kondo import shell_scale, wilson_hopping


LAM = grids(1)["main"][0]
RHO = log_density(LAM)
NMAX = 40
START = 16
RATIOS = (GTP, ALTERNATE)


def resonant_level(n, temperature, v):
    """Untruncated per-spin spectral averages for d, f0, ..., fN at resonance."""
    e, w = end_spectrum([v] + [wilson_hopping(i, LAM) for i in range(n)])
    thermal = w*kernel(e, temperature)
    # e <d> = V <f0> and the scattering vertex is V d.
    return thermal @ (e/v)**2 / RHO, math.pi**2*RHO*v**2*thermal.sum()


def free_response(n, temperature):
    """Unitary-limit Y and its derivative with respect to 1/V² at zero."""
    e, w = end_spectrum([wilson_hopping(i, LAM) for i in range(1, n)])
    b = wilson_hopping(0, LAM)**2*w
    k = kernel(e, temperature)
    # Spectral integral of z B(z)^2: the diagonal is a double pole.
    de = np.subtract.outer(e, e)
    np.fill_diagonal(de, 1.)
    divided = np.subtract.outer(e*k, e*k)/de
    np.fill_diagonal(divided, k*(1-e/temperature*np.tanh(e/(2*temperature))))
    derivative = 2*(b @ (e**2*k)) - b @ divided @ b
    return math.pi**2*RHO*np.array([b @ k, derivative])


def even_weight(n, g):
    temperature = g*shell_scale(n, LAM)
    even, odd = (free_response(j, temperature)[1] for j in (n, n+1))
    if not even*odd < 0:
        raise ValueError(f"No opposite-sign parity responses at shell {n}, g={g}")
    return float(odd/(odd-even))


def check_response():
    """Check both parities against direct diagonalization including the resonant level."""
    for n in (6, 7):
        temperature = GTP*shell_scale(n, LAM)
        limit, derivative = free_response(n, temperature)

        def direct(v):
            t = [v] + [wilson_hopping(i, LAM) for i in range(n)]
            e, u = np.linalg.eigh(np.diag(t, 1) + np.diag(t, -1))
            return (u[:2]**2 @ kernel(e, temperature))[::-1]*[1/RHO, math.pi**2*RHO*v**2]

        np.testing.assert_allclose(resonant_level(n, temperature, 0.05), direct(0.05), rtol=0, atol=1e-12)
        step = 0.005
        y1, y2 = (direct(1/math.sqrt(u))[1] for u in (step, 2*step))
        numerical = (-3*limit + 4*y1 - y2)/(2*step)
        np.testing.assert_allclose(numerical, derivative, rtol=1e-6, atol=0)


def fit(y):
    dy = np.diff(y)
    if not np.isfinite(y).all():
        raise ValueError("Non-finite thermal weight")
    if np.any(dy*dy[0] <= 0):
        return "—", "—"
    slope, residual = log_slopes(y[:, None], LAM)
    return f"{slope[0]:.5f}", f"{residual:.1e}"


def analyze(root, runs):
    check_response()
    weights = {g: even_weight(44, g) for g in RATIOS}
    drift = max(abs(w-even_weight(40, g)) for g, w in weights.items())
    if drift > 1e-9:
        raise ValueError(f"Unconverged free-chain parity weights: {drift}")

    # The odd shell has a smaller energy scale. Reweight its transitions at
    # the temperature of the preceding even shell.
    factors = [f for g in RATIOS for f in (g, g*math.sqrt(LAM))]
    shells = range(START, NMAX, 2)
    rows, comparisons = [], []
    highest = max(cutoff for _, cutoff in grids(1).values())
    smallest = math.inf
    with (root / "screened.tsv").open("w") as out:
        print("model\tV_or_keepenergy\tg\tN_even\tT\tw_even\tX_even\tY_even\tX_odd\tY_odd\tY_pair", file=out)

        def record(model, param, g, pairs):
            nonlocal smallest
            w = weights[g]
            even, odd = pairs[:, 0, 1], pairs[:, 1, 1]
            combined = w*even + (1-w)*odd
            for n, pair, value in zip(shells, pairs, combined, strict=True):
                print(model, param, g, n, g*shell_scale(n, LAM), w, *pair.ravel(), value, sep="\t", file=out)
            power, residual = fit(combined[:6])
            smallest = min(smallest, min(abs(np.diff(combined[4:8]))))
            if model == "Kondo" and param == highest:
                equal, _ = fit((even[:6]+odd[:6])/2)
                comparisons.append(f"| {g} | {equal} | {power} | {combined[-1]:.7f} |")
            rows.append(f"| {model} | {param} | {g} | {fit(even[:6])[0]} | {fit(odd[:6])[0]} | "
                        f"{power} | {residual} | {fit(combined[:4])[0]} | {fit(combined[4:8])[0]} |")

        for v in (0.05, 0.1):
            for g in RATIOS:
                pairs = [[resonant_level(j, g*shell_scale(n, LAM), v) for j in (n, n+1)] for n in shells]
                record("Level", v, g, np.array(pairs))
        for (_, _, grid), (directory, _) in runs.items():
            lam, cutoff = grids(1)[grid]
            if lam != LAM:
                raise ValueError("The free and Kondo chains must use the same Lambda")
            data = reconstruct(directory, 1, lam, factors)*[1/RHO, math.pi**2*RHO]
            for i, g in enumerate(RATIOS):
                # Row zero of the reconstruction corresponds to N=1.
                pairs = np.stack((data[START-1::2, 2*i], data[START::2, 2*i+1]), axis=1)
                record("Kondo", cutoff, g, pairs)
    return weights, drift, rows, highest, comparisons, smallest


def report(path, weights, drift, rows, highest, comparisons, smallest):
    path.write_text(rf"""# Fully screened Kondo scattering on a Wilson chain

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
$\Lambda={LAM}$. At `keepenergy={highest}` the Kondo exponents over shells 16–27 are:

| $g$ | Equal weights | Free-chain weights | Last combined $Y$ (shells {NMAX-2}–{NMAX-1}) |
| ---: | ---: | ---: | ---: |
{chr(10).join(comparisons)}

Here $g=T/D_N$ is the ratio of the temperature to the scale of the even shell,
and $Y$ the vertex weight, equal to one in the unitary limit. The plateau still
depends on $g$. Recovering the power of the correction does not fix its
continuum coefficient or plateau.

## Matched temperatures and cutoff dependence

The weights $X$ and $Y$ per spin are [defined](SP2K_SCATTERING.md#normalization-and-reconstruction)
in the scattering benchmark. For even $N$ let
$T=g D_N$ with $D_N=(1+\Lambda^{{-1}})\Lambda^{{(1-N)/2}}/2$.
The odd shell $N+1$ uses $g\sqrt{{\Lambda}}$ times its own scale, so its
temperature is identical. Define

$$
P_N(T)=w Y_N(T)+(1-w)Y_{{N+1}}(T).
$$

The weights of the even shell are $w={weights[GTP]:.9f}$ at $g={GTP}$ and
$w={weights[ALTERNATE]:.9f}$ at $g={ALTERNATE}$. Neither the interacting data nor an assumed
quadratic exponent enters their [calculation](#free-chain-calculation-of-the-weights).

The even, odd and combined columns give the slope of
$\ln\lvert Z_{{N+2}}(T/\Lambda)-Z_N(T)\rvert$ against
$\ln T$, with $Z_N$ equal to $Y_N$, $Y_{{N+1}}$ or $P_N$, respectively.
The main window spans shells 16–27 (six pairs, five differences).
The residual is the maximum absolute deviation from the combined fit in
log units. The last two columns repeat that fit on shells 16–23 and 24–31.
A dash marks a zero or sign reversal in the differences.

| Model | $V$ or `keepenergy` | $g$ | Even | Odd | Combined | Residual | 16–23 | 24–31 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(rows)}

The resonant level uses hybridization $V$; the Kondo rows vary `keepenergy`.
The Kondo calculation reconstructs $Y$ from the chain end. The larger ratio of
the temperature to the scale of the odd shell makes the result particularly
sensitive to the range of kept energies. The window 24–31 also probes the
limits of double precision: the smallest combined difference is {smallest:.2e}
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
Y_{{\rm cont}}=1-\frac{{\pi^2}}{{3}}(1-V^2)^2(T/\Gamma)^2+O(T^4).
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
\mathcal T(z)=\frac{{1}}{{uz-g_0(z)}},\qquad
\mathcal T(z)\big\vert_{{u=0}}=B-z,\qquad
\partial_u\mathcal T(z)\big\vert_{{u=0}}=-z(z-B)^2.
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
\frac{{A_N(T)}}{{\pi^2\rho_\Lambda}}=2\sum_i b_i e_i^2 K(e_i) -
\sum_{{ij}}b_i b_j\frac{{F(e_i)-F(e_j)}}{{e_i-e_j}},
\qquad A_N=\partial_u Y_N\big\vert_{{u=0}}.
$$

Here $e_i$ are the one-particle energies on sites $1,\ldots,N$,
$b_i=t_0^2\lvert\psi_i(1)\rvert^2$, and the diagonal quotient is
$F'(e_i)=K(e_i)[1-(e_i/T)\tanh(e_i/(2T))]$. The script checks this
derivative by one-sided finite differences of directly diagonalized
chains at $N=6,7$.

The combination $P_N$ cancels the leading free-chain response if
$w=A_{{N+1}}/(A_{{N+1}}-A_N)$ at common $T$ in the large-$N$
limit. The values above use $N=44$; moving to $N=40$ changes them by at
most {drift:.2e}. Whether the Kondo model has the same parity dependence is tested
by the variation of `keepenergy` above.

## Reproduction

From the repository root with a Release build including `SYM_MORE` and the
[scientific Python dependencies](README.md#running-tests), choose a new directory:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k_screened.py --build build --work-root build/sp2k-screened
```

The [script](benchmark_sp2k_screened.py) uses the [one-channel scattering
settings](SP2K_SCATTERING.md#reproduction) with `Nmax={NMAX}` and the values of
`keepenergy` listed above. `screened.tsv` gives the temperatures, weights, $X$
and $Y$ on both shells and $P_N$ for each pair. `--analyze` regenerates the TSV
file and this report from the saved runs.
""")
    print(f"Even-shell weights: {weights}. {path}")


if __name__ == "__main__":
    cases = [(1, 1, grid) for grid in grids(1)]
    root, runs = sweep(__doc__, partial(calculate, nmax=NMAX), cases)
    report(root / "SP2K_SCREENED.md", *analyze(root, runs))
