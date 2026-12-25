"""Compare scattering estimators with free and unitary Wilson-chain references."""

from fractions import Fraction
from functools import cache
import math
from typing import NamedTuple

import numpy as np

from benchmark_sp2k import SETTINGS, SITES, WINDOW, grid_settings
from sp2k_scaling import START, exponents, log_density, log_slopes, shift_factor
from validate_spin1_kondo import shell_scale, wilson_hopping


def kernel(energies, temperature):
    w = np.exp(-abs(energies)/temperature)
    return w/(temperature*(1+w)**2)


def end_spectrum(hoppings):
    """Signed one-particle energies and weights on the first site, including any zero mode."""
    h = np.diag(hoppings, 1) + np.diag(hoppings, -1)
    # Resolve the small energies via the hopping block between the two sublattices.
    u, s, _ = np.linalg.svd(h[::2, 1::2])
    w = u[0]**2
    pair = w[:len(s)]/2
    return np.r_[s, -s, np.zeros(len(w)-len(s))], np.r_[pair, pair, w[len(s):]]


def reference_shell(n, lam, g):
    """X of the clean chain and Y at the unitary limit, per spin and channel."""
    t = [wilson_hopping(i, lam) for i in range(n)]
    temperature = g*shell_scale(n, lam)
    rho = log_density(lam)
    e, w = end_spectrum(t)
    x = w @ kernel(e, temperature) / rho
    # -1/g0(z) = t0² g1(z) - z; only the first term carries spectral weight.
    e, w = end_spectrum(t[1:])
    y = math.pi**2*rho*t[0]**2*(w @ kernel(e, temperature))
    return x, y


@cache
def references(lam, g):
    # Reach the asymptotic two-cycle while the last hopping is still resolved.
    n = 2*math.ceil(26/math.log(lam))
    ref = np.array([reference_shell(j, lam, g) for j in range(n-2, n+2)])
    np.testing.assert_allclose(ref[:2], ref[2:], rtol=0, atol=1e-9)
    np.testing.assert_allclose(ref[2:, 1], shift_factor(lam)*ref[2:, 0][::-1], rtol=0, atol=1e-9)
    return ref[2:].mean(axis=0)


def cft_amplitude(k, m):
    theta = math.pi/(k+2)
    return math.cos((m+1)*theta)/math.cos(theta) if 2*m != k else 0.


class Estimates(NamedTuple):
    vertex: float
    electron: float
    plain_ratio: float
    difference: float
    ratio: float
    total: float


def estimates(x, y, free, unitary):
    if not np.isfinite([x, y, free, unitary]).all() or min(x, y) < 0 or x+y == 0 or min(free, unitary) <= 0:
        raise ValueError("Invalid spectral weights for scattering normalization")
    a, b = x/free, y/unitary
    return Estimates(1-2*y, 2*x-1, (x-y)/(x+y), a-b, (a-b)/(a+b), a+b)


def flow_checks(flow, lam, free, unitary):
    """Compare successive windows and test the power without fixing the plateau."""
    earlier, later = (estimates(*window.mean(axis=0), free, unitary).ratio for window in np.split(flow, 2))
    pairs = flow.reshape(-1, 2, 2).mean(axis=1)
    ratio = np.array([estimates(x, y, free, unitary).ratio for x, y in pairs])
    power, _ = log_slopes(ratio[:, None], lam)
    vertex, _ = exponents(flow[:, 1], lam)
    return abs(later-earlier), power[0], vertex.mean()


def analyze(root, results, gtp, alternate):
    values, checks = {}, {}
    with (root / "normalization.tsv").open("w") as out:
        print("k", "2S", "grid", "Lambda", "keepenergy", "gtp", "X", "Y", "X_free", "Y_unitary",
              *Estimates._fields, "CFT", "drift", "ratio_exponent", "vertex_exponent", sep="\t", file=out)
        for (k, m, grid), data in results.items():
            lam, cutoff = grid_settings(k, grid)
            # Take the parity-balanced means before forming any ratios.
            for i, g in enumerate((gtp, alternate)):
                flow = data[START-1:, 2*i:2*i+2]  # reconstructed rows start at shell 1
                x, y = flow[-WINDOW:].mean(axis=0)
                free, unitary = references(lam, g)
                estimate = estimates(x, y, free, unitary)
                key = k, m, grid, g
                values[key] = estimate
                if 0 < m < k:
                    checks[key] = flow_checks(flow, lam, free, unitary)
                print(k, m, grid, lam, cutoff, g, x, y, free, unitary, *estimate, cft_amplitude(k, m),
                      *checks.get(key, (math.nan,)*3), sep="\t", file=out)
    return values, checks


def normalization_report(root, results, gtp, alternate):
    values, checks = analyze(root, results, gtp, alternate)
    models = [(k, m) for k in SETTINGS for m in range(1, k)]
    exact = np.array([cft_amplitude(k, m) for k, m in models])
    expected_power = np.array([2/(k+2) for k, m in models])
    rows, errors, changes, controls = [], [], [], []
    for (k, m), target in zip(models, exact, strict=True):
        main = values[k, m, "main", gtp]
        cut, high, mesh = (values[k, m, grid, gtp].ratio-main.ratio for grid in ("cut", "high", "mesh"))
        temp = values[k, m, "main", alternate].ratio-main.ratio
        rows.append(f"| {k} | {Fraction(m, 2)} | {target:+.6f} | {main.ratio:+.6f} | {main.ratio-target:+.2e} | "
                    f"{main.total-1:+.2e} | {cut:+.2e} | {high:+.2e} | {mesh:+.2e} | {temp:+.2e} |")

    baseline = np.array([values[k, m, "main", gtp] for k, m in models])
    plain_shift = max(abs(values[k, m, "main", alternate].plain_ratio-values[k, m, "main", gtp].plain_ratio)
                      for k, m in models)
    for grid in ("main", "cut", "high", "mesh"):
        for g in (gtp, alternate):
            data = np.array([values[k, m, grid, g] for k, m in models])
            delta = data[:, :-1]-exact[:, None]
            vertex, electron, plain, difference, ratio = np.max(abs(delta), axis=0)
            rms = np.sqrt(np.mean(delta**2, axis=0))
            errors.append(f"| {grid} | {g} | {vertex:.3g} | {electron:.3g} | {plain:.3g} | {difference:.3g} | "
                          f"{ratio:.3g} | {rms[0]:.3g} | {rms[-1]:.3g} |")
            pair = max(abs(values[k, m, grid, g].ratio + values[k, k-m, grid, g].ratio)
                       for k, m in models if 2*m < k)
            zero = max(abs(values[k, m, grid, g].ratio) for k, m in models if 2*m == k)
            shift = np.max(abs(data-baseline), axis=0)
            drift, pr, py = np.array([checks[k, m, grid, g] for k, m in models]).T
            changes.append(f"| {grid} | {g} | {shift[0]:.3g} | {shift[-2]:.3g} | {pair:.2e} | {zero:.2e} | "
                           f"{max(drift):.2e} | {100*max(abs(pr/expected_power-1)):.3f}% | {max(abs(pr-py)):.2e} |")

    for k, m, grid in results:
        if 0 < m < k:
            continue
        v = values[k, m, grid, gtp]
        controls.append(f"| {k} | {Fraction(m, 2)} | {v.vertex:+.6f} | {v.ratio:+.10f} | {v.total-1:+.2e} |")

    raw = abs(baseline[:, 0]-exact)
    normalized = abs(baseline[:, -2]-exact)
    better = np.count_nonzero(normalized < raw)
    nonzero = exact != 0
    relative = max(normalized[nonzero]/abs(exact[nonzero]))
    path = root / "SP2K_NORMALIZATION.md"
    path.write_text(rf"""# Normalizing overscreened Kondo scattering with free chains

The [scattering benchmark](SP2K_SCATTERING.md#scattering-amplitudes) estimates
the single-electron amplitude of 15 overscreened models from the vertex weight
alone. Here the electron and vertex weights, each divided by its value for a
noninteracting reference chain, are combined in a ratio in which a common scale
error cancels. On the main grid the largest absolute deviation from boundary CFT
changes from **{max(raw):.3g}** for the vertex estimate to **{max(normalized):.3g}** for the ratio,
a **{100*(1-max(normalized)/max(raw)):.1f}%** reduction. The error decreases in {better} of {len(models)} models. For the {nonzero.sum()}
nonzero amplitudes, the largest relative error of the ratio is {100*relative:.3f}%. Each
estimate uses one impurity spin and two reference chains, independently
of the complementary spin and the CFT prediction.

## Estimator

At particle-hole symmetry the continuum zero-energy identities are
$\mathcal S^{{(1)}}=2X-1=1-2Y$ and $X+Y=1$, with $X$ and $Y$ the
[electron and vertex weights](SP2K_SCATTERING.md#normalization-and-reconstruction).
On a finite Wilson chain, first average each weight over shells
{SITES-WINDOW}–{SITES-1}, giving equal weight to the two parities. Define

$$
x=\frac{{\overline X}}{{X_0}},\qquad y=\frac{{\overline Y}}{{Y_{{\rm U}}}},\qquad
\mathcal S_R=\frac{{x-y}}{{x+y}}.
$$

$X_0$ is the free electron weight and $Y_{{\rm U}}$ the vertex weight in the
unitary limit. Each is the mean over an even and an odd shell in the
low-energy limit, at the same $\Lambda$ and temperature ratio $g=T_N/D_N$ as
the interacting run, where $D_N=(1+\Lambda^{{-1}})\Lambda^{{(1-N)/2}}/2$.
Dividing by $x+y$ cancels a common multiplicative error. For a target
amplitude $s$ with $\lvert s\rvert<1$, write $x=(1+s)(1+\epsilon_x)/2$
and $y=(1-s)(1+\epsilon_y)/2$. Then

$$
\mathcal S_R-s=\frac{{(1-s^2)(\epsilon_x-\epsilon_y)}}{{2(x+y)}}.
$$

The effect of unequal relative errors remains. The column $x+y-1$ provides a
separate check on the overall normalization.

## Amplitudes

The last four columns give signed changes from the main ratio estimate.
The `cut` (lower) and `high` (higher) grids decrease and increase `keepenergy`
by one; `mesh` increases $\Lambda$ by one. The temperature column changes $g$
from {gtp} to {alternate} on the same transitions. The ratio was chosen as the estimator on the other grids;
the `high` runs test this choice. See the
[model and mesh parameters](SP2K_ENTROPY.md#parameters-and-free-bath-check).

| $k$ | $S$ | CFT | Ratio | Ratio − CFT | $x+y-1$ | Lower | Higher | Mesh | Temperature |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(rows)}

## Error and sensitivity

The table gives the maximum absolute errors over all {len(models)} models, followed
by the root-mean-square errors for the vertex and ratio. The vertex and
electron columns use $1-2\overline Y$ and $2\overline X-1$. The plain ratio is
$(\overline X-\overline Y)/(\overline X+\overline Y)$; the difference is
$x-y$. These comparisons separate the effect of the reference chains
from that of dividing by the total weight.

| Grid | $g$ | Vertex | Electron | Plain ratio | Difference | Ratio | RMS vertex | RMS ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(errors)}

At $g={gtp}$ the difference $x-y$ has the smallest maximum error on the `high`
grid, but this error is 20 times larger on the `cut` grid. The error of the
ratio changes by less than 10% between the `cut`, `main` and `high` grids.
Most of the reduction in temperature sensitivity is already present in the
plain ratio: its maximum shift on the main grid is {plain_shift:.3g} when $g$ changes
from {gtp} to {alternate}.

The shifts below are maximum absolute changes from the main grid at $g={gtp}$.
For the ratio, the pair and zero columns give the largest absolute sum
over the six complementary pairs and the largest magnitude for the three
self-complementary spins, $S=k/4$. Drift compares shells {SITES-WINDOW}–{SITES-1} with {START}–{SITES-WINDOW-1}.

To check the leading correction to scaling, form the ratio for each consecutive
even–odd pair over shells {START}–{SITES-1}. At fixed $g$ their temperatures, $T_N$ and
$T_N/\sqrt{{\Lambda}}$, both fall by a factor $\Lambda$ from one pair to the next.
Fit the [successive differences](SP2K_SCALING.md#extracting-the-exponent)
to obtain the exponent $p_R$. The final columns give the maximum relative
deviation of $p_R$ from $2/(k+2)$ and the maximum absolute difference from
$p_Y$, the mean of the two parity slopes for the vertex. These exponents
describe the approach to the
[NRG fixed point at finite cutoff](SP2K_SCALING.md#sensitivity-and-scope).

| Grid | $g$ | Vertex shift | Ratio shift | Pair sum | Zeros | Drift | Exponent error | $\lvert p_R-p_Y\rvert$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(changes)}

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
$Y_{{\mathrm{{U}},p}}=C_\Lambda X_{{0,1-p}}$, both to absolute tolerance $10^{{-9}}$,
where $p=N\bmod 2$ and $C_\Lambda$ is computed independently from the
Wilson hoppings in the one-shell shift. Thus the ratio can equivalently be written
$(C_\Lambda\overline X-\overline Y)/(C_\Lambda\overline X+\overline Y)$
in the fixed-point limit.

For the three solver controls at $g={gtp}$ one weight is nearly zero.
The ratio then approaches $+1$ or $-1$ regardless of a scale error
in the other weight. The total provides a separate check.

| $k$ | $S$ | Vertex | Ratio | $x+y-1$ |
| ---: | ---: | ---: | ---: | ---: |
{chr(10).join(controls)}

## Reproduction

Use the [scattering benchmark prerequisites](SP2K_SCATTERING.md#reproduction).
From the repository root, choose a new directory:

```sh
python3 -B test/scientific/benchmark_sp2k_scattering.py --build build --work-root build/sp2k-extended --higher-cutoff
```

The script runs {len(results)} calculations, including the {len(models)} higher-cutoff cases.
Use `--analyze --higher-cutoff` with the same work directory to regenerate
the results. The [analysis](sp2k_normalization.py) writes `normalization.tsv`
with the two input means, references and estimators for every spin, grid
and temperature ratio. The drift and exponent columns apply only to
overscreened spins (`nan` for the three controls).
""")
    print(f"Maximum main-grid error: vertex {max(raw):.3g}, ratio {max(normalized):.3g}. {path}")
