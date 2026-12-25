# Work Distribution and Loschmidt Echo: Examples and Checks

Two examples and one test of the
[two-measurement work distribution](tdnrg.md#work-distribution-and-loschmidt-echo) $P(W)$, the Loschmidt
amplitude $G(t)$ and the echo $L(t)=|G(t)|^2$. For a resonant level,
an exact solution on the **same Wilson chain** measures the error introduced
by truncation. For an interacting impurity, the Crooks and Jarzynski relations
test the internal consistency of the two complete NRG bases. They hold even
when the NRG approximation changes the dynamics appreciably, so they say nothing about the accuracy of $G(t)$.

## Reproducing the figures

Use a build with `nrg` and `nrginit++`, Python 3, NumPy and Matplotlib.
From the repository root:

```sh
cmake --build build --target nrg nrginit++ --parallel 2
python3 tdnrg/examples/04_rlm_work_echo/run.py build
python3 tdnrg/examples/05_siam_work_echo/run.py build 2
python3 tdnrg/diagnostics/work_fluctuation/run.py build 2
```

The last argument of the second and third scripts is the number of parallel
runs. Each script writes `summary.dat` and `figure.png` beside `run.py`.
The `run*/` directories there contain the inputs, logs and
[solver outputs](output-formats.md#tdnrg_workbin-and-tdnrg_echodat).
The driver reuses runs with the same inputs. To compare versions of the solver,
move the earlier `run*/` directories aside first.

All three calculations use the spinful Anderson model with a flat band of
half-width $D=1$, `symtype=QS`, `discretization=Z` and
$\hbar=k_B=1$; `keep` counts multiplets. Work is positive when the quench supplies energy to the
system. The amplitudes and echoes are undamped.

## 04: Resonant level against the exact determinant

The level moves from $-\Gamma$ to $+\Gamma$ at $U=0$,
$\Gamma=0.02$ and $T=0.002$. The calculation uses $\Lambda=2$,
$z=1$, `Nmax=24` and `keep=240`. The impurity couples to the first chain orbital $f_0$
with $V=\sqrt{2D\Gamma/\pi}$. The reference reads the onsite energies
and hoppings for $f_0,\ldots,f_{24}$ from `data`. This removes the
continuum discretization error from the comparison.

Let $h_i,h_f$ be the one-particle matrices of one spin species and
$f_i=[1+\exp(h_i/T)]^{-1}$. The grand-canonical trace of a product of
one-body evolution operators is the determinant of one plus their product
in the one-particle space. Dividing by the initial partition function gives

$$
G_\sigma(t)=\det\negthinspace\left[1-f_i+f_i e^{ih_i t}e^{-ih_f t}\right],
\qquad G(t)=G_\uparrow(t)G_\downarrow(t)=G_\sigma(t)^2 .
$$

The two spin species contribute the same **complex** factor. Taking its
modulus before multiplication would lose the work phase.
`test/scientific/quench_free.py` evaluates the determinant in the initial
eigenbasis; `test/scientific/test_quench.py` checks it against a full
Fock-space trace, including unequal spin sectors.

![Resonant-level work density, echo and real and imaginary parts of the amplitude](images/tdnrg/rlm_work_echo.png)

Only the upper-left panel uses a Gaussian of standard deviation
$\sigma=0.15\Gamma$. The script convolves the TDNRG lines directly and
Fourier transforms $G(t)e^{-\sigma^2t^2/2}$ for the exact curve. Both
curves show densities per unit work. The other panels use the original
amplitudes. The largest absolute differences on the sampled time mesh are:

| $\Gamma t$ | $\max\lvert G-G_{\rm exact}\rvert$ | $\max\lvert L-L_{\rm exact}\rvert$ |
|---|---:|---:|
| 0–1 | 0.0826 | 0.1146 |
| 1–2 | 0.0809 | 0.1011 |
| 2–6 | 0.0569 | 0.0222 |

The exact mean work is $\Delta\varepsilon_d\langle n_d\rangle_i=0.060033$.
Using the initial FDM occupancy gives $0.060052$, yet the first moment
of the TDNRG work distribution is $0.065138$. The difference arises
because the two truncated complete-basis Hamiltonians no longer differ
by just $\Delta\varepsilon_d n_d$.

**Binning error.** For a bin of
probability $p_j$, centroid $W_j$ and width $b_j$, the linear term
in the phase expansion about $W_j$ integrates to zero. The variance
within that bin is at most $b_j^2/4$. Thus

$$
|\delta G(t)|\le \frac{t^2}{8}\sum_j p_j b_j^2,\qquad
b_j\le (10^{1/B}-1)|W_j|,
$$

where $B$ is `tdnrg_bins`. The width bound also holds near the
ground-state threshold because the solver uses the nearer of that threshold
and zero. With $B=4000$ the bound is $2.1\times10^{-5}$ or less
through $\Gamma t=6$, so the differences in the table are not a binning error.

## 05: From the Kondo regime to mixed valence

Raise $\varepsilon_d$ from $-U/2$ to zero with $U=0.4$ and
$\Gamma=0.04$. The initial symmetric impurity has a low Kondo scale
of order $\sqrt{U\Gamma/2}\exp[-\pi U/(8\Gamma)]\simeq 0.0018$.
The two initial temperatures straddle this scale. The calculation uses
$\Lambda=3$, `Nmax=20`, `keep=160`, `tdnrg_bins=4000` and four twists
$z=1/4,1/2,3/4,1$.

![Cumulative work distribution and the two averages of the echo at two temperatures](images/tdnrg/siam_work_echo.png)

At zero temperature the initial energy is $E_0^i$, so
$W\ge\Delta E_0=E_0^f-E_0^i$. Here $\Delta E_0$ ranges from
0.16275 to 0.16294 across twists. At finite temperature an excited initial
state can supply energy. The left panel sums the original line weights up
to $W$, without broadening across the threshold. At $T=\Gamma$ the
probability of negative work is $5.12\times10^{-4}$ (red dot).
At $T=0.01\Gamma$ it is far below the plotted range; underflow in the
Boltzmann factors limits the accuracy of this extreme tail.

For each twist the script obtains $\Delta F=F_f-F_i$ from `F_fdm` in
the two solver logs. Averaging the dissipated work
$\langle W\rangle-\Delta F$ over twists gives:

| $T/\Gamma$ | $\langle W\rangle$ | $\Delta F$ | Dissipated work |
|---:|---:|---:|---:|
| 0.01 | 0.20503 | 0.16289 | 0.04215 |
| 1 | 0.20133 | 0.17018 | 0.03115 |

The untruncated mean is $0.2$ at both temperatures by particle-hole
symmetry of the initial state. The hotter system loses coherence more
rapidly after $\Gamma t\simeq2$. The solid curve is the echo of the
averaged distribution, $|\overline G|^2$; the dashed curve averages
the individual echoes. Their difference
$\overline L-|\overline G|^2=\overline{|G-\overline G|^2}$
measures the variation of the complex amplitude with $z$.

## Diagnostic: Crooks and Jarzynski

Is the work distribution, including its negative-work tail, consistent with the equilibrium free energies of
the two Hamiltonians? The forward quench is
$(\varepsilon_d,U)=(-0.17,0.7)\to(0.05,0.3)$ at $\Gamma=0.08$.
The reverse quench starts in thermal equilibrium with the final
Hamiltonian at the **same** temperature. The two directions have the same
chain and truncation settings: $\Lambda=3$, $z=1$, `Nmax=6`, `keep=30`.
$\Delta F$ comes from the independent FDM free energies. With $P_F,P_R$
the forward and reverse distributions, respectively,

$$
P_F(W)e^{(\Delta F-W)/T}=P_R(-W),\qquad
J=\int dW\thinspace P_F(W)e^{(\Delta F-W)/T}=1 .
$$

The second identity follows by integrating the first. Both are exact for the two truncated Hamiltonians. The script
approximates $J$ by $\sum_j p_j^F e^{(\Delta F-W_j)/T}$ using the
probabilities and centroids of the saved bins. Both identities refer to
the full chain at a fixed twist. In general $\Delta F$ depends on the
twist, so check them before averaging over $z$.

![Crooks ratios, Jarzynski errors and the contribution from negative work](images/tdnrg/work_fluctuation.png)

- **Left:** the circles use probabilities in common intervals $B$ of
  width $0.02D$ and their reflections $-B$. The lines show
  $(W-\Delta F)/T$. The log ratio for an interval is bounded by the line
  at its endpoints; it need not equal the value at the midpoint. For a
  quantitative check, `Crooks_L1` in `summary.dat` sums the absolute
  differences between the exponentially reweighted forward masses and the
  reflected reverse masses, including both overflow intervals. At $10^5$
  bins per decade the largest discrepancy across temperatures is
  $1.3\times10^{-12}$ or less.
- **Middle:** a bin centroid preserves mean work but underestimates the
  mean exponential by convexity. At $T=0.01$, $|J-1|$ falls from
  $3.36\times10^{-2}$ at 10 bins per decade to $9.44\times10^{-7}$
  at 1000 and $8.31\times10^{-13}$ at $10^5$.
- **Right:** $J(W<0)$ restricts the sum to negative work without
  renormalizing it. At $T=0.01$ those events carry only
  $3.80\times10^{-8}$ of the probability but contribute 0.141 to $J$.
  The script exponentiates $\log p_j^F+(\Delta F-W_j)/T$ to avoid
  overflow. This cannot recover probabilities already rounded to zero.

For your own quench, increase `tdnrg_bins` until $|J-1|$ converges to zero. If a deviation remains, the
temperature can be too low to represent the negative-work tail.
