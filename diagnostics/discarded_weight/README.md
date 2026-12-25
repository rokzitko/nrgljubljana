# Discarded weight: a convergence measure for NRG truncation

Does the calculation keep enough states? The *discarded weight* $\varepsilon_D$ of A. Weichselbaum,
[Phys. Rev. B **84**, 125130 (2011)](https://doi.org/10.1103/PhysRevB.84.125130)
([arXiv:1106.0916](https://arxiv.org/abs/1106.0916)), estimates the truncation error of quantities calculated from density matrices
(DM-NRG and FDM spectral functions and expectation values) from a single run, without repeating it with more states.
It does not apply to the shell thermodynamics `td`
([below](#what-the-discarded-weight-does-and-does-not-certify)).

```ini
[param]
discarded_weight=true      # write discarded_weight.dat and a summary line
discarded_weight_n0=6      # number of later shells traced out (default 6)
discarded_weight_chi=0.05  # window of highest kept energies (default 5%)
```

`nrg` prints, after the NRG sweep,

```text
Discarded weight (n0=6, chi=0.05): eps_D(chi)=1.932e-12 at N=54, eps_D(min)=3.662e-13 at N=25
```

and writes the per-shell values to `discarded_weight.dat`
([format](../../docs/docs/output-formats.md#discarded_weightdat)).

## How to read the result

- **Acceptable value.** For the symmetric single-impurity Anderson model (SIAM) at $\Lambda=2$, Weichselbaum finds
  converged physical data for $\varepsilon_D(\chi=0.05) \lesssim 10^{-12}$
  (and $\varepsilon_D(\min) \lesssim 10^{-16}$). In example 01 the error of $\langle n_d^2\rangle$ is $2\times10^{-5}$ at
  $\varepsilon_D(\chi)=2\times10^{-12}$. This value is guidance for one model class, not a universal criterion.
  Calibrate it once for the quantity and accuracy you need, as in example 01.
  Then use $\varepsilon_D$ to compare runs and models.
- **If it is too large,** increase `keepenergy`, or `keep` if it limits the number of multiplets. Even/odd oscillations and plateaus as a function of
  `keepenergy` reflect the bunching of NRG levels: raising the cutoff changes
  nothing until it crosses the next group of levels.
- **The profile.** $\varepsilon_n$ along the chain shows where states are
  missing. With a fixed number of states (`keep`), the early, high-entropy
  shells dominate. With an energy cutoff (`keepenergy`), the error is spread
  more evenly (example 02).
- **Number of shells** $n_0$. Use
  $n_0 \gtrsim \lceil \ln M_K / \ln d\rceil$ for $M_K$ kept states and $d$ states per
  site (4 per channel for spinful electrons). Beyond that,
  the result depends only weakly on $n_0$. The reason is that tracing out $n_0$ sites from $g$ ground states gives
  $\operatorname{rank}\hat\rho^{[n;n_0]} \le g\thinspace d^{n_0}$. If the kept space is larger, the
  density matrix has exact zero eigenvalues, and $\varepsilon_n$ becomes meaningless, often absurdly small (example 03).
  `nrg` then prints a warning and adds a `# WARNING` line to the file; the bound is in the column `rank_bound`.
- **Window** $\chi$. $\chi$ sets how much of the top of the kept spectrum is
  averaged. $\varepsilon_D$ changes by less than a factor of 3 between $\chi=0.01$ and $0.1$
  (example 03). Keep the default for comparisons.
- **Exact zeros for other reasons.** Decoupled degrees of freedom
  (for example, a lead combination that does not couple to the impurity) also
  produce exact zero eigenvalues: `eps_min` = 0 and very small `eps_chi`. This
  is correct, because those kept states are irrelevant.
- **Twists.** Each value of $z$ is a separate NRG run. Use the largest
  $\varepsilon_D$ over the $z$ values.
- **Interleaved chains** (`substeps=true`): $n_0$ counts substeps, and $d$ is
  the dimension of one substep site.

### What the discarded weight does and does not certify

$\varepsilon_D$ measures whether the kept states of every shell are sufficient
to represent the *low-energy* states of the later shells. Quantities built
from those states converge with $\varepsilon_D$: FDM/DM-NRG
expectation values and spectra at $T \ll \omega_N$, fixed-point spectra, and
the ground-state properties at the end of the chain (examples 01, 04).

Conventional single-shell thermodynamics (`td`) is different. At shell $N$ it
evaluates the partition function of that shell's spectrum at $T_N = \omega_N/\bar\beta$.
The states near the energy cutoff $E_K$ = `keepenergy` contribute Boltzmann factors of order
$e^{-\bar\beta E_K}$, multiplied by a large density of states. This
contribution converges only slowly with `keepenergy`, even at very small
$\varepsilon_D$ (example 01c: $\max_N\vert\Delta S_\mathrm{imp}\vert \approx 3\times10^{-2}$
at $\varepsilon_D \approx 2\times10^{-12}$). For `td`, use the separate
estimate `td_truncation=true` ([`../td_truncation`](../td_truncation/README.md)),
vary `keepenergy` or `betabar`, or use FDM thermodynamics (`fdm`, `tdfdm`).

## Definition

Let $\vert s\rangle_n$ be the eigenstates of the Wilson-chain Hamiltonian
$H_n$ at shell $n$, with energies $E^n_s$ in units of $\omega_n$ above the
ground state of the shell. The kept states of shell $n$ are the basis in which
all later shells are built. To measure how important each kept state is for
the physics at lower energies:

1. Take the fully mixed ground-state space $G$ of shell $n' = n+n_0$, with
   degeneracy $g$ (states within `grouptol` of the ground state, multiplets
   counted with their multiplicity):
   $\hat\rho_{0,n'} = \frac{1}{g}\sum_{s\in G}\vert s\rangle_{n'}\langle s\vert$.
2. Trace out the sites $n+1,\dots,n+n_0$ with the DM-NRG backward update
   $\hat{\mathcal P}$:
   $\hat\rho^{[n;n_0]} = \hat{\mathcal P}_ {n+1}\cdots\hat{\mathcal P}_ {n+n_0}\thinspace\hat\rho_{0,n+n_0}$.
   The result is a density matrix in the kept space of shell $n$,
   $\operatorname{Tr}\hat\rho^{[n;n_0]} = 1$.
3. Diagonalize it, $\hat\rho^{[n;n_0]}\vert r\rangle = \rho_r\vert r\rangle$,
   and assign each eigenvector the energy
   $E_r = \langle r\vert H_n\vert r\rangle = \sum_s \vert\langle s\vert r\rangle\vert^2 E^n_s$.
4. The weights of the kept states near the truncation energy estimate the
   weight of the discarded states just above it:

   $$\varepsilon_n(\chi) = \Big\langle \rho_r \Big\rangle_{E_r \ge (1-\chi)\max_r E_r},
   \qquad \varepsilon_n(\min) = \min_r \rho_r ,$$

   with $\varepsilon_n = 0$ at shells without truncation.
5. The discarded weight of the run is the largest value along the chain,
   $\varepsilon_D = \max_n \varepsilon_n$.

The weights $\rho_r$ decay roughly exponentially with $E_r$ (Fig. 4 of the
paper). The window average (`eps_chi`, Eq. 19a of the paper) is therefore a
smooth estimate of the weight at the truncation edge. The minimum eigenvalue
(`eps_min`, Eq. 19b) follows the same trends but fluctuates more; in example 01 it is smaller by a factor between 1 and 140.

- The window average and the state counts include the multiplicity of each multiplet, so the
  result does not depend on the symmetry type: `QS` and `QSZ` runs of the same
  model agree to about $10^{-9}$ relative accuracy (checked in the tests).
- The cost is about $n_0$
  DM-NRG sweeps over the kept spaces. For the SIAM runs below this is less than
  a second. `discarded_weight=true` stores the eigenvectors of all shells but does not start
  a DM-NRG sweep. It can be combined with `fdm`, `dmnrg`, or `cfs`, and the
  values are then identical.
- Shells $n > N_\mathrm{max}-1-n_0$ cannot be evaluated. They are absent from the
  file.

## Examples

The examples run in seconds to minutes on a laptop. Each directory holds `param`, a file `runs`
(one run per line: name and parameter overrides), the resulting
`summary.dat`, and `figure.png`. Solver outputs are not tracked. Recompute them
with

```sh
cd diagnostics/discarded_weight/examples
./run.sh 01_keepenergy_sweep [bindir]   # nrginit++ and nrg from bindir or PATH
python3 plot.py 01_keepenergy_sweep     # figure.png and summary.dat
```

`bindir` must contain both programs, like the `bin` directory of an installation.

### 01 SIAM: discarded weight versus `keepenergy`, and what it predicts

Symmetric SIAM with the parameters of the paper: $U=0.2$, $\epsilon_d=-U/2$,
$\Gamma=0.01$, $\Lambda=2$, $N_\mathrm{max}=60$, `QS`
($T_K=\sqrt{\Gamma U/2}\thinspace e^{-\pi U/8\Gamma}\approx1.2\times10^{-5}$). `keepenergy` $E_K$ runs from 3 to 10. The run
with $E_K=10$ is the reference. Observables:

- the FDM expectation value $\langle n_d^2\rangle = 1 + 2\langle n_{d\uparrow}n_{d\downarrow}\rangle$
  at $T=10^{-8} \ll T_K$, with $\langle n_d\rangle = 1$ exactly by
  particle-hole symmetry (reproduced to $10^{-14}$);
- the impurity susceptibility $T\chi_\mathrm{imp}$ and entropy
  $S_\mathrm{imp}$ from `td`, with a band-only reference run (`ref.param`)
  subtracted at the same truncation.

![01](examples/01_keepenergy_sweep/figure.png)

| $E_K$ | mean kept states | $\varepsilon_D(\chi)$ | $\varepsilon_D(\min)$ | $\vert\Delta\langle n_d^2\rangle\vert$ | $\max_N\vert\Delta S_\mathrm{imp}\vert$ |
|---|---|---|---|---|---|
| 3 | 73 | $5.3\times10^{-6}$ | $5.7\times10^{-7}$ | $1.6\times10^{-3}$ | $0.31$ |
| 4 | 132 | $3.5\times10^{-8}$ | $1.5\times10^{-8}$ | $7.2\times10^{-5}$ | $0.12$ |
| 5 | 240 | $3.7\times10^{-10}$ | $3.4\times10^{-10}$ | $2.3\times10^{-5}$ | $4.3\times10^{-2}$ |
| 6 | 417 | $1.9\times10^{-12}$ | $3.7\times10^{-13}$ | $2.2\times10^{-5}$ | $3.1\times10^{-2}$ |
| 7 | 634 | $1.5\times10^{-14}$ | $1.1\times10^{-15}$ | $1.7\times10^{-6}$ | $1.6\times10^{-2}$ |
| 8 | 913 | $1.4\times10^{-15}$ | $9.3\times10^{-17}$ | $1.2\times10^{-8}$ | $3.4\times10^{-3}$ |
| 9 | 1337 | $4.2\times10^{-17}$ | $3.0\times10^{-19}$ | $9.9\times10^{-8}$ | $1.1\times10^{-3}$ |

(a) $\varepsilon_D$ falls by about two decades per unit of $E_K$ up to $E_K=7$, and by 1 to 1.5 decades between 7 and 9. It is
$1.9\times10^{-12}$ at $E_K=6$ and also at $6.5$, because no new level group is added in between, and falls below
$10^{-12}$ between $6.5$ and 7 (Fig. 6 of the paper: $E_K\approx5.5$).
(b) The FDM error falls together with $\varepsilon_D$, roughly as
$\sqrt{\varepsilon_D}$ over eleven decades, with scatter of about one decade.
Below $\varepsilon_D\approx10^{-14}$ the errors are no longer monotonic, because the
reference run itself limits the comparison.
(c) The single-shell thermodynamics converges much more slowly in $E_K$ and
does not follow $\varepsilon_D$; see [above](#what-the-discarded-weight-does-and-does-not-certify).

### 02 Fixed number of states versus fixed energy cutoff

The same SIAM, truncated to `keep` = 150 or 250 multiplets
(`keepenergy=-1`) or at `keepenergy` = 5 or 6.

![02](examples/02_keep_vs_keepenergy/figure.png)

With a fixed number of multiplets, $\varepsilon_N$ is largest at the beginning of
the chain, where the spectrum is densest ($N\approx 3$ to $5$). It decreases by
four to five decades towards the strong-coupling fixed point: the
early shells limit the accuracy, and the late shells keep more states than necessary. With a
fixed `keepenergy`, $\varepsilon_N$ varies by two to three decades. The number
of kept states adapts: about 900 states early on, about 250 at the
strong-coupling fixed point. At a similar average number of states, `keep=250`
(570 states on average) gives $\varepsilon_D = 5\times10^{-12}$ and
`keepenergy=6` (417 states) gives $2\times10^{-12}$. The paper argues for energy-based truncation for this reason.

### 03 Dependence on $n_0$ and $\chi$

The same SIAM at `keepenergy=6`.

![03](examples/03_n0_and_chi/figure.png)

| run | $n_0$ | $\chi$ | $\varepsilon_D(\chi)$ | $\varepsilon_D(\min)$ | shells above the rank bound |
|---|---|---|---|---|---|
| n0_3 | 3 | 0.05 | $1.5\times10^{-12}$ | 0 | 55 |
| n0_4 | 4 | 0.05 | $2.0\times10^{-12}$ | $7.1\times10^{-14}$ | 24 |
| n0_5 | 5 | 0.05 | $3.2\times10^{-12}$ | $4.2\times10^{-13}$ | 0 |
| n0_6 | 6 | 0.05 | $1.9\times10^{-12}$ | $3.7\times10^{-13}$ | 0 |
| n0_8 | 8 | 0.05 | $2.1\times10^{-12}$ | $4.3\times10^{-13}$ | 0 |
| n0_10 | 10 | 0.05 | $2.1\times10^{-12}$ | $4.5\times10^{-13}$ | 0 |
| chi0.01 | 6 | 0.01 | $2.2\times10^{-12}$ | | 0 |
| chi0.2 | 6 | 0.2 | $3.7\times10^{-11}$ | | 0 |

For $n_0 \ge 5$, $\varepsilon_D$ is stable to within a factor of 2. Here
$M_K\lesssim900$ and $d=4$ give $\lceil\ln M_K/\ln d\rceil = 5$. For $n_0 = 3$
and 4 the kept space exceeds the rank bound $g\thinspace4^{n_0}$ at the number of shells given in the last column. On
most of them $\varepsilon_n$ drops to $10^{-20}$ or below or vanishes (dotted
gray), but the maximum over the chain still looks plausible: do not ignore the warning of `nrg`.
A larger $\chi$ averages over lower-lying states with larger
weights and raises $\varepsilon_D$ ($5.3\times10^{-12}$ for $\chi=0.1$).

### 04 Two-channel Kondo model: a harder case

The two-channel spin-1/2 Kondo model with equal couplings, $\rho J = 0.15$,
$\Lambda=3$, `QSLR`. It flows to the non-Fermi-liquid fixed point. Each site
adds $d=16$ states. Convergence is checked through the lowest 20 levels of the
last two shells (from `flow.jsonl`), compared with $E_K=8$.

![04](examples/04_two_channel_kondo/figure.png)

| $E_K$ | mean (max) kept states | $\varepsilon_D(\chi)$ | max $\vert\Delta E\vert/\omega_N$ | run time |
|---|---|---|---|---|
| 4 | 547 (1184) | $3.1\times10^{-7}$ | $4.0\times10^{-3}$ | 1 s |
| 5 | 1070 (1372) | $1.3\times10^{-8}$ | $8.8\times10^{-4}$ | 4 s |
| 6 | 2135 (3292) | $2.7\times10^{-11}$ | $1.6\times10^{-4}$ | 14 s |
| 7 | 3501 (4404) | $1.9\times10^{-12}$ | $1.8\times10^{-5}$ | 43 s |
| 8 | 5773 (7640) | $1.0\times10^{-14}$ | reference | 206 s |

(a) At equal `keepenergy` the two-channel model keeps four to six times more
states than the SIAM of example 01, and its discarded weight is still larger, although $\Lambda=3$ instead of 2.
It falls to $1.9\times10^{-12}$ only at $E_K=7$. A cutoff calibrated on the SIAM
is therefore insufficient here, and $\varepsilon_D$ shows this
from a single run.
(b) Unlike the SIAM, $\varepsilon_N$ does not decrease towards the end of the
chain. The non-Fermi-liquid fixed point has a dense low-energy spectrum, so
truncation matters at every shell.
(c) The error of the fixed-point levels falls monotonically with
$\varepsilon_D$, approximately as $\varepsilon_D^{0.4}$ (fit over $E_K=4$–7). The level error is
about $10^{-4}\thinspace\omega_N$ at $\varepsilon_D\sim10^{-11}$. The run time grows
by a factor of 3 to 5 per unit of $E_K$: use $\varepsilon_D$ of short runs
to choose `keepenergy` before a production calculation.

### 05 Entanglement flow

Which fixed points does the kept space describe, and where are the crossovers? `entanglement_flow=60` writes at least 60 levels of the spectra of $\hat\rho^{[n;n_0]}$ for each shell
to `entanglement/flow.json(l)`
([format](../../docs/docs/output-formats.md#entanglementflowjson-and-entanglementflowjsonl)). The flow viewer
lists `…/entanglement` as a separate run. The entanglement energies are
$\xi_r=-\ln\rho_r$, measured from $\xi_0=-\ln\max_r\rho_r$. The figure
compares them with the energy flow of the same run (SIAM of example 01,
$E_K=6$, even $N$, $\pm Q$ sectors degenerate by particle-hole symmetry).

![05](examples/05_entanglement_flow/figure.png)

The entanglement flow shows the crossovers of the energy flow at the same
shells. The flows go from the free-orbital fixed point to the local-moment
fixed point and, below $T_K$ ($N\approx30$), to the strong-coupling fixed
point (Weichselbaum 2011, Sec. III). At the strong-coupling fixed point both
spectra have the structure of a free-fermion problem. The energy levels
$0.656$, $1.311$, $1.967$ ($\omega_N$) are sums of single-particle levels. So
are the entanglement levels $2.425$, $4.850$, $7.276$, $9.702$, i.e. multiples
of a single-particle entanglement energy $2.425$, in the same symmetry sectors.
This is expected because $\hat\rho^{[n;n_0]}$ of a Fermi liquid is Gaussian.
Each level carries the weight $\rho_r = e^{-\xi_r}$ ($\xi_0 = 0.34$ here).
The states in the window of $\varepsilon_n$, at the highest kept energies,
have $\rho_r \sim \varepsilon_n \sim 10^{-12}$, i.e.
$\xi_r - \xi_0 \approx 27$, far above the plotted range.

## Tests

- `test/unit/discarded_weight/`: the evaluation of $\varepsilon_n$ for
  diagonal, rotated, multiplet and complex blocks; the ground-state projector;
  the summary; and the entanglement levels.
- `test/check_discarded_weight.py`, registered with `ctest -L diagnostics`:
  a small SIAM. It checks the file layout and trace, `QS` = `QSZ`, monotonic
  decrease with `keepenergy`, $n_0$ insensitivity, the rank-deficiency
  warning, identical results with `fdm=true`, $\varepsilon_D=0$ without
  truncation, and the rejection of invalid parameters. For `entanglement_flow` it checks the
  format, one record per evaluated shell, and equal spectra (with
  multiplicities) for `QS` and `QSZ`.

## Limitations

- Not available for the symplectic symmetry types (`SP2KSU2`, `SP2KSZ`), which
  do not support density matrices.
- `project` is ignored: the ground-state space is the full one.
- The calculation runs on the master process after the NRG sweep, like the
  density-matrix preparation. It has not been tested separately under MPI.
- $\varepsilon_D$ estimates the truncation error only. Discretization
  ($\Lambda$, $z$ averaging) and broadening errors are [separate](../README.md).
