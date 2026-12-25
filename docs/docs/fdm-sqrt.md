# When to use square-root FDM

**Use conventional full-density-matrix (FDM) dynamics for routine
spectra and Matsubara data.** For static averages, take the FDM trace.
For a weak spectral line, check the unbroadened energy and integrated
weight at several cutoffs and twists.

Conventional FDM gave smaller Matsubara errors in the Green function $G$
in 205 of 216 noninteracting tests. For an interacting Anderson impurity
at $T=10^{-3}D$ it gave smaller errors in $G$ and in the self-energy
[estimators](siam-self-energy.md#the-self-energy-trick) FG and IFG in all
24 [comparisons with Monte Carlo](#production-convergence) on the same
Wilson chain. See the [recommendations by observable](siam-self-energy.md#recommendations-by-observable)
for the choice of estimator and averaging order.

## When positive residues are required

[Discrete full IFG](solver-workflow.md#discrete-pole-expansion), the
expansion of the self-energy in poles, requires positive semidefinite
joint fermionic residues. Truncation can violate this condition in
conventional FDM. The experimental square-root contraction
([`fdm_sqrt=true`](parameter-reference.md#square-root-fdm)) enforces it in
exact arithmetic before trimming. It replaces $P_k\rho$ in transitions
from a discarded state to the kept space by
$\sqrt{\rho}\thinspace P_k\sqrt{\rho}$, where $\rho$ is the reduced
density matrix and $P_k$ projects onto a kept energy.

> **Warning: `fdm_sqrt=true` can create spurious low-energy peaks.**
> It preserves integrated spectral weights but can transfer weight to a
> transition with zero bare amplitude. In a strongly truncated interacting
> chain, a causal IFG self-energy placed [4.08% of its dynamic weight](#a-spurious-pole-in-the-self-energy)
> in an interval with negligible weight in exact calculations.

- **Poles and damping.** For square-root FDM, keep `discard_immediately=0`
  and `discard_trim=0`. Check the saved residues with `nrg-selfenergy --diagnostics`.
  Extract full IFG at each twist before broadening. In the flat-band
  Anderson model a [fit with a free intercept](siam-fermi-liquid.md#measuring-the-two-slopes)
  gave a stable curvature, while the
  [absolute damping](siam-fermi-liquid.md#how-reliable-is-the-absolute-rate)
  was sensitive to truncation.
- **Weak and subgap lines.** Compare both contractions on the same chain.
  Check electron peaks against independent excitation energies.
  The square root reduced weight away from the bound states in all 48
  [noninteracting gapped tests](#subgap-spectroscopy). Both contractions
  produced the same [spurious feature in a pseudogap](#pseudogap).

Neither the commutator of the kept Hamiltonian with the density matrix
nor the population near the cutoff provides a [reliable convergence
threshold](#can-a-density-diagnostic-certify-convergence). Below, energies
and temperatures are in units of the half-bandwidth $D=1$ and electron
weights refer to one spin. A *twist* is a value of the discretization
parameter $z$, and *cutoff* stands for `keep` or `keepenergy`.

## A positive peak inside an empty interval

At $T=0.001$ square-root FDM assigned 2.55% of the electron weight
to a line at $\omega=-0.00325506$ for a noninteracting level. The
nearest transition with weight above $10^{-12}$ had $|\omega|=0.04757$
in the original chain and $0.02780$ in the [projected Hamiltonian](#separating-projection-and-shell-dynamics).
The false line increased $-\mathrm{Im}\thinspace G(i\pi T)$ to 29 times
the exact value. Conventional FDM had less than $10^{-15}$ negative
weight in the entire spectrum.

| Observable | Exact chain | Exact projected | Conventional | Square root |
| --- | ---: | ---: | ---: | ---: |
| Free: weight at $\lvert\omega\rvert<0.01$ | 0 | 0 | 0 | 0.025499 |
| Free: $-\mathrm{Im}\thinspace G(i\pi T)$ | 0.13720 | 0.09443 | 0.09898 | 4.01201 |
| Interacting: weight at $\lvert\omega\rvert<0.05$ | 0 | 0 | −0.019168 | 0.004093 |

The [unbinned weights](data/fdm/short.dat) are shown as zero below
$10^{-12}$ in magnitude. Both chains have three bath sites with vanishing
onsite energies to roundoff, impurity–bath hopping $V=0.22487011$,
bath hoppings 0.61854974 and 0.56067054, $\Lambda=3$ and $z=1/2$.

For $(U,\epsilon_d)=(0,-0.43)$ we kept four QS multiplets (seven
states). A fifth multiplet removed the line. For $(0.7,-0.17)$ we
kept eight multiplets (15 states). The spurious weight vanished at
nine multiplets and returned at 16 ($7.54\times10^{-5}$ with the
square root). Agreement between two cutoffs therefore does not prove
convergence.

### A spurious pole in the self-energy

**Check self-energy poles against an independent self-energy.** A pole
can occur at a [zero of the electron propagator](solver-workflow.md#discrete-input-checks).
Conversely, for $U=0$ the IFG estimator gives $\Sigma=0$ even with a
false electron line.

For the interacting chain at $T=0.001$, $z=1/2$ and `keep=7`, we used
contour integration to measure the weight of $-\mathrm{Im}\thinspace\Sigma^R/\pi$
in $0.01<\omega<0.05$ independently of the pole extraction.

Applying [full IFG](siam-self-energy.md#the-self-energy-trick) to the
exact Lehmann correlators of either Hamiltonian gave less than $10^{-13}$.
The [square-root shell calculation](data/fdm/ifg-poles.dat) gave
0.00469721 before binning and 0.00469718 afterwards, out of a total
dynamic weight of 0.11505. The extracted poles reproduced the binned
weight, with 0.00466940 in a single pole at $\omega=0.029205$.
The error was already present in the unbinned shell dynamics.

In five of the 25 truncated cases with projected weight below $10^{-10}$
in this window, the unbinned square-root result exceeded $10^{-6}$.
These strongly truncated examples show that false poles are possible.
Their weights do not estimate the error at [production cutoffs](#production-convergence).

### Why the weight moves

Let $a$ be the vector of transition amplitudes from a fixed discarded
state to the kept space. With $S=\sqrt{\rho}$, the change relative to the real part of the conventional
one-sided contraction is

$$
a^\dagger S P_k S a-\mathrm{Re}\thinspace a^\dagger P_k\rho a
=-\tfrac12 a^\dagger[S,[S,P_k]]a .
$$

The sum over $k$ vanishes. The two spectra coincide if $\rho$ commutes
with the kept Hamiltonian. Otherwise $P_k a=0$ can coexist with
$P_k S a\ne0$: a transition with zero bare amplitude acquires weight
$\lVert P_k S a\rVert^2$. More generally, if a positive semidefinite
weight matrix vanishes on every vector orthogonal to the range of $P_k$,
it must be supported inside that range. The sum of such matrices can
only give a density matrix block diagonal in energy.

The lesser and greater integrals are preserved separately. Detailed
balance, $A^{<}=f A$ in the solver's weight convention, is a stronger
condition. Here $A$ is the electron spectral density and $f$ the
Fermi function. In the free example at $T=0.003$, the unbinned difference
$\int f A\thinspace d\omega-n_\sigma$ was $-0.006439$ with the square
root and below $10^{-14}$ in magnitude with conventional FDM. For the
interacting chain with `keep=8` at $T=0.05$, the square root reduced
the discrepancy from $-0.005538$ to $0.000024$.

## Separating projection and shell dynamics

**A smaller error on the projected chain can mean a larger error on
the original chain.** We diagonalized the 256-state interacting chain
with two Hamiltonians. In the original one the last site couples to
the entire previous shell. In the projected one it couples only to the
kept space, leaving four environment copies of each discarded level.

The difference between the two exact Lehmann sums measures the effect
of projection. Comparing FDM with the exact projected result measures
the additional error from assigning transitions to shell energies.
Comparing the two FDM results isolates the choice of density contraction.
For both FDM and the projected reference we evaluated the same IFG
functional with the full projected Hartree trace, including discarded
thermal weight. Projection changes the equations of motion, so this IFG
functional need not equal a Dyson self-energy for the bare bath. We
verified the Dyson identity on the untruncated chain.

The table counts cases where square-root FDM gave the smaller RMS
error over the first eight positive Matsubara frequencies, using
direct solver values. We used four twists, $T=0.001,0.05$ and `keep`
of 4, 6, 7, 8, 9, 12, 16 or 24. Eight cases tied within $10^{-10}$
in each comparison.

| Target | Against exact projected | Against exact chain |
| --- | ---: | ---: |
| Electron $G$ | 54/64 | 16/64 |
| Full IFG | 49/64 | 18/64 |

![Ratios of square-root to conventional RMS errors against the projected and untruncated chains](images/siam/fdm-projection.png)

Both axes show the square-root RMS error divided by the conventional
error. Points in the upper left quadrant have a smaller shell error
and a larger total error: 40 cases for $G$ and 34 for IFG.
With conventional FDM the projection and shell errors partially
canceled in 52 cases for $G$ and 48 for IFG.

At $T=0.001$ the exact original chain has negligible electron weight
in $|\omega|<0.05$ for every twist. In 28 of the 32 cases the projected
weight was also below $10^{-10}$. In these 28 cases, square-root FDM
gave weight above $10^{-6}$ in 11; conventional FDM gave positive
weight above this threshold in three and negative weight of this
magnitude in eight.

## Resonant levels and structured baths

For each noninteracting run we diagonalized the actual finite one-body
chain, including the impurity. For the superconductor we used the
particle component of the Bogoliubov–de Gennes eigenvectors on the
impurity. The table gives median relative errors
$\lVert G-G_{\rm exact}\rVert_2/\lVert G_{\rm exact}\rVert_2$ in percent
on the first eight Matsubara points. Each entry is conventional / square root.

| Bath | `keep=40` | `keep=160` | `keep=640` |
| --- | ---: | ---: | ---: |
| [Flat](data/fdm/flat.dat) | 4.41 / 5.23 | 0.717 / 0.860 | 0.274 / 0.314 |
| [Pseudogap](data/fdm/power.dat) | 3.22 / 4.07 | 1.12 / 1.24 | 0.284 / 0.316 |
| [Hard gap](data/fdm/hard.dat) | 2.85 / 3.61 | 0.676 / 0.884 | 0.0306 / 0.0404 |
| [Superconductor](data/fdm/bcs.dat) | 3.55 / 3.80 | 0.371 / 0.383 | 0.0257 / 0.0262 |

Each calculation uses $z=1/4,1/2,3/4,1$ in separate runs. The flat
band has $\Gamma=0.08$, $\epsilon_d=-0.43,-0.04,0$, $\Lambda=2,3$
and $T=0.001,0.01$ (144 pairs). The other baths use $\Lambda=2$
and $T=0.001$ (24 pairs each). All 216 conventional spectra had
negative bins. Both contractions overestimated the second moment
$M_2^G=\epsilon_d^2+V^2$. Even after binning the exact poles identically,
the excess and the integrated absolute error in cumulative spectral
weight were larger with the square root in **all 216 pairs**.

### Subgap spectroscopy

**Square-root FDM reduced spurious in-gap weight away from the bound states.**
For $\epsilon_d=-0.04,-0.17$, normal-state width 0.08 and gap 0.1,
the [normal bath with a hard gap](data/fdm/hard-poles.dat) has one
subgap pole and the [superconductor](data/fdm/bcs-poles.dat) has two.
We excluded a window of radius 0.005 around each exact pole, wide
enough to include the largest observed displacement. The table gives
the largest sum of absolute bin weights in the rest of $|\omega|<0.09$
over all twists and impurity levels (conventional / square root).

| Bath | `keep=40` | `keep=160` | `keep=640` |
| --- | ---: | ---: | ---: |
| Hard gap | 0.00237 / 0.00119 | $7.31\times10^{-4}$ / $6.25\times10^{-6}$ | $3.15\times10^{-6}$ / $1.25\times10^{-8}$ |
| Superconductor | 0.00136 / 0.000134 | $7.87\times10^{-5}$ / $8.11\times10^{-7}$ | $1.24\times10^{-7}$ / $1.48\times10^{-11}$ |

Changing the window radius to 0.004 or 0.006 left the ordering unchanged
in all 48 cases. At `keep=640` and radius 0.005 the absolute errors
for both contractions were below $4.7\times10^{-7}$ in pole centroids
and $6.1\times10^{-6}$ in areas. These noninteracting tests do not
establish accuracy near an interacting singlet–doublet crossing.

### Pseudogap

**Both contractions can mimic a zero mode.** For
$\Gamma(\omega)=0.08\sqrt{|\omega|}$ on resonance ($\epsilon_d=0$),
at $z=1/2$, `keep=640` and `Nmax=36`, both methods put 0.004386
in the two innermost bins at $\pm10^{-11}$. The exact closest pole
was at distance $2.26\times10^{-6}$. The [smallest kept–discarded
separation](data/fdm/separation.dat) was $5.62\times10^{-10}$, so only
discarded–discarded transitions could contribute to these bins. Adding
six sites left the weight at 0.004386. [Lowering the temperature](data/fdm/resonance.dat)
on the original chain to $10^{-5}$ and $10^{-7}$ reduced it to
$3.34\times10^{-5}$ and zero. The noninteracting reference spectrum
is temperature independent.

Wider windows hardly show this artifact. Let $W(b)$ be the
twist-averaged weight inside $|\omega|<b$. At `keep=640` the finite-window
slope $\log[W(0.008)/W(0.002)]/\log 4-1$ was −0.653 on resonance and
+0.610 at $\epsilon_d=-0.04$ for both contractions. The exact finite-chain
values were −0.657 and +0.601.

## Production convergence

For the [flat-band interacting SIAM](siam-self-energy.md#physical-problem)
we compared 88 pairs of runs at seven temperatures. At the two
temperatures below, we used eight twists at each energy cutoff.
For electron bin weights $w_b$, the negative weight is
$\sum_{w_b<0}|w_b|$ in conventional FDM. The redistributed weight is
$\tfrac12\sum_b|w_b^{\rm sqrt}-w_b^{\rm conv}|$ on identical bins.
The table gives twist averages in percent.

| `keepenergy` | Negative, $T=10^{-3}$ | Redistributed, $T=10^{-3}$ | Negative, $T=10^{-6}$ | Redistributed, $T=10^{-6}$ |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0.212 | 3.13 | 1.158 | 8.50 |
| 10 | 0.060 | 2.40 | 1.027 | 8.07 |
| 12 | 0.023 | 1.95 | 0.644 | 7.21 |

At cutoff 10 and $T=10^{-6}$ the [redistributed weight](data/fdm/cold.dat)
was 7.46% even after rebinning on the [coarser grid](data/fdm/warm.dat)
used at $T=10^{-3}$. The chain lengths also differ: `Nmax` was 59–61
at $10^{-6}$ and 39–41 at $10^{-3}$. Only $1.34\times10^{-7}$ of the
unit weight moved inside $|\omega|<10T$ on the finer grid. Total
redistribution alone says little about a specific low-energy observable.

- **Matsubara accuracy.** At $T=0.001$, conventional FDM gave smaller
  RMS errors for direct $G$, FG and IFG on every one of the 24 matched
  chain and cutoff comparisons against CTSEG. At cutoff 12 the square
  root increased the error of the mean IFG self-energy from
  $2.085\times10^{-4}$ to $2.348\times10^{-4}$, a
  [paired change](data/fdm/ctseg.dat) of $(2.631\pm0.013)\times10^{-5}$
  including only Monte Carlo uncertainty.
- **Higher moments.** In all 88 production pairs the measured second
  electron moment exceeded the [sum rule at the measured charge](siam-self-energy.md#truncation-and-numerical-resolution).
  The square root increased this excess in every pair. It also increased
  both [equation-of-motion residuals](siam-self-energy.md#separating-bath-and-solver-errors)
  in all 24 comparisons at $T=10^{-3}$.
- **Low-temperature damping.** At $T=10^{-6}$ the frequency slope of the
  square-root IFG [damping](data/fdm/slopes.dat) agreed with the
  excitation energies [within 5%](siam-fermi-liquid.md#comparison-with-the-fixed-point)
  at all three cutoffs, whereas the
  [narrow Gaussian average](siam-fermi-liquid.md#how-reliable-is-the-absolute-rate)
  exceeded the prediction by up to 67%.

### Can a density diagnostic certify convergence?

We reconstructed the [kept density matrices](data/fdm/density.dat)
by tracing out successive sites. For each truncated shell we measured
$\lVert[H_K,\rho]\rVert_F/E_{\max}$ and the trace in the upper 5% of
the kept excitation energy range. Here $E_{\max}$ is the largest kept
excitation and $\rho$ retains its FDM weight. At each temperature we
ranked the 24 runs by the maximum over shells of each diagnostic.

The commutator's Spearman correlation with redistribution was 0.70
at $10^{-3}$ and 0.92 at $10^{-6}$. Its correlation with square-root
IFG error against CTSEG on the same chains at $10^{-3}$ was 0.57; for the edge
population it was 0.13. At $10^{-6}$ the commutator correlated only
0.21 with the change in direct IFG between contractions. The pooled
correlations depend strongly on the cutoff. At $10^{-3}$ the correlations
between commutator and redistribution at fixed cutoff were −0.33,
−0.43 and −0.24 (eight twists each). Neither diagnostic gives a
threshold below which the result can be trusted.

## Numerical checks and reproduction

### Underflow in saved residues

Even with zero trimming, 19 of 36 short interacting square-root runs
at $T=0.001$ failed [pole extraction](data/fdm/ifg-poles.dat):
`nrg-selfenergy` rejected 18 in the residue checks and failed to locate
one interlacing zero. All 19 had subnormal entries. At these magnitudes,
rounding can leave a zero diagonal with a nonzero mixed entry. The
counts can depend on the floating-point environment.

For diagnosis only, we removed whole residue matrices containing
subnormal entries from separate copies of the spectra. All 36
extractions then reproduced the contour integrals of the unmodified
bins within $2\times10^{-13}$. The largest sum of absolute entries
removed in a run was $3.33\times10^{-37}$. The `keep=7` example at
$z=1/2$ and all 88 production square-root runs had no such entries.
Keep both trimming thresholds at zero: independent trimming of matrix
elements can itself spoil positivity.

### Resolution and density matrices

All paired solver runs used zero trimming and identical seeds.
The [resolution checks](data/fdm/control.dat) include untruncated
chains, doubled bin density and longer chains. The four untruncated
one-body controls agreed with direct $G$ to relative RMS below
$2\times10^{-14}$. On the main 216 chains, reconstructing $G$ from
bins changed any of the eight points by at most $1.12\times10^{-5}$.
Doubling the bin density in the four controls changed the redistribution
by less than 0.001 of the unit weight. Adding six sites changed the
relative RMS error by at most $1.1\times10^{-5}$ in the three length
checks. The hard-gap chain already included the full discrete bath.
The [pole controls](data/fdm/control-poles.dat) use the same windows.

For the short chains we formed $\rho=XX^\dagger$ from thermal amplitudes
and computed the root from the singular values of $X$. The largest
absolute discrepancy with the solver across the four direct correlators
was $3.42\times10^{-8}$, versus $4.00\times10^{-8}$ when diagonalizing
$\rho$ directly. Both maxima occurred in the free example, where
eigenvalues near $10^{-17}$ are sensitive to roundoff before taking
the root. The false line survived both calculations. Conventional
FDM agreed within $3.7\times10^{-13}$. Reconstructed production
charges agreed with the solver within $6\times10^{-15}$.

[Reproduction commands and table definitions](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/README.md#square-root-fdm-studies)
cover all four studies and the figure.
