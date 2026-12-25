# Fundamental symplectic Kondo impurity: Sp(4) and Sp(6)

The benchmark tests the isotropic
[fundamental Kondo model](../../docs/docs/sp2k-impurities.md#fundamental-symplectic-kondo-impurity),
Eq. (3) of [Lotem et al., Phys. Rev. B **110**, 235122 (2024)](https://doi.org/10.1103/PhysRevB.110.235122),
in which a $2k$-state impurity couples to $k$ leads with the exchange
$J_{\rm Sp}$. The references are:

- the boundary entropy and the single-fusion spectrum of CFT, Eq. (1)
  and Sec. V of the paper, for Sp(4) to Sp(10);
- the published **unperturbed** NRG spectra, the leftmost black levels of
  [Fig. 7(b,c)](https://arxiv.org/html/2407.12093v3#A3.F7), for Sp(4) and Sp(6);
- the spin-1/2 $k$-channel Kondo model, which has the same fixed-point spectrum.

The impurity entropy agrees with CFT within $3.7\times10^{-6}$ for Sp(4) and
Sp(6) without an energy cutoff, and within $8.4\times10^{-4}$ for Sp(8) and
$2.2\times10^{-4}$ for Sp(10) with `keepenergy=8`, in units of $k_B$; for
Sp(10) a mean bath error of 0.008 cancels. The lowest multiplets have the
predicted quantum numbers and degeneracies.

Fig. 7 uses the microscopic island Anderson model. The universal low-energy
levels and entropy can be compared without matching its bare tunneling or
assigning the two models the same Kondo temperature.

## Low-temperature comparison

Use $J_{\rm Sp}=0.4$ in the [discretized Hamiltonian](README.md#exchange-constants-in-the-sp2k-reports),
a flat band of half-width one, the Yoshida mesh at
$z=1$ (unshifted here), and 64 bath sites, with all channels of a site added in
one step. Lotem et al. use $\Lambda=4$, one twist (their $z=0$), and a nominal
limit of 2000 multiplets. The symmetry whose multiplets are counted need not be
the same: all calculations here keep complete
$\mathrm{SU}(2)\times\mathrm{Sp}(2k)$ multiplets. Subtract an independent bath
run with identical truncation and temperatures $T_N=D_N/1.25$, where
$D_N=(1+\Lambda^{-1})\Lambda^{(1-N)/2}/2$, and compare its entropy with that of
the free finite chain. Shell $N$ contains $N+1$ bath sites, so even shell
indices correspond to the **odd** panels in the paper.

The continuum entropy, in units of $k_B$, is $\ln[2\cos(\pi/(k+2))]$.
Average the last eight shell differences with equal weight on both parities.
The main runs use $\Lambda=4$ and `keep=2000` without an energy cutoff;
the last two columns show the effect of `keepenergy=8` ("cutoff 8").

| Model | CFT | Main run | NRG minus CFT | $\Lambda=4$, cutoff 8 | $\Lambda=3$, cutoff 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sp(4) | 0.34657359 | 0.34657729 | $+3.70\times10^{-6}$ | 0.346496 | 0.346481 |
| Sp(6) | 0.48121183 | 0.48120859 | $-3.23\times10^{-6}$ | 0.480948 | 0.480668 |

For odd and even numbers of bath sites, the entropy means of the main runs are
0.3000532 and 0.3931014 for Sp(4), and 0.4380786 and 0.5243386 for Sp(6). The
parity averages change by
$7.4\times10^{-12}$ and $4.3\times10^{-10}$ from the preceding eight
shells. The largest deviations of the bath entropy from
the exact free chain on the last eight shells are $5.2\times10^{-13}$ and
$9.9\times10^{-8}$, respectively.

For the spectra, write a free tower as $(\omega_a,I)$, with $2I=a$
for even chain length and $2I=k-a$ for odd. Single fusion acts on the
symplectic factor: $\omega_b$ occurs for $b=a\pm1$ within $0\le b\le k$.
The predicted primary energy and physical degeneracy are

$$
h(b,I)=\frac{b(2k+2-b)}{4(k+2)}+\frac{I(I+1)}{k+2},
\qquad d=(2I+1)\dim\omega_b .
$$

Subtract the ground energy and normalize to the first gap separately on
each parity. The table omits the first two ratios, which are 0 and 1 by
definition; the degeneracy column includes both. Figure ratios are read
from the line centers in the [published vector graphic](https://arxiv.org/html/2407.12093v3/Fig7_NRG_Appendix.svg),
not from numerical data. The $\Lambda=4$ column uses the main runs;
the $\Lambda=3$ column uses `keepenergy=8`.

| Model | Bath sites | Physical degeneracies | CFT ratios | NRG, $\Lambda=3$ | NRG, $\Lambda=4$ | Fig. 7, $\Lambda=4$ |
| --- | --- | --- | --- | --- | --- | --- |
| Sp(4) | both | 2, 4, 10, 12 | 4, 5 | 4.01, 5.05 | 4.05, 5.17 | 4.25, 5.50 |
| Sp(6) | odd | 3, 12, 14, 28, 42, 24 | 2, 5, 6, 7 | 2.00, 5.01, 6.02, 7.08 | 2.00, 5.04, 6.11, 7.27 | 1.94, 4.94, 6.00, 7.12 |
| Sp(6) | even | 2, 6, 28, 18 | 3, 3 | 3.01, 3.03 | 3.04, 3.10 | 3.00, 3.06 |

On the even Sp(6) chain the coincident continuum primaries have
$(\omega_2,I=1/2)$ and $(\omega_1,I=1)$, giving 46 states in all.
At finite $\Lambda$, both the published and calculated spectra split this
level; the splitting is smaller at $\Lambda=3$. The multiplet counts
agree; the finite-mesh ratios need not match the plotted values to their
digitization precision.
Removing the energy cutoff at fixed `keep=2000` changes the tabulated
gap ratios by at most $1.8\times10^{-5}$ for Sp(4) and $2.3\times10^{-5}$
for Sp(6) over the last eight shells.

The Sp(4) first gap spans only 7.42 units in the SVG file; division by this
small gap magnifies differences. As a second comparison, align the ground
positions and fit **one** vertical energy scale per parity by least squares to
all displayed gaps. At $\Lambda=4$ the largest
line-center offsets are 0.42 SVG units for Sp(4) and 0.15 for Sp(6), against
a plotted line width of 2.00. The spectra agree at the resolution of the
published figure; the line width is not an uncertainty of the NRG data.

## Sp(8) pilot: truncation and the lowest multiplets

With four leads the single-fusion prediction is $S_{\rm imp}=\ln\sqrt{3}$
in units of $k_B$. Two impurity/bath pairs use the same $\Lambda=4$ mesh,
coupling, 64 sites and average over the last eight shells as above. The bath
error is the largest absolute deviation from the exact free-chain entropy over
those shells.

| `keepenergy` | Peak kept multiplets (impurity/bath) | $S_{\rm imp}$ | NRG minus $\ln\sqrt{3}$ | Bath error |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 347/257 | 0.535245 | −0.014062 | 0.030810 |
| 8 | 971/757 | 0.548467 | −0.000839 | 0.002541 |

Both entropy plateaus drift by less than $6\times10^{-9}$ between adjacent
eight-shell windows, yet raising `keepenergy` shifts the entropy by 0.0132:
late-shell stability alone would underestimate the truncation error.

Below the first conformal descendant ($h-h_0<1$), the multiplets
have the predicted quantum numbers and degeneracies on each of the last eight
shells. The gap ratios change by less than 0.0024 between the two cutoffs. The
ratios below refer to the first gap of the same parity:

| Bath sites | Physical degeneracies in energy order | Continuum gap ratios | NRG gap ratios, cutoff 8 |
| --- | --- | --- | --- |
| Odd | 4, 24, 54, 48, 84, 144, 108, 40 | 0, 1, 2, 3, 6, 7, 8, 9 | 0, 1, 2.001, 3.003, 6.039, 7.079, 8.165, 9.375 |
| Even | 2, 8, 24, 54 | 0, 1, 7/3, 8/3 | 0, 1, 2.409, 2.694 |

## Sp(10) pilot

For five leads, single fusion predicts $S_{\rm imp}/k_B=\ln[2\cos(\pi/7)]=0.58886261$.
The other parameters and the averages are those of the Sp(8) runs.

| `keepenergy` | Peak kept multiplets (impurity/bath) | $S_{\rm imp}/k_B$ | NRG minus CFT | Max. bath entropy error |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 464/359 | 0.551220 | −0.037643 | 0.100563 |
| 8 | 1392/1263 | 0.588652 | −0.000211 | 0.015065 |

At cutoff 8 the entropy obtained with the NRG bath is close to the prediction,
but this agreement does not establish its absolute error. Subtracting the
exact free-chain entropy from the same truncated impurity run gives
0.580560: the subtraction of the NRG bath cancels a mean bath error of
−0.008092. The limit of 2000 multiplets was not reached at either cutoff.

All ten odd-chain and four even-chain primaries below the first conformal
descendant have the predicted quantum numbers and degeneracies on the
last eight shells at both cutoffs. The largest change in a gap ratio on raising
the cutoff is 0.0264.

| Bath sites | Physical degeneracies in energy order | Continuum gap ratios | NRG gap ratios, cutoff 8 |
| --- | --- | --- | --- |
| Odd | 5, 40, 132, 220, 165, 264, 495, 440, 220, 60 | 0, 1, 2, 3, 4, 7, 8, 9, 10, 11 | 0, 1, 2.000, 3.002, 4.004, 7.035, 8.064, 9.119, 10.227, 11.476 |
| Even | 2, 10, 30, 88 | 0, 1, 2, 5/2 | 0, 1, 2.060, 2.523 |

Both runs use `dsyevr` with `diagratio=0.05`. As a check at cutoff 8,
full diagonalization (`dsyevd`) gave the same kept counts through four
bath sites for the impurity and the bath. The shell entropies agreed within
$1.5\times10^{-14}$ and the energies in `annotated.dat` within
$2.4\times10^{-14}$ in shell units.

## Comparison with the spin-1/2 multichannel Kondo fixed point

The two models couple to different currents of the same free bath:
$\mathrm{Sp}(2k)_1$ for the fundamental moment and $\mathrm{SU}(2)_k$ for
the conventional spin. They nevertheless have the same residual entropy
and primary spectrum [after identifying the symmetry labels](https://arxiv.org/abs/2407.12093).
Write a final sector as $(\omega_b,j)$, where $j$ denotes charge isospin in
the fundamental model and physical spin in the conventional model. On an
even chain the free towers obey $2j=b$; on an odd chain they obey $2j=k-b$.
Fusing with $\omega_1$ changes the column index by one. Fusing instead
with spin $1/2$ changes $2j$ by one. Restricting both indices to $0,\ldots,k$
therefore gives **the same pairs on the same bath-site parity**:
$\lvert 2j-b\rvert=1$ on even chains and $\lvert 2j-(k-b)\rvert=1$ on odd
chains. Each pair has the same conformal weight and physical degeneracy
$(2j+1)\dim\omega_b$ in the two descriptions.

The numerical check uses a separate `--sp2k-kondo` run with `spin=1/2`
and $J_z=J_\perp=0.4$. All chain, diagonalization and truncation settings
match the fundamental run. These bare couplings do not set equal Kondo
temperatures: even the free-moment entropies differ, $\ln 2$ and $\ln(2k)$.
For each shell, subtract each model's ground energy and match its lowest
multiplets by the full sector label. The table gives the largest absolute
gap difference in shell units over the last eight shells ($h-h_0<1$),
without fitting a scale. $\Delta S$ is the fundamental minus the spin-$1/2$
entropy, averaged over that window in units of $k_B$.

| $k$ | `keepenergy` | Primaries (odd/even) | Max. gap difference, odd | Max. gap difference, even | $\Delta S$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 8 | 4/4 | 2.19e−8 | 1.55e−8 | −1.42e−10 |
| 3 | 8 | 6/4 | 6.38e−7 | 3.39e−7 | −3.63e−9 |
| 4 | 8 | 8/4 | 5.33e−6 | 2.32e−6 | −2.56e−8 |
| 5 | 8 | 10/4 | 2.25e−5 | 8.28e−6 | −9.01e−8 |

At cutoff 6 the largest gap differences over either parity are
$5.39\times10^{-6}$ for $k=4$ and $2.30\times10^{-5}$ for $k=5$.
The common bath cancels from $\Delta S$. For example, at $k=5$ and cutoff 6
the two entropies agree within $10^{-7}$ even though each is about
0.038 below the continuum value. The comparison tests the shared
fixed-point spectrum; it does not measure the leading irrelevant operators.

## Physical finite-chain reference

The [exact test](validate_sp2k_fundamental.py) constructs Hermitian
generators in the physical lead basis (all spin-up flavors, then all
spin-down flavors): products of the three Pauli matrices with real symmetric
channel matrices, and of the identity with imaginary antisymmetric channel
matrices, each with trace norm squared $1/2$. The reference applies
$\sum_A J_{\rm Sp}T^A_{\rm imp}\psi^\dagger T^A\psi$
directly, conserving bath particle number and all total symplectic Cartan
weights. On the seed and after the first step it compares all absolute energies
for each set of these quantum numbers. The largest reference has
$6\cdot 4^6=24576$ states, with at most 312 states in a block.

The tests also compare single-component Matsubara responses for `G_imp`,
`C_imp`, `T_imp` and the signed mixed pair `f0-T_imp`. For example, the
diagonal component of `C_imp` is $(P_1-P_2)/\sqrt{8}$, where $P_a$
projects onto the two impurity states in channel $a$. The electron and
exchange vertex are constructed independently from their physical
operators. At $k=1$ the levels and generator response reproduce the ordinary
spin-$1/2$ Kondo model. At ranks one through six the seed spectrum checks all
fusion branches in $\omega_1\otimes\omega_a$ and their physical degeneracies.

## Reproduction

Use a Release build with `SYM_MORE=ON`. The scientific CTests also require
`TEST_SCIENTIFIC=ON` and the [scientific Python environment](README.md#running-tests).
From the repository root:

```sh
cmake --build build --target instantiate nrg sp2k_impurity --parallel 2
ctest --test-dir build -R '^(scientific_sp2k_fundamental|scientific_sp6_fixed_point|sp2k_impurity)$' --output-on-failure --no-tests=error
python3 -B test/scientific/benchmark_sp2k_fundamental.py --build build --work-root build/fundamental-main
python3 -B test/scientific/benchmark_sp2k_fundamental.py --build build --work-root build/fundamental-cut8 --cutoff 8
python3 -B test/scientific/benchmark_sp2k_fundamental.py --build build --work-root build/fundamental-lambda3-cut8 --lambda 3 --cutoff 8
```

The script keeps `param`, `data`, logs, `td` and `annotated.dat` in
separate bath and impurity directories. It writes `entropy.tsv` and
`levels.tsv` for each rank. Use `--analyze` with the original arguments to
regenerate the tables without rerunning the solver.

The main runs kept up to 2000 impurity multiplets. Degeneracies at the
truncation energy raised the bath maxima to 2489 for Sp(4) and 2262 for
Sp(6). The Sp(6) bath uses `dsyevr` with `diagratio=0.05`: all eigenvalues
enter the shell entropy, while the solver computes only the eigenvectors
needed for truncation or requested by `diagratio`. Over the first ten
shells its entropies agree with full `dsyev` to within $2.1\times10^{-13}$.
On Apple Silicon with Accelerate, the impurity/bath runs took 2.7/12.3 min
for Sp(4) and 10.4/16.4 min for Sp(6); the largest solver-reported memory
use was 1660 MB for the Sp(6) impurity.

For Sp(8):

```sh
python3 -B test/scientific/benchmark_sp2k_fundamental.py --build build --work-root build/fundamental-pilot-sp8-E6 --rank 4 --cutoff 6
python3 -B test/scientific/benchmark_sp2k_fundamental.py --build build --work-root build/fundamental-pilot-sp8-E8 --rank 4 --cutoff 8
```

For Sp(10), where the impurity and bath runs at cutoff 8 each took about seven
minutes on Apple Silicon with Accelerate, with peak solver-reported memory of
2304 and 3594 MB, respectively:

```sh
python3 -B test/scientific/benchmark_sp2k_fundamental.py --build build --work-root build/fundamental-pilot-sp10-E6 --rank 5 --cutoff 6
python3 -B test/scientific/benchmark_sp2k_fundamental.py --build build --work-root build/fundamental-pilot-sp10-E8 --rank 5 --cutoff 8
```

For the comparison with spin 1/2, after all the runs above:

```sh
python3 -B test/scientific/benchmark_sp2k_fundamental.py --build build --work-root build/fundamental-cut8 --rank 2 3 --cutoff 8 --spin-control
for E in 6 8; do
  python3 -B test/scientific/benchmark_sp2k_fundamental.py --build build --work-root "build/fundamental-pilot-sp8-E$E" --rank 4 --cutoff "$E" --spin-control
  python3 -B test/scientific/benchmark_sp2k_fundamental.py --build build --work-root "build/fundamental-pilot-sp10-E$E" --rank 5 --cutoff "$E" --spin-control
done
```

`--spin-control` reads the completed fundamental and bath runs, performs the
spin-1/2 runs in `spin-half/`, and writes the gaps of each multiplet to
`spin-comparison.tsv` for each
rank. Add `--analyze` to regenerate the comparison from the saved runs.
