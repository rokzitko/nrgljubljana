# Scientific Validation

This opt-in suite includes comparisons of untruncated, finite-chain
single-impurity Anderson model (SIAM) calculations with a separately
constructed exact-diagonalization (ED) reference. The saved-output regression
comparisons are described in [`test/README.md`](../README.md).

The [truncated-chain tests](#truncated-chain-spectra-and-thermodynamics)
independently calculate spectra and thermodynamics after successive
multiplet cutoffs. They also check the low-temperature entropy of a doublet
and the sign convention for two-channel charge correlators.

The [AutoSym model regressions](AUTOSYM.md) run both initialization and
the solver against occupation-space ED for 18 local models, including
correlated hopping, a two-channel Hund impurity and two Andreev qubits.
The [longer Wilson chains](AUTOSYM.md#longer-wilson-chains) check a finite
interacting chain, symmetry equivalence after truncation, FDM shell weights
and resonant-level convergence against the exact chain and continuum.
The `nrginit-cpp` cases need neither AutoSym nor Mathematica at test time.

The separate [asymmetric finite-star qualification](STAR.md) exercises scalar
chain frontends, a nontrivial seed, and a nonflat noninteracting Green function.
It does not change the flat-SIAM fixtures, provenance, or reference assumptions
documented below.

[`scientific_sp2k_bands`](validate_sp2k_bands.py) tests symmetric power-law
and tabulated baths, including divergent DOS, hard gaps, Wilson-chain
spectral weights and a two-site Kondo comparison with exact diagonalization.
The [two-channel pseudogap benchmark](../../docs/docs/sp2k-pseudogap.md)
compares the stable and critical flows with published NRG thermodynamics.

The separate [QSTZ dynamical-spin regression](QSTZ_SPIN.md) checks an exact,
untruncated three-channel spin response against an independent free-fermion
Wick sum, including the zero Matsubara frequency. Its prepared input needs
`SYM_ALL`, but no Mathematica at test time.

[`scientific_sp2k_fundamental`](validate_sp2k_fundamental.py) checks the
symplectic Kondo initializer against physical lead fermions and explicit
impurity generators. The [Sp(4) and Sp(6) benchmark](SP2K_FUNDAMENTAL.md)
compares bath-subtracted entropies, both chain parities and physical
degeneracies with the unperturbed fixed points of Lotem et al.
[`scientific_sp6_fixed_point`](validate_sp6_fixed_point.py) runs 32 bath
sites at $\Lambda=4$ and `keepenergy=8`. On bath lengths 25–32 it checks
for one Sp(6) singlet ground multiplet with degeneracy 3 on odd lengths
and 2 on even lengths. Its parity-averaged, bath-subtracted entropy must
agree with $\ln[(1+\sqrt{5})/2]$ to $5\times10^{-4}$ in units of $k_B$;
the measured cutoff bias is $-2.63\times10^{-4}$.

[`scientific_sp2k_anderson_hund`](validate_sp2k_anderson_hund.py) checks
the two-orbital atomic and resonant-level limits, charge- and spin-resolved
levels, the Hund moment, charge variance, and electron and orbital responses
against physical Fock-space calculations. It also reproduces the one-orbital
Anderson reference and the free seed energies and degeneracies for three to six orbitals.

[`scientific_sp2k_impurity`](validate_sp2k_impurity.py) uses the
[reduced model examples](../../docs/docs/sp2k-impurities.md) with `SYM_MORE`.
It checks absolute energies and Matsubara responses for a Hund pair,
a complex three-spin cluster and a symmetric Anderson impurity against
uncoupled spin and Fock-space diagonalization in both spin symmetries.
The Sp(4) fundamental example is checked in a Nambu Fock basis using the
generator completeness relation. Other checks cover two independent
adjoint embeddings, a spin octupole, a spinless odd operator, complex
hybridization, ordered tensor products, the Casimir formula and malformed input.

[`scientific_sp2k_boundary`](validate_sp2k_boundary.py) compares independent
Fock-space channel anisotropy and composite-pairing weights on the five-channel
seed and on one and two sites with two channels. It also checks all five
boundary probes, the mixed quadrupole response and scaling with degenerate
projectors. It needs `SYM_MORE` and `h5dump` in `PATH`. With h5py installed
it checks the analysis of `raw.h5` against the energy-resolved two-site
weights and the full trace. The separate [five-channel benchmark](SP2K_BOUNDARY.md)
requires h5py and measures dimensions, mixing and crossover scales with
cutoff and mesh controls and explicitly perturbed axial runs.

[`scientific_sp2k_groups`](validate_sp2k_groups.py) checks the five-channel
partitions `5`, `4 1`, `3 2`, `3 1 1` and `2 2 1` against Fock ED on the
full seed and in selected two-site charge sectors. The `3 2` seed also
tests both per-channel scattering normalizations. Smaller systems check
restoration of symmetry, a spectator bath, and real and complex scalar,
spin and group-resolved electron responses. The axial tests also compare
fixed-projection spectra and longitudinal and spin-up responses against
Fock ED with unequal exchanges, single-ion anisotropy and a local field.
The [three-plus-two benchmark](SP2K_GROUPS.md) requires h5py and measures
the crossover on both sides of equal exchange. Its
[axial control](SP2K_GROUPS.md#fixed-spin-projection-control) compares
retained levels, thermodynamics, scattering amplitudes and computational cost.
At equal exchange the [single-ion benchmark](SP2K_SINGLE_ION.md) measures
the odd-shell triplet splitting and impurity entropy for both signs of $D$.

[`scientific_sp2k_rotations`](validate_sp2k_rotations.py) checks `SP2K` and
the three $\pi$ rotations against Fock-space spectra, spin means and
Matsubara correlators, and compares a truncated five-channel axial flow
in the unrestricted, rotation and fixed-projection bases.

The [`scientific_spin1_kondo`](validate_spin1_kondo.py) test requires `SYM_MORE`.
It compares `SP2KSU2` and `SP2KSZ` with independently constructed Fock-space
Hamiltonians for $S=1$ through six channels and all 15 overscreened combinations
$0<2S<k\le 6$. It checks absolute spectra and thermodynamics of full short chains
through three channels. At $k=4,5,6$ it checks the full seed, the two-site state
count and all spin projections with one electron per channel across the two sites
(at $k=6$ the first channel is empty). The native `instantiate` tool prepares the
inputs. Other checks cover complex data, checkpoint replay, the free-spin limits
$S_{\rm imp}=\ln(2S+1)$ and $T\chi_{\rm imp}=S(S+1)/3$, and twelve-site flows
with matched truncation. The twelve-site flows use $\Lambda=4$ to limit the
amplification of roundoff by shell rescaling. They compare thermodynamics and
levels within each spin projection and bath irrep at $(k,S)=(3,1),(5,1),(6,3/2)$.
Separate [residual entropy](SP2K_ENTROPY.md) and [single-electron scattering](SP2K_SCATTERING.md)
benchmarks compare all 15 overscreened cases with boundary CFT, varying the
cutoff and discretization. The scattering runs also test the [leading correction
to scaling](SP2K_SCALING.md) and compare the retained spectra of complementary
spins one Wilson site apart. With `--higher-cutoff` the driver also
[compares scattering normalizations](SP2K_NORMALIZATION.md) against free
and unitary reference chains. The [fully screened control](SP2K_SCREENED.md)
compares the one-channel Kondo model with an untruncated resonant level
at matched shell temperatures. Each report includes reproduction commands.

#### Exchange constants in the SP2K reports

The reports and the reference values quote the exchange constant $J_0$ of the
Hamiltonian of the **discretized** band. For the Yoshida discretization
`instantiate` multiplies the physical exchange $J$ in `param` by the correction
$A_\Lambda=\frac{1}{2}\frac{\Lambda+1}{\Lambda-1}\ln\Lambda$ (1.155 for $\Lambda=4$, 1.207 for
$\Lambda=5$, 1.297 for $\Lambda=7$, 1.337 for $\Lambda=8$). The benchmark programs therefore write
$J=J_0/A_\Lambda$ to `param`. Runs with the same $J_0$ and different $\Lambda$ belong to different
physical couplings, so compare only universal quantities, such as residual
entropies and scattering amplitudes, between them.

## Running Tests

The suite requires Python >=3.10 and NumPy >=1.26,<3, in addition to the normal
[source-build dependencies](../../README.md#advanced-compilation-from-source).
`TEST_SCIENTIFIC` defaults to `OFF`; enabling it requires `Build_Tests=ON` and a
top-level build. Leaving it off adds no scientific-test Python or NumPy
dependency to the default build.

The `scientific_matrix_adaptive` test also requires `h5dump` in `PATH`
to verify ordinary and sensitivity weights. It runs with `SYM_ALL` and uses
the [spinless matrix baths](../../discretization/SL/README.md).
The native scalar adaptive tests use `h5dump` to check seed and shell energy
slopes, spectrum weights, and reader compatibility. They cover an interior
twist, both mesh edges, and symbolic QS template instantiation.

From the repository root, create an environment outside the checkout, install
the requirements, and configure the existing `build` tree with that exact
interpreter:

```sh
python3 -m venv "$HOME/nrg-scientific-venv"
"$HOME/nrg-scientific-venv/bin/python" -m pip install \
  -r test/scientific/requirements.txt
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/nrgljubljana" \
  -DBuild_Tests=ON -DTEST_SCIENTIFIC=ON \
  -DPython3_EXECUTABLE="$HOME/nrg-scientific-venv/bin/python"
cmake --build build --target nrg nrginit++ nrgchain instantiate mixchain adapt broaden binavg mats bw specmoments nrg-selfenergy --parallel
ctest --test-dir build -L '^scientific$' --output-on-failure --no-tests=error
```

CMake checks NumPy using `Python3_EXECUTABLE`, and CTest uses the same
interpreter. Installing NumPy into a different Python environment will not
satisfy that check. CTest runs the build-tree `nrg` target and prefers the
build-tree library; installation is not required. For a multi-config generator,
select the same configuration with `cmake --build build --config Release` and
`ctest --test-dir build -C Release`, retaining the other options above.

The flat-SIAM suite registers a Python unit-test entry and 12 prepared-data
NRG comparisons under the `scientific` label. The solver comparisons use
three committed fixtures at two temperatures
(`T=0.05`, `0.2`) times two execution modes (`rescaled`, `absolute`). Their exact
names are:

```text
scientific_unit
scientific_siam_qsz_T005_rescaled
scientific_siam_qsz_T005_absolute
scientific_siam_qsz_T02_rescaled
scientific_siam_qsz_T02_absolute
scientific_siam_qs_T005_rescaled
scientific_siam_qs_T005_absolute
scientific_siam_qs_T02_rescaled
scientific_siam_qs_T02_absolute
scientific_siam_u0_qsz_T005_rescaled
scientific_siam_u0_qsz_T005_absolute
scientific_siam_u0_qsz_T02_rescaled
scientific_siam_u0_qsz_T02_absolute
```

With `SYM_ALL`, the `nrginit_cpp_scientific_prepare_*` tests regenerate
the three inputs with `nrginit++` on each enabled chain backend. Each
generated seed runs all four independent ED comparisons. The
[Mathematica fixture preparation](#fixture-preparation) tests exercise the
legacy initializer when enabled. All tests of this suite that start a Wolfram
kernel have the label `mathematica`; exclude it to run on a system without a
license. To run only the prepared-data checks, exclude the `chain-generation`
label.

```sh
ctest --test-dir build -L '^scientific$' -LE '^chain-generation$' \
  --output-on-failure --no-tests=error
```

A focused run, or a direct invocation with an explicit work root, is:

```sh
ctest --test-dir build \
  -R '^scientific_siam_qsz_T005_rescaled$' --output-on-failure --no-tests=error
"$HOME/nrg-scientific-venv/bin/python" -B test/scientific/validate_siam.py \
  --fixture test/scientific/fixtures/siam_qsz \
  --nrg build/c++/nrg --temperature 0.05 --mode rescaled \
  --work-root build/scientific-validation
```

The direct commands here use the single-config executable path; adjust it for
multi-config builds. CTest also fixes numerical-library thread counts to one
and uses `LC_ALL=C`. The adapter applies these settings to each NRG subprocess.

## Truncated-chain spectra and thermodynamics

With `TEST_SCIENTIFIC=ON`, build `nrg` and run:

```sh
cmake --build build --target nrg --parallel 2
ctest --test-dir build -R '^scientific_lehmann_' --output-on-failure --no-tests=error
```

[`validate_lehmann.py`](validate_lehmann.py) copies only `param` and `data`
into a fresh run directory and requires `DONE`. These tests use NumPy and
the prepared inputs in the source tree. They need no saved spectra, Git
history, SciPy or Mathematica.

| Suffix of `scientific_lehmann_` | Comparison |
| --- | --- |
| `gt_ls` | `test55_gt_ls`: FT, DM-NRG, CFS and FDM spectra, including the separate signed greater and lesser parts of CFS and FDM. |
| `mats` | `test65_algorithms_mats`: FT, DM-NRG and FDM on the real axis and at 30 Matsubara frequencies, including the bosonic static limit. |
| `average` | The same chain at $T=0.4$ with `NN2avg`, `goodE=1.2` and `fdm_cutoff=0.01`. The cutoff removes one populated shell from thermodynamics. All shells still contribute to FDM spectra. |
| `complex` | With `SYM_MORE`, the `test225_project_SPSU2_trivial` seed with pairing $\Delta_1=0.1i$ on the first added site and $\Delta_n=0.1$ elsewhere. Checks both components of DM-NRG spectra on both axes with `NN1` and `keep=20`. |
| `parity` | `test213_project_evenQ`: enumerate the 2048 states of even total charge, including the environment of every discarded state. Check `tdfdm`, `customfdm`, transport, static charge response, and spectra including electron addition and removal. |
| `parity_cold` | With `SYM_MORE`, `test226_project_SPSU2_even` at $T=10^{-5}$ and `betabar=125`. The selected ground state is over $1200T$ above the unrestricted minimum. Check CFS and FDM spectra, the projected trace, and the energy zero in `td`. |
| `parity_charge` | At high temperature, verify sector counts in `tdfdm` and `td_truncation.dat`. The static FDM correlator of total charge gives $\langle Q^2\rangle=3$ for six spinful orbitals at fixed even parity, including the charge variance of the last environment orbital. |
| `parity_long` | Extend the same seed to `Nmax=540` with analytic hoppings and `keep=3`. Check the high-temperature entropy $1083\ln 2$, occupation and density traces when environment counts exceed the double-precision range and some shell weights round to zero. |
| `doublet` | `legacy_qs_nrg1` at $T=10^{-99}$: $S=\ln 2$, $C=0$ and $F=E$ to output precision. |
| `charge_qs`, `charge_spsu2` | Channel exchange, oddness of the charge commutator and linearity of the six CFS spectra of `Q1`, `Q2` and `Qdiff` in `legacy_globalop_Q1Q2-*`. The seed and added sites must use `Qdiff = Q2 - Q1`. `charge_spsu2` requires `SYM_MORE`. |

For the first six cases, [`lehmann.py`](lehmann.py) constructs the Anderson
Hamiltonian with impurity term $\delta n_d+(U/2)(n_d-1)^2$, hybridization
$V=\sqrt{2\Gamma/\pi}$ and analytic flat-band Wilson hoppings at $D=z=1$.
It diagonalizes in sectors of fixed $2S_z$. Each spin multiplet contributes
exactly one state at $2S_z=0$ or $1$ to the cutoff count. The first three
cases use a five-site bath with `keep=100` and retain the full final shell.
For `tdfdm` the reference enumerates all 4096 states of the discarded basis,
including environment copies, before applying the thermal cutoff.

The reference traces out the last site in the occupation basis and evaluates
the impurity electron, density and longitudinal spin responses. FT and DM-NRG
interpolate between shell scales at the transition energy for Matsubara
sums and at the logarithmic bin center for real-frequency broadening.
The comparison tests the specified NRG approximations. It does not measure
their error relative to an untruncated chain or the continuum.
[`test_lehmann.py`](test_lehmann.py) checks the untruncated limit against
[`ed_siam.py`](ed_siam.py), integrated addition and removal weights, static
bosonic terms, logarithmic binning and the partition of unity of the shell windows.

Every predicted table must match in shape and have finite entries. Frequency
and temperature grids use relative tolerance `1e-8` with exact zeros.
Dependent columns must satisfy both the [strict regression limits](../README.md#built-in-tolerance-policies)
and `abs(actual - expected) <= 1e-10 + 1e-7 * abs(expected)`, separately
for real and imaginary parts. The doublet and channel checks use limiting
values and identities between observables.

## Discrete self-energy

The [pole tests](../../docs/docs/discrete-ifg.md) check extraction on a given
set of bins. To assess physical accuracy, compare with [CT-HYB on the
Matsubara axis](#eight-twist-siam-and-ct-hyb), the [low-temperature
fixed-point spectrum](#low-temperature-fermi-liquid-coefficient) or
[exact finite-chain dynamics](#square-root-fdm-studies). See the
[recommendations by observable](../../docs/docs/siam-self-energy.md#recommendations-by-observable).

`scientific_ifg` (`TEST_CHAIN_RKPW=ON`) generates the four ordered SIAM
correlators and Hartree term from the supplied QS template. It checks every
saved bin, greater plus lesser spectra, direct solver Matsubara data, the
unbroadened rational identity and causality failures. The 256-state reference
uses the finite-star weight from `instantiate.log` and the chain in `data`.
With truncation it compares shell-local FDM and exact dynamics of the same
projected Hamiltonian. The occupation, double occupancy and Hartree term
in `customfdm` must agree directly with the complete projected Lehmann sum.

The default `fdm_identity` test uses an isolated Anderson atom with
zero-energy bath sites. Successive shells discard the doubly occupied
and empty impurity states. At each `fdmexpvn` it checks $\langle I\rangle=1$,
the exact atomic occupations and the global charges, including the
contribution of the maximally mixed environment.

```sh
cmake --build build --target nrg nrginit++ adapt instantiate nrg-selfenergy workflow_self_energy workflow_matrix --parallel 2
ctest --test-dir build -R '^(fdm_identity|scientific_ifg|solver_workflow_(self_energy(_cli)?|matrix))$' --no-tests=error --output-on-failure
```

For an optional comparison of all processing orders, run:

```sh
python3 -B test/scientific/benchmark_ifg.py build --points 48 --jobs 3
```

The sweep creates `ifg-orders-*` directories under the build tree.
`summary.jsonl` includes inapplicable and rejected cases;
inspect the reasons before comparing results. `points` is the number of
logarithmic samples per sign. The script retains inputs, solver outputs,
per-twist `reference.json`, postprocessing logs, pole files and sampled
self-energies. `mats_rms` compares the trapezoidal spectral integral with
mean direct per-twist IFG on 16 Matsubara frequencies, including finite
mesh and broadening errors. `identity_error` tests the raw pole expansion
against its own estimator on exactly the same bins. For the two short
chains `ed_rms` uses the mean untruncated ED self-energy as reference.
`projected_rms` uses full-excitation IFG on the projected Hamiltonian.
The corresponding `*_pole_rms` errors bypass broadening and quadrature.
IFG repeats on a doubled grid for these chains and the asymmetric
square-root FDM case. Timing and peak RSS refer to the postprocessor
on Unix. The CLI test also checks HDF5 input layout when h5py is available.

For the [real-frequency line shape](../../docs/docs/discrete-ifg.md#real-frequency-line-shape),
set `orders` to the `ifg-orders-*` directory printed by the sweep. The
following comparison requires SciPy. It uses the two short-chain cases
from the sweep, including the unbroadened `poles.dat` files.

```sh
python3 -B test/scientific/ifg_lineshape.py "$orders" > "$orders/finite-chain.dat"
```

Use the same `--points` value as in the sweep to locate the pole files.
The [table](../../docs/docs/data/siam/finite-chain.dat) compares the damping
with the mean of the two untruncated ED Dyson spectra at Gaussian widths
$\eta=T,2T,4T$. `relative_error` and `coarse_error` are integrated absolute
errors divided by the integrated reference on the same interval. The
last column gives the minimum signed damping on the fine mesh.

For the [semicircular SIAM comparison](https://arxiv.org/html/2605.04974v2),
use SciPy in addition to the test dependencies. Download
`Figs1-2_SIAM-low-energy.zip` from [Zenodo](https://zenodo.org/records/22829586).
The script checks its checksum. Run with `--keep` and no values for the
published-data analysis alone, or omit `--published` for local runs only.

```sh
python3 -B test/scientific/ifg_low_energy.py build --published Figs1-2_SIAM-low-energy.zip --keep 160 400 800 --jobs 3
```

`ifg-semicircle-*/summary.json` records the fitting windows, regularization
scales, individual twists, fits omitting one twist at a time, pooled
results and rejected spectra. It checks the pooling correction on the
Matsubara grid against the mixed-correlator covariance. The local
calculation uses $D=1$, $U=2$, $\epsilon_d=-1$, $\Gamma(\omega)=\sqrt{1-\omega^2}/2$,
$\Lambda=1.7$, four twists, `Nmax=48` and $T=2\times10^{-5}$.
See the [semicircular SIAM results](../../docs/docs/discrete-ifg.md#semicircular-siam)
for the sensitivity to truncation, pooling and the fit interval.

For a scalar Jamova snapshot with both mixed correlators, use
`--fixed-bath /path/to/snapshot --nz 2 --temperature 0.01 --alpha 0.3`
with `benchmark_ifg.py`, matching `param.loop`. This mode uses the USED
mesh, `SigmaHd`, the peak-frequency kernel and `broaden_gamma=0.2`.
It writes results separately from the retained calculation.

### Eight-twist SIAM and CT-HYB

The [finite-temperature comparison](../../docs/docs/siam-self-energy.md)
uses direct FDM Matsubara data at $T=10^{-3}D$ for the primary FG and IFG
test. The broadening sweep uses the same saved bins for each processing
order. Use a fresh `work` path and a build with QS symmetry, the RKPW
backend and the targets listed above. The scripts use
Python 3.10 or later with NumPy; plotting also needs Matplotlib >=3.7. For
Monte Carlo, use a separate environment with `triqs=4.0.2`,
`triqs_cthyb=4.0.1`, `triqs_ctseg=4.0.1` and NumPy (tested with Python
3.12). Only the `ifg_cthyb.py` commands require this environment.
For example, with Conda:

```sh
conda create -p "$PWD/build/qmc" -c conda-forge python=3.12 numpy \
  triqs=4.0.2 triqs_cthyb=4.0.1 triqs_ctseg=4.0.1
qmc="$PWD/build/qmc/bin/python"
```

Run from the repository root. Set `jobs` to the number of independent
processes or numerical workers the host can support. Keep the two
cutoff checks next to `work` with the indicated suffixes. The full
calculation includes 48 NRG runs, 416 Monte Carlo replicas and a
separate 48-replica check. The Monte Carlo runs alone took about
4.1 hours summed over serial workers on the arm64 macOS host.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
work=build/siam8
jobs=4
python3 -B test/scientific/ifg_siam.py build "$work" --jobs "$jobs"
python3 -B test/scientific/ifg_siam.py build "$work-e8" --jobs "$jobs" --cutoff 8
python3 -B test/scientific/ifg_siam.py build "$work-e12" --jobs "$jobs" --cutoff 12
python3 -B test/scientific/ifg_axes.py "$work" --raw --cli build/tools/nrg-selfenergy \
  --jobs "$jobs" --alpha 0.1 0.2 0.3
python3 -B test/scientific/ifg_axes.py "$work" --alpha 0.1 0.2 --ratio 0.25
python3 -B test/scientific/ifg_axes.py "$work" --alpha 0.1 0.2 0.3 --points 4096
python3 -B test/scientific/ifg_axes.py "$work" --alpha 0.2 --span 12
python3 -B test/scientific/check_ifg_siam.py "$work" --cli build/tools/nrg-selfenergy
"$qmc" -B test/scientific/ifg_cthyb.py "$work" segment --jobs "$jobs"
"$qmc" -B test/scientific/ifg_cthyb.py "$work" matrix --jobs "$jobs" \
  --replicas 16 --cycles 250000 --chain-replicas 8 --chain-cycles 200000
"$qmc" -B test/scientific/ifg_cthyb.py "$work" segment --jobs "$jobs" --baths 0 \
  --first 48 --replicas 96 --warmup 60000 --segment-grid 16385
"$qmc" -B test/scientific/ifg_cthyb.py "$work" segment --jobs "$jobs" --baths 1 2 3 4 5 6 7 8 \
  --first 12 --chain-replicas 24 --warmup 60000 --segment-grid 16385
"$qmc" -B test/scientific/ifg_cthyb.py "$work" matrix --jobs "$jobs" --baths 0 \
  --first 16 --replicas 64 --cycles 250000 --warmup 60000
check="$work/check-z7"
mkdir -p "$check/standard/7"
cp "$work/standard/7/data" "$work/standard/7/instantiate.log" "$check/standard/7/"
"$qmc" -B test/scientific/ifg_cthyb.py "$check" segment --jobs "$jobs" --baths 7 \
  --first 24 --chain-replicas 72 --warmup 60000 --segment-grid 16385
python3 -B test/scientific/ifg_compare.py "$work" "$work/results" --check-z7
python3 -B test/scientific/plot_ifg_siam.py "$work" "$work/results" "$work/figures"
```

`standard/` and `sqrt/` retain every solver input, log, `customfdm`,
four untrimmed spectra and four direct Matsubara files. The cutoff
calculations use the same eight baths. `poles/` stores raw CLI probes, pole expansions
and rejections. `axes/` stores direct observables and the independent
real-frequency quadrature. Its filenames give contraction, mesh size,
log-Gaussian width, crossover frequency in units of temperature and
half-width of the frequency interval. `check_ifg_siam.py` checks the
finite-Hamiltonian sums, bath, normalization, covariance, mesh refinement,
analytic estimates and the missing term of `ifg-im`. Passing `--cli`
also runs the slower Steffen KK comparison.

Each `qmc/SOLVER/BATH/NNN.npz` holds one serial TRIQS replica. Bath 0 is
the continuum, 1 through 8 are the individual `data` files. Keep these
archives: `config` records the seed and settings; `delta`, `g_tau` and
`g_iw` retain the input and spin-resolved output. The segment runs also
store `f_tau` and `f_iw`. The replica limits are exclusive. The second
batch starts at `--first` with new seeds and longer equilibration.
The separate `check-z7/` sample uses indices 24–71. To reproduce only the
main comparison, omit that sample and `--check-z7`. It never contributes
to the mean over the eight chains.

`ifg_compare.py` requires all 416 main replicas, checks the bath and
seed identifiers, and writes `reference.json` (jackknife errors and
independent splits), `truncation.json` (each cutoff, twist and mean),
`MODE-matched.json`, `MODE-mean.json` and `MODE.json`. Complex numbers are `[real,imag]`;
the two components of a complex error are separate standard errors.
`raw` denotes direct Matsubara estimates; keys with a mesh size denote
estimates after broadening. `sigma_rms` and `g_rms` refer to the first
eight positive frequencies, with the continuum segment data as reference
except in the matched and chain-mean results. `fg_rms` uses the ratio of
the segment measurements of $F$ and $G$ as reference. `sigma_change_se` and `g_change_se`
give the paired errors of the differences from unbroadened conventional
per-twist FG. For discrete results, `sigma_order_se` and `g_order_se`
compare with broadening first at the same width and twist treatment.
In `cutoff.dat`, `sigma_cutoff_se` and `g_cutoff_se` refer to the
RMS difference from cutoff 10 at fixed estimator and contraction.
The four `.dat` tables in `results/` and PNGs in `figures/` reproduce
the eight-twist results in `docs/docs/data/siam/` and `docs/docs/images/siam/`.

### Low-temperature Fermi-liquid coefficient

The [low-temperature benchmark](../../docs/docs/siam-fermi-liquid.md)
compares the frequency and thermal slopes of the scattering rate with
an estimate from the excitation energies. It uses the same model, QS
build, numerical libraries and TRIQS environment
as the [eight-twist comparison](#eight-twist-siam-and-ct-hyb). Install
SciPy in the analysis environment as well. The two sets of raw inputs
are independent. Use a fresh `fl` directory; analysis scripts also
require new output directories. Run from the repository root.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
fl=build/siam-fl
jobs=4
python3 -B test/scientific/check_ifg_fl.py
for t in 1 3 10 30 100 250; do
  python3 -B test/scientific/ifg_siam.py build "$fl/t$t" --jobs "$jobs" \
    --temperature "${t}e-6" --bins 1200 --flow 48 --mats 3
done
python3 -B test/scientific/ifg_siam.py build "$fl/e12/t1" --jobs "$jobs" \
  --temperature 1e-6 --bins 1200 --flow 48 --mats 3 --cutoff 12
python3 -B test/scientific/ifg_siam.py build "$fl/e12/t3" --jobs "$jobs" \
  --temperature 3e-6 --bins 1200 --flow 48 --mats 3 --cutoff 12 --contraction sqrt
python3 -B test/scientific/ifg_siam.py build "$fl/long/t1" --jobs "$jobs" \
  --temperature 1e-6 --bins 1200 --flow 48 --mats 3 --contraction sqrt --twists 4 8 --ratio 1e-4
python3 -B test/scientific/ifg_siam.py build "$fl/fine/t1" --jobs "$jobs" \
  --temperature 1e-6 --bins 2400 --flow 48 --mats 3 --contraction sqrt --twists 4 8
python3 -B test/scientific/ifg_siam.py build "$fl/matched/b30000" --jobs "$jobs" \
  --temperature 3.3333333333333335e-5 --bins 1200 --flow 48 --mats 3
python3 -B test/scientific/ifg_fl.py "$fl" "$fl/results" --thermal 3 10 30 \
  --longer "$fl/long" --finer "$fl/fine" --cli build/tools/nrg-selfenergy
python3 -B test/scientific/ifg_fl.py "$fl/e12" "$fl/results/e12" \
  --temperatures 1 --cutoff 12 --thermal 3
python3 -B test/scientific/ifg_fl.py "$fl/matched" "$fl/results/matched" --beta 30000
python3 -B test/scientific/plot_ifg_fl.py "$fl/results" "$fl/figures"
```

The first six temperatures require 96 runs, the cutoff and resolution
checks another 28, and the matched point at $\beta=30000$ another 16.
These 140 calculations took about 2.6 hours summed over serial workers,
using up to about 0.8 GB per worker at cutoff 12 on arm64 macOS.
`--ratio` implements the initializer's
`Tmin_ratio` convention. `--flow` stores the lowest multiplets on each
shell for the independent fixed-point calculation. The direct FDM
files supply three positive Matsubara points. `--cli` checks the
Gaussian convolution of each discrete estimator against its explicit
pole expansion for the last twist. `--thermal` selects the higher
temperatures for the difference from $T=10^{-6}$ at fixed Gaussian
width. `extrapolated.dat` also gives the frequency slopes after
extrapolating each temperature pair linearly in $T^2$ to zero.
The cutoff-12 table includes only the square-root contraction
at the higher temperature. To reproduce the figures without running
either solver, use `docs/docs/data/siam-fl` as the first argument of
`plot_ifg_fl.py`.

To compare [estimates of the quasiparticle weight](../../docs/docs/siam-fermi-liquid.md#quasiparticle-weight)
from one and three direct Matsubara points, use the public flat-band
tables or substitute `"$fl/results"` for `docs/docs/data/siam-fl`.
The first command needs no solver run. To reproduce the combined
[table](../../docs/docs/data/siam-fl/quasiparticles.dat), set `semi` to
the directory printed by `ifg_low_energy.py` for `--keep 160 400 800`.

```sh
python3 -B test/scientific/ifg_qp.py docs/docs/data/siam-fl
python3 -B test/scientific/ifg_qp.py docs/docs/data/siam-fl --semicircle "$semi" > "$semi/quasiparticles.dat"
```

`per-z` averages the self-energies before computing $Z$. `averaged`
uses the estimator on the mean correlators. `negative_twists` counts
negative $D_0$ before either average. The script retains these cases
to test the sign even when the fitted slope looks reasonable.

For continuum CT-HYB use the segment solver in the environment above.
The arguments of `sample_fl` are inverse temperature, first index,
exclusive upper index, measurement cycles, warm-up cycles, time
histogram size and updates per cycle, in that order.

```sh
qmc="$PWD/build/qmc/bin/python"
sample_fl() {
  "$qmc" -B test/scientific/ifg_cthyb.py "$fl/b$1" segment --jobs "$jobs" \
    --beta "$1" --baths 0 --first "$2" --replicas "$3" --cycles "$4" \
    --warmup "$5" --segment-grid "$6" --length-cycle "$7" --scale 32
}
sample_fl 4000  0  8 200000 30000  16385 24
sample_fl 4000  8 16 100000 30000  32769 96
sample_fl 10000 0  8  80000 30000  32769 24
sample_fl 10000 8 16  40000 30000  65537 96
sample_fl 30000 0  4  20000 25000  65537 24
sample_fl 30000 4 12  10000 25000 131073 96
```

The 44 runs took about 3.1 hours summed over serial workers. The
following single-stream checks stay outside the ensembles. The
first two commands use identical random numbers in different energy
units. The last two test equilibration at $\beta=10^5$.

```sh
"$qmc" -B test/scientific/ifg_cthyb.py "$fl/timing/b4000" segment --beta 4000 \
  --single 0 900 25000 --warmup 15000 --segment-grid 16385 --length-cycle 24
"$qmc" -B test/scientific/ifg_cthyb.py "$fl/timing/s32/b4000" segment --beta 4000 \
  --single 0 900 25000 --warmup 15000 --segment-grid 16385 --length-cycle 24 --scale 32
"$qmc" -B test/scientific/ifg_cthyb.py "$fl/timing/s32/b100000" segment --beta 100000 \
  --single 0 900 300 --warmup 12000 --segment-grid 65537 --length-cycle 24 --scale 32
"$qmc" -B test/scientific/ifg_cthyb.py "$fl/timing/extended/b100000" segment --beta 100000 \
  --single 0 900 2000 --warmup 80000 --segment-grid 65537 --length-cycle 24 --scale 32
```

Reduce the ensembles with the analysis interpreter. Omit `--pilots`
if skipping the four single-stream checks.

```sh
python3 -B test/scientific/ifg_fl_ct.py "$fl" "$fl/ct" --pilots \
  --ensemble 4000 0 8 --ensemble 4000 8 8 --ensemble 10000 0 8 \
  --ensemble 10000 8 8 --ensemble 30000 0 4 --ensemble 30000 4 8
```

Each `--ensemble` takes the inverse temperature, first index and
**count**. The odd index uses double the number of bath intervals.
TRIQS 4.0.2's default generator initializes with `seed | 1`. The
low-temperature nominal seeds $20000000+1000\beta+j$ thus give one
stream for each adjacent even/odd grid pair. `ifg_fl_ct.py` checks
this pairing, omits both runs together and keeps the two cycle lengths
separate. `cthyb.dat` gives the central estimate, standard error and
estimated jackknife bias for each quantity, including the paired grid
difference. The bias is not subtracted. `samples.dat` preserves the
first three spin-averaged frequencies and local observables of each
run. `replicas.json` retains the full configurations, Matsubara data
and effective seeds. `--pilots` compares the measured arrays in the two
energy units and writes `pilots.dat`. The `.dat` tables under `results/`
and `ct/`, together with `quasiparticles.dat`, reproduce the files in
`docs/docs/data/siam-fl/`.

### Square-root FDM studies

The [four studies](../../docs/docs/fdm-sqrt.md) compare conventional
and square-root FDM on identical Wilson chains with `discard_immediately=0`
and `discard_trim=0` for both.

> **Warning:** The experimental `fdm_sqrt=true` contraction can produce
> [spurious peaks](../../docs/docs/fdm-sqrt.md#a-positive-peak-inside-an-empty-interval)
> even when the self-energy is causal and the zeroth moments are correct.

To check the published tables and regenerate the figure without a solver,
use Python 3.10 or later with NumPy, SciPy and Matplotlib:

```sh
python3 -B test/scientific/check_fdm.py docs/docs/data/fdm --figure build/fdm-figures
```

#### Finite-chain references

For fresh runs, enable `SYM_MORE` for SPSU2 and install h5py in the
analysis environment. Use new paths under the build tree. Run from
the repository root with one BLAS thread per worker. The 315 pairs
include 80 short chains, 216 longer chains and 19 controls. Allow
about half an hour of serial computation and 0.25 GB per solver
process on arm64 macOS. The `resonance` control needs the `power` results.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/nrgljubljana/" -DSYM_MORE=ON
cmake --build build --parallel 2 --target nrg adapt instantiate nrginit++ nrg-selfenergy
raw=build/fdm-runs
out=build/fdm-results
jobs=3
python3 -B test/scientific/fdm_runs.py build "$raw" short flat hard power bcs control resonance --jobs "$jobs"
python3 -B test/scientific/fdm_benchmark.py "$raw" "$out" short flat hard power bcs control resonance
python3 -B test/scientific/fdm_poles.py "$raw" "$out" build/tools/nrg-selfenergy
```

`fdm_runs.py` enumerates the cases. For the QS template, `adapt --integral`
and `instantiate` supply the actual finite-star hybridization and
hoppings. The hard gap uses `boundary=0.1`, `mMAX=10` and the complete
22-site bath. For the superconductor `nrginit++` generates an SPSU2
flat band with $\Gamma=0.08$ and onsite pairing 0.1 on each bath site.
The parameters `nmax` and `keep` in the tables denote the last bath
index and requested multiplet cutoff. Degenerate levels may increase
the number retained. The short chains use 150 bins per decade and
`emin=1e-7`; the longer ones use 1,200 and `emin=1e-11` except for
the doubled-resolution controls. `data` is identical between paired
runs; the reference reads the actual finite chain.

`fdm_poles.py` measures the IFG weight by contour integration before
and after binning, then checks the sum of extracted residues. It records
failed extractions and tests [underflow](../../docs/docs/fdm-sqrt.md#underflow-in-saved-residues)
on separate copies. The filtered inputs are for diagnosis only.

#### Production convergence

Reuse the eight twists from the
[$T=10^{-3}D$ benchmark](#eight-twist-siam-and-ct-hyb) (`siam8` and both cutoff
directories, including all 288 primary CTSEG replicas under `siam8/qmc/segment`)
and the [low-temperature study](#low-temperature-fermi-liquid-coefficient)
(`siam-fl/t*` and `siam-fl/e12/t1`). Only the `ifg_siam.py` solver
runs and the `segment` commands for the primary replicas are required
from those sections. Add both contractions at `keepenergy=8` and
$T=10^{-6}D$ for each twist. The 48 forward runs use about 20 GB of
raw HDF5 output. Keep them separate from the original solver results.

```sh
work=build/siam8
fl=build/siam-fl
python3 -B test/scientific/ifg_siam.py build "$fl/e8/t1" --jobs "$jobs" \
  --temperature 1e-6 --bins 1200 --flow 48 --mats 3 --cutoff 8
python3 -B test/scientific/fdm_runs.py build "$raw" forward --warm "$work" --cold "$fl" --jobs "$jobs"
python3 -B test/scientific/fdm_density.py "$raw" "$work" "$fl" "$out/density.dat" --jobs "$jobs"
python3 -B test/scientific/fdm_production.py "$work" "$fl" "$out"
python3 -B test/scientific/check_fdm.py "$out" --figure build/fdm-figures
```

#### Table definitions

The tables under `$out` correspond to [`docs/docs/data/fdm/`](../../docs/docs/data/fdm/).
Electron weights refer to one spin and $D=1$. The `mode` column uses
`standard` for conventional FDM and `sqrt` for square-root FDM.

- `short.dat`: `states` counts physical states kept at the only
  truncation. `full`, `proj` and `shell` refer to exact, exact projected
  and unbinned shell dynamics. `nearest` gives the signed nearest
  transition with absolute residue above $10^{-12}$, `low` the weight
  inside 0.01 (free) or 0.05 (interacting). `trunc`, `shell` and
  `total` after an observable name are RMS distances from projected
  to full, solver to projected and solver to full on eight frequencies.
  `discarded_H` is the first discarded shell's share of the Hartree term. Both projected
  and shell IFG use the full projected Hartree trace. `check` is
  the maximum absolute difference between solver and independent shell
  correlators (SVD root); `check_eigh` uses a density eigendecomposition
  for the square root.
- `flat`, `hard`, `power`, `bcs`, `control` and `resonance`: `ref_`
  denotes one-body ED. `G0` and `G_rel` are absolute first-point and
  relative eight-point RMS errors. `cdf` integrates the absolute
  difference of cumulative weights, `dm2_grid` the second-moment
  excess, both against identically binned ED. `gap` is the smallest
  absolute one-body energy, `below_gap` the signed weight inside
  95% of it and `floor` the weight in the two innermost bins.
  `separation.dat` tests whether a kept–discarded transition could
  enter these bins. `offpole` and `offpole_abs` give signed and
  absolute weights inside 0.09 excluding windows of radius 0.005
  about the exact subgap poles (zero placeholders outside the gapped
  tests). `offpole_abs004` and `offpole_abs006` vary the exclusion
  radius to 0.004 and 0.006. `hard-poles.dat`, `bcs-poles.dat` and
  `control-poles.dat` give exact energies and masses and the corresponding
  window centroids and areas.
- In `short.dat` and the six noninteracting tables, `W002`, `W008`,
  `W01` and `W05` use symmetric windows of radii 0.002, 0.008, 0.01
  and 0.05. `n_ls` is the integrated lesser weight. `balance` sums
  $|A_b^{<}-f_b A_b|$ over bins, `dn` is
  $\sum_b f_b A_b-n_\sigma$, and `bin_max` is the largest change from
  direct to binned $G$ on eight frequencies. `ref_balance` includes
  only binning of the equilibrium reference.
- `ifg-poles.dat`: $T=0.001$, interacting short chains, square-root
  FDM. `S1` is the full dynamic IFG weight. `projected`, `shell` and
  `binned` measure the weight in $0.01<\omega<0.05$ by integrating
  $\Sigma(\zeta)/(2\pi i)$ counterclockwise on the circle of radius
  0.02 about 0.03. Double the quadrature order until the change is
  below $10^{-13}$. `keep=10000` gives the untruncated reference for
  each twist. `cli_sum` is the corresponding sum from the original
  bins, `cli_pole` and `cli_residue` give the energy and residue of
  the strongest pole in the interval (zero for no poles). All three
  are −1 on rejection (`status=residue` or `root`). `subnormal_bins`
  counts joint matrices with any subnormal entry. `removed` sums
  the absolute entries of those matrices. `control_sum` repeats
  extraction on a copy omitting those matrices. `fdm_poles.py`
  retains both logs, successful pole expansions and control inputs
  under `$raw/pole-check-*`.
- `warm.dat` and `cold.dat`: `j` is $8z$. `moved` is half the absolute
  difference summed over bins, `moved_10T` restricts it to $|\omega|<10T$,
  `moved600` uses a common 600 bins per decade down to $10^{-10}$.
  `dn` uses the FDM trace, `dm1` and `dm2` subtract the SIAM sum rules
  at that charge. `rd` and `rq` are RMS [equation-of-motion residuals](../../docs/docs/siam-self-energy.md#separating-bath-and-solver-errors).
  `dG`, `dFG` and `dIFG` compare contractions; `Gbin` and `IFGbin`
  compare direct and binned values. These RMS distances use eight
  warm or three cold frequencies. The warm `*_error` columns compare
  each chain with CTSEG; `ctseg.dat` compares twist means with matched
  or continuum CTSEG using paired delete-one-replica errors.
- `density.dat`: per-shell kept trace, commutator and upper-edge
  population. Each discarded Boltzmann factor includes the remaining
  environment dimension $4^{N_{\max}-N}$. The partial trace uses the
  ratio of child to parent spin multiplicities. The script checks
  the running trace and reconstructs the seed charge.
- `slopes.dat`: at $T=10^{-6}D$, the fixed-point estimate uses shells
  44, 46 and 48. `C_omega` is the [finite-temperature slope](../../docs/docs/siam-fermi-liquid.md#measuring-the-two-slopes)
  fitted over widths $16T$ through $48T$; `R_T` uses width $T$.

## Kondo Cross-Symmetry Tests

The tests `scientific_spin1_kondo_cross_k1` through
`scientific_spin1_kondo_cross_k5` require `SYM_MORE`. At $S=1$ each compares `SP2KSU2` with `QS` at
$(J_z,J_\perp,D)=(0.20,0.20,0)$ and `SP2KSZ` with `QSZ` at
$(0.24,0.18,0.05)$. NumPy constructs the `QS` and `QSZ` seeds from the Fock
Hamiltonian and creation operators. Native `instantiate` prepares the
symplectic seeds. All four runs use the same $\Lambda=10$, $z=1$ Yoshida chain
and `fixeps=1e-10`.

The first three ranks compare complete spectra and thermodynamics through
three sites for $k=1,2$ and two sites for $k=3$. The last two ranks compare the
full one-site seed spectrum, then use a shared excitation cutoff of $0.15$
for the isotropic pair and $0.19$ for the axial pair. This retains 19 physical
seed states at $k=4$ and 34 at $k=5$. Each solver extends its projected seed
by one site and the test compares all resulting states. Spectra include
physical multiplicities in every total-spin or spin-projection sector summed
over charge. The tests also compare shell temperature, entropy, heat capacity,
and the longitudinal spin variance $T\chi_z$.

`scientific_spin1_kondo_operators` uses `h5dump` in `PATH` to read both
impurity singlets from `raw.h5`. It compares $\mathrm{Tr}(P_E O)$ and
$\mathrm{Tr}(P_E O P_{E'} O)$ over degenerate eigenspaces against Fock ED
and independently seeded `QSZ` through two sites. The axial two-channel cases
use local fields $B=\pm0.071$, including a complex solver run and a matched
seed projection with cutoff $0.25$. A five-channel seed is checked against
full Fock ED. One-channel isotropic and decoupled cases check the complete
equal-time sums, including elastic weight. The test compares signed
unbroadened FT bins and four Matsubara frequencies, including zero, to
the final two-site Lehmann sum. Only shell zero belongs to the even
patching sequence on this chain. A five-site field
run compares expectations and FT bins with `QSZ` across four matched truncations.
The isotropic `SP2KSU2` rank-1 and rank-2 reduced matrices are checked against
the same energy-projector weights and forward spectra. Separate matched-cutoff
runs compare `SP2KSU2` with `SP2KSZ` and axial FDM with `QSZ`. On untruncated
chains the axial FDM commutator bins, greater-function elastic and total
weights, and Matsubara values are compared to the last-shell Fock-space trace.
The isotropic cases cover $S=0,1/2,\ldots,3$, including vanishing tensors of
rank greater than $2S$. The axial tests check an independent quartic splitting
at $S=2$ and the constant energy shifts when $S_z^4$ reduces to a linear
combination of $S_z^2$ and the identity at smaller spins.
The fermion tests construct the channel-zero electron and the spin-exchange
vertex directly in the Fock basis. They check both autocorrelators and their
mixed response in signed FT bins, on the Matsubara axis and in the thermal
transport integral, including complex arithmetic and vanishing exchange.
On untruncated chains they also check the reconstruction of both thermal
autocorrelators from the open chain end.

Run the cross-symmetry and independent Fock-space checks together with

```sh
ctest --test-dir build -R '^scientific_spin1_kondo($|_operators$|_cross_k[1-5]$)' \
  --output-on-failure --no-tests=error
```

## Two-Site Tensor Spectra

The `scientific_qst_tensor_spectrum` and
`scientific_qj_tensor_spectrum` cases require `SYM_ALL`. They use an
untruncated, flat, three-channel bath with two sites. The oracle treats it
as three identical spinful dimers and derives the hopping from the analytic
`Z` chain at `z=1`. For hopping $t$ it checks the following integrated
weights, allowing for the split between adjacent logarithmic bins.

- `QST` measures the orbital $T_z$ on the first site, with weights
  $\pm\tanh[t/(2T)]$ at frequencies $\pm 2t$. This includes both spin
  components.
- `QJ` measures the spectral function of a normalized $j=3/2$ fermion
  component on the first site, with weight $1/2$ at each of $\pm t$.

The `data` inputs in `fixtures/tensor_spectra` were generated with
Mathematica and are sufficient for all tests without the `mathematica` label. The
`_generated` variants run the same checks with fresh initializer output
in a scratch directory, using the checked-in model and QST basis files.

```sh
ctest --test-dir build -R '^scientific_(qst|qj)_tensor_spectrum($|_generated$)' \
  --output-on-failure --no-tests=error
```

## Reference Boundary

| File | Responsibility |
| --- | --- |
| [`ed_siam.py`](ed_siam.py) | Build the Hamiltonian and fermion operators from physical parameters; solve all number sectors; evaluate thermodynamics, expectations, and Lehmann Green functions. |
| [`test_ed.py`](test_ed.py) | Check fermion anticommutation, sector dimensions and eigenpairs, atomic and noninteracting limits, thermal limits, spectral moments, and invalid inputs. |
| [`test_validation.py`](test_validation.py) | Check parsers, symmetry multiplicities, fixture integrity, isolation, backend parameter/provenance handoffs, and failure handling without running real NRG or Mathematica. |
| [`validate_siam.py`](validate_siam.py) | Translate a fixture model into NRG parameters, inspect its seed and chain coefficients, run NRG, and compare parsed outputs with ED. |
| [`prepare_siam.py`](prepare_siam.py) | Generate candidate NRG inputs with the repository initializer and qualify them before writing or checking fixtures. |

The independent reference is the Hamiltonian/operator construction and the
full finite-temperature calculation from the model specification. ED does not
read NRG `data`, eigenvalues, eigenvectors, operator matrices, or saved reference
outputs to construct its answer. The adapter reads those input/output formats
only on the NRG side of the comparison.

ED uses `numpy.linalg.eigh`. NumPy and NRG may share a LAPACK implementation or
even the same eigensolver algorithm, so this is not a claim of an independent
diagonalization algorithm or independent numerical libraries.

## Hamiltonian And API

`AndersonModel(epsilon_d, U, V, zeta, t, B=0.0)` describes one impurity `d` and
bath sites `f0`, `f1`, ... . All parameters must be finite and real. Hopping is
spin-conserving, with no spin-flip, pairing, or complex hopping terms. There must
be 1-5 bath sites, at most 6 spatial orbitals including the impurity, and
`len(t) == len(zeta) - 1`.

The physical Hamiltonian is:

```text
H = epsilon_d * (n_d_up + n_d_down) + U * n_d_up * n_d_down
  + (B/2) * (n_d_up - n_d_down)
  + sum_j zeta_j * (n_j_up + n_j_down - 1)
  + V * sum_sigma (d_sigma^dagger f0_sigma + h.c.)
  + sum_j t_j * sum_sigma (fj_sigma^dagger f(j+1)_sigma + h.c.)
```

In particular, the impurity uses the unshifted `epsilon_d * n_d + U * n_d_ud`
convention, the bath onsite terms are centered at one electron, and positive
`B` raises the up-spin impurity level by `B/2`. Dropping the bath constant
`-sum_j zeta_j` changes absolute energies and free energies, even though it
does not change excitation gaps.

Spin orbitals are ordered `d_up, d_down, f0_up, f0_down, f1_up, ...`, starting at
bit zero of the integer Fock basis. For `L` spatial orbitals, the full space has
`4**L` states. `solve(model)` diagonalizes every `(N_up, N_down)` sector, whose
dimension is `binomial(L, N_up) * binomial(L, N_down)`, and retains every state.
The returned `AndersonSolution.energies` and `.vectors` are grouped by sector,
not globally sorted; `.sector_energies` exposes that grouping and
`.energies.min()` gives the ground energy.

The ensemble includes all particle-number sectors at chemical potential zero,
with `k_B=1` and finite, strictly positive `T`. It is not restricted to half
filling or a fixed particle number. `thermodynamics(T)` returns `E`, `F`, `S`,
and `C` for the entire finite chain, not impurity quantities obtained by
subtracting a free bath. `expectations(T)` returns `I`, `n_d`, and `n_d_ud`.
`greens(T, frequencies)` returns an array of shape `(2, len(frequencies))`,
ordered up then down, from the full thermal Lehmann sum. Supply actual complex
frequency arguments away from poles: it adds neither a factor of `i` nor
broadening implicitly.

The solver can be used without CMake, NRG, fixtures, or Mathematica. With the
Python environment above, this example runs from the repository root:

```sh
PYTHONPATH=test/scientific "$HOME/nrg-scientific-venv/bin/python" -B - <<'PY'
import numpy as np
from ed_siam import AndersonModel, solve

model = AndersonModel(-0.41, 0.93, -0.27, (0.14, -0.22), (0.31,), B=0.19)
solution = solve(model)
T = 0.2
omega = (2 * np.arange(64) + 1) * np.pi * T
print(solution.thermodynamics(T))
print(solution.expectations(T))
print(solution.greens(T, 1j * omega)[:, 0])
PY
```

Standalone self-checks likewise need only Python and NumPy:

```sh
"$HOME/nrg-scientific-venv/bin/python" -B -m unittest discover \
  -s test/scientific -p 'test_*.py'
```

## Fixture Models

The NRG adapter has a narrower, explicit model source schema than the general
`AndersonModel` API. Each fixture's `model.json` must contain exactly the
top-level fields `symmetry` and `model`. `symmetry` is `QS` or `QSZ`; `model`
must contain exactly these fields:

| Field | Meaning and constraint |
| --- | --- |
| `epsilon_d`, `U`, `B` | Finite real impurity parameters in the Hamiltonian above; `B` is mandatory in the JSON and must be zero for `QS`. |
| `Gamma` | Constant hybridization width, finite and nonnegative. |
| `D` | Bath half-bandwidth, finite and positive. |
| `Lambda` | Logarithmic discretization parameter, finite and greater than one. |
| `z` | Discretization twist; only `z=1` is supported. |
| `bath_sites` | Integer number of bath sites; 2-5 for the NRG adapter, which requires an extension beyond the `d+f0` seed. |

`flat_band_model(parameters)` constructs the reference chain from these
physical parameters rather than from the fixture's numerical coefficient
trailer. As a standalone helper it also permits one bath site and defaults
an omitted `B` to zero. For a flat band with `discretization=Z` at `z=1`, the
analytic physical coefficients are:

```text
zeta_j = 0
V = sqrt(2 * D * Gamma / pi)
t_n = D * (1 - Lambda^(-1)) / log(Lambda) * Lambda^(-n/2)
      * (1 - Lambda^(-(n+1)))
      / sqrt((1 - Lambda^(-(2*n+1))) * (1 - Lambda^(-(2*n+3))))
```

Here `log` is the natural logarithm, `n >= 0`, and `t_n` connects `f_n` to
`f_(n+1)`. `wilson_hopping(n, Lambda, D=1.0)` implements this formula without
iteration-dependent rescaling. This is the `Z` convention, not the usual
Wilson prefactor `(1 + Lambda^(-1))/2` from a different discretization.

The registered baseline uses `D=1`, `Lambda=2`, `z=1`, `B=0`, and three bath
sites. The JSON files remain the source of the full parameter sets:

| Fixture | Case |
| --- | --- |
| [`siam_qsz`](fixtures/siam_qsz/model.json) | Interacting, particle-hole-asymmetric SIAM with charge and spin-projection symmetry. |
| [`siam_qs`](fixtures/siam_qs/model.json) | The same interacting model with charge and SU(2) spin symmetry. |
| [`siam_u0_qsz`](fixtures/siam_u0_qsz/model.json) | Noninteracting (`U=0`) counterpart with charge and spin-projection symmetry. |

### Prefixes And Normalization

The initializer includes `d+f0` in the seed. Thus `Ninit=0`, `Nmax=2` means
the final system is `d+f0+f1+f2`, not an impurity with only two bath sites:

| Compared prefix | Physical state count |
| --- | ---: |
| Seed `d+f0` | 16 |
| First extension `d+f0+f1` | 64 |
| Final extension `d+f0+f1+f2` | 256 |

With `calc0=true`, the seed and first extension both have report index `N=0`;
the final extension has `N=1`. The validator checks this report sequence and
every prefix against the corresponding independently constructed ED chain.
It uses full diagonalization (`diag=dsyevd`, `diagratio=1`) and a keep limit
large enough for the full space (`keep=256` here). More importantly, it checks
every subspace's expected dimension and requires `kept == total`, so a run
cannot silently truncate states and still pass.

For each prefix with `L` spatial orbitals, charge is
`Q = N_up + N_down - L`. `QS` labels reduced multiplets by `(Q, SS)` with
`SS=2*S+1`; each multiplet energy is expanded over its `2*S+1` spin projections
before comparison with ED. `QSZ` labels physical sectors by `(Q, SSZ)` with
`SSZ=2*Sz+1=N_up-N_down+1`, **not** `2*Sz`. Its second label can be zero or
negative. The state counts above include all spin multiplicities.

Green functions are normalized per spin, with unit zeroth spectral moment and
`G_sigma(i*omega) ~ 1/(i*omega)` at large frequency. In `QS`, the single
`spec_FDMmats_dens_A_d-A_d.dat` file represents either identical spin component,
not a spin sum. In `QSZ`, the `-u` and `-d` suffixes select the up/down components
and both are compared. There is no extra factor of two or fitted normalization.

## Comparisons And Artifacts

The adapter checks the real legacy `#!9` seed in physical units (`# SCALE 1`,
`data_has_rescaled_energies=false`), including its ground-energy offset and
sector spectra. It checks every hopping and onsite coefficient in the chain
trailer against the analytic formula, including the final trailer hopping
that is not needed in the last finite-chain Hamiltonian. It then checks
absolute ground energies, all sector energies and excitation gaps at every
prefix, the no-truncation subspace counts, and final-chain observables:

- `customfdm`: identity, impurity occupancy, and impurity double occupancy.
- `tdfdm`: full-chain energy, heat capacity, free energy, and entropy.
- `spec_<algorithm>_dens_A_d-A_d*.dat` for `FTmats`, `DMNRGmats` and
  `FDMmats`: real and imaginary parts of the Green
  function at 64 positive fermionic Matsubara frequencies
  `omega_n=(2*n+1)*pi*T`, `n=0,...,63`.

`parameter_text()` in `validate_siam.py` is the source of the complete runtime
parameters. It selects direct Matsubara evaluation for all three algorithms
and FDM expectations, with `fdm_cutoff=0`. No real-frequency binning, broadening,
or subsequent spectral-to-Matsubara transform enters this comparison.
`rescaled` and `absolute` select `absolute=false` and `absolute=true` execution,
respectively; both are compared in the same physical units, not by matching
one NRG run to the other.

Current numerical comparisons use the symmetric rule
`abs(actual - expected) <= atol + rtol * max(abs(actual), abs(expected))`:

| Quantity | `atol` | `rtol` |
| --- | ---: | ---: |
| Energies, gaps, thermodynamics, expectations, Green-function components | `1e-11` | `1e-10` |
| Each chain hopping and onsite coefficient | `5e-15` | `5e-15` |
| Matsubara frequency grid | `1e-14` | `1e-14` |

Shapes, sector sets, dimensions, and required table columns are checked
explicitly; empty comparisons and nonfinite numerical values fail. These
tolerances belong to the scientific adapter, not to `compare.pl` or `.tol`
regression sidecars.

Each invocation creates a fresh `run-*` directory beneath its `--work-root`
and requires a fresh `DONE` marker. CTest work roots are under
`build/test/scientific/runs/<config>/<test-name>/`. Successful and failed run
directories are preserved: inspect `param`, `data`, NRG stdout/stderr in `log`,
and the generated outputs when present. `validation.json` records status,
errors, the executable, NumPy version and build configuration, and per-quantity comparison counts
and maximum absolute errors. Initial schema or provenance failures can occur
before a run directory is created; `log` exists once NRG has been launched.
The validator prints the run path; use CTest's `-V` to see it on successful
runs as well.

## Fixture Preparation

The 12 prepared-data comparisons consume committed `data` and `provenance.json`
files and need no Mathematica kernel or license. Regeneration is separate
coverage requiring a licensed Wolfram kernel and a built `nrg`; these tests
have the label `mathematica`. Each generation run creates a fresh candidate and
qualifies it against the same independent ED oracle at both temperatures in
both execution modes, not against output from the other backend.

### Backend-Qualified CTest Coverage

Generation tests are registered only with `TEST_SCIENTIFIC=ON`, detected
Mathematica (`Mathematica_FOUND`), and `SYM_ALL=ON`. They iterate the parent
configuration's `CHAIN_TEST_BACKENDS` list, filtered by `TEST_CHAIN_LEGACY` and
`TEST_CHAIN_RKPW` (both default `ON`). Three tests are registered per enabled
backend:

```text
scientific_prepare_siam_qsz_legacy
scientific_prepare_siam_qs_legacy
scientific_prepare_siam_u0_qsz_legacy
scientific_prepare_siam_qsz_rkpw
scientific_prepare_siam_qs_rkpw
scientific_prepare_siam_u0_qsz_rkpw
```

Each has labels `scientific`, `chain-generation`, and `chain-legacy` or
`chain-rkpw`, uses `--check` and an explicit `--backend`, and has an independent
work root under `build/test/scientific/runs/<config>/<test-name>/`. They inherit
the build-tree library environment and single-thread settings used by the
prepared-data tests. There are no cross-backend test dependencies or shared
generated artifacts. RKPW qualification does not invoke the production legacy
generator and remains runnable with the legacy generation tests disabled or
removed, regardless of production defaults. The committed historical fixtures
are still inspected for integrity, not used as the candidate's ED oracle.

For RKPW-only generation coverage, configure with these additional options
(alongside the install prefix and Python selection shown above):

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/nrgljubljana" \
  -DBuild_Tests=ON -DTEST_SCIENTIFIC=ON -DSYM_ALL=ON \
  -DTEST_CHAIN_LEGACY=OFF -DTEST_CHAIN_RKPW=ON \
  -DPython3_EXECUTABLE="$HOME/nrg-scientific-venv/bin/python"
cmake --build build --target nrg nrgchain instantiate --parallel
ctest --test-dir build -R '^scientific_prepare_.*_rkpw$' \
  --output-on-failure --no-tests=error
```

Mathematica must be detected during configuration and its kernel must have a
working license. With both backends enabled, select all six using
`-R '^scientific_prepare_'`, only legacy using
`-R '^scientific_prepare_.*_legacy$'`, or a single fixture using
`-R '^scientific_prepare_siam_qs_rkpw$'`. The 12 prepared-data tests retain their
original names and are not duplicated or relabeled as RKPW generation tests.

### Direct Preparation

From the repository root, replace the kernel path below with your executable:

```sh
"$HOME/nrg-scientific-venv/bin/python" -B test/scientific/prepare_siam.py \
  --fixture test/scientific/fixtures/siam_qsz \
  --kernel /path/to/WolframKernel \
  --nrg build/c++/nrg \
  --backend rkpw \
  --work-root build/scientific-preparation \
  --check
```

Choose exactly one action: `--check` as above, or replace it with `--write` to
update that fixture's `data` and `provenance.json` only after all four
temperature/mode validations pass. Repeat with the other fixture paths when
regenerating the complete suite. Candidate directories, `initialization.log`,
and validation runs are preserved under a fresh `prepare-*` directory.

`--backend legacy|rkpw` defaults to `legacy` for compatibility with existing
preparation commands. Legacy explicitly pins `tri=old` and
`tridiag_method=lanczos`; RKPW explicitly pins `tri=rkpw` and
`tridiag_method=rkpw`. Both retain `wilsonchain=legacy`, which selects the
scalar data interface, not the generation algorithm. The selected backend is
passed to all four candidate validations. Calling `validate_siam.py` alone
with `--backend` only selects runtime parameters for existing data; it does not
regenerate that data or change its recorded origin.

`--source` defaults to the repository containing the script. Preparation calls
that source tree's `nrginit/sneg.m` and `nrginit/initial.m` directly, sets
`PACKAGEPATH={NRGDIR}` and `SYMTYPE="runtime"`, and resolves the actual symmetry
from the generated parameters. It does not use an installed `nrginit` wrapper
or home-directory overrides such as `~/sneg.m`. Both the candidate directory
and its parent are fresh, preventing optional modules in the caller's working
directory from overriding repository modules. `HOME` is not changed, so normal
kernel license discovery remains available.

Provenance records the model-case and `data` SHA-256 hashes, source revision,
aggregate initializer-source hash, preparation-script hash, kernel version,
`mMAX`, `prec`, the selected `backend`, and the full generation parameter text
(`parameters`). The generation parameters use `T=0.05` and `rescaled` mode;
the candidate is then validated in both modes at both temperatures. Historical
committed provenance retains the actual parameters used at its creation,
including omitted parameters that then used defaults. It is not rewritten or
reinterpreted as having used the newly selected backend.

`--check` regenerates a new candidate and revalidates it against ED. It also
inspects the stored fixture's seed and coefficients and verifies its case/data
hashes, without modifying source files. It does **not** require byte equality
between the candidate and stored `data`, nor does it compare their operator
matrices or eigenvector phases. Run the scientific CTest suite to validate the
stored fixtures end to end. Provenance hashes detect changed stored inputs;
they are not a byte-for-byte regeneration criterion.

### Convergence Checks

Preparation defaults to `mMAX=80` (`--mmax 80`) and `prec=1000`
(`--precision 1000`). These control the discretization/Lanczos sum cutoff and
initializer arithmetic precision, not the number of retained many-body states.
A higher-cutoff, higher-precision check is:

```sh
"$HOME/nrg-scientific-venv/bin/python" -B test/scientific/prepare_siam.py \
  --fixture test/scientific/fixtures/siam_qsz \
  --kernel /path/to/WolframKernel \
  --nrg build/c++/nrg \
  --backend legacy \
  --work-root build/scientific-preparation \
  --mmax 120 --precision 1500 --check
```

For a convergence study, first vary one control at a time: use
`--mmax 120 --precision 1000`, then `--mmax 80 --precision 1500`, before the
combined check above. Repeat for each fixture and retain the provenance and
validation reports to compare numerical errors.
Repeat with `--backend rkpw` to qualify that backend independently; `prec`
controls upstream initializer arithmetic, while RKPW reconstruction uses
machine arithmetic.

### Initial Qualification

On 2026-09-05, all 12 numerical cases and 50 Python self/contract checks passed
on Linux x86-64 with GCC 14.2, MKL 2024.0 ILP64, Python 3.13.1, and NumPy 2.3.1.
The 13-entry scientific CTest suite took about five seconds with two concurrent
tests. The largest absolute discrepancy among the checked numerical values was
approximately `3.1e-14`; each quantity was judged against its own stated
tolerance, without fitted offsets or normalization.

The fixtures were prepared with Wolfram Mathematica 13.3. The primary QSZ case
also passed all four temperature/mode checks after separate regenerations at
`mMAX=120, prec=1000` and `mMAX=80, prec=1500`. These checks address the short
chain's coefficient preparation, not continuum convergence. The OpenBLAS and
MKL LP64 configurations enabled in GitHub CI were not run during this local
qualification.

## Validation Limits

The following limits apply to the untruncated flat-SIAM comparisons in
`validate_siam.py`:

- No states are truncated. The tests do not qualify truncation errors or the
  FDM discarded-kept/kept-discarded (`DK`/`KD`) contributions that require
  discarded states at earlier shells.
- Three bath sites at `D=1`, one `Lambda`, and `z=1` do not establish continuum,
  chain-length, discretization, or z-averaging convergence. The schema's wider
  parameter range is not a qualification of every accepted model.
- The NRG fixtures use `B=0` and a flat band. General bath onsite terms, signed
  hoppings, and finite fields have standalone ED checks, not the same complete
  NRG fixture coverage. Complex, spin-mixing, and superconducting models are
  outside this reference's scope.
- Direct Matsubara checks do not validate real-frequency binning, broadening,
  analytic continuation, or the other spectral algorithms.
- The adapter uses serial CPU `dsyevd` diagonalization and BLAS multiplication.
  Passing it does not qualify GPU/CUDA, distributed, or alternative solver
  paths, even if those features were enabled when building NRG.
- NumPy-backed ED can share LAPACK with NRG. The independent physical
  construction and analytic-limit self-checks do not eliminate all common
  numerical-library failure modes.
