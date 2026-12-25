# Scientific Validation

These tests compare results of `nrg` with independent solutions: exact
diagonalization (ED) in occupation space, exact one-particle solutions,
analytic limits and published results. They are off by default. The
comparisons with stored output files are described in the
[test guide](../README.md), the build options and labels of all test suites
in [Testing](../../docs/docs/testing.md).

## Running Tests

The suite requires Python >=3.10 and NumPy >=1.26,<3, in addition to the
[source-build dependencies](../../README.md#advanced-compilation-from-source).
The option `TEST_SCIENTIFIC` (default `OFF`) requires `Build_Tests=ON` and a
top-level build.

From the repository root, create a Python environment outside the checkout,
install the requirements, and configure the existing `build` tree with this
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
interpreter; NumPy in another Python environment does not satisfy the check.
CTest runs the programs of the build tree; no installation is needed. For a
multi-config generator, select the same configuration with
`cmake --build build --config Release` and `ctest --test-dir build -C Release`,
keeping the other options above.

Tests that start a Wolfram kernel have the label `mathematica`; exclude it on a
system without a license. The label `chain-generation` marks tests that generate
their input or their Wilson chain anew. To leave them out:

```sh
ctest --test-dir build -L '^scientific$' -LE '^chain-generation$' \
  --output-on-failure --no-tests=error
```

Some tests without this label also generate input:
`nrginit_cpp_scientific_adaptive_*`, `nrginit_cpp_scientific_siam_calibration`,
`nrginit_cpp_qstz_spin_*`, `nrginit_cpp_*_tensor_spectrum`, and most
[finite-star tests](STAR.md).

To run one test with CTest, or directly with a chosen directory for the results:

```sh
ctest --test-dir build \
  -R '^scientific_siam_qsz_T005_rescaled$' --output-on-failure --no-tests=error
"$HOME/nrg-scientific-venv/bin/python" -B test/scientific/validate_siam.py \
  --fixture test/scientific/fixtures/siam_qsz \
  --nrg build/c++/nrg --temperature 0.05 --mode rescaled \
  --work-root build/scientific-validation
```

The direct commands on this page use the program paths of a single-config
build; adjust them for multi-config builds. CTest sets the number of
threads of the numerical libraries to one and `LC_ALL=C`; `validate_siam.py`
applies the same settings to each `nrg` process.

## Overview

### Tests

In the names below, `*` stands for the rest of the name. Tests with the prefix
`nrginit_cpp_` generate their input with `nrginit++`. "Requires" lists the
conditions beyond `TEST_SCIENTIFIC=ON`; CTest does not list a test whose build
options are off. `scientific_sp2k_impurity`, `scientific_sp2k_boundary`,
`scientific_spin1_kondo_operators`, `scientific_matrix_adaptive` and the tests of
$dE/dz$ also need `h5dump` in `PATH` at run time.

| Test | What is checked | Reference | Requires | Details |
| --- | --- | --- | --- | --- |
| `scientific_unit` | Reference solutions and parsers, without a run of `nrg` | Analytic limits, sum rules | | [Independent reference](#independent-reference) |
| `scientific_siam_*` | Untruncated flat-band SIAM chains: spectra, thermodynamics, Green functions | ED | | [Untruncated SIAM](#untruncated-siam) |
| `scientific_prepare_*`, `nrginit_cpp_scientific_prepare_*` | The same with inputs generated anew by `nrginit` or `nrginit++` | ED | `SYM_ALL`; Mathematica for `nrginit` | [Fixture preparation](#fixture-preparation) |
| `scientific_lehmann_*` | Spectra and thermodynamics after successive truncations; low-temperature entropy of a doublet; signs of two-channel charge correlators | Independent shell sums, limiting values | `SYM_MORE` for three cases | [Truncated chains](#truncated-chain-spectra-and-thermodynamics) |
| `*scientific_autosym_*` | Initialization and solution of 18 local models, including correlated hopping, a two-channel Hund impurity and two Andreev qubits; [longer chains](AUTOSYM.md#longer-wilson-chains) | ED, exact resonant level | `SYM_MORE`, `SYM_ALL` for some models | [AutoSym models](AUTOSYM.md) |
| `scientific_star_*` | Each program that calculates a scalar chain, for an asymmetric four-pole bath | Exact chain and Green function at $U=0$ | `SYM_ALL` for `nrginit++` and `nrginit`; Mathematica for `nrginit` | [Finite star](STAR.md) |
| `*_qstz_spin_*` | Spin response of an untruncated three-channel chain, including zero Matsubara frequency | Wick sum of free fermions | `SYM_ALL` | [QSTZ spin](QSTZ_SPIN.md) |
| `*_qst_tensor_spectrum*`, `*_qj_tensor_spectrum*` | Orbital and $j=3/2$ spectra of a two-site chain | Dimer | `SYM_ALL`; Mathematica for `_generated` | [Tensor spectra](#two-site-tensor-spectra) |
| `scientific_ifg` | Self-energy correlators and extracted poles | ED | `TEST_CHAIN_RKPW` | [Self-energy](#discrete-self-energy) |
| `*_adaptive_resonant_level` | Adaptive and fixed broadening at $B=0$ and $0.001$; the adaptive error must be smaller | Resonant level in the continuum | Mathematica for `nrginit` | [Adaptive broadening](../../docs/docs/adaptive-broadening.md) |
| `*_siam_calibration` | Example SIAM: $T_K=1/(4\chi_\mathrm{imp})$ between $8\times10^{-5}$ and $1.2\times10^{-4}$, occupation between 1.08 and 1.12 | Documented values of the example | Mathematica for `nrginit` | [Examples](../../broadening/README.md) |
| `nrginit_cpp_scientific_adaptive_{instantiation,interior,upper_edge,lower_edge}`, `scientific_adaptive_derivatives` | $dE/dz$ of seed and shell energies, weights of the spectra, their reading by the tools. Twists inside the mesh and at both mesh edges, symbolic `QS` template | Runs at nearby $z$ | Mathematica for `scientific_adaptive_derivatives` | [Adaptive broadening](../../docs/docs/adaptive-broadening.md) |
| `scientific_matrix_discretization_sl`, `scientific_matrix_adaptive` | Spinless baths with a matrix $\Gamma$: moments and broadened spectra of short chains; the second test also $dE/dz$ and sensitivity weights | Exact one-particle poles | `SYM_ALL` | [Spinless matrix baths](../../discretization/SL/README.md) |
| `scientific_matrix_chain` | Matrix Wilson chains read from `chain_file` for `QJ`, `QSTZ`, `QSLR`, `ISO2LR`, `SP2KSU2` and `SP2KSZ`; restart, two MPI ranks, rejected input | Exact free-fermion spectra | `SYM_MORE`, `SYM_ALL` | [Matrix chains](../../docs/docs/matrix-wilson-chains.md) |
| `scientific_quench_wide_band` | Wide-band formula for a resonant level after a quench, without a run of `nrg` | Stars of 4000 bath levels | | [TDNRG](../../tdnrg/README.md) |
| `scientific_bcft` | Characters and fusion rules in `tools/bcft`; fits, if SciPy is installed | Free fermions in Fock space | | [BCFT](../../docs/docs/kondo-bcft.md) |
| `scientific_spin1_kondo` | `SP2KSU2` and `SP2KSZ` Kondo models with up to six channels: $S=1$ and all overscreened spins | ED, free-spin limits | `SYM_MORE` | [Kondo models](#symplectic-kondo-and-anderson-models) |
| `scientific_spin1_kondo_cross_k*`, `scientific_spin1_kondo_operators` | The same models; impurity and electron operators | `QS`, `QSZ`, ED | `SYM_MORE` | [Cross-symmetry tests](#kondo-cross-symmetry-tests) |
| `scientific_sp2k_*`, `scientific_sp6_fixed_point` | Baths, channel groups, rotations, boundary operators and impurities of the `SP2K*` types | ED, fixed-point entropy | `SYM_MORE` | [Kondo models](#symplectic-kondo-and-anderson-models) |

### Benchmark Programs

CTest does not run these programs. The linked pages contain the results and the
commands. All `benchmark_sp2k*` programs require `SYM_MORE`.

| Program | Calculation | Reference | Besides NumPy | Results |
| --- | --- | --- | --- | --- |
| `benchmark_sp2k.py` | Residual entropy of all 15 overscreened models with $k\le6$ | Boundary CFT | | [Entropy](SP2K_ENTROPY.md) |
| `benchmark_sp2k_scattering.py` | Single-electron scattering in the same models | Boundary CFT | | [Scattering](SP2K_SCATTERING.md), [scaling](SP2K_SCALING.md), [normalization](SP2K_NORMALIZATION.md) |
| `benchmark_sp2k_screened.py` | Fully screened one-channel model | Untruncated resonant level at matched shell temperatures | | [Screened model](SP2K_SCREENED.md) |
| `benchmark_sp2k_fundamental.py` | Entropy, levels and degeneracies of Sp(4) and Sp(6) impurities on chains of both parities | Fixed points of Lotem et al. | | [Fundamental impurity](SP2K_FUNDAMENTAL.md) |
| `benchmark_sp2k_boundary.py` | Five-channel spin-one model: scaling dimensions, mixing, crossover scales | Boundary CFT | h5py | [Boundary operators](SP2K_BOUNDARY.md) |
| `benchmark_sp2k_groups.py`, `benchmark_sp2kg_axial.py` | Three plus two channels: crossover on both sides of equal exchange; [axial control](SP2K_GROUPS.md#fixed-spin-projection-control) | Predicted powers of $\lvert J_A-J_B\rvert$ | h5py | [Channel groups](SP2K_GROUPS.md) |
| `benchmark_sp2k_single_ion.py` | Splitting of the odd-shell triplet and impurity entropy for both signs of $D$ at equal exchange | Predicted power of $\lvert D\rvert$ | h5py | [Single-ion anisotropy](SP2K_SINGLE_ION.md) |
| `benchmark_sp2k_pseudogap.py` | Stable and critical flows of the two-channel pseudogap model | Published NRG thermodynamics | | [Pseudogap](../../docs/docs/sp2k-pseudogap.md) |
| `benchmark_ifg.py`, `ifg_lineshape.py`, `ifg_low_energy.py` | Self-energy for each processing order | ED of short chains, published data | SciPy for the last two | [Processing orders](#processing-orders) |
| `ifg_siam.py`, `ifg_axes.py`, `ifg_compare.py` | Self-energy of the SIAM at $T=10^{-3}D$ | CT-HYB (`ifg_cthyb.py`) | TRIQS, Matplotlib | [CT-HYB](#eight-twist-siam-and-ct-hyb) |
| `ifg_fl.py`, `ifg_fl_ct.py`, `ifg_qp.py` | Fermi-liquid scattering rate and $Z$ | Excitation energies at the fixed point, CT-HYB | SciPy, TRIQS, Matplotlib | [Fermi liquid](#low-temperature-fermi-liquid-coefficient) |
| `fdm_*.py` | Conventional and square-root FDM | Exact finite chains, CT-HYB | SciPy, h5py, Matplotlib | [Square-root FDM](#square-root-fdm-studies) |

## Untruncated SIAM

The `scientific_siam_*` tests compare single-impurity Anderson model (SIAM)
chains with a flat band, solved by `nrg` without truncation, with ED of the same
finite chain. Three stored inputs are used at two temperatures (`T=0.05`, `0.2`)
and with two settings of the energy scale (`rescaled`, `absolute`). Together with
the self-checks of the references, the names are:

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

### Independent Reference

| File | Purpose |
| --- | --- |
| [`ed_siam.py`](ed_siam.py) | Build the Hamiltonian and fermion operators from physical parameters; diagonalize all particle-number sectors; evaluate thermodynamics, expectation values, and Lehmann Green functions. |
| [`test_ed.py`](test_ed.py) | Check fermion anticommutation, sector dimensions and eigenpairs, atomic and noninteracting limits, thermal limits, spectral moments, and invalid inputs. |
| [`test_validation.py`](test_validation.py) | Check the parsers, symmetry multiplicities, integrity of the stored inputs, parameters of both chain methods, and handling of failures, without running `nrg` or Mathematica. |
| [`validate_siam.py`](validate_siam.py) | Convert a model into `nrg` parameters, inspect its seed and chain coefficients, run `nrg`, and compare the output with ED. |
| [`prepare_siam.py`](prepare_siam.py) | Generate new inputs with an initializer of this repository and check them before writing or checking the stored ones. |

ED constructs the Hamiltonian, the operators and all finite-temperature
quantities from the model parameters. It does not read `data`, eigenvalues,
eigenvectors, operator matrices or saved output of `nrg`; only
`validate_siam.py` reads these files, to obtain the values to be compared.

ED uses `numpy.linalg.eigh`. NumPy and `nrg` may use the same LAPACK library and
even the same eigensolver, so the diagonalization itself is not checked by an
independent algorithm.

### Hamiltonian And API

`AndersonModel(epsilon_d, U, V, zeta, t, B=0.0)` describes one impurity `d` and
bath sites `f0`, `f1`, ... . All parameters must be finite and real. Hopping
conserves spin; there are no spin-flip, pairing, or complex hopping terms. The
model has 1-5 bath sites, at most 6 spatial orbitals including the impurity, and
`len(t) == len(zeta) - 1`.

The physical Hamiltonian is:

```text
H = epsilon_d * (n_d_up + n_d_down) + U * n_d_up * n_d_down
  + (B/2) * (n_d_up - n_d_down)
  + sum_j zeta_j * (n_j_up + n_j_down - 1)
  + V * sum_sigma (d_sigma^dagger f0_sigma + h.c.)
  + sum_j t_j * sum_sigma (fj_sigma^dagger f(j+1)_sigma + h.c.)
```

The impurity term is `epsilon_d * n_d + U * n_d_ud` without a shift, the bath
onsite terms are centered at one electron, and positive
`B` raises the up-spin impurity level by `B/2`. Dropping the bath constant
`-sum_j zeta_j` would change absolute energies and free energies, but not
excitation energies.

Spin orbitals are ordered `d_up, d_down, f0_up, f0_down, f1_up, ...`, starting at
bit zero of the integer Fock basis. For `L` spatial orbitals, the full space has
`4**L` states. `solve(model)` diagonalizes every `(N_up, N_down)` sector, whose
dimension is `binomial(L, N_up) * binomial(L, N_down)`, and keeps every state.
The returned `AndersonSolution.energies` and `.vectors` are grouped by sector,
not globally sorted; `.sector_energies` gives the energies of each sector and
`.energies.min()` the ground-state energy.

The ensemble includes all particle-number sectors at chemical potential zero,
with `k_B=1` and finite, positive `T`. `thermodynamics(T)` returns `E`, `F`, `S`,
and `C` of the entire finite chain, without subtraction of a free
bath. `expectations(T)` returns `I`, `n_d`, and `n_d_ud`.
`greens(T, frequencies)` returns an array of shape `(2, len(frequencies))`,
ordered up then down, from the full thermal Lehmann sum. Give the actual complex
frequencies, away from poles: the function adds neither a factor of `i` nor
broadening.

The solver can be used without CMake, `nrg`, or Mathematica. With the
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

The self-checks of `scientific_unit` can also be run directly:

```sh
"$HOME/nrg-scientific-venv/bin/python" -B -m unittest discover \
  -s test/scientific -p 'test_*.py'
```

### Fixture Models

A fixture is a directory with the stored input of one model: `model.json`, `data`
and `provenance.json`. `validate_siam.py` accepts fewer models than
`AndersonModel`. Each `model.json` must contain exactly the
fields `symmetry` and `model`. `symmetry` is `QS` or `QSZ`; `model`
must contain exactly these fields:

| Field | Meaning and constraint |
| --- | --- |
| `epsilon_d`, `U`, `B` | Finite real impurity parameters in the Hamiltonian above; `B` is required and must be zero for `QS`. |
| `Gamma` | Constant hybridization width, finite and nonnegative. |
| `D` | Bath half-bandwidth, finite and positive. |
| `Lambda` | Logarithmic discretization parameter, finite and greater than one. |
| `z` | Discretization twist; only `z=1` is supported. |
| `bath_sites` | Integer number of bath sites, 2-5: `nrg` must add at least one site to the seed `d+f0`. |

`flat_band_model(parameters)` constructs the reference chain from these
parameters, not from the coefficients stored in `data`. Used alone, it
also permits one bath site and sets an omitted `B` to zero. For a flat band with
`discretization=Z` at `z=1`, the coefficients are:

```text
zeta_j = 0
V = sqrt(2 * D * Gamma / pi)
t_n = D * (1 - Lambda^(-1)) / log(Lambda) * Lambda^(-n/2)
      * (1 - Lambda^(-(n+1)))
      / sqrt((1 - Lambda^(-(2*n+1))) * (1 - Lambda^(-(2*n+3))))
```

Here `log` is the natural logarithm, `n >= 0`, and `t_n` connects `f_n` to
`f_(n+1)`. `wilson_hopping(n, Lambda, D=1.0)` returns this value without the
rescaling of the NRG iteration. The usual Wilson prefactor
`(1 + Lambda^(-1))/2` belongs to a different discretization.

The three tested models use `D=1`, `Lambda=2`, `z=1`, `B=0`, and three bath
sites. The JSON files contain all parameters:

| Fixture | Case |
| --- | --- |
| [`siam_qsz`](fixtures/siam_qsz/model.json) | Interacting, particle-hole-asymmetric SIAM with charge and spin-projection symmetry. |
| [`siam_qs`](fixtures/siam_qs/model.json) | The same interacting model with charge and SU(2) spin symmetry. |
| [`siam_u0_qsz`](fixtures/siam_u0_qsz/model.json) | Noninteracting (`U=0`) counterpart with charge and spin-projection symmetry. |

#### Prefixes And Normalization

A prefix is the chain up to a given bath site. The seed contains `d+f0`. Thus
`Ninit=0`, `Nmax=2` gives the final system `d+f0+f1+f2` with three bath sites:

| Compared prefix | Physical state count |
| --- | ---: |
| Seed `d+f0` | 16 |
| First extension `d+f0+f1` | 64 |
| Final extension `d+f0+f1+f2` | 256 |

With `calc0=true`, `nrg` labels both the seed and the first extension with `N=0`;
the final extension has `N=1`. `validate_siam.py` checks this sequence and
compares every prefix with ED of the corresponding chain.
It uses full diagonalization (`diag=dsyevd`, `diagratio=1`) and a limit
large enough for the full space (`keep=256`). It also checks
the dimension of every subspace and requires `kept == total`, so a run that
truncates states fails.

For a prefix with `L` spatial orbitals, charge is
`Q = N_up + N_down - L`. `QS` labels reduced multiplets by `(Q, SS)` with
`SS=2*S+1`; each multiplet energy is repeated for its `2*S+1` spin projections
before comparison with ED. `QSZ` labels physical sectors by `(Q, SSZ)` with
`SSZ=2*Sz+1=N_up-N_down+1`, **not** `2*Sz`. Its second label can be zero or
negative. The state counts above include all spin multiplicities.

Green functions are normalized per spin, with unit zeroth spectral moment and
`G_sigma(i*omega) ~ 1/(i*omega)` at large frequency. In `QS`, the file
`spec_FDMmats_dens_A_d-A_d.dat` contains one spin component, not a spin sum. In
`QSZ`, the suffixes `-u` and `-d` select the up and down components and both are
compared. No factor of two or fitted normalization is applied.

### Comparisons And Output Files

`validate_siam.py` first checks the seed in `data` (real format `#!9`, physical
units `# SCALE 1`, `data_has_rescaled_energies=false`), including its ground-energy
offset and sector spectra. It checks every hopping and onsite coefficient
in `data` against the analytic formula, including the last hopping,
which the final Hamiltonian does not use. It then checks the
absolute ground-state energies, all sector energies and excitation energies of every
prefix, the numbers of kept states, and the observables of the final chain:

- `customfdm`: identity, impurity occupancy, and impurity double occupancy.
- `tdfdm`: full-chain energy, heat capacity, free energy, and entropy.
- `spec_<algorithm>_dens_A_d-A_d*.dat` for `FTmats`, `DMNRGmats` and
  `FDMmats`: real and imaginary parts of the Green
  function at 64 positive fermionic Matsubara frequencies
  `omega_n=(2*n+1)*pi*T`, `n=0,...,63`.

`parameter_text()` in `validate_siam.py` writes the complete `param`. All three
algorithms are evaluated directly on the Matsubara axis, and the FDM expectation
values use `fdm_cutoff=0`; binning and broadening on the real axis do not
enter. `rescaled` and `absolute` select `absolute=false` and `absolute=true`.
Each is compared with ED in physical units, not with the other.

The comparison uses the symmetric rule
`abs(actual - expected) <= atol + rtol * max(abs(actual), abs(expected))`:

| Quantity | `atol` | `rtol` |
| --- | ---: | ---: |
| Energies, gaps, thermodynamics, expectations, Green-function components | `1e-11` | `1e-10` |
| Each chain hopping and onsite coefficient | `5e-15` | `5e-15` |
| Matsubara frequency grid | `1e-14` | `1e-14` |

Shapes, sets of sectors, dimensions, and required table columns are also
checked; empty comparisons and nonfinite values fail. `compare.pl` and the
`.tol` files of the regression tests are not involved.

Each run creates a new `run-*` directory under its `--work-root` and must write
`DONE`. For CTest the work root is
`build/test/scientific/runs/<config>/<test-name>/`. The directories of
successful and failed runs are kept: `param`, `data`, the output of `nrg` in
`log`, and the output files. `validation.json` records the status, errors, the
`nrg` program, NumPy version and build configuration, and for each quantity the
number of comparisons and the maximum absolute error. An invalid `model.json` or
a changed stored file can stop the test before it creates a run directory; `log`
exists once `nrg` has started. `validate_siam.py` prints the run path; use
`ctest -V` to see it for successful tests.

### Fixture Preparation

The 12 `scientific_siam_*` tests read the stored `data` and `provenance.json`
files and need no Mathematica. Other tests generate the input anew and
compare the result of `nrg` with the same ED reference
at both temperatures and both settings of the energy scale. They require
`SYM_ALL=ON`:

- `nrginit_cpp_scientific_prepare_*` use `nrginit++`.
- `scientific_prepare_*` use `nrginit`. CMake must have found Mathematica
  (`Mathematica_FOUND`), and the kernel needs a license. Label: `mathematica`.

#### Tests For Each Chain Method

There is one test for each fixture and each method enabled by
`TEST_CHAIN_LEGACY` and `TEST_CHAIN_RKPW` (both default `ON`). With `nrginit`:

```text
scientific_prepare_siam_qsz_legacy
scientific_prepare_siam_qs_legacy
scientific_prepare_siam_u0_qsz_legacy
scientific_prepare_siam_qsz_rkpw
scientific_prepare_siam_qs_rkpw
scientific_prepare_siam_u0_qsz_rkpw
```

The names with `nrginit++` have the prefix `nrginit_cpp_`. The tests have the labels
`scientific`, `chain-generation`, and `chain-legacy` or
`chain-rkpw`, use `--check` and an explicit `--backend`, and write to separate
directories `build/test/scientific/runs/<config>/<test-name>/`. The tests of one
method do not use the other method or its results.

To test the generation only with RKPW, configure with these additional options:

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/nrgljubljana" \
  -DBuild_Tests=ON -DTEST_SCIENTIFIC=ON -DSYM_ALL=ON \
  -DTEST_CHAIN_LEGACY=OFF -DTEST_CHAIN_RKPW=ON \
  -DPython3_EXECUTABLE="$HOME/nrg-scientific-venv/bin/python"
cmake --build build --target nrg nrgchain instantiate --parallel
ctest --test-dir build -R '^scientific_prepare_.*_rkpw$' \
  --output-on-failure --no-tests=error
```

With both methods enabled, select all six tests with
`-R '^scientific_prepare_'`, the legacy ones with
`-R '^scientific_prepare_.*_legacy$'`, or one fixture with
`-R '^scientific_prepare_siam_qs_rkpw$'`.

#### Direct Preparation

From the repository root, replace the kernel path below with yours:

```sh
"$HOME/nrg-scientific-venv/bin/python" -B test/scientific/prepare_siam.py \
  --fixture test/scientific/fixtures/siam_qsz \
  --kernel /path/to/WolframKernel \
  --nrg build/c++/nrg \
  --backend rkpw \
  --work-root build/scientific-preparation \
  --check
```

`--check` generates the input, compares it with ED, and then inspects
the seed, coefficients and hashes of the stored fixture. It changes no
file of the fixture. It does **not** require the new and the stored `data` to be
identical, and it does not compare their operator matrices or the phases of
eigenvectors. To compare the stored fixtures with ED, run the 12 tests above.

`--write`, in place of `--check`, updates `data` and
`provenance.json` of the fixture after all four comparisons with ED pass.
Repeat the command for the other fixtures. The generated input,
`initialization.log`, and the runs are kept in a new `prepare-*` directory.

`--initializer build/nrginit++/nrginit++` in place of `--kernel` runs
`nrginit++`; this is possible only with `--check`.

`--backend legacy|rkpw` defaults to `legacy`. Legacy sets `tri=old` and
`tridiag_method=lanczos`; RKPW sets `tri=rkpw` and
`tridiag_method=rkpw`. Both keep `wilsonchain=legacy`, which selects the
format of scalar chains in `data`, not the method. In
`validate_siam.py`, `--backend` only selects parameters of the run with existing
data.

`--source` defaults to the repository that contains the script. With `--kernel`,
the script runs `nrginit/sneg.m` and `nrginit/initial.m` of that source tree
directly, sets `PACKAGEPATH={NRGDIR}` and `SYMTYPE="runtime"`, and takes the
symmetry type from `param`. It does not use an installed `nrginit` or files in
the home directory such as `~/sneg.m`. The working directory and its parent are
new, so optional modules in the directory of the caller cannot replace those of
the repository. `HOME` is not changed, so that the kernel finds its license.

`provenance.json` records the SHA-256 hashes of the model and `data`, source
revision, hash of the initializer sources, hash of the script, kernel version
(for `nrginit++`: path and hash of the program), `mMAX`, `prec`, `backend`, and
the full parameter text of the generation (`parameters`), with `T=0.05` and
`rescaled`. The hashes detect changes of the stored files. The stored
`provenance.json` files contain the parameters used when the fixtures were
created; parameters missing there had the default values of that version.

#### Convergence Checks

Preparation defaults to `mMAX=80` (`--mmax 80`) and `prec=1000`
(`--precision 1000`). These are the cutoff of the sums over discretization intervals
and the precision of the arithmetic, not a number of many-body states.
A check with a higher cutoff and higher precision is:

```sh
"$HOME/nrg-scientific-venv/bin/python" -B test/scientific/prepare_siam.py \
  --fixture test/scientific/fixtures/siam_qsz \
  --kernel /path/to/WolframKernel \
  --nrg build/c++/nrg \
  --backend legacy \
  --work-root build/scientific-preparation \
  --mmax 120 --precision 1500 --check
```

For a convergence study, first vary one parameter at a time: use
`--mmax 120 --precision 1000`, then `--mmax 80 --precision 1500`, before the
combined check above. Repeat for each fixture and for `--backend rkpw`, and compare
the errors in `validation.json`. RKPW calculates the chain in machine precision;
`prec` then controls only the preceding steps of the initializer.

### Recorded Results

On 2026-09-05, all 12 comparisons and 50 Python self-checks passed
on Linux x86-64 with GCC 14.2, MKL 2024.0 ILP64, Python 3.13.1, and NumPy 2.3.1.
The 13 tests took about five seconds with two at a time.
The largest absolute difference was approximately `3.1e-14`.

The fixtures were prepared with Wolfram Mathematica 13.3. The QSZ case
also passed all four comparisons after separate generation with
`mMAX=120, prec=1000` and `mMAX=80, prec=1500`. These checks concern the
coefficients of the short chain, not convergence to the continuum. This run did not
include the OpenBLAS and MKL LP64 configurations of the CI on GitHub.

### Validation Limits

The `scientific_siam_*` tests do not cover:

- Truncation errors and the FDM contributions between kept and discarded states
  (`DK`/`KD`), which require discarded states on earlier shells. See
  [below](#truncated-chain-spectra-and-thermodynamics).
- Convergence with chain length, `Lambda` or z averaging: all chains have three
  bath sites, `D=1`, one `Lambda`, and `z=1`. Other parameters allowed in
  `model.json` have not been tested.
- Fields, signed hoppings, and bath onsite terms: the fixtures use `B=0` and a
  flat band. The ED self-checks include these terms; the [AutoSym
  models](AUTOSYM.md) have fields and the [finite star](STAR.md) bath onsite
  terms. Complex, spin-mixing, and superconducting models are outside this
  reference.
- Binning and broadening on the real axis, analytic continuation, and other
  spectral algorithms.
- Diagonalization on a GPU or with MPI, and other diagonalization or
  multiplication routines: the tests use serial `dsyevd` and BLAS on the CPU,
  also if `nrg` was built with other features.
- Errors of a LAPACK library shared by NumPy and `nrg`. The independent
  construction and the analytic limits do not exclude all of them.

## Truncated-chain spectra and thermodynamics

These tests calculate spectra and thermodynamics after successive truncations
and compare them with `nrg` runs that keep the same states. They need only `nrg`:

```sh
cmake --build build --target nrg --parallel 2
ctest --test-dir build -R '^scientific_lehmann_' --output-on-failure --no-tests=error
```

[`validate_lehmann.py`](validate_lehmann.py) copies `param` and `data` of a
regression test into a new run directory, runs `nrg` and requires `DONE`. It does
not read the reference spectra stored with the test.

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
$V=\sqrt{2\Gamma/\pi}$ and analytic flat-band Wilson hoppings at $D=z=1$. It
diagonalizes in sectors of fixed $2S_z$. Each spin multiplet has exactly one
state at $2S_z=0$ or $1$, so these states count the kept multiplets. The first
three cases use a five-site bath with `keep=100` and keep the full final shell.
For `tdfdm` the reference enumerates all 4096 states of the discarded basis,
including environment copies, before applying the thermal cutoff.

The reference traces out the last site in the occupation basis and evaluates
the impurity electron, density and longitudinal spin responses. FT and DM-NRG
interpolate between shell scales at the transition energy for Matsubara
sums and at the logarithmic bin center for real-frequency broadening.
The comparison tests that `nrg` implements these approximations. It does not
measure their error relative to an untruncated chain or the continuum.
[`test_lehmann.py`](test_lehmann.py) checks the untruncated limit against
[`ed_siam.py`](ed_siam.py), integrated addition and removal weights, static
bosonic terms, logarithmic binning and the partition of unity of the shell windows.

All tables must have the expected shape and finite entries. Frequency and
temperature grids use relative tolerance `1e-8` with exact zeros. Dependent
columns must satisfy both the [strict regression
limits](../README.md#built-in-tolerance-policies) and
`abs(actual - expected) <= 1e-10 + 1e-7 * abs(expected)`, separately for real
and imaginary parts. The doublet and channel checks use limiting values and
identities between observables.

## Symplectic Kondo And Anderson Models

These tests require `SYM_MORE`. `instantiate` prepares the inputs. To run them and
the [cross-symmetry tests](#kondo-cross-symmetry-tests):

```sh
ctest --test-dir build -R '^scientific_(sp2k|sp6|spin1)_' --output-on-failure --no-tests=error
```

[`scientific_spin1_kondo`](validate_spin1_kondo.py) compares `SP2KSU2` and
`SP2KSZ` with Fock-space Hamiltonians for $S=1$ through six channels and for all
15 overscreened combinations $0<2S<k\le 6$. It checks:

- through three channels, absolute spectra and thermodynamics of the full short
  chains;
- at $k=4,5,6$, the full seed, the number of states of two sites, and all spin
  projections with one electron per channel on the two sites
  (at $k=6$ the first channel is empty);
- the free-spin limits $S_{\rm imp}=\ln(2S+1)$ and $T\chi_{\rm imp}=S(S+1)/3$;
- twelve-site flows of the two symmetry types with matched truncation:
  thermodynamics and the levels for each spin projection and bath representation
  at $(k,S)=(3,1),(5,1),(6,3/2)$. They use $\Lambda=4$ to limit the
  amplification of roundoff by the rescaling of the shells;
- complex data and a restart from checkpoints.

[`scientific_sp2k_bands`](validate_sp2k_bands.py) tests symmetric power-law and
tabulated baths: divergent densities of states, hard gaps, spectral weights of
the Wilson chain, and a two-site Kondo model against ED.

[`scientific_sp2k_groups`](validate_sp2k_groups.py) checks the five-channel
partitions `5`, `4 1`, `3 2`, `3 1 1` and `2 2 1` against ED for the full seed
and for selected charge sectors of two sites. The `3 2` seed also tests both
per-channel scattering normalizations. Smaller systems check the restored
symmetry at equal exchange, a group decoupled from the impurity, and real and
complex scalar, spin and group-resolved electron responses. The axial tests also
compare spectra at fixed $S_z$ and longitudinal and spin-up responses with ED
for unequal exchanges, single-ion anisotropy and a local field.

[`scientific_sp2k_rotations`](validate_sp2k_rotations.py) checks `SP2K` and
the three types with a $\pi$ rotation (`SP2KX4`, `SP2KY4`, `SP2KZ4`) against
Fock-space spectra, spin expectation values and
Matsubara correlators. A truncated five-channel axial flow is compared between
`SP2K`, `SP2KZ4` and `SP2KSZ`.

[`scientific_sp2k_boundary`](validate_sp2k_boundary.py) compares the weights of
channel anisotropy and composite pairing with Fock-space results for the
five-channel seed and for one and two sites with two channels. It also checks
all five boundary operators, the mixed quadrupole response and scaling with
degenerate projectors. If h5py is installed, it also checks the analysis of
`raw.h5` against the energy-resolved two-site weights and the full trace.

[`scientific_sp2k_impurity`](validate_sp2k_impurity.py) uses the [impurity
examples](../../docs/docs/sp2k-impurities.md). It checks absolute energies and
Matsubara responses of a Hund pair, a complex three-spin cluster and a symmetric
Anderson impurity in `SP2KSU2` and `SP2KSZ` against diagonalization in an
uncoupled spin basis and in Fock space. The Sp(4) fundamental example is checked
in a Nambu Fock basis using the completeness relation of the generators. Other
checks cover two independent adjoint embeddings, a spin octupole, a spinless odd
operator, complex hybridization, ordered tensor products, the Casimir formula
and malformed input.

[`scientific_sp2k_anderson_hund`](validate_sp2k_anderson_hund.py) checks the
two-orbital atomic and resonant-level limits, charge- and spin-resolved levels,
the Hund moment, charge variance, and electron and orbital responses against
Fock-space calculations. It also reproduces the one-orbital Anderson reference
and the free seed energies and degeneracies for three to six orbitals.

[`scientific_sp2k_fundamental`](validate_sp2k_fundamental.py) checks the input
of the symplectic Kondo model against physical lead fermions and explicit
impurity generators; see [the
report](SP2K_FUNDAMENTAL.md#physical-finite-chain-reference).
[`scientific_sp6_fixed_point`](validate_sp6_fixed_point.py) runs 32 bath sites
at $\Lambda=4$ and `keepenergy=8`. On bath lengths 25–32 it checks for one Sp(6)
singlet ground multiplet with degeneracy 3 on odd lengths and 2 on even lengths.
The parity-averaged, bath-subtracted entropy must agree with
$\ln[(1+\sqrt{5})/2]$ to $5\times10^{-4}$ in units of $k_B$; the measured error
of the truncation is $-2.63\times10^{-4}$.

### Exchange constants in the SP2K reports

The reports and the reference values quote the exchange constant $J_0$ of the
Hamiltonian of the **discretized** band. For the Yoshida discretization
`instantiate` multiplies the physical exchange $J$ in `param` by the correction
$A_\Lambda=\frac{1}{2}\frac{\Lambda+1}{\Lambda-1}\ln\Lambda$ (1.155 for
$\Lambda=4$, 1.207 for $\Lambda=5$, 1.297 for $\Lambda=7$, 1.337 for
$\Lambda=8$). The benchmark programs therefore write $J=J_0/A_\Lambda$ to
`param`. Runs with the same $J_0$ and different $\Lambda$ have different
physical couplings. Compare only universal quantities, such as residual
entropies and scattering amplitudes, between them.

### Kondo Cross-Symmetry Tests

The tests `scientific_spin1_kondo_cross_k1` through
`scientific_spin1_kondo_cross_k5` require `SYM_MORE`. At $S=1$ each compares
`SP2KSU2` with `QS` at $(J_z,J_\perp,D)=(0.20,0.20,0)$ and `SP2KSZ` with `QSZ`
at $(0.24,0.18,0.05)$. NumPy constructs the `QS` and `QSZ` seeds from the Fock
Hamiltonian and creation operators; `instantiate` prepares the symplectic seeds.
All four runs use the same $\Lambda=10$, $z=1$ Yoshida chain and `fixeps=1e-10`.

The tests with $k\le3$ compare complete spectra and thermodynamics through
three sites for $k=1,2$ and two sites for $k=3$. Those with $k=4,5$ compare the
full one-site seed spectrum, then truncate both runs at the excitation energy $0.15$
for the isotropic pair and $0.19$ for the axial pair. This keeps 19 physical
seed states at $k=4$ and 34 at $k=5$. Each solver extends its projected seed
by one site and the test compares all resulting states. Spectra include
physical multiplicities in every total-spin or spin-projection sector summed
over charge. The tests also compare the shell temperature, entropy, heat capacity,
and the longitudinal spin variance $T\chi_z$.

`scientific_spin1_kondo_operators` reads both impurity singlets from `raw.h5`
with `h5dump`. It compares $\mathrm{Tr}(P_E O)$ and
$\mathrm{Tr}(P_E O P_{E'} O)$ over degenerate eigenspaces with Fock ED and with
`QSZ` runs from a separately constructed seed through two sites. The axial
two-channel cases use local fields $B=\pm0.071$, including a complex solver run
and a matched seed truncation at $0.25$. A five-channel seed is checked against
full Fock ED. One-channel isotropic and decoupled cases check the complete
equal-time sums, including elastic weight. The test compares signed unbroadened
FT bins and four Matsubara frequencies, including zero, to the final two-site
Lehmann sum. Only shell zero belongs to the even patching sequence on this
chain. A five-site field run compares expectations and FT bins with `QSZ` across
four matched truncations. The isotropic `SP2KSU2` rank-1 and rank-2 reduced
matrices are checked against the same energy-projector weights and forward
spectra. Separate runs with matched truncation compare `SP2KSU2` with `SP2KSZ`
and axial FDM with `QSZ`. On untruncated chains the axial FDM commutator bins,
greater-function elastic and total weights, and Matsubara values are compared to
the last-shell Fock-space trace. The isotropic cases cover $S=0,1/2,\ldots,3$,
including vanishing tensors of rank greater than $2S$. The axial tests check an
independent quartic splitting at $S=2$ and the constant energy shifts when
$S_z^4$ reduces to a linear combination of $S_z^2$ and the identity at smaller
spins. The fermion tests construct the channel-zero electron and the
spin-exchange vertex directly in the Fock basis. They check both autocorrelators
and their mixed response in signed FT bins, on the Matsubara axis and in the
thermal transport integral, including complex arithmetic and vanishing exchange.
On untruncated chains they also check the reconstruction of both thermal
autocorrelators from the open chain end.

To run these tests together with `scientific_spin1_kondo`:

```sh
ctest --test-dir build -R '^scientific_spin1_kondo($|_operators$|_cross_k[1-5]$)' \
  --output-on-failure --no-tests=error
```

## Two-Site Tensor Spectra

The tests `scientific_qst_tensor_spectrum` and
`scientific_qj_tensor_spectrum` require `SYM_ALL`. They use an
untruncated, flat, three-channel bath with two sites, which is equivalent
to three identical spinful dimers with the hopping $t$ of the analytic
`Z` chain at `z=1`. The integrated weights are compared with the exact values,
allowing for the split between adjacent logarithmic bins:

- `QST` measures the orbital $T_z$ on the first site, with weights
  $\pm\tanh[t/(2T)]$ at frequencies $\pm 2t$. This includes both spin
  components.
- `QJ` measures the spectral function of a normalized $j=3/2$ fermion
  component on the first site, with weight $1/2$ at each of $\pm t$.

These two tests read the stored `data` in `fixtures/tensor_spectra`, generated with
Mathematica. The `_generated` variants (label `mathematica`) and
`nrginit_cpp_{qst,qj}_tensor_spectrum` run the same checks with new input from
`nrginit` and `nrginit++`, calculated from the stored model files.

```sh
ctest --test-dir build -R '^scientific_(qst|qj)_tensor_spectrum($|_generated$)' \
  --output-on-failure --no-tests=error
```

## Discrete self-energy

`scientific_ifg` (`TEST_CHAIN_RKPW=ON`) generates the four ordered SIAM
correlators and the Hartree term from the stored QS template. It checks every
saved bin, the sum of greater and lesser spectra, the Matsubara data of the
solver, the identity between the pole expansion and the estimator without
broadening, and the rejection of noncausal expansions. The reference with 256
states uses the finite-star weight from `instantiate.log` and the chain in
`data`. With truncation it compares shell-local FDM and the exact dynamics of
the same projected Hamiltonian. The occupation, double occupancy and Hartree
term in `customfdm` must agree with the complete projected Lehmann sum.

`fdm_identity` belongs to the default test suite. It uses an isolated Anderson
atom with zero-energy bath sites. Successive shells discard the doubly occupied
and empty impurity states. At each `fdmexpvn` it checks $\langle I\rangle=1$,
the exact atomic occupations and the global charges, including the contribution
of the maximally mixed environment.

```sh
cmake --build build --target nrg nrginit++ adapt instantiate nrg-selfenergy workflow_self_energy workflow_matrix --parallel 2
ctest --test-dir build -R '^(fdm_identity|scientific_ifg|solver_workflow_(self_energy(_cli)?|matrix))$' --no-tests=error --output-on-failure
```

`solver_workflow_self_energy_cli` also checks the layout of HDF5 input when h5py is
available.

These tests check the [extraction of poles](../../docs/docs/discrete-ifg.md)
from a given set of bins. To assess physical accuracy, compare with [CT-HYB on
the Matsubara axis](#eight-twist-siam-and-ct-hyb), the [low-temperature
fixed-point spectrum](#low-temperature-fermi-liquid-coefficient) or [exact
finite-chain dynamics](#square-root-fdm-studies). See the [recommendations by
observable](../../docs/docs/siam-self-energy.md#recommendations-by-observable).

### Processing orders

The estimator can be evaluated before or after broadening, and for each twist or for
averaged correlators. To compare all four orders, run:

```sh
python3 -B test/scientific/benchmark_ifg.py build --points 48 --jobs 3
```

The program creates an `ifg-orders-*` directory in the build tree with the
inputs, solver outputs, `reference.json` of each twist, logs, pole files and
sampled self-energies. `summary.jsonl` includes inapplicable and rejected cases;
inspect the reasons before comparing results. `points` is the number of
logarithmic samples per sign. `mats_rms` compares the trapezoidal spectral
integral with the mean over twists of direct IFG on 16 Matsubara frequencies; it
includes mesh and broadening errors. `identity_error` tests the raw pole
expansion against its own estimator on the same bins. For the two short chains
`ed_rms` uses the mean untruncated ED self-energy as reference. `projected_rms`
uses full-excitation IFG on the projected Hamiltonian. The corresponding
`*_pole_rms` errors bypass broadening and quadrature. For these chains and the
asymmetric square-root FDM case, IFG is repeated on a doubled grid. Times and
peak memory refer to `nrg-selfenergy` and are recorded on Unix only.

For the [real-frequency line
shape](../../docs/docs/discrete-ifg.md#real-frequency-line-shape), set `orders`
to the `ifg-orders-*` directory printed by `benchmark_ifg.py`. The following
comparison requires SciPy. It uses the two short-chain cases and their
unbroadened `poles.dat` files.

```sh
python3 -B test/scientific/ifg_lineshape.py "$orders" > "$orders/finite-chain.dat"
```

Use the same `--points` value as for `benchmark_ifg.py` to locate the pole files.
The [table](../../docs/docs/data/siam/finite-chain.dat) compares the damping
with the mean of the two untruncated ED Dyson spectra at Gaussian widths
$\eta=T,2T,4T$. `relative_error` and `coarse_error` are integrated absolute
errors divided by the integrated reference on the same interval. The
last column gives the minimum signed damping on the fine mesh.

### Semicircular SIAM

For the [semicircular SIAM comparison](https://arxiv.org/html/2605.04974v2),
use SciPy in addition to the test dependencies. Download
`Figs1-2_SIAM-low-energy.zip` from [Zenodo](https://zenodo.org/records/22829586).
The script verifies its checksum. Use `--keep` without values to analyze only the
published data, or omit `--published` to analyze only local runs.

```sh
python3 -B test/scientific/ifg_low_energy.py build --published Figs1-2_SIAM-low-energy.zip --keep 160 400 800 --jobs 3
```

`ifg-semicircle-*/summary.json` records the fitting windows, regularization
scales, individual twists, fits omitting one twist at a time, results from
pooled correlators and rejected spectra. It checks the pooling correction on the
Matsubara grid against the mixed-correlator covariance. The local calculation
uses $D=1$, $U=2$, $\epsilon_d=-1$, $\Gamma(\omega)=\sqrt{1-\omega^2}/2$,
$\Lambda=1.7$, four twists, `Nmax=48` and $T=2\times10^{-5}$. See the
[semicircular SIAM results](../../docs/docs/discrete-ifg.md#semicircular-siam)
for the sensitivity to truncation, pooling and the fit interval.

### Bath of a DMFT iteration

To use a saved iteration of the DMFT program Jamova for one orbital, with both
mixed correlators, add
`--fixed-bath /path/to/snapshot --nz 2 --temperature 0.01 --alpha 0.3` to the
command `benchmark_ifg.py`. The values must agree with `param.loop` of that
iteration. This mode uses the mesh in `mesh.used.dat`, `SigmaHd`, the
peak-frequency kernel and `broaden_gamma=0.2`. It does not write into the saved
iteration.

### Eight-twist SIAM and CT-HYB

The [finite-temperature comparison](../../docs/docs/siam-self-energy.md) uses
direct FDM Matsubara data at $T=10^{-3}D$ for the primary FG and IFG test. The
comparison of broadening widths uses the same saved bins for each processing
order. Use a new `work` path and a build with the targets listed
[above](#discrete-self-energy). The scripts use Python 3.10 or later with NumPy;
plotting also needs Matplotlib >=3.7. For Monte Carlo, use a separate
environment with `triqs=4.0.2`, `triqs_cthyb=4.0.1`, `triqs_ctseg=4.0.1` and
NumPy (tested with Python 3.12). Only the `ifg_cthyb.py` commands require this
environment. For example, with Conda:

```sh
conda create -p "$PWD/build/qmc" -c conda-forge python=3.12 numpy \
  triqs=4.0.2 triqs_cthyb=4.0.1 triqs_ctseg=4.0.1
qmc="$PWD/build/qmc/bin/python"
```

Run from the repository root. Set `jobs` to the number of processes the
computer can run at the same time. Keep the directories of the two runs with
other values of `keepenergy` next to `work` with the indicated suffixes. The full
calculation includes 48 NRG runs, 416 Monte Carlo replicas and a
separate 48-replica check. The Monte Carlo runs alone took about
4.1 hours of serial computing time on arm64 macOS.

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

`standard/` and `sqrt/` contain every solver input, log, `customfdm`, four
untrimmed spectra and four direct Matsubara files. The runs with other values of
`keepenergy` use the same eight baths. `poles/` stores the self-energies sampled
by `nrg-selfenergy`, pole expansions and rejections. `axes/` stores direct
observables and the independent real-frequency quadrature. Its file names give
contraction, mesh size, log-Gaussian width, crossover frequency in units of
temperature and half-width of the frequency interval. `check_ifg_siam.py` checks
the finite-Hamiltonian sums, bath, normalization, covariance, mesh refinement,
analytic estimates and the missing term of `ifg-im`. Passing `--cli` also runs
the slower comparison with the Steffen rule for the Kramers–Kronig transform.

Each `qmc/SOLVER/BATH/NNN.npz` holds one serial TRIQS replica. Bath 0 is the
continuum, 1 through 8 are the individual `data` files. Keep these archives:
`config` records the seed and settings; `delta`, `g_tau` and `g_iw` retain the
input and spin-resolved output. The segment runs also store `f_tau` and `f_iw`.
`--replicas` and `--chain-replicas` are exclusive upper indices. The second
batch starts at `--first` with new seeds and longer equilibration. The separate
`check-z7/` sample uses indices 24–71. To reproduce only the main comparison,
omit that sample and `--check-z7`. It does not enter the mean over the eight
chains.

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

The [low-temperature benchmark](../../docs/docs/siam-fermi-liquid.md) compares
the frequency and thermal slopes of the scattering rate with an estimate from
the excitation energies. It uses the same model, build, and TRIQS environment as
the [eight-twist comparison](#eight-twist-siam-and-ct-hyb). Install SciPy in the
analysis environment as well. The two studies share no results. Use a new `fl`
directory; the analysis scripts also require new output directories. Run from
the repository root.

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

The first six temperatures require 96 runs, the checks of `keepenergy`, chain
length and bin width another 28, and the matched point at $\beta=30000$ another 16.
These 140 runs took about 2.6 hours of serial computing time and up to about 0.8
GB per process at `keepenergy=12` on arm64 macOS. `--ratio` has the meaning of
`Tmin_ratio` of the initializer. `--flow` stores the lowest multiplets on each
shell for the independent fixed-point calculation. The direct FDM files supply
three positive Matsubara points. `--cli` checks the Gaussian convolution of each
discrete estimator against its explicit pole expansion for the last twist.
`--thermal` selects the higher temperatures for the difference from $T=10^{-6}$
at fixed Gaussian width. `extrapolated.dat` also gives the frequency slopes
after extrapolating each temperature pair linearly in $T^2$ to zero. The table
for `keepenergy=12` includes only the square-root contraction at the higher
temperature. To reproduce the figures without running either solver, use
`docs/docs/data/siam-fl` as the first argument of `plot_ifg_fl.py`.

To compare [estimates of the quasiparticle
weight](../../docs/docs/siam-fermi-liquid.md#quasiparticle-weight) from one and
three direct Matsubara points, use the public flat-band tables or substitute
`"$fl/results"` for `docs/docs/data/siam-fl`. The first command below needs no
solver run. To reproduce the combined
[table](../../docs/docs/data/siam-fl/quasiparticles.dat), set `semi` to the
directory printed by `ifg_low_energy.py` for `--keep 160 400 800`.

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

The 44 runs took about 3.1 hours of serial computing time. The following checks
with one random-number stream each are not part of the ensembles. The first two
commands use identical random numbers in different energy units. The last two
test equilibration at $\beta=10^5$.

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
run. `replicas.json` contains the full configurations, Matsubara data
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

For new runs, enable `SYM_MORE` for SPSU2 and install h5py in the
analysis environment. Use new paths under the build tree. Run from
the repository root with one BLAS thread per process. The 315 pairs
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
index and requested number of kept multiplets. Degenerate levels may increase
the number kept. The short chains use 150 bins per decade and
`emin=1e-7`; the longer ones use 1,200 and `emin=1e-11` except for
the doubled-resolution controls. `data` is identical between paired
runs; the reference reads the actual finite chain.

`fdm_poles.py` measures the IFG weight by contour integration before and after
binning, then checks the sum of extracted residues. It records failed
extractions and tests the [underflow of
residues](../../docs/docs/fdm-sqrt.md#underflow-in-saved-residues) on separate
copies. The copies without these residues are for diagnosis only.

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
