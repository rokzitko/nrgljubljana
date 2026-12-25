# Testing

The project uses unit tests, regression tests of the solver and of the tools,
tests of the initializers, and comparisons with independent exact solutions.
This page describes the suites and how to select them. The harness, the comparison of
output files and the rules for new test cases are in the
[test guide](https://github.com/rokzitko/nrgljubljana/blob/master/test/README.md).

## Running The Tests

After [building](getting-started.md#build), run the default suite:

```sh
ctest --test-dir build -j 4 --output-on-failure --timeout 3600 --no-tests=error
```

A name (`-R`) or a label (`-L`) selects a part; `-N` only lists the tests:

```sh
ctest --test-dir build --output-on-failure --no-tests=error -R '^(store|test_clean|test0_clean)$'
ctest --test-dir build --output-on-failure --no-tests=error -R '^(adapt|nrgchain)'
ctest --test-dir build --output-on-failure --no-tests=error -R '^(test_dmnrg_only|test_fdm_only|test65_algorithms_mats)$'
ctest --test-dir build -N -L '^scientific$'
```

| Label | Tests |
| --- | --- |
| `nrginit-cpp` | Native initializer: evaluator, models, templates and the solver runs that follow; `nrginit-cpp-complex` and `nrginit-cpp-dmft` are parts of it |
| `conventions` | Agreement between symmetry types |
| `scientific` | Independent exact solutions; needs `TEST_SCIENTIFIC=ON` |
| `autosym`, `autosym-chain` | Local models checked against occupation-space spectra; parts of `scientific` |
| `tdnrg` | Time-dependent NRG |
| `adaptive-broadening` | Adaptive broadening |
| `matrix-discretization` | Matrix-valued Wilson chains |
| `chain-qualification` | [Accuracy of the chain coefficients](#scalar-mapping-qualification) |
| `chain-legacy`, `chain-rkpw` | [Tests of each tridiagonalization method](#independent-chain-backends) |
| `chain-fixed-seed`, `chain-preparation`, `chain-generation` | Chain tests with a stored seed, with a seed generated anew, and generation only |
| `diagnostics`, `flowviewer` | Convergence diagnostics, `autotune`, and the flow viewer |
| `mathematica` | Tests that start a Wolfram kernel |

These options of `cmake` decide which suites exist. A suite whose
conditions are not met is absent from the list and is not reported as skipped.

| Condition | Suites |
| --- | --- |
| `Build_Tests=ON` (default) | All |
| `SYM_MORE=ON`, `SYM_ALL=ON` (default) | Tests of the corresponding symmetry types |
| `TEST_SCIENTIFIC=ON` | [Scientific validation](#scientific-validation); Python 3.10 or newer, NumPy 1.26 or newer, below 3 |
| `TEST_LONG=ON` | Long regression tests |
| Wolfram kernel found, `NRGLJUBLJANA_ENABLE_MATHEMATICA=ON`, `SYM_ALL=ON` | [Legacy initializer](#legacy-mathematica-suites) |
| `TEST_CHAIN_LEGACY=ON`, `TEST_CHAIN_RKPW=ON` (default) | Tests of the two tridiagonalization methods |
| `TEST_CHAIN_CROSSCHECK=ON` | Direct comparison of the two methods |
| `TEST_CHAIN_QUALIFICATION_EXTENDED=ON` | Extended accuracy tests |

## Unit Tests

`test/unit/` contains focused C++ tests for:

- parameter parsing
- eigenspectrum containers
- operator storage
- workdir behavior
- subspace and symmetry helpers
- numerical utilities
- file I/O and HDF5 persistence

These tests are built as individual binaries and run through CTest.

## Regression Tests For `nrg`

The `test/c++/`, `test/c++sym_basic/`, `test/c++sym_more/`, `test/c++sym_all/`, and related directories exercise the full executable on prepared `param` and `data` inputs and compare outputs against reference results.

This is where end-to-end behavior across many symmetry types is checked.
The `test/c++sym_conventions/` cases solve the same physical problem with
different symmetry types and compare against shared references, which fixes the
conventions that must agree between symmetry types (see
[Symmetry Framework](symmetry-framework.md#conventions-shared-by-all-symmetry-types)).
The `chain-fixed-seed` cases select a runtime reconstruction backend while
retaining the same committed seed; they do not test matched-backend seed
generation. Separate `chain-preparation` cases regenerate `data` before running
the solver and require Mathematica.

### Solver Coverage And Limits

All 38 symmetry types are compared with exact diagonalization by the separate program
[`symmetry_verification`](https://github.com/rokzitko/nrgljubljana/blob/master/symmetry_verification/REPORT.md),
and most also have prepared solver regressions. `SP2KSU2` and `SP2KSZ` add
end-to-end runs in the opt-in scientific suite, including cross-symmetry
comparisons with `QS` and `QSZ` for ranks 1 through 5. Independent Fock-space
checks cover both symplectic types through rank 6, including every overscreened
spin $0<2S<k$ for $k=2,\ldots,6$.
`SP2KGSU2` adds grouped exchange tests for the five-channel partitions
`5`, `4 1`, `3 2`, `3 1 1` and `2 2 1`, and independent checks of spin,
exchange and fermion responses on short chains.
For `SP2KGSZ`, tests resolve the spectra in individual spin projections,
including nonzero single-ion anisotropy in the `3 2` partition.

| Area | What the tests check |
| --- | --- |
| Hamiltonians | The convention suite compares thermodynamics, expectation values and spectra across symmetry types. It includes complex pairing, nonzero anomalous hopping, polarized and channel-mixing chains, and interleaved steps. The `mixchain_u1_rotation` test checks the sign of spin mixing through a rotated observable. |
| Physics settings | Prepared cases exercise changes to `Lambda`, `z`, `bandrescale`, `T`, `betabar`, truncation, projection, patching, binning, and broadening. Multiplying all energies and `bandrescale` by the same number must change only the unit of the results; the test runs with both initializers. `instantiate` with a template of `nrginit` is compared with direct generation for several `Gamma`, `z`, `bandrescale` and discretization schemes. The coupling constants of the symplectic models are compared with those of `nrginit++`, and the period averages of Floquet runs with the solution of the one-particle problem. The independent SIAM tests check both rescaled and absolute energies. Checkpoint regressions compare resumed and uninterrupted physical outputs. |
| Response files | Strict references cover the FT, DM-NRG, CFS and FDM families, including Matsubara and signed greater/lesser files. The kept-state tests check CHIT and the three transport moments analytically. The scientific tensor tests check `orbspin` and `specq` signed bin weights on a two-site chain. |
| Tables and diagnostics | Strict comparisons cover `td`, `custom`, `tdfdm`, `customfdm`, `customfloquet`, `annotated.dat`, `energies.nrg`, `absolute_energies.dat`, `report.nrg`, and `subspaces.dat`. The state-vector validator also checks dimensions, energies and orthonormality. |
| Spectral bin files | Native `.bin` widths, bin order, and signed weights have direct checks for both solver scalar types. Adaptive tests check HDF5 metadata, sensitivity and elastic weights, and parity between the ordinary HDF5 bins and actual `.bin` output. |

Coverage is sampled per feature. `NNtanh`, `keepall`, and the shifted bin
grid have focused unit checks. `fdm_identity` checks the partition function,
energy, free energy, entropy and heat capacity after `fdm_cutoff` excludes a
populated shell of a decoupled impurity. It also tests the elastic weight of
local and global correlators. The HDF5
regressions check readability and finite datasets, with thinner coverage of
the exact contents selected by flags such as `h5ops`. The default suite runs
historical reference cases, while independent exact results exercise a
smaller set of model and parameter combinations.

## Tool Tests

`test/tools/` contains standalone tool coverage. These tests are useful when changing parsing, I/O, or command-line behavior in `tools/`.

## Native initializer tests

The `nrginit-cpp` suite covers the Wolfram evaluator, SNEG expressions,
local model and basis hooks, and seed, template, and solver regressions.
It runs without Mathematica, including comparisons to archived seeds
from the legacy initializer.

```sh
ctest --test-dir build -L '^nrginit-cpp$' --output-on-failure --no-tests=error
```

## Legacy Mathematica suites

Several suites depend on Mathematica being available during configuration:

- `test/nrginit/`
- `test/nrginit_spsu2/`
- `test/nrginit+nrgrun/`
- `test/models/`
- `test/templates/`

These cover the higher-level initialization and generated-input workflow.
The tests load NRG modules from the checkout and staged fixtures, not from
`~` or `~/nrg`. Whenever a kernel is available, `nrginit_module_isolation`
checks this in the main kernel and both adaptive probes without changing
`HOME` for license discovery.

All four configuration conditions must be satisfied for these suites to be
registered: `Build_Tests=ON`, `SYM_ALL=ON`,
`NRGLJUBLJANA_ENABLE_MATHEMATICA=ON`, and successful Mathematica discovery.
The Conda recipe additionally defaults its
`nrgljubljana_enable_mathematica` and `nrgljubljana_build_tests` variants to
`OFF`; CMake kernel hints do not override those recipe variants.

## Scalar Mapping Qualification

`scalar_chain_qualification_legacy` and `scalar_chain_qualification_rkpw`
independently compare the tool and real/complex runtime wrappers against a
precision-converged mathematical oracle. The compact cases cover non-flat
power-law, asymmetric and bounded hard-gap stars. A separate cutoff study
distinguishes accurate reconstruction of a finite star from omitted-shell
error. Every requested hopping is checked relatively, including the tail;
onsite errors use a local chain scale.

```sh
cmake --build build --target scalar_chain_qualification --parallel 2
ctest --test-dir build -R '^scalar_chain_qualification_(legacy|rkpw|report_(legacy|rkpw))$' \
  --output-on-failure --no-tests=error
```

`TEST_CHAIN_QUALIFICATION_EXTENDED=ON` adds a larger set of cases; it is
independent of `TEST_LONG`. The relative accuracy required of each hopping is
$2\times10^{-12}$, a target chosen for the tests and not a bound that follows
from theory. There is one known exception: for the case
`gap_large_lambda` the RKPW method can miss the target at the hop with index 19, with a relative error of
$4.35\times10^{-12}$ on the tested x86-64 build. This is reported as `ADVISORY` and does not
fail the test. All other deviations do. The exact case, the format of the report
and the commands are in the
[qualification guide](https://github.com/rokzitko/nrgljubljana/blob/master/test/CHAIN_QUALIFICATION.md).

With `TEST_SCIENTIFIC=ON`, `scientific_star_*_legacy` and
`scientific_star_*_rkpw` additionally qualify a four-pole asymmetric,
noninteracting impurity model across `nrgchain`, runtime reconstruction,
full `instantiate`, and fresh Mathematica initialization when available.
They check nonzero bath onsites, coupling normalization, `Ninit=1` seed and
prefix spectra, and both components of the impurity Green function against
an independent reference. Legacy uses a strict three-site mathematical
prefix; RKPW checks the complete finite star. Prepared seeds and symbolic
templates allow the first three frontends to run without Mathematica.

`TEST_SCIENTIFIC_STAR_EXTENDED=ON` expands physical units, temperature, and
solver-energy conventions. It is distinct from the numerical acceptance gate
above. Build `nrg nrgchain instantiate` before running these scientific tests.
See `test/scientific/STAR.md` for their provenance and independence contracts.

## Independent Chain Backends

Scalar-chain producers use separate `base_legacy` and `base_rkpw` test names
and workdirs, sharing only immutable source fixtures and references. For
example, use `nrginit0_minimal_rkpw`, `test46_adapt_prepare_rkpw`, or the
dedicated `nrginit_pipeline_rkpw` (formerly `nrginit_rkpw_pipeline`).

`TEST_CHAIN_LEGACY` and `TEST_CHAIN_RKPW` both default to `ON`. Configure with
`-DTEST_CHAIN_LEGACY=OFF -DTEST_CHAIN_RKPW=ON` to retain only independent RKPW
coverage. A `chain-rkpw` test does not invoke the production legacy backend or
consume another test's generated outputs; deleting legacy registrations must
retain shared fixtures, references, and staging helpers. `chain-legacy` has the
corresponding independent meaning. Production selectors still default to
`tri=old` and `tridiag_method=lanczos`.

Optional `TEST_CHAIN_CROSSCHECK=ON` requires both backends enabled. These tests
carry `chain-crosscheck`, `chain-uses-legacy`, and `chain-uses-rkpw`, not the
independent backend labels. Neutral default-policy tests inspect parsing or
dispatch without executing a chain backend.

```sh
ctest --test-dir build -N -L '^chain-rkpw$'
ctest --test-dir build -L '^chain-rkpw$' --output-on-failure --no-tests=error
# Only after explicitly enabling crosschecks and both backends:
ctest --test-dir build -L '^chain-crosscheck$' --output-on-failure --no-tests=error
```

Use `ctest -N` to check coverage after applying the Mathematica, symmetry, long,
and scientific gates, rather than relying on a fixed total. The repository's
[test guide](https://github.com/rokzitko/nrgljubljana/blob/master/test/README.md#independent-chain-backends)
records the source-case inventory and the `ChainBackendTests.cmake` /
`chain-backend.pl` input-only staging contract. Backend tests do not regenerate
golden references.

## Scientific Validation

`TEST_SCIENTIFIC=ON` adds independent checks, including 12 SIAM prepared-data
runs against exact diagonalization. With Mathematica and `SYM_ALL`, three
additional SIAM fixture-generation tests per enabled backend run the four
temperature and energy-mode checks against the same oracle using fresh
candidates. The QST and QJ tensor tests also have independently regenerated
variants when Mathematica is available.

The [truncated-chain tests](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/README.md#truncated-chain-spectra-and-thermodynamics)
compute spin-resolved Lehmann sums independently of the saved references.
They check real-frequency spectra, signed greater and lesser weights,
Matsubara responses, FDM thermodynamics and two-channel charge identities.
`SYM_MORE` adds complex DM-NRG and superconducting charge checks.

The [AutoSym regressions](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/AUTOSYM.md)
start from local model sources and check both the seed and the first complete
shell against independent occupation-space spectra, thermodynamics and
response functions. The `autosym-chain` group extends the Anderson models
to test repeated truncation, FDM shell weights and the noninteracting
Green function against the exact finite chain and flat-band continuum.
The native tests use the inputs shipped with this repository.

```sh
# Prepared inputs and independent shell sums, using only the nrg target:
ctest --test-dir build -R '^scientific_lehmann_' --output-on-failure --no-tests=error
# Local models with nrginit++ and each enabled chain algorithm:
ctest --test-dir build -L '^autosym$' -L '^nrginit-cpp$' \
  --output-on-failure --no-tests=error
# Scientific coverage without a Wolfram kernel, even if CMake has found one:
ctest --test-dir build -L '^scientific$' -LE '^mathematica$' \
  --output-on-failure --no-tests=error
# Independently regenerated RKPW coverage, when its gates are enabled:
ctest --test-dir build -R '^scientific_prepare_.*_rkpw$' \
  --output-on-failure --no-tests=error
```

See the [scientific suite guide](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/README.md)
for Python requirements, model conventions, and validation limits.

## CI Coverage

The current CI (`.github/workflows/build.yml`) exercises:

- Linux (GCC 12 and 14, Clang 15 and 18; x86-64 and arm64) and macOS 15 and 26, with
  OpenBLAS, MKL (32-bit and 64-bit integers) and Accelerate
- the scientific tests, in two of the Linux jobs
- a build with CUDA
- sanitizer builds (ASan/UBSan, Debug): weekly and on manual dispatch only, because the full suite takes several hours
- static analysis builds
- documentation builds

All jobs of `build.yml` also run weekly (Mondays 02:00 UTC), and the conda packaging
workflow (`conda.yml`) weekly on Mondays 04:00 UTC, to detect changes in dependencies
and runner images between pushes. Scheduled runs use the default branch.
