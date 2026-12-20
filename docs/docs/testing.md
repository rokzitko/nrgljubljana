# Testing

The project uses a mix of unit tests, executable regression tests, tool tests, and Mathematica-dependent integration suites.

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

With both symmetry build sets enabled, 30 symmetry types have prepared
solver regressions. `SP2KSU2` and `SP2KSZ` add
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
| Physics settings | Prepared cases exercise changes to `Lambda`, `z`, `bandrescale`, `T`, `betabar`, truncation, projection, patching, binning, and broadening. The independent SIAM tests check both rescaled and absolute energies. Checkpoint regressions compare resumed and uninterrupted physical outputs. |
| Response files | Strict references cover the FT, DM-NRG, CFS and FDM families, including Matsubara and signed greater/lesser files. The kept-state tests check CHIT and the three transport moments analytically. The scientific tensor tests check `orbspin` and `specq` signed bin weights on a two-site chain. |
| Tables and diagnostics | Strict comparisons cover `td`, `custom`, `tdfdm`, `customfdm`, `annotated.dat`, `energies.nrg`, `absolute_energies.dat`, `report.nrg`, and `subspaces.dat`. The state-vector validator also checks dimensions, energies and orthonormality. |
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
from the legacy initializer. Enable `SYM_MORE` and `SYM_ALL` for the
extended and full symmetry coverage.

```sh
cmake --build build --parallel 2
ctest --test-dir build -L '^nrginit-cpp$' --output-on-failure --no-tests=error
```

<a id="mathematica-dependent-suites"></a>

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

## Long Tests

Long-running suites are gated behind `-DTEST_LONG=ON`.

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

`TEST_CHAIN_QUALIFICATION_EXTENDED=ON` separately enables the larger numerical
acceptance sweep. It defaults OFF and is not enabled by `TEST_LONG`. On the
tested GCC/x86-64 build, RKPW hop index 19 of the exact `gap_large_lambda` case
has relative error around `4.35e-12`. Only this hop's relative-error miss is a
non-blocking advisory; all other hops/onsites, finite/positive checks, and
independent reference convergence remain fatal. Legacy is unchanged. The
unchanged `2e-12` is a provisional engineering target reused from earlier tests,
not a theoretical/paper bound or demonstrated physics requirement.

The report contract records the hop as `known_gap_hop` (`gated=0`), prints
`ADVISORY` on exceedance, and counts exceeding frontend rows (including repeats)
in JSON `advisories`. `passed-with-advisories` requires completed real execution
with advisories and no fatal failures or skips, never a no-op. Platform rounding
may meet the target without an advisory. There is no global tolerance relaxation,
`WILL_FAIL` inversion, numerical fix, or production-default change. Success
neither proves a universal `2e-12` bound nor recommends a default switch. The
exact tuple, full report contract, commands and measured limit are documented
in `test/CHAIN_QUALIFICATION.md`.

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
# License-free scientific coverage, even if regeneration tests are registered:
ctest --test-dir build -L '^scientific$' -LE '^chain-generation$' \
  --output-on-failure --no-tests=error
# Independently regenerated RKPW coverage, when its gates are enabled:
ctest --test-dir build -R '^scientific_prepare_.*_rkpw$' \
  --output-on-failure --no-tests=error
```

See the [scientific suite guide](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/README.md)
for Python requirements, model conventions, and validation limits.

## Local Commands

Build and run the default test suite:

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/nrgljubljana/
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Useful focused runs from `CONTRIBUTING.md`:

```sh
ctest --test-dir build --output-on-failure -R '^(store|test_clean|test0_clean)$'
ctest --test-dir build --output-on-failure -R '^(adapt|nrgchain)'
ctest --test-dir build --output-on-failure -R '^(test_dmnrg_only|test_fdm_only|test65_algorithms_mats)$'
```

## CI Coverage

The current CI (`.github/workflows/build.yml`) exercises:

- Linux and macOS build matrices
- sanitizer builds (ASan/UBSan, Debug): weekly and on manual dispatch only, because the full suite takes several hours
- static analysis builds
- documentation builds

All jobs of `build.yml` also run weekly (Mondays 02:00 UTC), and the conda packaging
workflow (`conda.yml`) weekly on Mondays 04:00 UTC, to detect changes in dependencies
and runner images between pushes. Scheduled runs use the default branch.

The CI setup is strict enough that it also catches test harness issues such as shared workdir races and platform-specific exception or filesystem behavior.
