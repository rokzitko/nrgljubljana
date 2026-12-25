# Testing

The test suite contains unit tests, regression tests of the solver and of the tools, tests of the
initializers, and comparisons with independent exact solutions. This page describes the suites and how to
select them. The runners, the comparison of output files and the rules for new test cases are in the [test
guide](https://github.com/rokzitko/nrgljubljana/blob/master/test/README.md).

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
| `nrginit-cpp` | `nrginit++`: evaluator, models, templates and the solver runs that follow; `nrginit-cpp-complex` and `nrginit-cpp-dmft` are parts of it |
| `conventions` | Agreement between symmetry types |
| `scientific` | Independent exact solutions; needs `TEST_SCIENTIFIC=ON` |
| `autosym`, `autosym-chain` | Local models checked against occupation-space spectra; parts of `scientific` |
| `tdnrg` | Time-dependent NRG |
| `adaptive-broadening` | Adaptive broadening |
| `matrix-discretization` | Matrix-valued Wilson chains |
| `chain-qualification` | [Accuracy of the chain coefficients](#scalar-mapping-qualification) |
| `chain-legacy`, `chain-rkpw` | [Tests of each tridiagonalization method](#independent-chain-backends) |
| `chain-qualification-extended` | Extended accuracy tests |
| `chain-crosscheck`, `chain-uses-legacy`, `chain-uses-rkpw` | Direct comparison of the two methods |
| `chain-fixed-seed` | `nrg` calculates the chain and starts from a stored seed; this does not test the generation of the seed |
| `chain-preparation` | Regression cases of the solver whose `data` is generated anew from the original input |
| `chain-generation` | Comparisons with independent results that generate the seed and the chain anew |
| `diagnostics`, `flowviewer` | Convergence diagnostics, `autotune`, and the flow viewer |
| `mathematica` | Scientific tests that start a Wolfram kernel. The [suites of `nrginit`](#legacy-mathematica-suites) do not have this label |

These options of `cmake` decide which suites exist. A suite whose
conditions are not met is absent from the list and is not reported as skipped.

| Condition | Suites |
| --- | --- |
| `Build_Tests=ON` (default) | All |
| `SYM_MORE=ON`, `SYM_ALL=ON` (default) | Tests of the corresponding symmetry types. In every suite the cases whose `symtype` is not compiled are absent |
| `TEST_SCIENTIFIC=ON` | [Scientific validation](#scientific-validation); Python 3.10 or newer, NumPy 1.26 or newer, below 3 |
| `TEST_SCIENTIFIC_STAR_EXTENDED=ON` | The [finite-star tests](#scalar-mapping-qualification) in further units, temperatures and energy conventions; needs `TEST_SCIENTIFIC=ON` |
| `TEST_LONG=ON`, `SYM_ALL=ON` | Long regression tests |
| Wolfram kernel found, `NRGLJUBLJANA_ENABLE_MATHEMATICA=ON`, `SYM_ALL=ON` | [Suites of `nrginit`](#legacy-mathematica-suites) |
| `TEST_CHAIN_LEGACY=ON`, `TEST_CHAIN_RKPW=ON` (default) | Tests of the two tridiagonalization methods |
| `TEST_CHAIN_CROSSCHECK=ON` | Direct comparison of the two methods; needs both preceding options |
| `TEST_CHAIN_QUALIFICATION_EXTENDED=ON` | Extended accuracy tests |

## Unit Tests

`test/unit/` contains C++ tests, one program for each file, of parameter parsing, eigenspectra, operators, the
workdir, subspaces and symmetry types, numerical functions, text files and HDF5 output.

## Regression Tests For `nrg`

`test/c++/`, `test/c++sym_basic/`, `test/c++sym_more/`, `test/c++sym_spsu2/`, `test/c++sym_all/` and
`test/complex/` run `nrg` on prepared `param` and `data` files and compare the output with reference results.
The `test/c++sym_conventions/` cases solve the same physical problem with different symmetry types and compare
against shared references, which fixes the conventions that must agree between symmetry types (see [Symmetry
Framework](symmetry-framework.md#conventions-shared-by-all-symmetry-types)).

### Solver Coverage And Limits

All 38 symmetry types are compared with exact diagonalization by the separate program
[`symmetry_verification`](https://github.com/rokzitko/nrgljubljana/blob/master/symmetry_verification/REPORT.md),
and most also have prepared solver regressions. For `SP2KSU2` and `SP2KSZ` the scientific suite contains
complete calculations, including comparisons with `QS` and `QSZ` for ranks 1 through 5. Independent Fock-space
checks cover both symplectic types through rank 6, including every overscreened spin $0<2S<k$ for
$k=2,\ldots,6$. `SP2KGSU2` adds grouped exchange tests for the five-channel partitions `5`, `4 1`, `3 2`,
`3 1 1` and `2 2 1`, and independent checks of spin, exchange and fermion responses on short chains. For
`SP2KGSZ`, tests resolve the spectra in individual spin projections, including nonzero single-ion anisotropy
in the `3 2` partition.

| Area | What the tests check |
| --- | --- |
| Hamiltonians | The convention suite compares thermodynamics, expectation values and spectra across symmetry types. It includes complex pairing, nonzero anomalous hopping, polarized and channel-mixing chains, and interleaved steps. The `mixchain_u1_rotation` test checks the sign of spin mixing through a rotated observable. |
| Physics settings | Prepared cases vary `Lambda`, `z`, `bandrescale`, `T`, `betabar`, truncation, projection, patching, binning, and broadening. Multiplying all energies and `bandrescale` by the same number must change only the unit of the results; the test runs with both initializers. `instantiate` with a template of `nrginit` is compared with direct generation for several `Gamma`, `z`, `bandrescale` and discretization schemes. The coupling constants of the symplectic models are compared with those of `nrginit++`, and the period averages of Floquet runs with the solution of the one-particle problem. The independent SIAM tests check both rescaled and absolute energies. Checkpoint regressions compare resumed and uninterrupted physical outputs. |
| Response files | Reference results cover the FT, DM-NRG, CFS and FDM families, including Matsubara and signed greater/lesser files. The kept-state tests check CHIT and the three transport moments analytically. The scientific tensor tests check `orbspin` and `specq` signed bin weights on a two-site chain. |
| Tables and diagnostics | Reference results cover `td`, `custom`, `tdfdm`, `customfdm`, `customfloquet`, `annotated.dat`, `energies.nrg`, `absolute_energies.dat`, `report.nrg`, and `subspaces.dat`. For `states.nrg` the comparison also checks dimensions, energies and orthonormality. |
| Spectral bin files | Record size, bin order, and signed weights of `.bin` files are checked for real and complex calculations. Adaptive tests check HDF5 metadata, sensitivity and elastic weights, and the equality of the ordinary HDF5 bins and the `.bin` output. |

The tests do not cover every combination of settings. `NNtanh`, `keepall`, and the shifted bin grid have unit
tests. `fdm_identity` checks the partition function, energy, free energy, entropy and heat capacity after
`fdm_cutoff` excludes a populated shell of a decoupled impurity. It also tests the elastic weight of local and
global correlators. The HDF5 regressions check that the files are readable and the numbers finite; the
contents selected by options such as `h5ops` are checked only in part. The default suite compares with stored
results of earlier versions; independent exact results cover a smaller set of models and parameters.

## Tool Tests

`test/tools/` tests the programs in `tools/`: command-line options, input parsing, and results.

## Native initializer tests

The `nrginit-cpp` tests cover the Wolfram Language evaluator, SNEG expressions, local models and bases, seeds,
templates, and the solver results that follow. They run without Mathematica and compare with stored seeds of
`nrginit`. The [test
guide](https://github.com/rokzitko/nrgljubljana/blob/master/test/README.md#native-initializer) lists the cases
by subject.

```sh
ctest --test-dir build -L '^nrginit-cpp$' --output-on-failure --no-tests=error
```

## Legacy Mathematica suites

These suites test `nrginit` and the calculations that start from its `data`:

- `test/nrginit/`
- `test/nrginit_spsu2/`
- `test/nrginit+nrgrun/`
- `test/models/`

They exist only if `Build_Tests=ON`, `SYM_ALL=ON`, `NRGLJUBLJANA_ENABLE_MATHEMATICA=ON`, and CMake has found
Mathematica. In `test/templates/` (`SYM_MORE=ON`), only `template50_template_*` needs the kernel. The Conda
recipe sets its variants `nrgljubljana_enable_mathematica` and `nrgljubljana_build_tests` to `OFF` by default;
CMake options for the location of the kernel do not change this.

The tests load the NRG modules from the source tree and the test directory, not from `~` or `~/nrg`. Whenever
a kernel is available, `nrginit_module_isolation` checks this in the main kernel and in the two additional
kernels that `nrginit` starts for adaptive broadening, without changing `HOME`, which Mathematica needs to
find its license.

## Scalar Mapping Qualification

`scalar_chain_qualification_legacy` and `scalar_chain_qualification_rkpw` compare the chain coefficients of
`nrgchain` and of `nrg` (real and complex) with a reference calculated in high precision. The cases include
power-law and asymmetric hybridization functions and hard gaps. The relative error of every hopping
coefficient is checked, including the tail of the chain; the error of the onsite energies is measured in units
of the local scale of the chain. A separate test distinguishes the error of the tridiagonalization from the
error due to the finite number of star levels.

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

With `TEST_SCIENTIFIC=ON`, `scientific_star_*_legacy` and `scientific_star_*_rkpw` compare a noninteracting
impurity coupled to four asymmetric poles with an independent solution. The chain is calculated by `nrgchain`,
`nrg`, `instantiate`, `nrginit++`, and, when available, `nrginit`. The tests check nonzero onsite energies of
the bath, the normalization of the coupling, the spectra of the seed with `Ninit=1` and of the first shells,
and both components of the impurity Green function. The Lanczos method is tested on the first three sites, the
RKPW method on the complete finite star. Build `nrg nrgchain instantiate nrginit++` before running these
tests. See
[`test/scientific/STAR.md`](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/STAR.md).

## Independent Chain Backends

Tests that calculate a scalar Wilson chain exist once for each tridiagonalization method, with names ending in
`_legacy` (Lanczos, `tri=old`, `tridiag_method=lanczos`) and `_rkpw` (`tri=rkpw`, `tridiag_method=rkpw`), for
example `nrginit0_minimal_rkpw` and `test46_adapt_prepare_rkpw`. The word `legacy_` at the beginning of a name
does not select the method. The two tests of a pair run in separate directories, share the input files and
reference results, and do not use each other's output. The options do not change the defaults of the programs,
`tri=old` and `tridiag_method=lanczos`.

To test only the RKPW method, configure with `-DTEST_CHAIN_LEGACY=OFF -DTEST_CHAIN_RKPW=ON`.

```sh
ctest --test-dir build -N -L '^chain-rkpw$'
ctest --test-dir build -L '^chain-rkpw$' --output-on-failure --no-tests=error
# Only with TEST_CHAIN_CROSSCHECK=ON:
ctest --test-dir build -L '^chain-crosscheck$' --output-on-failure --no-tests=error
```

The comparisons of the two methods have the label `chain-crosscheck`, but neither `chain-legacy` nor
`chain-rkpw`. The [test
guide](https://github.com/rokzitko/nrgljubljana/blob/master/test/README.md#independent-chain-backends)
describes how such pairs are defined.

## Scientific Validation

The tests enabled by `TEST_SCIENTIFIC=ON` compare with independent solutions. The [scientific suite
guide](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/README.md) describes the Python
requirements, the models, and the limits of the validation. The main groups are:

| Tests | Reference |
| --- | --- |
| `scientific_siam_*`: 12 runs of the SIAM with prepared `data` | exact diagonalization |
| `scientific_prepare_*`: the same with `data` generated by `nrginit`, for 4 combinations of temperature and energy mode (needs Mathematica and `SYM_ALL`); `nrginit_cpp_scientific_prepare_*` with `nrginit++` | exact diagonalization |
| tensor operators in `QST` and `QJ`, also with data generated by Mathematica | free two-site bath |
| `scientific_lehmann_*`: [truncated chains](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/README.md#truncated-chain-spectra-and-thermodynamics); spin-resolved real-frequency spectra, signed greater and lesser weights, Matsubara functions, FDM thermodynamics, charge identities for two channels; with `SYM_MORE` also complex DM-NRG and superconducting baths | separately calculated Lehmann sums |
| `*_autosym_*`: [local models](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/AUTOSYM.md), seed and first complete shell | spectra, thermodynamics and response functions in the occupation-number space |
| `autosym-chain`: Anderson models with repeated truncation, FDM weights of the shells, and the noninteracting Green function | exact finite chain and flat-band continuum |

```sh
# Prepared inputs, needs only the program nrg:
ctest --test-dir build -R '^scientific_lehmann_' --output-on-failure --no-tests=error
# Local models with nrginit++ and each enabled chain algorithm:
ctest --test-dir build -L '^autosym$' -L '^nrginit-cpp$' \
  --output-on-failure --no-tests=error
# Without a Wolfram kernel, even if CMake has found one:
ctest --test-dir build -L '^scientific$' -LE '^mathematica$' \
  --output-on-failure --no-tests=error
# Data generated by nrginit with the RKPW method:
ctest --test-dir build -R '^scientific_prepare_.*_rkpw$' \
  --output-on-failure --no-tests=error
```

## CI Coverage

`.github/workflows/build.yml` runs on every push and pull request to `master`:

- Linux (GCC 12 and 14, Clang 15 and 18; x86-64 and arm64) and macOS 15 and 26, with
  OpenBLAS, MKL (32-bit and 64-bit integers) and Accelerate
- the scientific tests, in two of the Linux jobs
- a build with CUDA
- static analysis
- the build of the documentation
- sanitizer builds (ASan/UBSan, Debug), only weekly and on manual start, because the full suite takes several
  hours

All jobs of `build.yml` also run weekly (Mondays 02:00 UTC), and the conda packaging
workflow (`conda.yml`) weekly on Mondays 04:00 UTC, to detect changes in dependencies
and runner images between pushes. Scheduled runs use the default branch.
