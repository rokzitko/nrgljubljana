# Project Structure

## Top-Level Layout

Programs and libraries:

- `c++/`: the solver `nrg` and its library `nrgljubljana_c`
- `nrginit++/`: the initializer `nrginit++`, which writes `data` and templates. `parser.cc` and `evaluator.cc` implement the Wolfram Language subset, `model.cc` and `models/` define the SNEG operations and models, and `seed.cc` writes symmetry-resolved matrices.
- `nrginit/`: the Mathematica initializer `nrginit` and the bundled SNEG library
- `tools/`: standalone programs before and after the NRG calculation, the workflow library (`solver_workflow/`) and the numerical library (`numerics/`)
- `scripts/`: helper scripts for inspecting or aggregating output files
- `hooks/`: examples of compiled observation hooks
- `discretization/`: discretization of matrix-valued hybridization functions with constant phases, with examples for `SL` symmetry

Examples and validation:

- `diagnostics/`: convergence checks for truncation, thermodynamics, $z$ averaging and the Wilson chain
- `tdnrg/`: scripts, examples and comparisons with publications for time-dependent NRG
- `broadening/`: examples of adaptive broadening
- `nrgspawn/`: examples and reference outputs for templates and `tools/instantiate/`
- `symmetry_verification/`: comparison of all symmetry types with exact diagonalization
- `test/`: unit tests, regression tests, tool tests, and Mathematica-driven integration suites

Documentation, build and distribution:

- `docs/`: this documentation; `website/`: the project home page
- `CMake/`, `share/`: CMake modules, installed package metadata and environment files
- `recipe/`: Conda recipe, see `README.conda.md`; `easybuild/`: EasyBuild configuration
- `.github/`: continuous integration and issue templates

## Core Native Code In `c++/`

Most of the solver is in headers, because the code is instantiated for `double` and `std::complex<double>`.
The table follows the flow of a calculation, which is also a suitable order for reading:

| Files | Content |
| --- | --- |
| `nrg.cc`, `nrg-lib.cc` | `main()`; selection of real or complex arithmetic; entry points of the library |
| `nrg-general.hpp` | `NRG_calculation`, the [sequence of the sweeps](runtime-flow.md) |
| `params.hpp`, `read-input.hpp` | [Reading of `param` and `data`](input-and-configuration.md#implementation-in-the-solver) |
| `core.hpp` | [One iteration](iteration-engine.md): Hamiltonian, diagonalization, truncation, recalculation |
| `invar.hpp`, `eigen.hpp`, `operators.hpp`, `subspaces.hpp`, `coef.hpp`, `stats.hpp`, `store.hpp` | [Data structures](data-structures.md) |
| `diag.hpp`, `diag_serial.hpp`, `diag_openmp.hpp`, `diag_mpi.hpp` | LAPACK and cuSOLVER wrappers, choice of the eigensolver, distribution of the subspaces over processes and threads |
| `splitting.hpp`, `truncation.hpp` | Correction of roundoff splittings of degenerate levels, number of kept states |
| `recalc.hpp`, `oprecalc.hpp` | Transformation of the operators to the new basis, choice of the operators to transform |
| `measurements.hpp`, `algo*.hpp`, `spectrum.hpp` | Thermodynamics, expectation values, spectral functions |
| `dmnrg.hpp` | Backward recursion for the density matrices |
| `workdir.hpp`, `output.hpp`, `h5.hpp` | [Workdir](state-and-persistence.md), text files and HDF5 output |
| `symmetry.hpp`, `mk_sym.hpp`, `symmetries.def`, `symmetry/` | [Symmetry types](symmetry-framework.md): interface, construction, registry, classes `sym-*-impl.hpp` |
| `abelian_shell.hpp`, `su2_shell.hpp`, `symplectic.cc` | [Coefficients of the added sites](symmetry-framework.md#coefficient-tables) |

## Standalone Tools In `tools/`

The C++ tools share the code in `common/` and headers in `c++/`. Only `instantiate` is linked with the solver library.

- discretization and calculation of the Wilson chain: `adapt`, `nrgchain`, `mixchain` (matrix-valued hybridization)
- generation of `data` from a template: `instantiate`
- choice of the numerical parameters and convergence: `autotune`
- update of old `param` files: `paramupdate`
- matrix and numerical transforms: `diag`, `hilb`, `kk`, `unitary`
- spectral postprocessing: `broaden`, `bw`, `resample`, `specmoments`, `nrg-selfenergy` (in `solver_workflow/`)
- averages and integration helpers: `binavg`, `intavg`, `integ`, `tdavg`, `mats`
- file and format utilities: `h5write`, `matrix`
- analysis of the level flow: `flowviewer` (command `nrgflow`), `bcft` (Python package `nrg-bcft`)
- libraries: `solver_workflow`, `numerics`

The [tools guide](tools.md) describes their use.

## Test Layout In `test/`

[Testing](testing.md) describes the suites and the options that enable them, the
[test guide](https://github.com/rokzitko/nrgljubljana/blob/master/test/README.md) the runners and comparison tools.

- `test/unit/`: C++ unit tests of data structures and utilities
- `test/c++/`: regression tests of `nrg`
- `test/c++sym_basic/`, `test/c++sym_more/`, `test/c++sym_spsu2/`, `test/c++sym_all/`, `test/complex/`: the same for further symmetry types and for complex data
- `test/c++sym_conventions/`: the same physical problem solved with different symmetry types and compared with shared references
- `test/tools/`: tests of the tools; `test/nrgspawn/`: a prepared template from `instantiate` to the results of `nrg`
- `test/nrginit++/`, `test/templates/`: tests of `nrginit++`, its seeds and templates
- `test/nrginit/`, `test/nrginit_spsu2/`, `test/nrginit+nrgrun*/`, `test/models*`: tests of `nrginit`, which need Mathematica
- `test/scientific/`: comparisons with independent exact solutions
- `test/tdnrg/`, `test/hooks/`, `test/mixchain+nrgrun/`, `test/impurity_entanglement/`, `test/pairing/`, `test/diag_fallback/`: tests of individual features
- `test/reference/`: high-precision reference values for the unit tests
- `test/test_long/`: tests with a long run time
