# Project Structure

## Top-Level Layout

- `c++/`: core solver, runtime orchestration, diagonalization wrappers, operator recalculation, stores, output handling, and symmetry abstraction
- `tools/`: standalone preprocessing and postprocessing executables such as `adapt`, `nrgchain`, `instantiate`, `broaden`, `hilb`, `resample`, and `unitary`
- `nrginit++/` builds native `data` and templates. `parser.cc` and `evaluator.cc` implement the Wolfram Language subset, `model.cc` and `models/` define the SNEG operations and models, and `seed.cc` writes symmetry-resolved matrices.
- `nrginit/` contains the legacy Mathematica initializer and bundled SNEG library.
- `nrgspawn/`: checked-in examples and reference outputs for the template-instantiation workflow implemented by `tools/instantiate/`
- `test/`: unit tests, regression tests, tool tests, and Mathematica-driven integration suites
- `share/`: installed package metadata and auxiliary CMake modules used by the build and downstream consumers
- `scripts/`: helper scripts for inspecting or aggregating output files
- `docs/`: documentation tree

## Core Native Code In `c++/`

The `c++/` directory is the heart of the runtime. The most important entry and coordination files are:

- `nrg.cc`: executable entry point
- `nrg-general.hpp`: high-level orchestration through `NRG_calculation`
- `core.hpp`: main iteration logic and postprocessing helpers
- `read-input.hpp`: parses the generated `data` file into in-memory structures
- `params.hpp`: runtime parameter model and parsing of `param`
- `symmetry.hpp`: abstract symmetry interface
- `mk_sym.hpp`: symmetry backend selection
- `diag.hpp`: LAPACK wrappers and eigensolver selection
- `eigen.hpp`: eigenspectrum storage and serialization
- `operators.hpp`: operator matrix containers
- `subspaces.hpp`: subspace layout and task generation
- `store.hpp`: thermodynamic and backward-sweep storage

If you are trying to orient yourself quickly, the most useful reading order is:

1. `nrg.cc`
2. `nrg-general.hpp`
3. `read-input.hpp`
4. `core.hpp`
5. `eigen.hpp`, `operators.hpp`, `store.hpp`, `subspaces.hpp`
6. `symmetry.hpp` and `mk_sym.hpp`

Concrete symmetry backends are listed in `symmetries.def`; their classes are in `c++/symmetry/sym-*-impl.hpp`, and CMake generates one factory source per type from `sym-instance.cc.in`.

See also:

- [Input and configuration](input-and-configuration.md)
- [Iteration engine](iteration-engine.md)
- [Data structures](data-structures.md)

## Standalone Tools In `tools/`

Each tool is built as its own executable and linked against the project's common utility code and core numerical dependencies. The tool set covers several categories:

- discretization and chain generation: `adapt`, `nrgchain`
- prepared-run instantiation: `instantiate`
- matrix and numerical transforms: `diag`, `hilb`, `kk`, `unitary`
- spectral postprocessing: `broaden`, `bw`, `resample`, `specmoments`
- averages and integration helpers: `binavg`, `intavg`, `integ`, `tdavg`, `mats`
- file and format utilities: `h5write`, `matrix`

## Test Layout In `test/`

The test tree is organized by style rather than by component:

- `test/unit/`: focused C++ unit tests for core data structures and utilities
- `test/c++/`: main regression runs for the C++ executable
- `test/c++sym_basic/`, `test/c++sym_more/`, `test/c++sym_all/`: regression suites across increasing symmetry coverage
- `test/c++sym_conventions/`: cross-symmetry tests with shared references for the same physical problem
- `test/tools/`: standalone tool tests
- `test/nrgspawn/`: prepared template-instantiation workflow tests
- `test/nrginit++/`: native initializer and generated-seed regressions
- `test/nrginit/`, `test/nrginit_spsu2/`, `test/nrginit+nrgrun*/`, `test/models*`, `test/templates/`: Mathematica-dependent initialization workflows
- `test/complex/`, `test/test_long/`: specialized or long-running suites
