# Developer Guide

## Local Workflow

Build only the affected targets and run the matching tests first; run the whole test suite if the change
touches code that several programs or symmetry types share. The commands are in [Getting
started](getting-started.md#build) and [Testing](testing.md), the tests for each kind of change in
[`CONTRIBUTING.md`](https://github.com/rokzitko/nrgljubljana/blob/master/CONTRIBUTING.md#local-build-and-tests).

## Where To Start Reading

[Project structure](project-structure.md#core-native-code-in-c) lists the source files of the solver in the
order in which a calculation uses them. [Runtime flow](runtime-flow.md) and [Iteration
engine](iteration-engine.md) describe the sequence of the steps, [Data structures](data-structures.md) and
[State and persistence](state-and-persistence.md) the data.

## Common Change Paths

| Change | Code | Tests |
| --- | --- | --- |
| Sequence of the calculation | `c++/nrg-general.hpp`, `c++/core.hpp`, `c++/step.hpp` | unit tests, `test/c++/` |
| Parameters or input | `c++/params.hpp`, `c++/read-input.hpp`, `nrginit++/`, `nrginit/` | unit tests, one or more directories under `test/c++/` |
| Models and observables | `nrginit++/models/`, `nrginit++/model.cc`, `nrginit/models.m`, `nrginit/operators.m` | `test/nrginit++/` |
| Symmetry types | `c++/symmetry.hpp`, `c++/symmetries.def` (registry), `c++/mk_sym.hpp`, `c++/symmetry/` (classes `sym-*-impl.hpp` and recalculation routines), `c++/table_terms.hpp` (application of the coefficients) | unit tests and regression suites |
| Recalculation of operators, measurements | `c++/operators.hpp`, `c++/oprecalc.hpp`, `c++/measurements.hpp`, `c++/spectral.hpp`, `c++/algo*.hpp` | unit tests and regression suites |
| Workdir and files | `c++/workdir.hpp`, `c++/store.hpp`, `c++/output.hpp` | unit tests and at least one `ctest -j` run |
| Tools | `tools/CMakeLists.txt`, the directory of the tool | `test/tools/` |
| Workflow library | `tools/solver_workflow/include/nrgljubljana/` | `tools/solver_workflow/tests/` |
| Compiled hooks | `c++/hook-context.hpp`, `c++/hook-library.hpp`, `hooks/` | `test/hooks/contract.py` |

The following changes require further steps.

### Parameter Or Input Changes

Update the documentation in the same change when a key, default, accepted value, validation rule, parser
behavior, or the program that uses a parameter changes: [runtime parameters](parameter-reference.md) for
`nrg`, [initializer parameters](initializer-parameters.md) for `nrginit++`, `nrginit` and `instantiate`. If a
parameter that is fixed when `data` is generated changes meaning, also update the first-run and model
initialization pages. If the two initializers then differ, add the difference to [`nrginit` and
`nrginit++`](nrginit-differences.md).

### Models And Observables

A new or changed model needs a row in the [model catalogue](model-catalogue.md) with the Hamiltonian, the parameters
and the symmetries. A new operator name for `ops` goes to [observables](native-observables.md), a new kind
of tensor operator to [operator conventions](operator-conventions.md).

### Changes Of The Format Of `data`

`data` and `data.in` are written by `nrginit++`, `nrginit`, `instantiate` and the workflow library, and read by
`c++/read-input.hpp`. Change all of them together and update [the format](data-format.md).

### Output

Update [Output format reference](output-formats.md) when a file name, creation condition, header, field order,
unit, precision rule or binary record changes, and [HDF5 output](hdf5-output.md) when an HDF5 path or a shell
label changes. The page describes the current behavior; the formats of diagnostic files can change between
releases.

### Tool Changes

Update the `README.md` in the directory of the tool and the [tools guide](tools.md). The option `--help` must
list the option; the tests `tool_help_*` check that `--help` works.

### Workflow Library

When functions are added to the public headers, increase `workflow_api_version` in `solver_workflow.hpp` and
the CMake property `WORKFLOW_API_VERSION` together. Add the functions with this level to the table in
[Calculations from C++ programs](solver-workflow.md#functions-and-api-levels).

### Removing A Feature

Add the removal to `REMOVED_FEATURES.md` with the date and the replacement. The user guides describe only
the present behavior.

## Documentation Checklist

For changes visible to users, check before merging:

- the parameter tables contain all new keys and no removed ones
- the tables state correctly which program uses each parameter
- the minimal example still uses valid settings and commands
- the conditions for the creation of output files and their layouts match the implementation
- `python3 -m mkdocs build --strict -f docs/mkdocs.yml` succeeds from the
  repository root
