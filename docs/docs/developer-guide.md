# Developer Guide

## Local Workflow

The shortest normal edit cycle is:

1. configure a local build
2. build the affected targets
3. run focused tests first
4. run broader CTest coverage if the change touches shared code paths

The commands are in [Getting started](getting-started.md#build) and [Testing](testing.md), the tests for each kind of
change in [`CONTRIBUTING.md`](https://github.com/rokzitko/nrgljubljana/blob/master/CONTRIBUTING.md#local-build-and-tests).

## Where To Start Reading

For most C++ changes, start with:

- `c++/nrg-general.hpp`
- `c++/core.hpp`
- `c++/params.hpp`
- `c++/read-input.hpp`
- `c++/eigen.hpp`
- `c++/operators.hpp`
- `c++/store.hpp`

These files define most of the runtime vocabulary and the main orchestration flow.

Useful companion pages in this documentation set:

- [Input and configuration](input-and-configuration.md)
- [Calculations from C++ programs](solver-workflow.md)
- [Runtime flow](runtime-flow.md)
- [Iteration engine](iteration-engine.md)
- [Data structures](data-structures.md)
- [State and persistence](state-and-persistence.md)

## Common Change Paths

### Runtime Flow Changes

Look at:

- `c++/nrg-general.hpp`
- `c++/core.hpp`
- `c++/step.hpp`

### Parameter Or Input Changes

Look at:

- `c++/params.hpp`
- `c++/read-input.hpp`
- `nrginit++/`
- `nrginit/`

Update the documentation in the same change when a key, default, accepted value, validation rule, parser
behavior, or initializer ownership changes: [runtime parameters](parameter-reference.md) for
`nrg`, [initializer parameters](initializer-parameters.md) for `nrginit++`, `nrginit` and
`instantiate`. If a generation-locked setting changes meaning, also update
the first-run and model initialization pages. If the two initializers then differ, add the
difference to [`nrginit` and `nrginit++`](nrginit-differences.md).

### Models And Observables

Look at:

- `nrginit++/models/` and `nrginit++/model.cc`
- `nrginit/models.m` and `nrginit/operators.m`
- `test/nrginit++/`

A new or changed model needs a row in the [model catalogue](model-catalogue.md) with the Hamiltonian, the parameters
and the symmetries. A new operator name for `ops` goes to [observables](native-observables.md), a new kind
of tensor operator to [operator conventions](operator-conventions.md).

### Changes Of The Format Of `data`

`data` and `data.in` are written by `nrginit++`, `nrginit`, `instantiate` and the workflow library, and read by
`c++/read-input.hpp`. Change all of them together and update [the format](data-format.md).

### Symmetry Work

Look at:

- `c++/symmetry.hpp`
- `c++/symmetries.def` (registry of the symmetry types) and `c++/mk_sym.hpp`
- `c++/symmetry/` (the classes, `sym-*-impl.hpp`, and their recalculation routines)
- `c++/table_terms.hpp` (interpretation of the coefficient tables)

### Operator Recalculation Or Measurement Changes

Look at:

- `c++/operators.hpp`
- `c++/oprecalc.hpp`
- `c++/measurements.hpp`
- `c++/spectral.hpp`
- `c++/algo*.hpp`

Update [Output format reference](output-formats.md) when a filename, creation
condition, header, field order, unit, precision rule or binary record changes, and
[HDF5 output](hdf5-output.md) when an HDF5
path or a shell label changes. The page describes current behavior without making every
diagnostic format a compatibility guarantee.

### Tool Changes

Look at:

- `tools/CMakeLists.txt`
- the corresponding subdirectory under `tools/`
- the matching tests in `test/tools/`

Update the `README.md` in the directory of the tool and the [tools guide](tools.md). The option `--help` must
list the option; the tests `tool_help_*` check that `--help` works.

### Workflow Library

Look at:

- `tools/solver_workflow/include/nrgljubljana/`
- `tools/solver_workflow/tests/`

When functions are added to the public headers, increase `workflow_api_version` in `solver_workflow.hpp` and the
CMake property `WORKFLOW_API_VERSION` together. Add the functions with this level to the table in
[Calculations from C++ programs](solver-workflow.md#consumer-setup).

### Compiled Hooks

Look at:

- `c++/hook-context.hpp` and `c++/hook-library.hpp`
- `hooks/` and `hooks/README.md`
- `test/hooks/contract.py`

### Removing A Feature

Add the removal to `REMOVED_FEATURES.md` with the date and the replacement. The user guides describe only
the present behavior.

## Testing Strategy

Prefer targeted tests first. The repository has enough breadth that broad runs are more useful after the local change is already stable.

If you touch:

- workdir or filesystem behavior: run unit tests and at least one `ctest -j` run
- `Params` or input parsing: run unit tests and one or more regression directories under `test/c++/`
- symmetry or recalculation logic: run both unit tests and regression suites
- tool code: run the matching tool tests under `test/tools/`

## Documentation Checklist

For user-visible changes, verify all of the following before merging:

- new and removed keys are reflected in the complete parameter tables
- initializer-only and shared ownership remains accurate
- the minimal example still uses valid settings and commands
- output triggers and layouts match their implementation
- `python3 -m mkdocs build --strict -f docs/mkdocs.yml` succeeds from the
  repository root
