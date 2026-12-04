# Developer Guide

## Local Workflow

The shortest normal edit cycle is:

1. configure a local build
2. build the affected targets
3. run focused tests first
4. run broader CTest coverage if the change touches shared code paths

Typical commands are collected in `CONTRIBUTING.md`.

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
- [Native solver workflow](solver-workflow.md)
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

Update [Parameter reference](parameter-reference.md) in the same change when a
key, default, accepted value, validation rule, parser behavior, or initializer
ownership changes. If a generation-locked setting changes meaning, also update
the first-run and model initialization pages.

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
condition, header, field order, unit, precision rule, binary record, or HDF5
path changes. The page describes current behavior without making every
diagnostic format a compatibility guarantee.

### Tool Changes

Look at:

- `tools/CMakeLists.txt`
- the corresponding subdirectory under `tools/`
- the matching tests in `test/tools/`

## Testing Strategy

Prefer targeted tests first. The repository has enough breadth that broad runs are more useful after the local change is already stable.

If you touch:

- workdir or filesystem behavior: run unit tests and at least one `ctest -j` run
- `Params` or input parsing: run unit tests and one or more regression directories under `test/c++/`
- symmetry or recalculation logic: run both unit tests and regression suites
- tool code: run the matching tool tests under `test/tools/`

## Documentation Checklist

For user-visible changes, verify all of the following before merging:

- new and removed runtime keys are reflected in the complete parameter tables
- initializer-only and shared ownership remains accurate
- the minimal example still uses valid settings and commands
- output triggers and layouts match their implementation
- `python3 -m mkdocs build --strict -f docs/mkdocs.yml` succeeds from the
  repository root
