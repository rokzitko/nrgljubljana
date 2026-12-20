# NRG Ljubljana

NRG Ljubljana is a numerical renormalization group framework for quantum
impurity models. For the [December 2026 release](release-2026-12.md), the
native `nrginit++` initializer brings model definition, seed construction,
and Wilson-chain generation into the C++ workflow. Most impurity calculations
can now start from a built-in model or a local `.m` definition and run end to
end without Mathematica.

This documentation set provides an end-user path from installation through a
first calculation, references the supported configuration and current output
formats, and documents the architecture for contributors and advanced users.

## The Big Picture

The project has three major layers:

1. `nrginit++/` prepares the initial Hamiltonian, basis, operators, and Wilson chain inputs. The legacy `nrginit/` launcher uses Mathematica for specialized models and hooks.
2. `c++/` runs the iterative NRG calculation, truncation, operator recalculation, and optional DM-NRG or FDM workflows.
3. `tools/` provides standalone utilities for preprocessing and postprocessing data.

The input side is centered around the `param` and `data` files. The runtime side revolves around a parameter object, a symmetry backend, eigenspectra for each invariant subspace, operator containers, and iteration history stores.

## Start Here

- [Research using NRG Ljubljana](publications.md): published applications in
  quantum impurity physics, DMFT, and correlated materials
- [Getting started](getting-started.md): build, test, and run the code locally
- [Choosing a self-energy estimator](siam-self-energy.md#recommendations-by-observable):
  FDM contraction, FG or IFG, broadening and twist averaging by observable
- [Parameter reference](parameter-reference.md): `param` syntax, ownership,
  defaults, constraints, and interactions
- [Output format reference](output-formats.md): current result filenames,
  columns, units, lifecycle, and implementation-dependent formats
- [Project structure](project-structure.md): top-level repository map
- [Input and configuration](input-and-configuration.md): how `param`, `data`, symmetry selection, and seed-state loading fit together
- [Runtime flow](runtime-flow.md): how execution moves from input to NRG phases and outputs
- [Iteration engine](iteration-engine.md): one iteration step in terms of the actual coordination functions in `core.hpp`
- [Data structures](data-structures.md): the central C++ types worth understanding first
- [State and persistence](state-and-persistence.md): what is stored on disk, what stays in memory, and how phases reuse state
- [Model initialization](nrginit-workflow.md) covers native and legacy input, custom Hamiltonians, and local operators.
- [Floquet formalism](floquet-formalism.md): periodic-drive notation, model construction, and quasienergy truncation
- [Developer guide](developer-guide.md): where to make changes for common tasks

## Documentation Scope

The goal of this MkDocs tree is to document both the user workflow and the
codebase as it exists in the repository:

- installation and the first end-to-end calculation
- user-facing parameters and current output layouts
- subsystem boundaries
- execution flow
- main data structures
- testing and maintenance workflow

It is not a full introduction to NRG theory.
