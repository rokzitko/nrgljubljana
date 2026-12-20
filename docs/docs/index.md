# NRG Ljubljana

NRG Ljubljana uses the numerical renormalization group (NRG) to solve
quantum impurity models. Calculate energy levels, thermodynamic quantities,
local expectation values and dynamical response functions for an impurity
coupled to one or more conduction bands.

## The Big Picture

For a first calculation, follow the
[Anderson impurity example](getting-started.md#first-end-to-end-calculation).

```text
param → nrginit++ → data → nrg → thermodynamics and spectra
```

1. In a new directory, write `param` to specify the model, bath,
   [symmetry](choosing-symmetry.md), truncation and observables.
2. Run `nrginit++` to map the bath onto a Wilson chain and write the
   initial Hamiltonian, operators and chain coefficients to `data`.
3. Run `nrg` in the same directory. It reads both files and diagonalizes
   the system one shell at a time. Look in `td` for shell thermodynamics,
   `custom` for scalar expectation values and separate files for requested spectra.

The native initializer handles built-in models and local `.m` files in
the [supported Wolfram Language and SNEG subset](nrginit-workflow.md#models-and-local-operators).
For model definitions or hooks that require the full Wolfram Language,
use `nrginit` with Mathematica in step 2.

## Start Here

- [Getting started](getting-started.md): build, test, and run the code locally
- [Input and configuration](input-and-configuration.md): when to regenerate `data` after editing `param`
- [Model initialization](nrginit-workflow.md): custom Hamiltonians, Wilson chains and local operators
- [Tools](tools.md): prepare baths, average runs and broaden spectra
- [Choosing a self-energy estimator](siam-self-energy.md#recommendations-by-observable):
  real-frequency spectra, Matsubara data and low-temperature damping
- [Parameter reference](parameter-reference.md): `param` syntax, ownership,
  defaults, constraints, and interactions
- [Output format reference](output-formats.md): current result filenames,
  columns, units, lifecycle, and implementation-dependent formats
- [Floquet formalism](floquet-formalism.md): periodic-drive notation, model construction, and quasienergy truncation
- [Research using NRG Ljubljana](publications.md): published applications in
  quantum impurity physics, DMFT, and correlated materials

## Architecture and development

- [Project structure](project-structure.md): top-level repository map
- [Runtime flow](runtime-flow.md): how execution moves from input to NRG phases and outputs
- [Iteration engine](iteration-engine.md): one iteration step in terms of the actual coordination functions in `core.hpp`
- [Data structures](data-structures.md): the central C++ types worth understanding first
- [State and persistence](state-and-persistence.md): what is stored on disk, what stays in memory, and how phases reuse state
- [Developer guide](developer-guide.md): where to make changes for common tasks

## Documentation Scope

The guides assume familiarity with quantum impurity models and the basics
of NRG. See the [release notes](release-2026-12.md) for version-specific changes.
