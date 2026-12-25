# NRG Ljubljana

NRG Ljubljana solves quantum impurity models with the numerical renormalization group (NRG).
It calculates energy levels, thermodynamic quantities,
local expectation values and dynamical response functions of an impurity
coupled to one or more conduction bands.

## Steps Of A Calculation

```text
param → nrginit++ → data → nrg → thermodynamics and spectra
```

1. In a new directory, write `param` to specify the model, bath,
   [symmetry](choosing-symmetry.md), truncation and observables.
2. Run `nrginit++` to map the bath onto a Wilson chain and write the
   initial Hamiltonian, operators and chain coefficients to `data`.
3. Run `nrg` in the same directory. It reads both files, diagonalizes
   the Hamiltonian shell by shell, and writes the thermodynamic quantities of each shell to `td`, the
   expectation values to `custom`, and each requested spectrum to a separate file.

`nrginit++` contains built-in models and reads local model files written in
a [subset of the Wolfram Language with SNEG operators](native-models.md#models-and-local-operators).
For models or hooks that require the full Wolfram Language,
use [`nrginit`](nrginit-legacy.md) with Mathematica in step 2.

## Start Here

- [Getting started](getting-started.md): installation, a [first calculation](getting-started.md#first-end-to-end-calculation) for the Anderson impurity, and $z$ averaging
- [Parameters to set first](parameter-reference.md#parameters-to-set-first), and
  [settings that run without an error but give wrong results](parameter-reference.md#inconsistent-settings-that-run-without-an-error)
- [Input and configuration](input-and-configuration.md): when to regenerate `data` after editing `param`
- [Log and error messages](troubleshooting.md): what `nrg` prints, and the causes of common errors
- [Research using NRG Ljubljana](publications.md): publications

## Find A Topic

| Topic | Pages |
| --- | --- |
| Impurity model | [Built-in models](model-catalogue.md), [your own Hamiltonian and operators](native-models.md), [symmetry types](choosing-symmetry.md), [magnetic anisotropy](howto-anisotropy.md) |
| Bath | [Shapes of the band](initializer-parameters.md#values-of-band), [meaning of `Gamma`](initializer-parameters.md#meaning-of-gamma-for-each-band), [superconductors](howto-superconducting.md), [several channels](howto-multichannel.md), [channel or spin mixing](matrix-wilson-chains.md) |
| Spectral functions | [Algorithms and operators](parameter-reference.md#operators-and-algorithms), [broadening](parameter-reference.md#choosing-omega0), [adaptive broadening](adaptive-broadening.md), [self-energy](siam-self-energy.md) |
| Thermodynamics | [`td`](output-formats.md#thermodynamics-td), [impurity contributions and averaging](tools.md#tdavg) |
| Accuracy | [Diagnostics of truncation, $z$ averaging and the chain](https://github.com/rokzitko/nrgljubljana/blob/master/diagnostics/README.md), [`autotune`](tools.md#autotune-observable-convergence), [flow viewer](https://github.com/rokzitko/nrgljubljana/blob/master/tools/flowviewer/README.md) |
| Many equivalent channels | [Symplectic symmetry](howto-multichannel.md#kondo-model-with-symplectic-symmetry), [general symplectic impurities](sp2k-impurities.md), [comparison with boundary conformal field theory](kondo-bcft.md) |
| Time dependence | [Quenches with TDNRG](tdnrg.md), [periodic driving with Floquet NRG](floquet-formalism.md) |
| Files | [Output files](output-formats.md), [HDF5 and shell indices](hdf5-output.md), [`data`](data-format.md) |
| Programming | [C++ library](solver-workflow.md), [compiled hooks](https://github.com/rokzitko/nrgljubljana/blob/master/hooks/README.md) |
| Older inputs | [Differences between `nrginit` and `nrginit++`](nrginit-differences.md), [removed features](https://github.com/rokzitko/nrgljubljana/blob/master/REMOVED_FEATURES.md) |

Complete lists: [runtime parameters](parameter-reference.md), [initializer parameters](initializer-parameters.md),
[observables](native-observables.md), [tools](tools.md).

## Architecture and development

- [Project structure](project-structure.md): directories of the repository
- [Runtime flow](runtime-flow.md): the parts of a run of `nrg`, from reading the input to the output
- [Iteration engine](iteration-engine.md): one step of the iteration and its functions in `core.hpp`
- [Data structures](data-structures.md): the main C++ types
- [State and persistence](state-and-persistence.md): what is stored on disk or in memory, and which part of the run uses it again
- [Symmetry framework](symmetry-framework.md): quantum numbers, coefficients and conventions shared by all symmetry types
- [Testing](testing.md): test suites and how to select them
- [Developer guide](developer-guide.md): where to make changes for common tasks

## Documentation Scope

The guides assume familiarity with quantum impurity models and the basics
of NRG. The [release notes](release-2026-12.md) list the changes in this version.
Pages under *Validation Studies* document accuracy tests of individual methods; they are
not needed to use the program.
