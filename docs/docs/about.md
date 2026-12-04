# About

NRG Ljubljana implements the numerical renormalization group for quantum
impurity calculations. The C++ programs cover model initialization, Wilson-chain
construction, iterative diagonalization, and analysis. The
[December 2026 release](release-2026-12.md) introduces `nrginit++` for built-in
models and local Hamiltonians written in the supported Wolfram Language and
SNEG subset. The legacy Mathematica initializer is available for specialized
workflows.

## Scope

The project covers:

- multiple impurity models and symmetry backends
- standard NRG iteration and density-matrix variants
- thermodynamic and spectral observables
- supporting preprocessing and postprocessing tools

## Origins

The framework started during Rok Zitko's PhD work at the University of Ljubljana and the "Jozef Stefan" Institute. Over time it accumulated a broad set of symmetry implementations, workflows, tests, and supporting tools.

## Contact

- home page: https://nrgljubljana.ijs.si/
- maintainer: Rok Zitko
- institute: "Jozef Stefan" Institute, Ljubljana, Slovenia
- email: rok.zitko@ijs.si

## License

The project is distributed under the GNU General Public License. See `COPYING` for the full text.
