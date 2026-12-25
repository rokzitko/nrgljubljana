[![build](https://github.com/rokzitko/nrgljubljana/actions/workflows/build.yml/badge.svg)](https://github.com/rokzitko/nrgljubljana/actions/workflows/build.yml)
[![conda](https://github.com/rokzitko/nrgljubljana/actions/workflows/conda.yml/badge.svg)](https://github.com/rokzitko/nrgljubljana/actions/workflows/conda.yml)

# NRG Ljubljana

NRG Ljubljana implements Wilson's numerical renormalization group (NRG) for
quantum impurity models. The continuum bath is logarithmically
discretized and mapped to a Wilson chain, whose sites are added successively to
the impurity. The Hamiltonian is diagonalized in symmetry sectors after each
addition and high-energy states are discarded. The resulting flow of rescaled
many-body levels and the associated thermodynamic and dynamical observables
span many decades of energy and temperature. For the single-impurity Anderson
model, this resolves the free-orbital and local-moment regimes, Kondo screening,
and the strong-coupling fixed point.

## December 2026 release · Native model initialization

**After roughly 20 years, NRG Ljubljana can run the usual impurity-model
calculations end to end without Mathematica.** The new C++ initializer
`nrginit++` builds the impurity Hamiltonian, symmetry-adapted basis, local
operator matrices, and Wilson chain. Run it in the calculation directory,
then run `nrg` for the iterative solution.

- Start with a built-in Anderson, Kondo, or multiorbital model. Native
  initialization also covers superconducting and spin-polarized baths,
  local spins and phonons, and several multichannel and spinless symmetries.
- Define your own Hamiltonian in `model.m` and observables in
  `modeloperators.m`. `nrginit++` evaluates a subset of Wolfram Language and
  implements common [SNEG](https://github.com/rokzitko/sneg) operations
  directly. Existing model definitions can often be copied into a local
  model file, with neither a Wolfram kernel nor a SNEG installation.
- The legacy `nrginit` launcher remains available for specialized workflows
  that use broader Wolfram Language features or legacy initialization hooks.

The December release also adds matrix-valued Wilson chains, derivative-based
adaptive spectral broadening, and a native symplectic Kondo workflow for
integer and half-integer spins with up to six equivalent channels.
See the [2026.12 release notes](docs/docs/release-2026-12.md) and the
[model initialization guide](docs/docs/nrginit-workflow.md) for examples and
supported configurations.

## Physical Quantities and NRG Schemes

- entropy, susceptibility, heat capacity, free energy, and local expectation values
- many-body level flows, crossover scales, and fixed-point spectra
- real-frequency spectral densities and Matsubara-frequency correlation functions
- linear-response conductance, transport moments, and finite-temperature response functions
- conventional NRG, complete-Fock-space (CFS), density-matrix NRG (DM-NRG), and full-density-matrix NRG (FDM-NRG)
- Abelian and non-Abelian symmetry sectors for charge, spin, axial charge (isospin), and orbital degrees of freedom
- logarithmic discretization, Wilson-chain coefficients, Hilbert transforms, $z$-averaging, and spectral broadening

## Validation and comparisons

The [symmetry validation suite](symmetry_verification/REPORT.md) compares NRG
without truncation against independent exact diagonalization of short Wilson
chains for all 38 registered symmetry types. In both real and complex arithmetic,
it checks many-body energies, thermodynamics, a local expectation value,
Matsubara correlators, and unbroadened real-frequency spectral weights.

The [self-energy guide](docs/docs/siam-self-energy.md#recommendations-by-observable)
explains how to compute real-frequency spectra and Matsubara data.
For the asymmetric Anderson impurity, it compares FG and IFG with
CT-HYB and checks the [Fermi-liquid damping](docs/docs/siam-fermi-liquid.md)
against the fixed-point spectrum.

The [packe](https://github.com/rokzitko/packe) community project collects
reference data for comparisons across impurity solvers. Each entry specifies
the model, observables, and numerical uncertainties. For the symmetric
Anderson model in the [SIAM tutorial](#siam-tutorial), compare the
[impurity entropy and uniform susceptibility](https://github.com/rokzitko/packe/tree/main/problems/siam-002)
or the [spectral density and self-energy](https://github.com/rokzitko/packe/tree/main/problems/siam-003).
You can [contribute independent results or report a discrepancy](https://github.com/rokzitko/packe#contribute-results).

## Installation

Install NRG Ljubljana from conda-forge in a dedicated environment with one
command:

```sh
conda create -n nrg -c conda-forge nrgljubljana
```

Activate it with `conda activate nrg`.

Packages are available for Linux x86-64, Linux aarch64, macOS x86-64,
and macOS arm64. See the [full Conda installation guide](README.conda-forge.md)
for Miniforge setup, updating, and troubleshooting.

The example below uses `nrginit++` from version `2026.12` or later. Check your
installation with `nrginit++ --version`. If conda-forge still offers an older
version on your platform, use a [source build](#advanced-compilation-from-source)
for the native workflow.

## First Calculation

Run a short single-impurity Anderson calculation in a fresh directory.
`nrginit++` writes `data` from `param`. A successful solver run writes `td`
for thermodynamics and `custom` for the requested impurity occupation.

```sh
cat > param <<'EOF'
[param]
symtype=QS
model=SIAM
band=flat
U=1.0
Gamma=0.1
delta=0.1
Lambda=2.0
discretization=Z
Nmax=4
keep=100
ops=n_d
EOF
nrginit++ && nrg
```

To adapt the Hamiltonian, start with the
[local model example](docs/docs/native-models.md#models-and-local-operators).
To extract additional observables from a running solver, see the
[compiled C++ hook manual and SIAM examples](hooks/README.md).

### SIAM tutorial

The [NRG Ljubljana SIAM tutorial](https://github.com/rokzitko/NRG_SIAM) is the
recommended introduction. Its first calculation considers the
particle-hole-symmetric single-impurity Anderson model with bath half-bandwidth
$D$, interaction $U=0.1D$, and constant hybridization spectrum
$\Gamma(\omega)=0.01D$ for $|\omega|\leq D$. It logarithmically discretizes the
hybridization spectrum, constructs the Wilson chain, and iteratively
diagonalizes the many-body Hamiltonian. With NRG Ljubljana installed, the
calculation can be completed in about ten minutes and requires Git, Bash, and
Make:

```sh
git clone https://github.com/rokzitko/NRG_SIAM.git
cd NRG_SIAM/01_minimal
make
```

The tutorial uses supplied Hamiltonian and operator matrix elements.
The calculation produces the following files.

- `run/td`: shell-by-shell thermodynamic quantities and thermal moments of total spin and charge
- `run/custom`: the impurity occupancy `n_d` and double occupancy `n_d_ud`

Inspect the first results with:

```sh
cat run/custom
cat run/td
```

At particle-hole symmetry, `n_d` should remain one within numerical precision.
The subsequent lessons extract the impurity entropy and susceptibility by
subtracting the corresponding impurity-free system, follow the crossover from
a local moment to the screened strong-coupling fixed point, display the
many-body level flow, and calculate the FDM-NRG impurity spectral density with
$z$-averaging.

## Example Result

[Lesson 5](https://github.com/rokzitko/NRG_SIAM/tree/main/05_z_averaging)
calculates the per-spin local impurity spectral function
$A(\omega)=-\mathrm{Im}\ G_{d\sigma}^R(\omega)/\pi$ with FDM-NRG. The
unbroadened, frequency-binned weights from four shifted logarithmic grids,
$z=0.25, 0.50, 0.75, 1.00$, are averaged before a common broadening is applied.
The figure shows $\pi\Gamma A(\omega)$: the narrow Kondo resonance is centered
at the Fermi level, while the Hubbard satellites occur near the atomic charge
excitation energies $\omega=\pm U/2$.

[![Four-twist z-averaged FDM-NRG impurity spectral function](https://raw.githubusercontent.com/rokzitko/NRG_SIAM/main/05_z_averaging/figures/z_averaged_spectrum.svg)](https://github.com/rokzitko/NRG_SIAM/tree/main/05_z_averaging)

No rescaling is used to impose the $T=0$ Friedel-sum-rule limit
$\pi\Gamma A(0)=1$. At $T=10^{-5}D$ and the smallest nonzero mesh frequency,
the four-grid average is $0.9986$. For each $z$, the unbroadened weights satisfy
the zeroth-moment sum rule and the odd moments vanish by particle-hole symmetry;
the averaged second moment is close to the exact flat-band result.

## Applications

NRG Ljubljana is used for research on:

- quantum dots, nanostructures, Kondo screening, and impurity quantum phase transitions
- magnetic impurities in superconductors and Yu-Shiba-Rusinov states
- molecular magnets, multiorbital impurity models, and magnetic anisotropy physics
- impurities in Dirac, Weyl, altermagnetic, and other structured hosts
- dynamical mean-field theory (DMFT) and correlated materials
- equilibrium reference calculations and benchmarks for other many-body methods

For research-grade DMFT(NRG) calculations for strongly correlated electron
systems, see
[DMFT_NRG_KLM](https://github.com/rokzitko/DMFT_NRG_KLM), a Kondo-lattice-model
implementation in which NRG is the DMFT impurity solver. It uses the improved
logarithmic discretization and self-energy estimator, accepts a user-specified
tabulated noninteracting density of states, adjusts the chemical potential to
the desired filling, and calculates single-particle spectra and transport
coefficients. It is a robust production-quality code.

## Publications Using NRG Ljubljana

The [research bibliography](docs/docs/publications.md) collects a
representative, non-exhaustive selection of applications by independent groups
and project collaborators in quantum impurity physics, superconductivity,
nanostructures, DMFT, and correlated materials.

If you publish work using NRG Ljubljana, please add your paper via a
[pull request](https://github.com/rokzitko/nrgljubljana/edit/master/docs/docs/publications.md)
or [open an issue](https://github.com/rokzitko/nrgljubljana/issues).

## Documentation

The [current documentation](https://auger.ijs.si/nrgljubljana/site/) describes
the definition of an impurity problem, numerical parameters, observables,
normalization conventions, and advanced numerical considerations. Useful
starting points are:

- first steps: [getting started](docs/docs/getting-started.md), [parameter files](docs/docs/input-and-configuration.md), [parameters to set first](docs/docs/parameter-reference.md#parameters-to-set-first)
- the model: [catalogue of built-in models](docs/docs/model-catalogue.md), [model initialization](docs/docs/nrginit-workflow.md), [your own Hamiltonian and operators](docs/docs/native-models.md), [symmetry types](docs/docs/choosing-symmetry.md), [differences between `nrginit` and `nrginit++`](docs/docs/nrginit-differences.md)
- the bath: [discretization and Wilson chain](docs/docs/initializer-parameters.md#discretization-and-wilson-chain), [superconducting baths](docs/docs/howto-superconducting.md), [matrix-valued hybridization](docs/docs/matrix-wilson-chains.md), [many equivalent channels](docs/docs/howto-multichannel.md)
- the results: [output files and units](docs/docs/output-formats.md), [HDF5 output](docs/docs/hdf5-output.md), [broadening and other tools](docs/docs/tools.md), [self-energy](docs/docs/siam-self-energy.md), [adaptive broadening](docs/docs/adaptive-broadening.md)
- is the result converged? [Diagnostics](diagnostics/README.md), [`autotune`](docs/docs/tools.md#autotune-observable-convergence), [RG flow viewer](tools/flowviewer/README.md)
- time dependence: [quenches with TDNRG](docs/docs/tdnrg.md), [periodic driving with Floquet NRG](docs/docs/floquet-formalism.md)
- fixed points: [boundary conformal spectra of Kondo models](docs/docs/kondo-bcft.md)
- extensions: [compiled hooks](hooks/README.md), [C++ library](docs/docs/solver-workflow.md), [developer guide](docs/docs/developer-guide.md)
- complete lists: [runtime parameters](docs/docs/parameter-reference.md), [initializer parameters](docs/docs/initializer-parameters.md), [observables](docs/docs/native-observables.md)

Release notes: [2026.12](docs/docs/release-2026-12.md), [2026.09](WHATS_NEW_2026.md).
[Removed features](REMOVED_FEATURES.md) lists settings that no longer exist and their replacements.

## Citation

If you use results produced with NRG Ljubljana, please cite the method paper
and the software release:

- R. &#381;itko and T. Pruschke, "Energy resolution and discretization artifacts in the numerical renormalization group," *Physical Review B* **79**, 085106 (2009), [doi:10.1103/PhysRevB.79.085106](https://doi.org/10.1103/PhysRevB.79.085106).
- R. &#381;itko, "NRG Ljubljana", citing the version used in your calculation. The September 2026 archive applies to version `2026.09`. [Software releases](https://github.com/rokzitko/nrgljubljana/releases), [September 2026 Zenodo record](https://doi.org/10.5281/zenodo.22547803)

[`CITATION.cff`](CITATION.cff) gives the software citation in a standard
citation format.

## Questions and Contributions

- Ask questions about setting up or interpreting a calculation in
  [GitHub Discussions](https://github.com/rokzitko/nrgljubljana/discussions/categories/q-a).
  Reproducible numerical problems can be submitted with the
  [bug report](https://github.com/rokzitko/nrgljubljana/issues/new?template=bug.md).
- See [`CONTRIBUTING.md`](CONTRIBUTING.md) for ways to add a published
  application, example, model, benchmark, documentation improvement, or code
  change.
- Visit the [project home page](https://nrgljubljana.ijs.si/) for additional background and examples.
- Contact Rok &#381;itko at [rok.zitko@ijs.si](mailto:rok.zitko@ijs.si) for project and research inquiries.

## Advanced: Compilation from Source

Most users should install the conda-forge distribution. Compile from source
when modifying the NRG implementation, enabling CUDA diagonalization, or using
a specific BLAS/LAPACK installation.

The programs require CMake 3.25 or newer, C and C++ compilers with C++20
support, threaded BLAS and LAPACK, MPI, Boost (with MPI and serialization), GSL,
GMP and HDF5. The default build with tests also needs Python 3 and Perl. The
configuration step downloads the remaining libraries. Mathematica is not needed.

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/nrgljubljana/
cmake --build build --parallel 4
ctest --test-dir build -j 4 --output-on-failure --timeout 3600 --no-tests=error
cmake --install build
source "$HOME/nrgljubljana/share/nrgljubljanavars.sh"
```

CMake requires an explicit absolute install prefix. Source
`nrgljubljanavars.sh` in each new shell that uses the installation. Details:

- [versions of the dependencies, builds without network access](docs/docs/getting-started.md#dependencies)
- [recipes for macOS with conda-forge and Homebrew](docs/docs/getting-started.md#macos)
- [all configure options](docs/docs/getting-started.md#configure-options)
- [32-bit and 64-bit integers in BLAS and LAPACK](docs/docs/getting-started.md#blaslapack-integer-abi)
- [parallel execution: threads, OpenMP runtimes and MPI](docs/docs/parallelism.md)
- [test suites](docs/docs/testing.md)
- [building Conda packages](README.conda.md)

## Contents of the Distribution

- `c++/`: iterative diagonalization, truncation, symmetries, operators, density matrices, and numerical routines
- `tools/`: bath discretization, Wilson-chain construction, spectral analysis, and numerical transformations
- `nrginit++/`: native initializer, built-in models, and Wolfram Language and SNEG support for local model files
- `nrginit/`: legacy Mathematica initializer and bundled SNEG library
- `nrgspawn/`: example inputs and reference results prepared with `tools/instantiate/`
- `test/`: numerical checks, native initialization and solver regressions, and optional Mathematica integration tests
- `share/`: CMake and environment files installed with NRG Ljubljana
- `scripts/`: utilities for inspecting and combining numerical results
- `hooks/`: examples of compiled observation hooks
- `diagnostics/`: checks of convergence with truncation, $z$ and chain length
- `tdnrg/`: worked quench calculations with time-dependent NRG
- `broadening/`: examples of adaptive broadening
- `symmetry_verification/`: comparison of all symmetry types with exact diagonalization
- `docs/`: current documentation

## Contributing

See `CONTRIBUTING.md` for research, documentation, example, benchmark, and code
contributions. Most contributions do not require compiling the source.

## License

NRG Ljubljana is distributed under the GNU General Public License. See `COPYING` for the full license text.

## Acknowledgements

NRG Ljubljana started during Rok &#381;itko's PhD work at the University of
Ljubljana and the Jo&#382;ef Stefan Institute. The implementation reflects
collaboration and discussions with researchers in the NRG community and
contributions from collaborators over many years.
