[![build](https://github.com/rokzitko/nrgljubljana/actions/workflows/build.yml/badge.svg)](https://github.com/rokzitko/nrgljubljana/actions/workflows/build.yml)
[![conda](https://github.com/rokzitko/nrgljubljana/actions/workflows/conda.yml/badge.svg)](https://github.com/rokzitko/nrgljubljana/actions/workflows/conda.yml)

# NRG Ljubljana

NRG Ljubljana implements Wilson's numerical renormalization group (NRG) for
quantum impurity models. The continuum bath is logarithmically
discretized and mapped to a Wilson chain, whose sites are added one by one to
the impurity. After each addition the Hamiltonian is diagonalized in the
subspaces of the chosen symmetry and the high-energy states are discarded. The
results are the flow of the rescaled many-body levels, and thermodynamic and
dynamical quantities over many decades of energy and temperature. For the single-impurity Anderson
model they show the free-orbital and local-moment regimes, Kondo screening,
and the strong-coupling fixed point.

## December 2026 release · Native model initialization

The C++ initializer `nrginit++` builds the impurity Hamiltonian, the
symmetry-adapted basis, the operator matrices and the Wilson chain, so that most
impurity-model calculations no longer need Mathematica. Run it in the calculation
directory, then run `nrg` for the iterative diagonalization.

- Built-in models: Anderson, Kondo, multiorbital and spinless models, local
  phonons, superconducting and spin-polarized baths, several channels.
- Your own models: define the Hamiltonian in `model.m` and observables in
  `modeloperators.m`. `nrginit++` evaluates a subset of the Wolfram Language and
  of [SNEG](https://github.com/rokzitko/sneg), so many existing model files can be
  used without a Wolfram kernel.
- The Mathematica initializer `nrginit` remains available for models and hooks
  outside this subset.

The release also adds matrix-valued Wilson chains, adaptive spectral
broadening, time-dependent NRG, and Kondo models with symplectic symmetry for any
spin and up to six equivalent channels.
See the [2026.12 release notes](docs/docs/release-2026-12.md), which also list
corrected results, and the [model initialization guide](docs/docs/nrginit-workflow.md).

## Physical Quantities and NRG Schemes

- entropy, susceptibility, heat capacity, free energy, and local expectation values
- many-body level flows, crossover scales, and fixed-point spectra
- real-frequency spectral densities and Matsubara-frequency correlation functions
- linear-response conductance, transport moments, and finite-temperature response functions
- conventional NRG, complete-Fock-space (CFS), density-matrix (DM-NRG) and full-density-matrix (FDM) spectral functions
- Abelian and non-Abelian symmetries for charge, spin, axial charge (isospin), and orbital degrees of freedom
- logarithmic discretization, Wilson-chain coefficients, Hilbert transforms, $z$ averaging, and spectral broadening

## Validation and comparisons

The [symmetry validation suite](symmetry_verification/REPORT.md) compares NRG
without truncation against independent exact diagonalization of short Wilson
chains for all 38 registered symmetry types. In both real and complex arithmetic,
it checks many-body energies, thermodynamics, a local expectation value,
Matsubara correlators, and unbroadened real-frequency spectral weights.

The [self-energy guide](docs/docs/siam-self-energy.md#recommendations-by-observable)
compares the FG and IFG estimators with continuous-time quantum Monte Carlo
(CT-HYB) for the asymmetric Anderson model. The
[Fermi-liquid damping](docs/docs/siam-fermi-liquid.md) is checked
against the fixed-point spectrum.

The [packe](https://github.com/rokzitko/packe) project collects
reference data from different impurity solvers. Each entry specifies
the model, observables, and numerical uncertainties. For the symmetric
Anderson model in the [SIAM tutorial](#siam-tutorial), compare the
[impurity entropy and uniform susceptibility](https://github.com/rokzitko/packe/tree/main/problems/siam-002)
or the [spectral density and self-energy](https://github.com/rokzitko/packe/tree/main/problems/siam-003).
You can [contribute independent results or report a discrepancy](https://github.com/rokzitko/packe#contribute-results).

## Installation

Install NRG Ljubljana from conda-forge in a separate environment:

```sh
conda create -n nrg -c conda-forge nrgljubljana
```

Activate it with `conda activate nrg`.

Packages are available for Linux x86-64, Linux aarch64, macOS x86-64,
and macOS arm64. See the [full Conda installation guide](README.conda-forge.md)
for Miniforge setup, updating, and troubleshooting.

The example below needs `nrginit++`, i.e. version `2026.12` or later. Check your
installation with `nrginit++ --version`. If conda-forge offers an older
version for your platform, [build from source](#advanced-compilation-from-source).

## First Calculation

Run a single-impurity Anderson model in a new directory.
`nrginit++` writes `data` from `param`. `nrg` writes the thermodynamic quantities to `td`
and the impurity occupation requested with `ops` to `custom`.

```sh
cat > param <<'EOF'
[extra]
U=1.0
Gamma=0.1
delta=0.1

[param]
symtype=QS
model=SIAM
band=flat
Lambda=2.0
discretization=Z
Nmax=4
keep=100
ops=n_d
EOF
nrginit++ && nrg
```

With `Nmax=4` this only tests the installation.
[Getting started](docs/docs/getting-started.md#first-end-to-end-calculation) continues with a
physical calculation. For your own Hamiltonian start from the
[local model example](docs/docs/native-models.md#models-and-local-operators).

### SIAM tutorial

The [NRG Ljubljana SIAM tutorial](https://github.com/rokzitko/NRG_SIAM) is the
recommended introduction. Its first calculation treats the
particle-hole-symmetric Anderson model with half-bandwidth
$D$, interaction $U=0.1D$, and constant hybridization function
$\Gamma(\omega)=0.01D$ for $|\omega|\leq D$. With NRG Ljubljana installed, it takes about ten minutes. It requires Git, Bash, and
Make:

```sh
git clone https://github.com/rokzitko/NRG_SIAM.git
cd NRG_SIAM/01_minimal
make
```

The matrix elements of the Hamiltonian and of the operators are supplied. The results are in two files:

- `run/td`: thermodynamic quantities of each shell and thermal moments of the total spin and charge
- `run/custom`: the impurity occupancy `n_d` and double occupancy `n_d_ud`

At particle-hole symmetry, `n_d` is one within numerical precision.
The following lessons calculate the impurity entropy and susceptibility by
subtracting the results without the impurity, follow the crossover from
a local moment to the strong-coupling fixed point, display the
flow of the many-body levels, and calculate the $z$-averaged FDM spectral function.

## Example Result

[Lesson 5](https://github.com/rokzitko/NRG_SIAM/tree/main/05_z_averaging)
calculates the per-spin local impurity spectral function
$A(\omega)=-\mathrm{Im}\ G_{d\sigma}^R(\omega)/\pi$ with FDM. The
unbroadened, frequency-binned weights from four shifted logarithmic grids,
$z=0.25, 0.50, 0.75, 1.00$, are averaged and then broadened.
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
- molecular magnets, multiorbital impurity models, and magnetic anisotropy
- impurities in Dirac, Weyl, altermagnetic, and other structured hosts
- dynamical mean-field theory (DMFT) and correlated materials
- reference results for other many-body methods

The [bibliography](docs/docs/publications.md) lists a
selection of these publications. If you publish work using NRG Ljubljana, please add your paper with a
[pull request](https://github.com/rokzitko/nrgljubljana/edit/master/docs/docs/publications.md)
or [open an issue](https://github.com/rokzitko/nrgljubljana/issues).

[DMFT_NRG_KLM](https://github.com/rokzitko/DMFT_NRG_KLM) is a DMFT code for the
Kondo lattice model with NRG as the impurity solver. It uses the improved
logarithmic discretization and self-energy estimator, accepts a
tabulated noninteracting density of states, adjusts the chemical potential to
the desired filling, and calculates single-particle spectra and transport
coefficients.

## Documentation

The documentation is available [online](https://auger.ijs.si/nrgljubljana/site/). Starting points:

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
- [`CONTRIBUTING.md`](CONTRIBUTING.md) explains how to add a published
  application, example, model, benchmark, documentation improvement, or code
  change. Most contributions do not require compiling the source.
- [Project home page](https://nrgljubljana.ijs.si/)
- Contact Rok &#381;itko at [rok.zitko@ijs.si](mailto:rok.zitko@ijs.si) for project and research inquiries.

## Advanced: Compilation from Source

Compile from source to modify the code, to use CUDA diagonalization, or to use
a specific BLAS/LAPACK library. Otherwise install the conda-forge package.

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
- `nrginit++/`: C++ initializer, built-in models, and Wolfram Language and SNEG support for local model files
- `nrginit/`: Mathematica initializer and bundled SNEG library
- `nrgspawn/`: example inputs and reference results prepared with `tools/instantiate/`
- `test/`: tests of the initializers, the solver and the tools
- `share/`: CMake and environment files installed with NRG Ljubljana
- `scripts/`: utilities for inspecting and combining numerical results
- `hooks/`: examples of compiled observation hooks
- `diagnostics/`: checks of convergence with truncation, $z$ and chain length
- `tdnrg/`: worked quench calculations with time-dependent NRG
- `broadening/`: examples of adaptive broadening
- `symmetry_verification/`: comparison of all symmetry types with exact diagonalization
- `docs/`: source of the documentation

## License

NRG Ljubljana is distributed under the GNU General Public License. See `COPYING` for the full license text.

## Acknowledgements

NRG Ljubljana started during Rok &#381;itko's PhD work at the University of
Ljubljana and the Jo&#382;ef Stefan Institute. Collaborators and researchers in the NRG community
have contributed to it through code, discussions and joint work.
