# Getting Started

Install the `nrgljubljana` package in a Conda environment or build it from
source. For the native workflow on this page, use version `2026.12` or newer.

```sh
conda create -n nrg -c conda-forge nrgljubljana
conda activate nrg
nrginit++ --version
```

If the native initializer is unavailable for your platform, follow the
[source build instructions](#build). Once installed, go to the
[first end-to-end calculation](#first-end-to-end-calculation).

## Dependencies

Source builds require CMake 3.25 or newer and C and C++ compilers with
C++20 support. These dependencies must be installed on the system regardless
of how the remaining C++ dependencies are resolved:

- threaded BLAS and LAPACK, typically MKL or OpenBLAS
- MPI with C++ support
- Boost 1.68 or newer, including the MPI and serialization components
- GSL 2.0 or newer
- GMP, including the C++ library
- HDF5 with the C and high-level components

OpenMP is required only when application-level OpenMP regions are enabled or
when the selected BLAS/LAPACK threading implementation requires it. The native
initializer `nrginit++` and `nrg` build and run without Mathematica. The legacy
`nrginit` launcher and its integration tests use a Wolfram kernel. Optional
CUDA support requires a CUDA Toolkit with cuSOLVER, cuBLAS, and cuDART.

### Dependency resolution

The default `NRGLJUBLJANA_USE_SYSTEM_DEPS=OFF` configuration downloads
CPM.cmake and uses it to obtain:

- GoogleTest 1.15.2 when tests are enabled (the default for a top-level build)
- Eigen 3.4.0 when a compatible system Eigen package is unavailable
- HighFive 3.1.0
- fmt 12.2.0
- range-v3 0.12.0

The first configure requires Git and network access unless these sources are
already available in the CPM source cache.

For a network-free build, install CMake config packages for Eigen 3.4 or newer,
HighFive, fmt 11 or newer, and range-v3, then configure with
`-DNRGLJUBLJANA_USE_SYSTEM_DEPS=ON`. GoogleTest must also be installed when
tests are enabled. The test suite also uses Perl with `Test::More` and `JSON::PP`,
and the HDF5 command-line tools. Set `-DPERL_EXECUTABLE=/path/to/perl` to select
a different Perl installation. Use `-DBuild_Tests=OFF` to build without tests.

### BLAS/LAPACK integer ABI

The BLAS integer ABI is independent of the operating system's pointer size.
The usual LP64 interface passes 32-bit integers to BLAS and LAPACK, while the
ILP64 interface passes 64-bit integers. NRG Ljubljana defaults to LP64 through
`NRGLJUBLJANA_BLAS_ILP64=OFF`; enabling the option selects ILP64. The option
also fixes CMake's `BLA_SIZEOF_INTEGER` to `4` or `8`, and configuration rejects
an explicitly contradictory value.

The selected BLAS and LAPACK libraries, the project declarations, and any
dispatcher interface must all use the same integer width and symbol naming
convention. An ABI mismatch may still link successfully but passes arguments
with the wrong layout and is unsafe. Typical explicit selections are:

```sh
# LP64 OpenBLAS
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/nrgljubljana/ \
  -DNRGLJUBLJANA_BLAS_ILP64=OFF -DBLA_VENDOR=OpenBLAS

# LP64 Intel MKL
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/nrgljubljana/ \
  -DNRGLJUBLJANA_BLAS_ILP64=OFF -DBLA_VENDOR=Intel10_64lp

# ILP64 Intel MKL
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/nrgljubljana/ \
  -DNRGLJUBLJANA_BLAS_ILP64=ON -DBLA_VENDOR=Intel10_64ilp
```

For ILP64, prefer MKL's direct `Intel10_64ilp` interface. An `mkl_rt`
dispatcher build is only compatible when its runtime interface layer is also
set to ILP64; NRG Ljubljana does not select that layer. OpenBLAS is compatible
with ILP64 only when the installed library was built for 64-bit integers and
exports a symbol convention detected by this project. Apple Accelerate is an
LP64 choice with the supported CMake versions. ILP64 declarations currently
use a 64-bit C++ `long`, so the option is not supported on LLP64 platforms such
as Windows. The ILP64 path is covered in CI on Linux x86-64 with Intel MKL.

## Build

CMake requires an explicit absolute install prefix. Configure, build, install,
and load the installed environment with:

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/nrgljubljana/
cmake --build build --parallel
cmake --install build
source "$HOME/nrgljubljana/share/nrgljubljanavars.sh"
```

Source `nrgljubljanavars.sh` in each new shell that will use the installation.
It sets the executable, library, include, and CMake package search paths. With
a nondefault `CMAKE_INSTALL_DATADIR`, the script is installed under that
directory instead of `share`; CMake prints the exact path during configuration.

### macOS

Two dependency routes are tested on Apple Silicon. Both use Apple Accelerate
for BLAS/LAPACK, which is LP64 only, so keep `NRGLJUBLJANA_BLAS_ILP64=OFF`.
Application OpenMP stays at its default `OFF`.

A conda-forge environment, as used for local development:

```sh
conda create -n nrg-build -c conda-forge cmake ninja c-compiler cxx-compiler perl \
  mpich libboost-devel libboost-mpi gsl gmp hdf5 eigen highfive fmt range-v3 gtest \
  "libblas=*=*accelerate" "liblapack=*=*accelerate"
conda activate nrg-build
cmake -S . -B build -G Ninja -DCMAKE_INSTALL_PREFIX=$HOME/nrgljubljana/ \
  -DNRGLJUBLJANA_USE_SYSTEM_DEPS=ON
```

Homebrew with LLVM clang, as in the macOS CI jobs:

```sh
brew install cmake llvm boost boost-mpi eigen hdf5 open-mpi gsl gmp
export PATH="$(brew --prefix llvm)/bin:$PATH" CC=clang CXX=clang++ CXXFLAGS=-stdlib=libc++
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/nrgljubljana/
```

On macOS the installed executables carry a loader-relative `LC_RPATH`
(`@loader_path/../lib`) to `libnrgljubljana_c`. They therefore run without
`DYLD_LIBRARY_PATH`, which System Integrity Protection removes whenever a
program is started through `/bin/sh`, `/usr/bin/env`, or the system Perl, as
in typical driver scripts. `nrgljubljanavars.sh` locates its installation tree
when sourced from bash or zsh. For locating the Mathematica kernel used by
`nrginit`, see [First End-To-End Calculation](#first-end-to-end-calculation).

For a debug build:

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/nrgljubljana/ -DCMAKE_BUILD_TYPE=Debug
```

Useful configure options:

- `-DBuild_Tests=ON|OFF` controls the test build (default: `ON` for a top-level build)
- `-DTEST_LONG=ON` enables long-running tests
- `-DTEST_CHAIN_LEGACY=ON|OFF` and `-DTEST_CHAIN_RKPW=ON|OFF` select independent scalar-chain test backends (both default: `ON`)
- `-DTEST_CHAIN_CROSSCHECK=ON` enables optional cross-backend comparisons, only with both backend tests enabled (default: `OFF`)
- `-DTEST_SCIENTIFIC=ON` enables Python/NumPy finite-chain ED validation (default: `OFF`)
- `-DASAN=ON -DUBSAN=ON` enables sanitizer builds
- `-DANALYZE_SOURCES=ON` turns on static analysis hooks
- `-DNRGLJUBLJANA_ENABLE_APP_OPENMP=ON|OFF` enables application-level OpenMP regions (default: `OFF`)
- `-DNRGLJUBLJANA_ENABLE_CUDA=ON|OFF` requests CUDA/cuSOLVER support (default: `OFF`)
- `-DNRGLJUBLJANA_ENABLE_MATHEMATICA=ON|OFF` controls Wolfram kernel discovery for legacy tests (default `OFF` on `aarch64`, `ON` otherwise).
- `-DNRGLJUBLJANA_INSTALL_NRGINIT=ON|OFF` controls installation of the legacy scripts (default `ON`). Native `nrginit++` is installed in either configuration.
- `-DNRGLJUBLJANA_BLAS_ILP64=ON|OFF` selects the 64-bit or 32-bit BLAS/LAPACK integer ABI (default: `OFF`)
- `-DNRGLJUBLJANA_INSTALL_NRGINIT=ON|OFF` controls installation of the `nrginit` scripts (default: `ON`)
- `-DNRGLJUBLJANA_USE_SYSTEM_DEPS=ON|OFF` uses preinstalled dependencies instead of CPM downloads (default: `OFF`)

## Test

Run the default test suite with:

```sh
ctest --test-dir build --output-on-failure --timeout 3600 --no-tests=error
```

Increase `--timeout` for slow machines or debug builds.

The native initializer tests and solver regressions with prepared data run
without Mathematica. CMake registers legacy initializer tests when it finds
Mathematica and the required symmetry build options are enabled.

Chain-producing tests have explicit `base_legacy`/`base_rkpw` names and
independent workdirs. To omit legacy coverage, configure with
`-DTEST_CHAIN_LEGACY=OFF`, then select RKPW with
`ctest --test-dir build -L '^chain-rkpw$' --output-on-failure --no-tests=error`.
These test options do not change production defaults. See
[Testing](testing.md#independent-chain-backends) for symmetry/Mathematica gates,
crosscheck labels, and the distinction between fixed-seed and regenerated
coverage. Prepared scientific fixtures need no license; their separately
gated regeneration tests do.

Useful focused runs from `CONTRIBUTING.md`:

```sh
ctest --test-dir build --output-on-failure -R '^(store|test_clean|test0_clean)$'
ctest --test-dir build --output-on-failure -R '^(adapt|nrgchain)'
ctest --test-dir build --output-on-failure -R '^(test_dmnrg_only|test_fdm_only|test65_algorithms_mats)$'
```

## First End-To-End Calculation

Prepare the minimal single-impurity Anderson model with `nrginit++`. The
initializer constructs the Hamiltonian and Wilson chain from `param`.

The impurity is a single orbital coupled to a flat conduction band. Up to
an additive constant, its local Hamiltonian is

$$
H_{\rm imp}=\epsilon_d(n_\uparrow+n_\downarrow)+U n_\uparrow n_\downarrow,
\qquad \epsilon_d=\delta-U/2.
$$

Here $n_\sigma$ counts electrons of spin $\sigma$ on the orbital. In units
of the half-bandwidth, the input below gives $\epsilon_d=-0.4$ and a
hybridization width $\Gamma=\pi\rho V^2=0.1$, where $\rho$ is the bath
density of states per spin and $V$ is the real hopping to the bath.

Start in a new directory. The initializers and `nrg` read and write the current
directory, and optional files left by an older calculation are not cleaned up
automatically.

```sh
run_dir="$(mktemp -d "$HOME/nrg-minimal.XXXXXX")"
cd "$run_dir"
cat > param <<'EOF'
[param]
symtype=QS
model=SIAM

U=1.0
Gamma=0.1
delta=0.1
band=flat

discretization=Z
Lambda=2.0

Nmax=4
keep=100

ops=n_d
EOF
```

Generate the seed Hamiltonian, operators, and Wilson-chain coefficients with
the native initializer.

To measure the von Neumann entropy of the bare Anderson orbital in the
ground state, add `impurity_entanglement=true` to `[param]` **before** running `nrginit++`.
The initializer supplies the required operators automatically. After `nrg`
finishes, read `S_vN` (in nats) and the ground-state degeneracy `g` in
[`impurity_entanglement.dat`](output-formats.md#bare-impurity-entropy).

```sh
nrginit++ && test -s data
```

### Run the solver

Run the iterative solver after the initializer writes `data`.

```sh
nrg && test -f DONE
```

For this input, the main persistent results are:

- `td`: one row of thermodynamic quantities for the seed problem and each NRG
  shell
- `custom`: expectation values for requested scalar operators, including
  `n_d`
- `DONE`: an empty completion marker created at the end of a successful fresh
  run when `done=true`

Inspect the headers and first data rows with:

```sh
sed -n '1,2p' td
sed -n '1,3p' custom
```

The first data row of `custom` should give $T\simeq 1.0201$ and
$\langle n_d\rangle\simeq 0.9630$ for the total occupation of the two spin
states. As a check, set `delta=0` and rerun both programs in a fresh directory.
Particle-hole symmetry then fixes the occupation to one at every shell.

`td` describes the impurity **and** the bath sites included at each shell.
For the thermodynamic impurity entropy, subtract the `S` column of a
matching bath-only run from that of the full system at the same shell
temperatures. For the bath, set `model=CLEAN` and omit `ops=n_d` and
`impurity_entanglement`. `Nmax=4` suffices to check the installation.
Studying the low-temperature Kondo regime requires a longer chain and
checks of convergence with truncation. See [Output formats](output-formats.md)
for the column definitions.

The runtime also creates a uniquely named temporary workdir for eigenspectra
and density matrices used between phases. `nrg -w DIR` or `NRG_WORKDIR=DIR`
selects the parent of that temporary directory; neither setting relocates
`td`, `custom`, spectra, or other persistent results. With the default
`resume=false`, the temporary workdir is for this run only.

For restartable calculations, set `resume=true` in `param` before the initial
run and invoke `nrg --checkpoint-dir DIR`. Unlike `-w`, this option creates or
reopens exactly `DIR`, locks it against concurrent solver processes, and
preserves the directory after exit. Repeat the same command after an
interruption; completed diagonalizations are loaded while all shells are
replayed to reconstruct complete output files. The checkpoint files are native
same-build artifacts and require unchanged `param` and `data` inputs. If `nrg`
rejects an unsupported unitary format, rerun with a fresh checkpoint directory;
there is no migration. Incompatible density files alone do not require a fresh
directory: `nrg` rebuilds the affected family.

It is normal for `nrg` to report initializer-only keys such as `model`, `U`,
`Gamma`, `band`, and `Nmax` under `Unused settings`. Review the list because a
misspelled runtime key appears in the same place. The complete ownership and
syntax rules are in the [parameter reference](parameter-reference.md).

## Model and chain variants

Set `Ninit=1` or `Ninit=2` to include additional Wilson sites when preparing
`data` with `nrginit++`. The solver starts from that cluster and continues
to `Nmax`, which must be larger than `Ninit`.
For native flat-band runs, `discretization=C` and `discretization=Y` select
the Campo–Oliveira and Yoshida schemes.

Use `symtype=QSZ` for spin-resolved spectra with `nrginit++`. To add a
local field to the built-in SIAM, set `variant=MAGFIELD` in `[param]`
and `B` in `[extra]`. For a spin-split Wilson band, set `polarized=true`,
`band=flat_with_bulk_field`, `discretization=Z`, and `bulkh` in `[param]`.
Use `B=0` for the `MAGFIELD` variant in QS or SPSU2.
Use `globalB` with `polarized=true` for a field on Wilson site zero.
With a build configured using `SYM_MORE=ON`, set `bcsgap` in `[param]`
for a flat band with constant superconducting pairing. Choose
`symtype=SPU1` for spin projection or `symtype=SPSU2` for SU(2) spin.
The same build supports `ISO`, `ISO2`, and `ISOSZ` for
particle-hole-symmetric flat bands. Use `ISOSZ` for a local field
on a particle-hole-symmetric SIAM with `delta=0`.

For the [symmetric superconducting junction](howto-superconducting.md#sds-junction-in-even-and-odd-channels),
set `symtype=SPSU2`, `model=ONE`, and `variant=SDS`. Supply opposite real
gaps in `[param]`, for example `bcsgap1=0.05` and `bcsgap2=-0.05`, and the
phase `phi` in `[extra]`. Request `ops=jc2` for the current.

With `SYM_ALL=ON`, `nrginit++` also prepares real flat-band seeds for
`U1`, `NONE`, `P`, `PP`, `QSZ4`, and `SPZ4`.
The same build supports the left–right symmetry variants for models with
identical flat bands in the two channels. A local model can assign
`lrchain` to specify which orbitals are exchanged under reflection.
It also supports `SU2` for particle-hole-symmetric models with
isospin symmetry, and `DBLQSZ`, `DBLSU2`, and `DBLISOSZ` for
two channels with separately conserved quantum numbers.
For `QSTZ` and `QSZTZ`, the same build accepts a
[local model declaring its orbital charges](nrginit-workflow.md#native-orbital-projection-models)
with three identical flat bands, `Ninit=0`, and zero or one impurity.
For QSZTZ transverse spin spectra, declare
`mtQSZTZLadderOps` in `modeloperators.m` before generating `data`.
[Transverse spin operators](nrginit-workflow.md#transverse-spin-operators)
For an impurity-free seed use `model=CLEAN`, `model=ZERO`, or
`model=ZERO3CH` for one, two, or three channels, respectively. If the
symmetry supports interleaved iteration, set `Ninit=0` with
`substeps=true` to grow the channels one at a time.
For four channels in QS, declare `def4ch[0]; H = H0;` in a local model
with `Ninit=0`.

For two side-coupled dots, use `model=SIDE` with interdot hopping `t`.
Set `variant=MAGFIELD` and `symtype=QSZ` to apply `[extra] B` to both dots.
[Models and local operators](nrginit-workflow.md#models-and-local-operators)

For two dot orbitals with separate Wilson channels and a shared charging
energy, use `model=SU4`, `symtype=QSZ`, and `Ninit=0`. Supply `B`, `Borb`,
and `phi` in `[extra]`.

Use `model=ZERO3CH` with `QST` or `QJ` for a three-channel flat bath
at `Ninit=0` with `SYM_ALL=ON`.
[Native QST and QJ baths](nrginit-workflow.md#native-qst-and-qj-baths)

For a single-channel neutral spin impurity, select `model=KONDO`
and set `spin`, `Jkondo`, and `B` in `[extra]`. Use `model=KONDO2CH`
with `Jkondo1` and `Jkondo2` for independent couplings to two channels.
For a custom exchange model, declare the spin in a local `.m` file with
`Ninit=0`.
Select `ops=S` for the reduced impurity operator in a total-spin
symmetry or `ops=SZ` for the longitudinal component where available.
[Native spin and orbital impurity states](nrginit-workflow.md#native-spin-and-orbital-impurity-states)

For Kondo exchange with a singly occupied impurity orbital, set
`variant=KONDO` with `model=SIAM`, `ONE`, or `3CH1` for one, two, or
three channels. Set `Jkondo` for one channel or one numbered `Jkondo`
coupling per channel in `[extra]`. Use `symtype=QS` and `substeps=true`
for interleaved iteration.
[Projected impurity models](nrginit-workflow.md#models-and-local-operators)

For a single neutral spin coupled to two channels with independent
anisotropy components, select `model=ONEKONDO2CH` and `variant=FULL`.
`variant=FULLBY` also accepts a field along the $y$ axis with
`options=COMPLEX`.
[Two-channel Kondo parameters](parameter-reference.md#model-and-initialization)

For two neutral spins in one channel, use `model=TWOKONDO` with
`spin1`, `spin2`, `Jkondo1`, `Jkondo2`, and `B` in `[extra]`.
For the two-channel model with bath isospin, use `model=TWOKONDO2CH`,
`variant=FULL`, and `symtype=SU2` with `SYM_ALL=ON`.
[Two-impurity exchange models](nrginit-workflow.md#native-spin-and-orbital-impurity-states)

For spinless flat bands with `SYM_ALL=ON`, choose `symtype=SL` for
total charge or `symtype=SL3` for three separately conserved charges.
Keep `substeps=false` for both spinless symmetries.
For three spinless dots with one channel each, also select `model=SL3`
and set `Ninit=0`. The dot energies, hybridizations, and interdot
repulsion are set in `[extra]`.
[SL3 parameters](parameter-reference.md#model-and-initialization)

For complex gaps or phase-dependent hopping, add `options=COMPLEX`
to a direct `nrginit++` calculation. A gap such as
`bcsgap=!0.1+0.1I` supplies both components. See
[complex seeds](nrginit-workflow.md#complex-seeds).

For a field along an arbitrary axis on the SIAM impurity, select
`variant=MAGFIELDXYZ` with `symtype=U1` or `SU2` in a `SYM_ALL=ON`
build. Set all three components `Bx`, `By`, and `Bz` in `[extra]`
and use `options=COMPLEX` when `By` is nonzero.

For a SIAM with anomalous impurity hybridization, use
`variant=MAJORANAUPDO` with `symtype=P` and set `majdeltaup`,
`majdeltado`, and `anodelta` in `[extra]`.

For an energy-dependent hybridization expressed in Wolfram Language,
use `band=dmft` and `discretization=Yoshida`. Set `gamma` in the
`[dmft]` section of `param`. See [Yoshida DMFT bands](nrginit-workflow.md#yoshida-dmft-bands).

For a semicircular hybridization, use `band=cosine` with
`discretization=Yoshida` or `discretization=Z`.

For a one-channel tabulated hybridization, use `band=asymode` with
`discretization=Z` and `solpath=.`. Generate the two
representative-energy tables with `adapt P` and `adapt N` in the
calculation directory, then run `nrginit++`. See
[native initialization](nrginit-workflow.md#native-initialization).

To initialize a QS or QSZ calculation from existing scalar Wilson
coefficients, set `band=manual` and `tri=manual`. Place the `xi`, `zeta`,
and `theta` tables in the calculation directory before running `nrginit++`.
Set site-zero onsite energies in the first entry of the corresponding `zeta`
tables. The initializer uses the chain length resolved from `Nmax` or `Tmin`.
See [manual scalar chains](nrginit-workflow.md#manual-scalar-chains).

The initializer prints `Success!` and leaves `data` in the calculation
directory on success. For specialized workflows that use the Wolfram kernel,
see [legacy Mathematica initialization](nrginit-workflow.md#legacy-mathematica-initialization).

For a calculation limited to the native site-zero seed, use `Ninit=0`
and `Nmax=0` with `nrginit++`.

To specify the SIAM level as an explicit `eps` in `[extra]`, use
`variant=EPS` or `variant=MAGFIELDEPS` with a longitudinal field.

To reuse the native SIAM seed structure at `Ninit=0` across parameter sets, add
`options=GENERATE_TEMPLATE` to `[param]` before running `nrginit++`.
Run `instantiate --template-dir .` to turn the resulting `data.in` bundle
into `data` for the current parameters. This works with flat bands and
with manual scalar tables for the one-channel QS SIAM. See
[reusable templates](nrginit-workflow.md#reusable-templates).
For adaptive broadening with a flat band, run `instantiate` with
`adaptive_broadening=true` to also prepare `dhdz.in`.

For a local one-channel QS Kondo-lattice model with a spinful dot and
one localized spin at `Ninit=0`, use
`options=GENERATE_TEMPLATE GENERATE_TEMPLATE_ALL` with the local
coefficients supplied in `[extra]`. The resulting template can be
instantiated for a fixed-mesh `asymode` bath as well.

For the particle–hole-symmetric Kondo model, `instantiate --sp2k-kondo`
generates `data` directly for the symplectic Kondo symmetries. Set `channels` (one to six)
and `spin` (default `1`, e.g. `3/2`) in `[extra]`. For a pseudogap or
integrably divergent DOS, set `band=powerlaw` and `exponent` in `[param]`;
see the [power-law and tabulated bath example](howto-multichannel.md#structured-baths).
For [groups of equivalent channels](howto-multichannel.md#groups-of-equivalent-channels)
use `SP2KGSU2` with e.g. `channels=5`, `groups=3 2` and `exchange=0.404 0.394`,
or `SP2KGSZ` when including a local `anisotropy`.
For [rhombic anisotropy or transverse fields](howto-multichannel.md#rhombic-anisotropy-and-transverse-fields)
use `SP2K` or a conserved rotation (`SP2KX4`, `SP2KY4`, `SP2KZ4`) with the ungrouped initializer.
For longitudinal impurity
responses, select `SP2KSZ`, set `B` and `D4` as needed (both default to zero) and request the
singlets in `[param] ops` before generating `data`. At isotropy, `SP2KSU2`
can generate the spin and quadrupole tensors with `ops=S_imp Q_imp`,
the [boundary probes](howto-multichannel.md#boundary-perturbations-at-isotropy)
with `ops=X_imp Channel_imp Potential_0` for two or more channels, or
the local electron and Kondo scattering vertex with `ops=f0 T_imp`. See the
[example parameter file and commands](howto-multichannel.md#kondo-model-with-symplectic-symmetry).
For a [fundamental symplectic Kondo moment](sp2k-impurities.md#fundamental-symplectic-kondo-impurity),
set `symtype=SP2KSU2` and `[extra] channels` and `jsp`, then run
`instantiate --sp2k-fundamental-kondo` followed by `nrg`.
For [degenerate Anderson–Hund orbitals](sp2k-impurities.md#multiorbital-andersonhund-impurity),
set `symtype=SP2KSU2`, supply `[extra] channels`, `JH` and `V`, and run
`instantiate --sp2k-anderson-hund` followed by `nrg`.
For a cluster or a general mixed-valence impurity, use
[`instantiate --sp2k-impurity FILE`](sp2k-impurities.md). The model file
specifies the multiplets, couplings and reduced operators. Regenerate `data`
after changing the model or adding operators to `ops`.

For a three-channel `symtype=QSZTZ` model, declare the impurity orbital charges
in the model before generating `data`. Regenerate the seed when those rules
change. See [native orbital-projection models](nrginit-workflow.md#native-orbital-projection-models).

For the native `QJ` bath, use three identical flat bands with `model=ZERO3CH`.
The legacy `QJ` model can also group impurity orbitals into triplets. See
[native QST and QJ baths](nrginit-workflow.md#native-qst-and-qj-baths) and
[legacy QJ basis initialization](nrginit-workflow.md#qj-basis).

<a id="optional-scalar-chain-backend"></a>

### Scalar chain backends

The native initializer uses Lanczos with `tri=old`, the default. Set
`tri=rkpw` before running `nrginit++` to write a complete scalar chain
using machine-arithmetic Rutishauser/Gragg–Harrod reconstruction.

```ini
tri=rkpw
```

To reconstruct the chain during solver startup with the same method used
for the seed, use the following settings.

```ini
tri=cpp
tridiag_method=rkpw
```

Regenerate `data` after changing the backend. Native Lanczos chooses at
least 4096 bits automatically; `preccpp` overrides the precision in bits.
Use full chain generation for a nonzero all-site
`globalh` shift with a compatible symmetry. The native initializer requires
`gap=0` or omission. See [scalar chain settings](parameter-reference.md#discretization-and-wilson-chain)
and [legacy chain reconstruction](nrginit-workflow.md#legacy-wilson-chain-reconstruction).

To move beyond the ungapped example, initializer nonzero hard gaps require
`band=asymode`, `adapt=false`, and complete fixed-mesh integral FSOL tables.
`boundary` is normalized to the band, and finite table coverage and resolvable
shells limit `mMAX`. See [Bounded hard gaps](nrginit-workflow.md#bounded-hard-gaps)
before changing these generation inputs; regenerate tables and `data` together.

## Combining spectra from several z runs

To reduce discretization oscillations, sample the same Anderson model at
four shifts $z$ of the logarithmic mesh. Each shift needs its own Wilson
chain. The following script runs in a new directory and saves unbroadened
full-density-matrix (FDM) spectra. `Tmin_ratio=0.1` sets the target chain
energy scale to one tenth of the physical temperature `T`.

```sh
(
  set -e
  work=$(mktemp -d)
  cd "$work"
  echo "Spectra: $work"
  i=0
  for z in 0.25 0.5 0.75 1; do
    i=$((i+1))
    mkdir "$i"
    cat > "$i/param" <<EOF
[param]
model=SIAM
symtype=QS
band=flat
U=1
Gamma=0.1
delta=0.1
Lambda=2
discretization=Z
z=$z
T=0.001
Tmin_ratio=0.1
keep=200
ops=A_d n_d
specd=A_d-A_d
fdm=true
savebins=true
broaden=false
EOF
    (cd "$i" && nrginit++ && nrg > nrg.log)
  done
  broaden -v spec_FDM_dens_A_d-A_d.bin 4 0.25 0.001
)
```

`broaden` reads the named spectrum from `1/` through `4/`, averages the
weights and broadens them with logarithmic width 0.25 at $T=0.001$.
Check that `Total weight` before broadening is close to one: the fermion
anticommutator gives unit weight **per spin**. The columns of `spec.dat`
are frequency $\omega$ and spectral density $A_{d\sigma}(\omega)$.
The finite output mesh and broadening kernel can change the integrated
area of this curve.

To compute z derivatives for adaptive broadening in a supported scalar
calculation, set `adaptive_broadening=true` before preparing the seed.
`savebins` then defaults to true, and spectra with z sensitivities use the
same basename with an `.h5` extension. Follow the
[adaptive broadening guide](adaptive-broadening.md) for complete examples.
