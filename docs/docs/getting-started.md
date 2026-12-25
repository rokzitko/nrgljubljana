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

These programs are needed in addition, depending on what you use:

| Program | Needed for |
| --- | --- |
| Python 3 | `autotune`, `nrg-hook-build` and the flow viewer `nrgflow`; configuring the build with tests (the default) |
| NumPy | Some of the default tests, which are skipped without it; the [scientific tests](testing.md#scientific-validation) need Python 3.10 or newer and NumPy 1.26 or newer, below 3 |
| Perl with `Test::More` and `JSON::PP` | Tests; the scripts in `scripts/` |
| HDF5 command-line tools (`h5dump`) | Tests |

Tests use the interpreters that CMake finds. Select others with
`-DPython3_EXECUTABLE=/path/to/python3` and `-DPERL_EXECUTABLE=/path/to/perl`.
A build with `-DBuild_Tests=OFF` needs neither Python nor Perl.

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
tests are enabled.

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
cmake --build build --parallel 4
cmake --install build
source "$HOME/nrgljubljana/share/nrgljubljanavars.sh"
```

The number after `--parallel` is the number of simultaneous compiler processes.
One solver source needs up to about 1.2 GB of memory; choose the number
accordingly. Without a number, `make` starts all compilations at once.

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
  python numpy "libblas=*=*accelerate" "liblapack=*=*accelerate"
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

### Configure options

| Option | Default | Meaning |
| --- | --- | --- |
| `SYM_MORE` | `ON` | Compile the extended set of symmetry types: superconducting, isospin and symplectic types, among others. The [table of symmetry types](choosing-symmetry.md#capabilities) lists the set of each type. |
| `SYM_ALL` | `ON` | Compile the remaining types: spinless, left–right, orbital and others. `-DSYM_ALL=OFF` shortens the compilation considerably. |
| `Build_Tests` | `ON` | Build the tests. |
| `TEST_LONG` | `OFF` | Long tests. |
| `TEST_SCIENTIFIC` | `OFF` | Comparison with independent exact solutions; needs NumPy. |
| `TEST_CHAIN_LEGACY`, `TEST_CHAIN_RKPW` | `ON` | Tests of the two [tridiagonalization methods](testing.md#independent-chain-backends). |
| `TEST_CHAIN_CROSSCHECK` | `OFF` | Direct comparison of the two methods. |
| `TEST_CHAIN_QUALIFICATION_EXTENDED` | `OFF` | Extended [accuracy tests of the chain coefficients](testing.md#scalar-mapping-qualification). |
| `NRGLJUBLJANA_USE_SYSTEM_DEPS` | `OFF` | Use installed packages instead of downloads. |
| `NRGLJUBLJANA_BLAS_ILP64` | `OFF` | 64-bit integers in BLAS and LAPACK, see [above](#blaslapack-integer-abi). |
| `NRGLJUBLJANA_ENABLE_APP_OPENMP` | `OFF` | OpenMP regions in the solver itself, see [parallelism](parallelism.md). |
| `NRGLJUBLJANA_MKL_THREADING_LAYER` | `AUTO` | Threading layer for MKL builds with `mkl_rt`, see [parallelism](parallelism.md). |
| `NRGLJUBLJANA_ENABLE_CUDA` | `OFF` | Diagonalization on NVIDIA graphics processors. |
| `NRGLJUBLJANA_STRICT_FLOATING_POINT` | `OFF` | For debugging: compile without fused multiply–add and other optimizations that change the rounding, and stop `nrg` at invalid floating-point operations where the platform allows it. |
| `NRGLJUBLJANA_ENABLE_MATHEMATICA` | `ON`, on `aarch64` Linux `OFF` | Search for a Wolfram kernel for the tests of the legacy initializer. |
| `NRGLJUBLJANA_INSTALL_NRGINIT` | `ON` | Install the legacy initializer `nrginit`. `nrginit++` is always installed. |
| `NRGLJUBLJANA_INSTALL_NRGINIT_DIR` | `nrginit` | Its directory, relative to the prefix. |
| `ASAN`, `UBSAN` | `OFF` | Address and undefined-behaviour sanitizers. |
| `ANALYZE_SOURCES` | `OFF` | Static analysis. |

All symmetry types are compiled by default. If the solver or `nrginit++`
rejects a `symtype` of the documentation, the program was configured
with `SYM_MORE=OFF` or `SYM_ALL=OFF`.

## Test

Run the default test suite with:

```sh
ctest --test-dir build -j 4 --output-on-failure --timeout 3600 --no-tests=error
```

It takes about 70 minutes of processor time in an optimized build, and
correspondingly less with several simultaneous tests (`-j`). Increase `--timeout` for slow machines or
debug builds. To check only that the solver works:

```sh
ctest --test-dir build --output-on-failure --no-tests=error -R '^(store|test_clean|test0_clean)$'
```

The tests need neither an installation nor Mathematica. [Testing](testing.md)
describes the individual suites, the options that enable them and the selection by
label.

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

## Other models and baths

The example uses the Anderson model with a flat band. For another problem:

| Task | Where to look |
| --- | --- |
| Choose a built-in model: several impurities or channels, Kondo and spinless models, magnetic field | [Model catalogue](model-catalogue.md), with the Hamiltonian, the parameters and the symmetries of each model |
| Write your own Hamiltonian and operators | [Models and local operators](native-models.md#models-and-local-operators) |
| Choose `symtype` | [Choosing a symmetry type](choosing-symmetry.md) |
| Choose the operators in `ops` | [Native observables](native-observables.md) |
| Use a tabulated $\Gamma(\omega)$, a power law, an analytic expression or a given Wilson chain | [Values of `band`](initializer-parameters.md#values-of-band), [worked examples](nrginit-workflow.md#native-initialization) |
| Set the hybridization for these baths correctly | [Meaning of `Gamma`](initializer-parameters.md#meaning-of-gamma-for-each-band) |
| Superconducting bath | [Superconducting baths](howto-superconducting.md) |
| Anisotropic spin, field in an arbitrary direction | [Magnetic anisotropy](howto-anisotropy.md) |
| Up to six equivalent channels | [Kondo model with symplectic symmetry](howto-multichannel.md#kondo-model-with-symplectic-symmetry) |
| Bath with mixing of the channels | [Matrix Wilson chains](matrix-wilson-chains.md) |
| Choose `Lambda`, `keep`, `z` and the other numerical parameters | [Parameters to set first](parameter-reference.md#parameters-to-set-first) |
| Vary the parameters of one model quickly | [Reusable templates](nrginit-workflow.md#reusable-templates) |
| Use a model written for the Mathematica initializer | [Differences between `nrginit` and `nrginit++`](nrginit-differences.md) |

Run the initializer again after each change of the model, of the bath or of the
list `ops`. In general `nrg` [does not detect](parameter-reference.md#inconsistent-settings-that-run-without-an-error)
that `data` was made with other parameters.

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
  broaden -v spec_FDM_dens_A_d-A_d.bin 4 0.25 0.001 1
)
```

`broaden` reads the named spectrum from `1/` through `4/`, averages the
weights and broadens them with logarithmic width $\alpha=0.25$. The last two
arguments are the temperature $T=0.001$ and the ratio $\omega_0/T=1$: peaks
at $\lvert\omega\rvert\lesssim\omega_0$ are broadened with the constant width
$\omega_0$. Do not omit the ratio. The default of `broaden` is
$\omega_0=10^{-9}T$, and the curve then has narrow spurious peaks at
$\lvert\omega\rvert<T$: in this example their height is 19, while the correct curve does not exceed 2.9.
See [choosing `omega0`](parameter-reference.md#choosing-omega0).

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
