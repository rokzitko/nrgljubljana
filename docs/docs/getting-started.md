# Getting Started

Install the `nrgljubljana` package in a Conda environment. The calculations on
this page need `nrginit++`, i.e. version `2026.12` or newer.

```sh
conda create -n nrg -c conda-forge nrgljubljana
conda activate nrg
nrginit++ --version
```

The [Conda guide](https://github.com/rokzitko/nrgljubljana/blob/master/README.conda-forge.md)
covers the installation of Conda itself and updates. If conda-forge has no
sufficiently new version for your platform, [build from source](#dependencies).

## First End-To-End Calculation

This calculation treats an Anderson impurity in a flat band and follows the
screening of its spin with decreasing temperature. Up to an additive constant,
the impurity Hamiltonian is

$$
H_{\rm imp}=\epsilon_d(n_\uparrow+n_\downarrow)+U n_\uparrow n_\downarrow,
\qquad \epsilon_d=\delta-U/2.
$$

Here $n_\sigma$ counts electrons of spin $\sigma$ on the orbital. In units
of the half-bandwidth, the input below gives $\epsilon_d=-0.4$ and a
hybridization width $\Gamma=\pi\rho V^2=0.1$, where $\rho$ is the bath
density of states per spin and $V$ is the real hopping to the bath.

Start in a new directory. The initializers and `nrg` read and write the current
directory, and optional files left by an older calculation are not removed.

```sh
run_dir="$(mktemp -d "$HOME/nrg-siam.XXXXXX")"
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

Nmax=50
keep=300

ops=n_d
EOF
```

`nrginit++` constructs the Hamiltonian of the impurity and the first site, the
operators and the coefficients of the Wilson chain, and writes them to `data`:

```sh
nrginit++ && test -s data
```

### Run the solver

```sh
nrg > log && test -f DONE
```

The run takes about a second. `nrg` reads `param` and `data` in the current
directory and writes all results there. Use a separate directory for each
calculation. The log goes to standard output and is saved only if you redirect
it. [Log and error messages](troubleshooting.md) explains it, and
[Parallelism](parallelism.md) how to set the number of threads and to run with MPI.

The results are:

- `td`: one row of thermodynamic quantities for the seed problem and each NRG
  shell
- `custom`: expectation values for requested scalar operators, including
  `n_d`
- `DONE`: an empty completion marker created at the end of a successful
  run when `done=true` (the default)

`nrg` lists initializer-only keys such as `model`, `U`,
`Gamma`, `band`, and `Nmax` under `Unused settings`. Review the list, because a
misspelled runtime key appears in the same place. The
[parameter reference](parameter-reference.md) gives the syntax of `param` and
the program that reads each parameter.

### Interpret the results

```sh
sed -n '1,2p' td
sed -n '1,3p' custom
tail -n 1 custom
```

Each row belongs to the temperature $T_N$ of a shell. The first data row of
`custom` gives $T\simeq 1.0201$ and $\langle n_d\rangle\simeq 0.9630$ for the
total occupation of the two spin states, the last one
$\langle n_d\rangle\simeq 0.9609$ at $T\simeq3\times10^{-8}$. As a check, set
`delta=0` and rerun both programs in a fresh directory. Particle-hole symmetry
then fixes the occupation to one at every shell.

`td` describes the impurity **and** the bath sites included at each shell. For
the impurity entropy, subtract the `S` column of a run for the bath alone
(`model=CLEAN`, without `ops=n_d`) at the same shell temperatures:

```sh
mkdir bath
sed -e 's/SIAM/CLEAN/' -e '/^ops=/d' param > bath/param
(cd bath && nrginit++ && nrg > log)
paste td bath/td | awk '!/^#/ {print $1, $9-$18}' > S_imp.dat
```

| $T$ | $S_{\rm imp}/k_B$ | |
| --- | --- | --- |
| 1.0 | 1.33 | nearly free orbital with four states, $\ln4=1.39$ |
| 0.064 | 0.69 | local moment, $\ln2=0.69$ |
| 0.0020 | 0.37 | Kondo crossover |
| $1.1\times10^{-5}$ | 0.004 | screened spin |

Before using such results, repeat the calculation with a larger `keep` and a
smaller `Lambda` to check the convergence. See
[Output formats](output-formats.md) for the definitions of the columns.

To measure the von Neumann entropy of the bare Anderson orbital in the
ground state, add `impurity_entanglement=true` to `[param]` **before** running `nrginit++`
(and omit it for the bath). The initializer supplies the required operators. After `nrg`
finishes, read `S_vN` (in nats) and the ground-state degeneracy `g` in
[`impurity_entanglement.dat`](output-formats.md#bare-impurity-entropy).

### Temporary files and restarts

For algorithms with a second sweep, such as FDM, `nrg` stores eigenspectra
and density matrices in a uniquely named temporary workdir. `nrg -w DIR` or `NRG_WORKDIR=DIR`
selects its parent directory, which must exist; the default is the current directory. `-w` takes precedence. Neither setting relocates
`td`, `custom`, spectra, or other results. The [size](parallelism.md#memory-and-disk-space) of the workdir can reach many gigabytes, and it
is left behind if the run is killed.

To be able to continue an interrupted run, set `resume=true` in `param` before the first
run and use `nrg --checkpoint-dir DIR`. This option creates or
reopens exactly `DIR`, locks it against concurrent solver processes, and
preserves the directory after exit. Repeat the same command after an
interruption: `nrg` loads the completed diagonalizations and repeats the rest of the calculation for all shells, so that the
output files are complete. A restart requires the same build of `nrg` and unchanged `param` and `data`; otherwise
use a new checkpoint directory. See the [details](parameter-reference.md#accumulation-and-linear-mesh).

## Other models and baths

| Task | Where to look |
| --- | --- |
| Choose a built-in model: several impurities or channels, Kondo and spinless models, magnetic field | [Model catalogue](model-catalogue.md), with the Hamiltonian, the parameters and the symmetries of each model |
| Write your own Hamiltonian and operators | [Models and local operators](native-models.md#models-and-local-operators) |
| Choose `symtype` | [Choosing a symmetry type](choosing-symmetry.md) |
| Choose the operators in `ops` | [Native observables](native-observables.md) |
| Use a tabulated $\Gamma(\omega)$, an analytic expression, a [power law](nrginit-workflow.md#yoshida-dmft-bands) or a given Wilson chain | [Values of `band`](initializer-parameters.md#values-of-band), [worked examples](nrginit-workflow.md#native-initialization) |
| Set the hybridization for these baths correctly | [Meaning of `Gamma`](initializer-parameters.md#meaning-of-gamma-for-each-band) |
| Superconducting bath | [Superconducting baths](howto-superconducting.md) |
| Anisotropic spin, field in an arbitrary direction | [Magnetic anisotropy](howto-anisotropy.md) |
| Up to six equivalent channels | [Kondo model with symplectic symmetry](howto-multichannel.md#kondo-model-with-symplectic-symmetry) |
| Bath with mixing of the channels | [Matrix Wilson chains](matrix-wilson-chains.md) |
| Choose `Lambda`, `keep`, `z` and the other numerical parameters | [Parameters to set first](parameter-reference.md#parameters-to-set-first) |
| Vary the parameters of one model quickly | [Reusable templates](nrginit-workflow.md#reusable-templates) |
| Use a model written for the Mathematica initializer | [Differences between `nrginit` and `nrginit++`](nrginit-differences.md) |

Run the initializer again after each change of the model, of the bath or of the
list `ops`. In most cases `nrg` [does not detect](parameter-reference.md#inconsistent-settings-that-run-without-an-error)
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
area of this curve; here it is 0.9995.

The curve has the Kondo resonance at $\omega\simeq0$ and charge-transfer maxima at
$\omega=-0.45$ and $0.70$, near $\epsilon_d=-0.4$ and $\epsilon_d+U=0.6$. The temperature
reduces the height of the resonance to 2.9. With `T=0.0001` it is 3.16, close to
the value $\sin^2(\pi\langle n_d\rangle/2)/\pi\Gamma=3.17$ of the Friedel sum rule.

To compute z derivatives for adaptive broadening in a supported scalar
calculation, set `adaptive_broadening=true` before preparing the seed.
`savebins` then defaults to true, and spectra with z sensitivities use the
same basename with an `.h5` extension. Follow the
[adaptive broadening guide](adaptive-broadening.md) for complete examples.

## Dependencies

This and the following sections are for users who build NRG Ljubljana from
source. A build requires CMake 3.25 or newer, C and C++ compilers with
C++20 support, and these libraries:

- threaded BLAS and LAPACK, typically MKL or OpenBLAS
- MPI with C++ support
- Boost 1.68 or newer, including the MPI and serialization components
- GSL 2.1 or newer
- GMP, including the C++ library
- HDF5 with the C and high-level components

Some features need additional programs:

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
when the selected BLAS/LAPACK threading implementation requires it.
`nrginit++` and `nrg` build and run without Mathematica; only the Mathematica
initializer `nrginit` and its tests use a Wolfram kernel. Optional
CUDA support requires a CUDA Toolkit with cuSOLVER, cuBLAS, and cuDART.

### Dependency resolution

By default (`NRGLJUBLJANA_USE_SYSTEM_DEPS=OFF`) the configuration downloads
CPM.cmake, a CMake script for downloading libraries, and uses it to obtain:

- GoogleTest 1.15.2 when tests are enabled (the default for a top-level build)
- Eigen 3.4.0 when no installed Eigen package is found
- HighFive 3.1.0
- fmt 12.2.0
- range-v3 0.12.0

If an installed Eigen is older than 3.4.0, the configuration stops. Add
`-DCMAKE_DISABLE_FIND_PACKAGE_Eigen3=ON` to ignore it and download version 3.4.0.

The first configure requires Git and network access unless these sources are
already available in the CPM source cache, the directory given by the environment variable
`CPM_SOURCE_CACHE` or by `-DCPM_SOURCE_CACHE=DIR`. To build on a computer without network access, configure once
elsewhere with this variable set, copy the directory and set the variable to its new location. Without the variable each build directory
downloads its own copy.

To use installed libraries instead, install CMake config packages for Eigen 3.4 or newer,
HighFive, fmt 11 or newer, and range-v3, then configure with
`-DNRGLJUBLJANA_USE_SYSTEM_DEPS=ON`. GoogleTest must also be installed when
tests are enabled.

## Build

Work in a shell in which no other installation of NRG Ljubljana is [selected](#several-installations). In the directory with the sources, configure, build, install,
and load the installed environment with:

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=$HOME/nrgljubljana/
cmake --build build --parallel 4
cmake --install build
source "$HOME/nrgljubljana/share/nrgljubljanavars.sh"
```

Set the install prefix explicitly. Without it the first configuration stops with `No install prefix given (or invalid)`, but the
**same command repeated in this build directory succeeds with the prefix `/usr/local`**; check the line `CMAKE_INSTALL_PREFIX:` of the output.

The number after `--parallel` is the number of simultaneous compiler processes.
One solver source needs up to about 1.2 GB of memory; choose the number
accordingly. Without a number, `make` starts all compilations at once.

Source `nrgljubljanavars.sh` in each new shell that will use the installation.
It sets the executable, library, include, and CMake package search paths. With
a nondefault `CMAKE_INSTALL_DATADIR`, the script is installed under that
directory instead of `share`; CMake prints the exact path during configuration.

On Linux the installed programs find the solver library only through `LD_LIBRARY_PATH`, which the script sets. Batch jobs must therefore source it too;
otherwise they stop with `error while loading shared libraries: libnrgljubljana_c...`. To avoid this, configure with
`-DCMAKE_INSTALL_RPATH=/absolute/prefix/lib` (`lib64` on some systems).

For environment modules, copy the installed `share/nrgljubljana.modulefile` to `nrgljubljana/2026.12` in a directory of `MODULEPATH`. The modules
of the compiler, MPI, BLAS and HDF5 must be loaded in addition.

### Which BLAS and LAPACK were found

Without `BLA_VENDOR` CMake takes the first library it finds. It also accepts the reference implementation of a Linux distribution
(`libblas`, `liblapack`), without a warning; the solver is then slow and uses one thread. Check the lines
`BLAS_LIBRARIES=` and `LAPACK_LIBRARIES=` of the configuration. It also prints `Using OpenBLAS for linear algebra`,
`Using Intel MKL for linear algebra` or, for any other library including Apple Accelerate, `Using BLAS/LAPACK vendor: unknown`.
Select a library with `-DBLA_VENDOR=OpenBLAS`, `Intel10_64lp`, `Apple` or another value in the
[CMake manual](https://cmake.org/cmake/help/latest/module/FindBLAS.html#blas-lapack-vendors).

The choice of BLAS, the compiler and MPI is stored in the build directory. Use a new build directory to change it.

### BLAS/LAPACK integer ABI

BLAS and LAPACK libraries exist with 32-bit integer arguments (LP64, the usual
case) and with 64-bit integer arguments (ILP64), both on 64-bit operating systems.
`NRGLJUBLJANA_BLAS_ILP64=OFF` (default) selects LP64 and `ON` ILP64. The option
also sets CMake's `BLA_SIZEOF_INTEGER` to `4` or `8`, and the configuration rejects
an explicitly contradictory value.

BLAS, LAPACK, NRG Ljubljana and any dispatcher library such as `mkl_rt` must use
the same integer width and the same symbol names. A mismatch can link
without an error, but the libraries then read wrong arguments. Typical explicit
selections are:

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

For ILP64 with MKL, use the direct `Intel10_64ilp` interface. The `mkl_rt`
dispatcher is rejected with `NRGLJUBLJANA_BLAS_ILP64=ON`. OpenBLAS is compatible
with ILP64 only when the installed library was built for 64-bit integers and
exports a symbol convention detected by this project. Apple Accelerate is an
LP64 choice with the supported CMake versions. The ILP64 declarations
use a 64-bit C++ `long`, so the option is not supported on platforms with a 32-bit
`long` (LLP64), such as Windows. ILP64 is tested on Linux x86-64 with Intel MKL.

### macOS

Two dependency routes are tested on Apple Silicon. Both use Apple Accelerate
for BLAS/LAPACK, which is LP64 only, so keep `NRGLJUBLJANA_BLAS_ILP64=OFF`.
Application OpenMP stays at its default `OFF`.

A conda-forge environment:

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
when sourced from bash or zsh.

### What is installed

| Directory | Contents |
| --- | --- |
| `bin/` | `nrg`, `nrginit++`, the [tools](tools.md), `autotune`, `nrgflow`, `nrg-hook-build`, `nrg-selfenergy` |
| `nrginit/` | Mathematica initializer `nrginit` |
| `lib/` or `lib64/` | Libraries and [CMake packages](solver-workflow.md#which-library-to-use) |
| `include/nrgljubljana/` | Header files |
| `share/` | `nrgljubljanavars.sh`, the modulefile, and the data of `autotune`, `nrgflow` and `nrg-hook-build` |

The scripts in `scripts/`, `diagnostics/`, `discretization/`, `broadening/` and `tdnrg/`, the program `tools/bcft` and the examples in `test/` are used from the source
directory. The installed directory can be moved; then edit the prefix in the modulefile.

### Several installations

The programs are small and load the solver from the library `libnrgljubljana_c`. All builds of one release use the same name for it, so it is possible to
run the program of one build with the library of another. No message appears.

- `nrgljubljanavars.sh` sets `LD_LIBRARY_PATH` and `DYLD_LIBRARY_PATH`. On macOS the latter takes precedence over the path stored in the program. After sourcing the script of
  installation A, both `build/c++/nrg` of a new build and `/path/to/B/bin/nrg` run with the **solver of A**. On Linux expect the same.
- `nrgljubljanavars.sh` keeps an existing value of `NRGLJUBLJANA_ROOT`. If A is active, sourcing the script of B **selects A again**. An active Conda environment with the package
  `nrgljubljana` also sets this variable.

To change the installation, open a new shell, or first run

```sh
unset NRGLJUBLJANA_ROOT LD_LIBRARY_PATH DYLD_LIBRARY_PATH
```

(restore other entries of the library paths if you need them). To see which library is loaded, use `DYLD_PRINT_LIBRARIES=1 nrg --version` on macOS and `ldd $(command -v nrg)` on
Linux.

`nrg --version` prints only the release. The Git revision of an installation is in `lib/cmake/nrgljubljana/nrgljubljana-config.cmake`
(`NRGLJUBLJANA_GIT_HASH`). It is the revision at the last configuration, without a mark for local changes. Run `cmake` again after `git pull` to update it. Save it together with
the log if a calculation has to be reproducible; the log itself does not contain the version.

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
| `NRGLJUBLJANA_ENABLE_CUDA` | `OFF` | Diagonalization (`diag=cuda`) and matrix products (`mult=cuda`) on NVIDIA graphics processors. If the CUDA Toolkit is not found, there is **only a warning** and the build continues without CUDA; look for `CUDA/cuSOLVER/cuBLAS support enabled`. |
| `NRGLJUBLJANA_STRICT_FLOATING_POINT` | `OFF` | For debugging: compile without fused multiply–add and other optimizations that change the rounding, and stop `nrg` at invalid floating-point operations where the platform allows it. |
| `NRGLJUBLJANA_ENABLE_MATHEMATICA` | `ON`, on `aarch64` Linux `OFF` | Search for a Wolfram kernel for the tests of the Mathematica initializer. |
| `NRGLJUBLJANA_INSTALL_NRGINIT` | `ON` | Install the Mathematica initializer `nrginit`. `nrginit++` is always installed. |
| `NRGLJUBLJANA_INSTALL_NRGINIT_DIR` | `nrginit` | Its directory, relative to the prefix. |
| `ASAN`, `UBSAN` | `OFF` | Address and undefined-behavior sanitizers. |
| `ANALYZE_SOURCES` | `OFF` | Static analysis. |
| `GPROF` | `OFF` | Compile with `-pg` for profiling. |
| `NRG_CXX_OPT` | empty | Additional compiler options for the solver, the initializer and the tools, separated by semicolons: `-DNRG_CXX_OPT="-O2;-g"`. |
| `BUILD_DEBIAN_PACKAGE` | `OFF` | Configuration for a Debian package with `cpack`; requires the prefix `/usr`. |
| `CMAKE_BUILD_TYPE` | `Release` | `Debug` for a debug build. No options for a specific processor are added. |

The options `SYM_MORE` and `SYM_ALL` add separate sets: `SYM_ALL=ON` does not include
the types of `SYM_MORE`. If the solver or `nrginit++`
rejects a `symtype` with `Symmetry type ... is not included in this build`, one of them was `OFF`.
`Unknown symmetry ...` means that the name is misspelled.

### If the configuration fails

| Message | Cause and remedy |
| --- | --- |
| `No install prefix given (or invalid)` | Add `-DCMAKE_INSTALL_PREFIX=...`. |
| `Unknown CMake command "CPMAddPackage"`, preceded by `file DOWNLOAD cannot compute hash on failed download` | No network access. See [dependency resolution](#dependency-resolution). |
| `Eigen >= 3.4.0 is required, found ...` | An old Eigen is installed. See [dependency resolution](#dependency-resolution). |
| `The test suite requires h5dump in PATH`, `The test suite requires Perl with Test::More and JSON::PP` | Install these programs or configure with `-DBuild_Tests=OFF`. |
| `Could NOT find BLAS` with `NRGLJUBLJANA_BLAS_ILP64=ON`; `MKL ILP64 was not detected` | No library with 64-bit integers was found, or `mkl_rt` was selected. See [integer ABI](#blaslapack-integer-abi). |
| `NRGLJUBLJANA_BLAS_ILP64=OFF requires BLA_SIZEOF_INTEGER=4, but 8 was requested` | Set only `NRGLJUBLJANA_BLAS_ILP64`. |
| `Could not determine BLAS symbol naming convention` | The library exports neither `dgemm_` nor `dgemm`. Select another one. |
| `TEST_SCIENTIFIC=ON requires Build_Tests=ON and a top-level build` | Add `-DBuild_Tests=ON`. |

If libraries from different package managers are mixed (see the lines `Found ...`), put the required one first with `-DCMAKE_PREFIX_PATH=DIR`, e.g. `$CONDA_PREFIX`.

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
