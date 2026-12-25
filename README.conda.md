# Building the Conda package

This page describes how to build the package `nrgljubljana` from the recipe in
`recipe/meta.yaml` and `recipe/build.sh`, with dependencies from conda-forge. To install the
published package see [Installing NRG Ljubljana with Conda](README.conda-forge.md).

## Which source is built

The recipe does not build the files in the working directory. By default it
clones the branch `master` from GitHub. Two environment variables select
another source:

| Variable | Default | Meaning |
| --- | --- | --- |
| `NRGLJUBLJANA_CONDA_GIT_URL` | `https://github.com/rokzitko/nrgljubljana.git` | Repository |
| `NRGLJUBLJANA_CONDA_GIT_REV` | `master` | Branch, tag or commit |

To build the last commit of the local repository, run from its root:

```bash
export NRGLJUBLJANA_CONDA_GIT_URL="file://$PWD"
export NRGLJUBLJANA_CONDA_GIT_REV="$(git rev-parse HEAD)"
conda build -c conda-forge recipe
```

Uncommitted changes are not included. The script `local_conda_build_test.sh`
sets the same variables, installs `conda-build` in the `base` environment, builds the
package with two jobs and runs the default tests.

## Build the package

From the root of the repository:

```bash
conda install -n base -c conda-forge conda-build
conda build -c conda-forge recipe
```

The package is written to the `conda-bld` directory of the Conda installation (for example `~/miniconda3/conda-bld/`).

The compilation and the tests use `CPU_COUNT` of conda-build as the number of jobs. To set the number of build jobs:

```bash
conda build -c conda-forge --variants "{nrgljubljana_build_jobs: ['64']}" recipe
```

The tests are not built by default. To build and run them, without the long ones:

```bash
conda build -c conda-forge --variants "{nrgljubljana_build_tests: ['ON']}" recipe
```

To build with one job count and test with another:

```bash
conda build -c conda-forge --variants "{nrgljubljana_build_tests: ['ON'], nrgljubljana_build_jobs: ['64'], nrgljubljana_test_jobs: ['8']}" recipe
```

Each test may take at most 7200 s by default. To use a longer limit for slow or debug builds:

```bash
conda build -c conda-forge --variants "{nrgljubljana_build_tests: ['ON'], nrgljubljana_test_timeout: ['14400']}" recipe
```

On Linux `aarch64` use Clang:

```bash
conda build -c conda-forge --variants "{c_compiler: ['clang'], cxx_compiler: ['clangxx']}" recipe
```

On NVIDIA Grace systems, build the Linux `aarch64` package with NVPL BLAS/LAPACK:

```bash
conda build -c conda-forge --no-anaconda-upload \
  --variants "{c_compiler: ['clang'], cxx_compiler: ['clangxx'], blas_impl: ['nvpl'], nrgljubljana_build_tests: ['ON']}" \
  recipe
```

To include long tests as well:

```bash
conda build -c conda-forge --variants "{nrgljubljana_build_tests: ['ON'], nrgljubljana_test_long: ['ON']}" recipe
```

To run only the tests whose names match a regular expression:

```bash
conda build -c conda-forge --variants "{nrgljubljana_build_tests: ['ON'], nrgljubljana_test_regex: ['^(adapt|nrgchain)']}" recipe
```

### Variants of the recipe

| Variant | Default | Meaning |
| --- | --- | --- |
| `blas_impl` | `mkl` on `linux-64`, `accelerate` on macOS, `openblas` on `linux-aarch64` | BLAS and LAPACK library; `nvpl` is also available on `linux-aarch64` |
| `nrgljubljana_build_tests` | `OFF` | Build and run the tests |
| `nrgljubljana_test_long` | `OFF` | Include the long tests |
| `nrgljubljana_test_regex` | empty | Run only the matching tests |
| `nrgljubljana_test_timeout` | `7200` | Limit for one test, in seconds |
| `nrgljubljana_build_jobs`, `nrgljubljana_test_jobs` | `0` | Number of simultaneous jobs; `0` means `CPU_COUNT` |
| `nrgljubljana_enable_mathematica` | `OFF` | Search for a Wolfram kernel |
| `nrgljubljana_strict_floating_point` | `OFF` | Compile with `NRGLJUBLJANA_STRICT_FLOATING_POINT=ON` |
| `nrgljubljana_cmake_build_type` | `Release` | `CMAKE_BUILD_TYPE` |

## Mathematica

The package always contains the `nrginit` scripts. The build does not search for
Mathematica, which is needed only for the tests of `nrginit`. To enable the search
use the variant `nrgljubljana_enable_mathematica`; the option
`NRGLJUBLJANA_ENABLE_MATHEMATICA` in `CMAKE_ARGS` has no effect, because the recipe sets it afterwards.

```bash
conda build -c conda-forge \
  --variants "{nrgljubljana_enable_mathematica: ['ON']}" \
  recipe
```

To run the tests that need Mathematica, enable both variants:

```bash
conda build -c conda-forge \
  --variants "{nrgljubljana_enable_mathematica: ['ON'], nrgljubljana_build_tests: ['ON']}" \
  recipe
```

A standard installation is found through the command `math`. For
another location set the paths in addition to the variant:

```bash
export CMAKE_ARGS="${CMAKE_ARGS:-} \
  -DMathematica_HOST_ROOT_DIR=/path/to/Wolfram \
  -DMathematica_ROOT_DIR=/path/to/Wolfram \
  -DMathematica_KERNEL_EXECUTABLE=/full/path/to/WolframKernel"
```

If the kernel was found, the log contains a line
like `Mathematica executable ...`. The tests are registered only with the full set of symmetry types.

The path of the kernel is not stored in the package. The installed `nrginit` runs `math`; to use another
executable, give it as the only argument, for example `nrginit /full/path/to/WolframKernel`.

## Install the local package

```bash
conda create -n nrg-local -c local -c conda-forge nrgljubljana
conda activate nrg-local
```

To replace it with a rebuilt package:

```bash
conda install -n nrg-local -c local -c conda-forge --force-reinstall nrgljubljana
```

## Check the installation

In the active environment:

```bash
command -v nrg
command -v adapt
nrginit++ --version
test -f "${CONDA_PREFIX}/lib/cmake/nrgljubljana/nrgljubljana-config.cmake"
test -x "${CONDA_PREFIX}/nrginit/nrginit"
command -v nrginit
echo "${NRGLJUBLJANA_ROOT}"
printf '%s\n' "${PATH}" | tr ':' '\n' | grep -Fx "${CONDA_PREFIX}/nrginit"
```

`NRGLJUBLJANA_ROOT` must be the prefix of the active environment, and its directory `nrginit/` must be in `PATH`.
While `NRGLJUBLJANA_ROOT` is set, sourcing the `nrgljubljanavars.sh` of another installation
[has no effect](docs/docs/getting-started.md#several-installations). Deactivate the environment first.

## Limitations

- The recipe does not support Windows.
- All variants use 32-bit integers in BLAS and LAPACK (LP64). `blas_impl` selects the library, not the size of the integers; there is no ILP64 variant.
