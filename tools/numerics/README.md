# Numerics library for DMFT programs

`nrgljubljana_numerics` (version 1.2.0) is a C++20 library for programs that couple an NRG
calculation to a lattice problem. It broadens NRG spectra and calculates Kramers–Kronig
transforms, lattice Green functions, and integrals of tabulated functions. It works without
the solver. The header is `nrgljubljana/numerics.hpp`, the namespace
`NRG::Numerics`. The interface uses only types of the C++ standard library.

## Example

From the unbroadened spectra of two NRG runs with different twists $z$ to the impurity Green
function, and from a self-energy to the lattice Green function and the occupation per spin:

```cpp
#include <nrgljubljana/numerics.hpp>
#include <numbers>

namespace num = NRG::Numerics;

// Spectral function A(w) at the frequencies "mesh", averaged over the runs
const num::BroadeningOptions options{.alpha = 0.3, .temperature = T, .omega0_ratio = 1};
const num::Table a = num::broaden_files({"1/spec.bin", "2/spec.bin"}, mesh, options);

// Im G = -pi A; Re G from the Kramers-Kronig transform, with 8 threads
num::Table im_g = a;
for (double &y : im_g.y) y *= -std::numbers::pi;
const num::Table re_g = num::kramers_kronig(im_g, 8);

// Lattice Green function for the density of states dos, clipping Im Sigma at -1e-6
const num::Lattice g = num::lattice(dos, re_sigma, im_sigma, mu, 1e-6);
const double occupation = num::integrate_fermi(g.spectral, T);
```

`mesh` must be symmetric around zero for the Kramers–Kronig transform. [Installation and
use](#installation-and-use) shows how to link the library.

## Conventions

```cpp
struct Table { std::vector<double> x; std::vector<double> y; };
```

- All energies and temperatures have the same unit, $k_B=1$. The Fermi level is at
  zero.
- In a `Table`, `x` and `y` must have the same length and contain finite numbers, and `x` must be
  strictly increasing with a finite total width. The tables are not sorted or modified.
- Between the points $y$ is interpolated by the Steffen piecewise cubic
  $S(x)$, which needs at least three points and does not overshoot them. Integrals and
  transforms are those of $S(x)$. They are calculated analytically on each interval, without
  quadrature error; only the Fermi integral at $T>0$ uses adaptive quadrature. $S(x)$ is zero
  outside the table.
- All functions accept values of both signs, except that the density of states
  in `lattice` must be nonnegative. Results are not normalized or made positive.
- The argument `jobs` is the number of threads, at most one for each output point. It must be
  at least 1; zero throws `std::invalid_argument`. Functions without this argument use one
  thread. The library does not read `OMP_NUM_THREADS` or other environment variables. The
  results do not depend on `jobs`: they are exactly equal for the same build and input.
  Different threads of your program can call the library at the same time.
- Failures are reported as standard C++ exceptions: invalid arguments, points outside the
  domain, overflow, nonfinite results, and a quadrature that misses its tolerance. An invalid
  mesh in `kramers_kronig` can throw `std::runtime_error` instead of `std::invalid_argument`.
  The library prints nothing, does not end the program and does not change the working
  directory. Only `load_spectrum_bins` and `broaden_files` access files; they only read them.

## Integrals and interpolation

```cpp
double integrate(const Table &);
double integrate_range(const Table &, double lower, double upper);
double integrate_moment(const Table &, unsigned moment);
double integrate_abs(const Table &);
double integrate_fermi(const Table &, double temperature,
                       double epsabs = 1e-10, double epsrel = 1e-9);
Table resample(const Table &, const std::vector<double> &grid);
```

| Function | Result |
| --- | --- |
| `integrate` | $\int S(x)\thinspace dx$ over the table |
| `integrate_range` | The integral over the part of `[lower,upper]` inside the table. The limits must be finite, with `lower <= upper`. |
| `integrate_moment` | $\int x^m S(x)\thinspace dx$. The power multiplies the interpolant; the products $x_i^m y_i$ are not interpolated. |
| `integrate_abs` | $\int\lvert S(x)\rvert\thinspace dx$. The intervals are divided at the roots of $S(x)$; the values $\lvert y_i\rvert$ are not interpolated. |
| `integrate_fermi` | $\int S(x)f(x)\thinspace dx$ with $f(x)=1/(e^{x/T}+1)$ |
| `resample` | $S(x)$ at the points of `grid` |

`integrate_fermi` requires a finite $T\geq0$. For $T=0$ it calculates the integral over $x<0$
analytically. For $T>0$ the sum of the error estimates of all intervals must not exceed
$\max(\mathtt{epsabs},\mathtt{epsrel}\thinspace\lvert I\rvert)$, where $I$ is the result;
otherwise the function throws an exception. The tolerances must be finite and nonnegative. If
`epsabs` is zero, `epsrel` must be at least `max(50*epsilon(double), 0.5e-28)`, i.e.
$1.1\times10^{-14}$.

`resample` requires a nonempty, finite and strictly increasing grid. Points outside the
domain $[a,b]$ of the table by more than
`32*epsilon(double)*max(abs(a),abs(b),b-a)` throw `std::domain_error`. For a smaller distance, which
arises from roundoff, the value at the end of the table is used; `Table::x` contains the
requested points.

## Kramers–Kronig transform

```cpp
Table kramers_kronig(const Table &);
Table kramers_kronig(const Table &, std::size_t jobs);
```

The result is, at the points $\omega$ of the input table,

$$
K(\omega)=\frac{1}{\pi}\operatorname{PV}\int\frac{S(E)}{E-\omega}\thinspace dE.
$$

With $S=\operatorname{Im}G^R$ it is $\operatorname{Re}G^R$, as for the program
[`kk`](../kk/README.md). The function $S$ need not be even or odd.

- The mesh must be symmetric around zero, within a relative tolerance of `1e-8`, and have an
  even number of points. It therefore cannot contain zero.
- At the first and last point the principal value generally diverges. The function returns the
  finite value $\pi^{-1}\int[S(E)-S(\omega)]/(E-\omega)\thinspace dE$ there.
- This transform is the slowest operation: its time grows about as the square of the number of
  mesh points. 500 points on a logarithmic mesh over five decades took 13 s with one thread,
  against 0.2 s for the program `kk` with its default method, adaptive quadrature of an Akima
  interpolant.

## Lattice Green function

```cpp
struct Lattice { Table real; Table spectral; };

Lattice lattice(const Table &dos, const Table &re_sigma, const Table &im_sigma,
                double mu, double clip_sigma, unsigned moment = 0);
Lattice lattice(const Table &dos, const Table &re_sigma, const Table &im_sigma,
                double mu, double clip_sigma, unsigned moment, std::size_t jobs);
```

For the density of states $\rho(E)$, the self-energy $\Sigma(\omega)$, the chemical potential
$\mu$ and $n$ equal to `moment`, `lattice` calculates

$$
G_n(\omega)=\int\frac{E^n\rho(E)}{z(\omega)-E}\thinspace dE,
\qquad
z(\omega)=\omega+\mu-\operatorname{Re}\Sigma(\omega)
+i\max[-\operatorname{Im}\Sigma(\omega),c],
$$

where $c$ is `clip_sigma`. The frequencies are those of the self-energy tables.

- **The two parts are normalized differently.** `Lattice::real` is $\operatorname{Re}G_n$,
  `Lattice::spectral` is $-\operatorname{Im}G_n/\pi$. The program [`hilb`](../hilb/README.md)
  without `-G` divides both parts by $-\pi$.
- The density of states must be nonnegative and is zero outside its table. It need not be
  normalized or symmetric, and it can be zero everywhere.
- The two self-energy tables must have exactly the same frequencies and at least one point.
  They are not interpolated.
- `mu` must be finite, and `clip_sigma` finite and at least $1.4916681462400413\times10^{-154}$, the
  square root of the smallest normal `double`. Positive values of
  $\operatorname{Im}\Sigma$, which violate causality, are replaced by $-c$ as well.
- For $n>0$ the result is an energy-weighted correlator, e.g. for the kinetic energy. For odd
  $n$ its spectral function can be negative. $E^n$ multiplies the interpolant of the density
  before the transformation. $G_1$ is not calculated from $zG_0-\int\rho(E)\thinspace dE$,
  which loses precision by cancellation.
- `moment` must fit in an `int`. High powers can overflow or exhaust the memory.

Each call interpolates the density of states again. For arguments far outside the band the
transform is calculated from [moments](../hilb/README.md#analytic-tabulated-algorithm), if
necessary in exact arithmetic, which can dominate the time: $G_1$ for a density with 2,601
points at 6,290 frequencies took 20 s with eight threads.

## Broadening of NRG spectra

```cpp
struct SpectrumBin { double frequency; double weight; };
using SpectrumBins = std::vector<SpectrumBin>;
enum class SpectrumLayout { real_pairs, complex_real, complex_imaginary };

SpectrumBins load_spectrum_bins(const std::string &,
                                SpectrumLayout = SpectrumLayout::real_pairs);
Table broaden(const std::vector<SpectrumBins> &, const std::vector<double> &mesh,
              const BroadeningOptions &);
Table broaden_files(const std::vector<std::string> &, const std::vector<double> &mesh,
                    const BroadeningOptions &,
                    SpectrumLayout = SpectrumLayout::real_pairs);
```

`broaden` averages the spectra of several runs and broadens them with the kernels of the program
[`broaden`](../broaden/README.md#broadening-definition), for a fixed width. `broaden_files`
reads the spectra with `load_spectrum_bins` first. Give the path of each file, for example
`{"1/spec.bin", "2/spec.bin"}`.

The weights at exactly equal frequencies are added, and the sum is divided by
the number of spectra, including empty ones. The bins need not be sorted, and the weights
can be negative. The list of spectra must not be empty. The total weight is not normalized.

The mesh must be nonempty, finite and strictly increasing; one or two points are allowed. It
can contain zero, where the hybrid kernels have only their Gaussian part. Input bins at zero
frequency are allowed for every kernel.

### Options

```cpp
enum class BroadeningKernel {
  hybrid_output_frequency, hybrid_peak_frequency, gaussian
};
struct BroadeningOptions {
  double alpha;
  double temperature;
  double omega0_ratio = 1e-9;
  BroadeningKernel kernel = BroadeningKernel::hybrid_output_frequency;
  double accumulation = 0;
  double filter_low = 0;
  double filter_high = std::numeric_limits<double>::max();
  bool keep_nonnegative = true;
  bool keep_negative = true;
  std::optional<double> final_gaussian_gamma;
  std::optional<double> final_derfd_gamma;
  std::size_t jobs = 1;
};
```

| Field | Meaning | Argument of `broaden` |
| --- | --- | --- |
| `alpha`, `temperature` | Logarithmic width $\alpha$ and temperature $T$ | `alpha`, `T` |
| `omega0_ratio` | Ratio $\omega_0/T$. With the default `1e-9` even the bins at $\lvert\omega\rvert<T$ have a width proportional to their frequency, which leaves narrow artificial peaks there. **For a spectrum at finite temperature set it to 1**, the default of `nrg` and of `SelfEnergyOptions` in the workflow library, or add a final convolution. See [choosing `omega0`](../../docs/docs/parameter-reference.md#choosing-omega0). | `omega0_ratio` |
| `kernel` | `hybrid_output_frequency`: crossover at the output frequency, as in `nrg`. `hybrid_peak_frequency`: crossover at the frequency of the bin, which conserves its weight. `gaussian`: Gaussian of width `alpha` (standard deviation `alpha/sqrt(2)`) without a shift by `accumulation`. | default, `-n`, `-g` |
| `accumulation` | [Accumulation point](../broaden/README.md#accumulation-point) $a$ of the logarithmic term | `-a` |
| `filter_low`, `filter_high` | Bins with $\lvert\omega\rvert$ below or above these limits are omitted; bins at the limits are kept. | `-l`, `-h` |
| `keep_nonnegative`, `keep_negative` | If false, bins at $\omega\geq0$ or $\omega<0$ are omitted. The sign is that of the frequency, not of the weight. If both are false, the result is zero. | `-N`, `-P` |
| `final_gaussian_gamma` | Final convolution with a Gaussian of standard deviation `gamma*temperature` | `-f` |
| `final_derfd_gamma` | Final convolution with the derivative of the Fermi function of width `gamma*temperature` | `-x` |
| `jobs` | Number of threads | `-j` |

`alpha`, `temperature`, `omega0_ratio` and each `gamma` must be finite and positive, as must
`omega0_ratio*temperature` and `gamma*temperature`. `accumulation` must be finite, and the
filters must satisfy `0 <= filter_low <= filter_high` with finite values.

If both final convolutions are set, the
[Gaussian](../broaden/README.md#final-gaussian-convolution) is applied first and the
[derivative of the Fermi function](../broaden/README.md#final-fermi-derivative-convolution)
second. The integral is a sum over the interior mesh points $j$ with the weight
`(mesh[j+1]+mesh[j])/2 - (mesh[j-1]+mesh[j])/2`; it is not normalized. The values at the
endpoints and at $\lvert\omega\rvert\geq100\thinspace\sigma$, with $\sigma$ equal to
`gamma*temperature`, are not changed.

For example, the command `broaden -x gamma -L mesh NAME Nz alpha T 1e-9` corresponds to

```cpp
NRG::Numerics::BroadeningOptions options{.alpha = alpha, .temperature = T};
options.final_derfd_gamma = gamma;
auto spectrum = NRG::Numerics::broaden_files(filenames_in_z_order, mesh, options);
```

### Files

`.bin` files contain `double` numbers in the byte order of the computer, without a header. The
layout is `real_pairs` for pairs (frequency, weight). For triples (frequency, real, imaginary),
which `nrg` writes with `reim=true`, select the component with `complex_real` or
`complex_imaginary`. **Triples read as pairs give wrong results**, without an exception if the
number of records is even. An incomplete record, a read error, or a nonfinite number, also in
the component that is not used, throws an exception. Empty files are valid.

From `.h5` files the library reads the ordinary bins; it does not contain adaptive broadening.
The library of the full build reads these files. For a separate build add
`-DNRGLJUBLJANA_NUMERICS_ENABLE_HDF5=ON`.

## Installation and use

The build of NRG Ljubljana includes the library and installs it as the CMake package
`nrgljubljana_numerics`, which is separate from the package `nrgljubljana` of the solver. In
the `CMakeLists.txt` of your program:

```cmake
find_package(nrgljubljana_numerics 1 CONFIG REQUIRED)
target_link_libraries(dmft PRIVATE nrgljubljana::numerics)
```

Set `CMAKE_PREFIX_PATH` to the installation prefix. The package needs GSL and threads, which it
finds itself, and, if installed by the full build, HDF5 with the high-level library. It needs
neither Boost nor the source directory.

To compile only this library from a checkout of the repository:

```sh
cmake -S tools/numerics -B build_numerics \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$PWD/build_numerics/install" \
  -DNRGLJUBLJANA_NUMERICS_BUILD_TESTS=ON
cmake --build build_numerics --parallel 2
ctest --test-dir build_numerics --output-on-failure --no-tests=error
cmake --install build_numerics
```

This requires CMake >=3.25, C++20, GSL >=2.1, Boost headers, and platform threads, but no
Eigen, MPI, BLAS/LAPACK, or downloads. It uses files from other directories of the repository,
so `tools/numerics` alone is not sufficient. The code uses POSIX headers; it is tested on Linux
and macOS. `BUILD_SHARED_LIBS=ON` selects a shared library instead of the default static
library.

You can also compile the library as a part of your program:

```cmake
add_subdirectory(path/to/nrgljubljana/tools/numerics numerics-build)
target_link_libraries(dmft PRIVATE nrgljubljana::numerics)
```

GSL has one error handler for the whole process. The library disables it during the
interpolation of a table and during quadrature and restores the previous one afterwards, also
after an exception. A mutex protects calls of the library from each other. Your program must
not change the handler in another thread during such a call, unless it uses the same class
`NRG::Tools::GslErrorHandlerGuard`. `broaden` does not use GSL.

## Tests

The tests are compiled with those of the solver, and in a separate build of the library by
default. Within another project set `NRGLJUBLJANA_NUMERICS_BUILD_TESTS=ON`. The names in CTest are:

| Test | Subject |
| --- | --- |
| `numerics.integration` | Integrals of constant, linear and cubic functions, roots in absolute integrals, Fermi integrals at zero and finite temperature |
| `numerics.resample` | Interpolation |
| `numerics.kk` | Sign, parity and endpoints of the Kramers–Kronig transform |
| `numerics.lattice` | Moments of the lattice Green function and cancellation far from the band |
| `numerics.parallel` | Exact equality of the results for 1, 2, 3, 8 and more threads than output points |
| `numerics.validation` | Rejection of invalid input |
| `numerics.gsl_handler` | Restoration of the GSL error handler, also for concurrent calls and after exceptions |
| `numerics.broadening.*` | Kernels, averaging, final convolutions, files, invalid input, concurrent calls |

`-DNRGLJUBLJANA_NUMERICS_BROADEN_CLI=/absolute/path/to/broaden` adds a comparison with the
program `broaden` for ten spectra with weights of both signs at 1, 3 and 20 threads; it
requires Python 3.

The program in `tests/consumer` checks the use of the installed package and of `add_subdirectory`:

```sh
cmake -S tools/numerics/tests/consumer -B build_numerics/package-consumer \
  -DCMAKE_PREFIX_PATH="$PWD/build_numerics/install"
cmake --build build_numerics/package-consumer --parallel 2
ctest --test-dir build_numerics/package-consumer --output-on-failure

cmake -S tools/numerics/tests/consumer -B build_numerics/subdir-consumer \
  -DNRGLJUBLJANA_NUMERICS_SOURCE_DIR="$PWD/tools/numerics"
cmake --build build_numerics/subdir-consumer --parallel 2
ctest --test-dir build_numerics/subdir-consumer --output-on-failure
```

To check it together with an installed solver, add the prefix of the solver to
`CMAKE_PREFIX_PATH` and set `-DNRGLJUBLJANA_NUMERICS_CHECK_SOLVER_PACKAGE=ON`. The program is
linked only to this library and does not run the solver.
