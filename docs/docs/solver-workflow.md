# Calculations from C++ programs

The library `nrgljubljana_workflow` runs complete NRG calculations from a C++20
program, e.g. as the impurity solver in a DMFT loop. Its functions, in the
namespace `NRG::Workflow`, discretize a hybridization function $\Gamma(\omega)$,
generate the initial Hamiltonian, run the solver, and read the results including
the self-energy. They use the numerical routines, parameters and defaults of `adapt`,
`nrgchain`, `mixchain`, `nrginit++`, `instantiate` and `nrg`, and write the same files.

## Minimal calculation

The example calculates the occupation of the symmetric Anderson impurity with
$U=0.4$ in a flat band, $\Gamma(\omega)=0.05$ on $[-1,1]$, at $T=10^{-3}$.
Save the parameters as `param` in an empty directory:

```ini
[param]
symtype=QS
model=SIAM
U=0.4
Lambda=2
z=1
Tmin=1e-4
T=1e-3
keep=1000
keepenergy=8
tri=none
chain_file=chain.dat
ops=n_d n_d^2 A_d
specd=A_d-A_d
fdm=true
fdmexpv=true
```

and the program as `main.cc`:

```cpp
#include <nrgljubljana/solver_chain.hpp>
#include <nrgljubljana/solver_output.hpp>
#include <nrgljubljana/solver_preparation.hpp>
#include <nrgljubljana/solver_workflow.hpp>

#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>

std::string contents(const std::string &path) {
  std::ifstream file(path);
  return {std::istreambuf_iterator<char>(file), {}};
}

int main() {
  using namespace NRG::Workflow;
  const auto param = read_parameter_sections(contents("param")).at("param");
  const auto nmax  = resolve_chain_length(param);   // Nmax from Tmin

  HybridizationFunction gamma;                      // -Im Delta(omega + i0)
  gamma.channels = 1;
  for (int k = -200; k <= 200; ++k) {
    gamma.omega.push_back(k/200.);
    gamma.real.push_back(0.05);
  }

  const auto chains = discretize_hybridization(gamma, param, {1.0}, nmax);  // z=1
  write_chain_file(chains.at(0), "chain.dat");
  generate_seed({"."});                             // writes data
  solve(".", std::filesystem::temp_directory_path().string());

  const auto values = read_final_values(contents("customfdm"));
  std::cout << "Nmax=" << nmax << " <n_d>=" << values.at("n_d")
            << " <n_d^2>=" << values.at("n_d^2") << '\n';
}
```

[Compile it](#installation-and-linking) and run it in the directory of `param`.
It takes about a second. Each step prints its log to the standard output
([or to a file](#log-files)). The last line is

```text
Nmax=26 <n_d>=1 <n_d^2>=1.17879
```

The directory then contains the Wilson chain `chain.dat`, the initial Hamiltonian
`data`, and the [output of `nrg`](output-formats.md): `td`, `custom`, `tdfdm`,
`customfdm`, the broadened spectral function `spec_FDM_dens_A_d-A_d.dat`, and
`DONE`. For a DMFT calculation fill `gamma` with the hybridization function of
each iteration and call the four functions from `discretize_hybridization` to `solve` again.

## Installation and linking

An [installation](getting-started.md#build) of NRG Ljubljana contains the library.
The `CMakeLists.txt` of the example is

```cmake
cmake_minimum_required(VERSION 3.25)
project(siam LANGUAGES CXX)
find_package(nrgljubljana_workflow CONFIG REQUIRED)
add_executable(siam main.cc)
target_link_libraries(siam PRIVATE nrgljubljana::workflow)
```

CMake finds the package after sourcing `nrgljubljanavars.sh`, or with `CMAKE_PREFIX_PATH`
set to the prefix, or with `nrgljubljana_workflow_DIR` set to
`/absolute/prefix/lib/cmake/nrgljubljana_workflow` (`lib64` on some systems).
Your program does not need the header files of MPI, BLAS, HDF5 or the solver. It
loads the libraries with which NRG Ljubljana was built, so run it with the same
modules and library paths.

To install only this library, `nrg-selfenergy` and the
[two-orbital template](#two-orbital-qs-template) from a build directory, use

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=/absolute/prefix
cmake --build build --target nrg-selfenergy --parallel 2
cmake --install build --component workflow
```

An existing build directory keeps its BLAS/LAPACK integer size and its MKL and OpenMP settings.

**Several versions of the solver.** The library loads its own copy of the solver from
`lib[64]/nrgljubljana/workflow`. On Linux this copy precedes the directories in
`LD_LIBRARY_PATH`. On macOS `DYLD_LIBRARY_PATH` has precedence: if it contains
[another installation](getting-started.md#several-installations), as after sourcing its
`nrgljubljanavars.sh`, the program uses both libraries of that installation without a message.
Do not link or preload another version of the solver in the same program: the version loaded first is used for all calls.

### Which library to use

The installation has three CMake packages for C++20 programs:

| Package, target | Use | Header |
| --- | --- | --- |
| `nrgljubljana_workflow`, `nrgljubljana::workflow` | Prepare, run and evaluate NRG calculations; this page | `nrgljubljana/solver_workflow.hpp` and the headers below |
| `nrgljubljana_numerics`, `nrgljubljana::numerics` | Broadening, Kramers–Kronig and Hilbert transforms, integrals of tabulated functions, without the solver; see its [manual](https://github.com/rokzitko/nrgljubljana/blob/master/tools/numerics/README.md) | `nrgljubljana/numerics.hpp` |
| `nrgljubljana`, `nrgljubljana::nrgljubljana_c` | The solver itself and its data structures, e.g. for [compiled hooks](https://github.com/rokzitko/nrgljubljana/blob/master/hooks/README.md). `NRG::run_nrg(calculation_directory, scratch_directory)` in `nrg-lib.hpp` runs a calculation with existing `param` and `data`. The interface can change in every release. | `nrg-lib.hpp` |

`nrgljubljana_workflow` includes the numerical library. Use the packages from an installation, not from a build
directory. In `find_package`, `nrgljubljana` accepts a request for the same or an older version, `nrgljubljana_workflow` only for the same
year, `nrgljubljana_numerics` for version 1. To compile with `nrgljubljana` you need the development files of Boost, MPI, BLAS/LAPACK, HDF5
and GSL, with `nrgljubljana_numerics` those of GSL and HDF5, with `nrgljubljana_workflow` none.

### Functions and API levels

The headers are in `nrgljubljana/`. The last column is the API level in which the
function appeared. It increases when functions are added and is independent of the
version of the package.

| Operation | Function | Header | API level |
| --- | --- | --- | --- |
| Determine `Nmax` from `Tmin`, or check the parameters of the preparation | `resolve_chain_length`, `validate_preparation_parameters` | `solver_preparation.hpp` | 1 |
| Read a parameter file, or check the parameters for a given [discretization](#discretization) | `read_parameter_sections`, `validate_preparation_parameters` with `ChainSource` | `solver_preparation.hpp` | 3 |
| Discretize $\Gamma(\omega)$ given in memory, or obtain scalar coefficients | `discretize_hybridization`, `diagonal_coefficients`, `nrgchain_coefficients` | `solver_chain.hpp` | 3 |
| Write a [chain file](#chains-for-the-solver) | `write_chain_file` | `solver_chain.hpp` | 5 |
| Generate `data` [as `nrginit++`](#seeds-from-nrginit) | `generate_seed` | `solver_workflow.hpp` | 5 |
| Query the channels and impurity orbitals of a model | `describe_model` | `solver_workflow.hpp` | 6 |
| List the symmetry, channels and operators of a [template](#templates) | `inspect_template_bundle` | `solver_preparation.hpp` | 1 |
| Evaluate a template with supplied coefficients | `instantiate` with `ChainCoefficients` | `solver_chain.hpp` | 3 for one channel, 4 for two |
| Evaluate a [two-orbital QS template](#two-orbital-qs-template) with channel mixing | `instantiate` with `WilsonChain` | `solver_chain.hpp` | 4 |
| Write the log of a step to [a file](#log-files) | `discretize`, `instantiate`, `solve` with the name of the file | `solver_workflow.hpp` | 2 |
| Read the [output of the solver](output-formats.md#reading-the-text-outputs) | `read_step_table`, `read_final_values`, `read_energy_flow`, `spectrum_file_name` | `solver_output.hpp` | 3 |
| [Collect FDM correlators](#correlators-and-broadening), with or without the self-energy | `collect_fdm`, `symmetric_self_energy`; `collect_fdm_correlators` | `solver_fdm.hpp` | 4; 7 |
| [Extract a self-energy](#self-energy-extraction) | `calculate_self_energy`, `evaluate_self_energy`, `discrete_self_energy` | `solver_self_energy.hpp` | 7 |

To require a level when the program is compiled, write

```cpp
#include <nrgljubljana/solver_workflow.hpp>
static_assert(NRG::Workflow::workflow_api_version >= 2);
```

In CMake, `get_target_property` reads the level from the property `WORKFLOW_API_VERSION` of the target
(`7` in this version). The program `nrg-selfenergy` exists since API level 7.

## Calculation directory and parameters

Each function that reads or writes a calculation takes the name of an existing
directory, which contains the parameter file.

- A relative calculation directory starts from the current directory of the program.
- `parameter_file` (default `param`) and `template_directory` (default `template`) start from the
  calculation directory, not from the directory of the parameter file. Absolute paths are accepted.
- File names inside the parameter file, e.g. `dos`, start from the calculation directory, as for the programs.
- `write_chain_file`, the log of `discretize_hybridization` and the functions that read results use
  names relative to the current directory of the program.

The functions of `solver_preparation.hpp` work on text and maps and read no files:

- `read_parameter_sections(text)` splits the text of a parameter file into its sections. It is strict: besides
  blank lines and whole-line `#` comments, it accepts only header lines that are exactly `[name]` and
  `key=value` lines inside a section. A section or key given twice is an error that names the line. What it accepts,
  `nrg` and the tools read the same way.
- `resolve_chain_length(section)` returns `Nmax` for the entries of `[param]`: the given `Nmax`, or the value that follows from
  `Tmin` or from `T` and `Tmin_ratio`. Values outside $[1,998]$ are errors.
- `validate_preparation_parameters(section, source)` checks the entries of `[param]`
  without $\Gamma$. With `ChainSource::nrgchain` (default) it checks the parameters of `adapt` and `nrgchain`. With `ChainSource::mixchain`
  it checks those of `discretize_hybridization`: `discretization`, which must be `Z`, the chain length
  (`Nmax`, or `Tmin` and its keys), `z`, `Lambda`, `bandrescale`, `tri` other than `cpp`, and the keys of the mesh and the chain.
  The keys of `adapt` and `nrgchain` are then not read.

## Discretization

`discretize_hybridization` takes $\Gamma(\omega)$ from memory, treats several coupled
channels, and returns the chains of all twists. `discretize` works with files as
`adapt` does, for one channel, one twist and one branch of frequencies per call.
For one channel both give [the same chain](#comparison-of-the-two-discretizations).

### Discretization from Gamma in memory

`discretize_hybridization` in `<nrgljubljana/solver_chain.hpp>` discretizes the hybridization matrix
$\Gamma(\omega)$ and tridiagonalizes it as [`mixchain`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/mixchain/README.md) does.

- `HybridizationFunction` holds the $N\times N$ matrix at each frequency, row-major, real or
  complex. The frequencies increase strictly and cover both signs.
- The entries of `[param]` have the names and defaults of `mixchain`. `channels`, `dos_prefix` and `z` are ignored,
  `Nmax` is replaced by the argument `nmax` (one length for all twists), `mMAX` defaults to `2*nmax`, and
  `discretization` must be `Z`.
- $\Gamma$ must be positive semidefinite at every frequency. An eigenvalue above $-10^{-8}$ of the largest one is set to
  zero; a more negative one is an error. Clip or project such a $\Gamma$ before the call.
- The result has one `WilsonChain` per twist: the coupling `V`, the onsite matrices `E` and the hopping
  matrices `T` for the sites `0..nmax`, with `E` and `T` in the energy units of the input, as in `chain.dat`.
- The remaining fields are the diagnostics of the
  [`mixchain` log](https://github.com/rokzitko/nrgljubljana/blob/master/tools/mixchain/README.md#chain-for-each-z), e.g. `continued_from_site`, the first site that
  depends on frequencies below the tabulated ones, and `sensitive_from_site`, the first site that is not determined to `sensitivity_tolerance`.

The function needs no calculation directory. If the last argument, `diagnostic_file`, is not empty, the log is written to this file.

**Check the normalization of the supplied bath.** The matrix returned as
`V` satisfies $V V^\dagger=\int\Gamma(\epsilon)d\epsilon$ in the units of
the input. If you supply $\Gamma=-\mathrm{Im}\thinspace\Delta^R=\pi\rho$
(the scalar width convention), the physical seed hopping for a model that
takes hoppings directly is $V/\sqrt{\pi}$. If you instead supply a
spectral-weight density $\rho$, the returned `V` is already the physical
seed hopping. Account for the same factor only once when a template converts
the integrated width to a hopping.
[`mixchain` normalization](https://github.com/rokzitko/nrgljubljana/tree/master/tools/mixchain#input)

### Discretization from files

With a one-channel [template](#templates) in `template/` the whole calculation is

```cpp
#include <nrgljubljana/solver_workflow.hpp>

using namespace NRG::Workflow;
discretize({"/work/case"});
discretize({"/work/case", "param", Branch::negative});
const auto initial = instantiate({"/work/case", "param", "template", 68});
solve("/work/case", "/work/scratch");
```

`discretize` reads the table `dos` (default `Delta.dat`) and writes `FSOL.dat` for the positive or `FSOLNEG.dat` for the negative branch,
and with the adaptive mesh also `GSOL.dat` or `GSOLNEG.dat`. Calculate both branches before the
initialization. `band=flat` needs neither.

The fourth member of `DiscretizationOptions`, `integral`, is `true` by default: the integral method is used even if
`param` contains `f_method=ode`, as with `adapt --integral`. With `integral=false` the parameter
file selects the method; its default is the integral method, too.

The parameter file must be a regular file or a symbolic link to one. A read error throws an exception.
**A file without a `[param]` block is not an error**: `discretize` then uses the defaults of `adapt`.

### Comparison of the two discretizations

For one channel, `discretize_hybridization` agrees with `adapt --integral` followed by `nrgchain`
to rounding if every $x=j+z$ is a node of `FSOL`, i.e. if $z$ is a multiple of `outputstep` (as for
two and four twists at the default $1/64$). Otherwise `nrgchain` interpolates `FSOL` linearly. The two then
differ by the interpolation error, which is quadratic in `outputstep`: up to $3\times10^{-5}$ at
$1/64$ in the test, at the first sites.

## Initialization

`generate_seed` evaluates a model like `nrginit++`, with the bath from `param` or from a
[chain file](#chains-for-the-solver). `instantiate` evaluates a [template](#templates), generated once with
`nrginit++` or `nrginit`, for new parameters and a new bath. Both write `data`.

### Chains for the solver

`write_chain_file(chain, path)` writes a `WilsonChain` as the [`chain_file`](matrix-wilson-chains.md) from which
`nrginit++` takes the coupling and site zero of the initial Hamiltonian and `nrg` the chain. The file is the `chain.dat` that `mixchain`
writes for the same $\Gamma$. An existing file is overwritten. With `tri=none` and `chain_file=chain.dat` in `param`
no template and no coefficient tables are needed. For several twists use one directory per twist, each with
its own `z` in `param`:

```cpp
auto chains = discretize_hybridization(gamma, param, twists, nmax);
write_chain_file(chains[i], directory + "/chain.dat");
generate_seed({directory});
solve(directory, scratch);
```

`generate_seed` takes $\Gamma$ as $\pi\rho\lvert v\rvert^2$, the convention of
`HybridizationFunction`, so the impurity hopping is $V/\sqrt{\pi}$.

The version of the file follows from the parameter `chain_gauge`:

- `polar` (default): version 1, the chain as built.
- `nambu`, for superconducting baths: version 2, in spin modes. Channels $2k-1$ and $2k$ of $\Gamma$ are the particle and hole
  channels of one spin-up and one spin-down mode, as for `mixchain` with `chain_version=2`. The file cannot hold an
  anomalous hybridization: `discretize_hybridization` stops if a particle-hole element of $\int\Gamma\thinspace d\omega$ exceeds
  `nambu_tolerance` (default $10^{-8}$) of its largest element. Below that, the
  particle-hole elements of `V` are the error of the discretization and are left out; their size relative to
  the largest element of `V` is `WilsonChain::anomalous_coupling`, also recorded in the file. For a chain that you construct yourself,
  `write_chain_file` checks `V` against its third argument (default $10^{-8}$).

**Absolute energies differ from those of a template by a constant.** `instantiate`
adds the onsite term of site $n>0$ as
$\zeta_n(n_n-1)$ in QS, subtracting the average occupancy, while `chain_file`
takes $E_n$ as it is, $E_n n_n$. The total energy and the absolute
thermodynamic energies (`E_fdm`, `F_fdm`) with `chain_file` are therefore
larger by $\sum_{n=1}^{N_{\max}} \mathrm{tr}\thinspace E_n$, the trace over the
channels of a polar `WilsonChain`. Everything relative to the ground state
(`td`, expectation values, spectra) is the same.

### Seeds from nrginit++

```cpp
#include <nrgljubljana/solver_workflow.hpp>

using namespace NRG::Workflow;
const auto seed = generate_seed({"/work/case"});
solve("/work/case", "/work/scratch");
```

`generate_seed` does the same as [`nrginit++`](nrginit-workflow.md#native-initialization) in the calculation
directory. It reads `param` and the model files named there
(`model=X.m`, `modeloperators.m`, `hook_basis`), and writes `data` (and
`dhdz.in` with `adaptive_broadening=true`), or `data.in` and its
matrices with `options=GENERATE_TEMPLATE`. `SeedResult.data_file` is the absolute path of `data` or `data.in`.
Errors are thrown as exceptions with the message of `nrginit++`. An older `data` then remains, while `nrginit++` deletes it at the start.

```cpp
const auto model = describe_model({"/work/case"});
// model.channels: 2, model.impurity_orbitals: {"d[1]", "d[2]"}
```

`describe_model` returns the number of conduction channels of the band declaration (`defKch[n]`) and
the impurity orbitals in the order of the seed: the entries of `impuritybasis`, or without it the declared `d[]`, `a[]`,
`b[]`. It writes nothing and does not read `ops`. The model parameters need no values and `H` need not be assigned, so
you can query a model before its parameters are known. Errors in the declarations (an unknown symmetry type, `impuritybasis` with a
Wilson orbital or a repeated orbital) are thrown as by `generate_seed`.

### Templates

`instantiate` evaluates a [reusable template](nrginit-workflow.md#reusable-templates) with the parameters in `param`. The template
must be real and unpolarized, without `pol2x2`, `substeps`, Floquet mode, `tri=cpp`, rescaled Wilson coefficients
or `nrgchain_tridiag=false`.

- **You must supply `nmax`**, the fourth member of `InitializerOptions`, between 1 and 998. Its default, zero, is an error. The value replaces
  `Nmax` of the parameter file, which is not changed. An explicit `mMAX` is kept. Otherwise `mMAX` is `2*nmax`, with `band=flat` or a
  template of `nrginit++` `max(80, 2*nmax)`.
- `InitializerResult.data_file` is the absolute path of `data`, `ground_energy` the lowest eigenvalue of the seed Hamiltonian
  in the units of the block `e` of `data`.
- Matrix files of the template are searched first in the template directory, then in the calculation directory.
- The parameters of the bath (density interpolation, tridiagonalization, flat
  band, adaptive mesh, hard gap) are those of the [command-line tools](tools.md). Beyond `xmax` the last
  value of `FSOL` is used if the bath has no gap. With a nonzero [hard gap](nrginit-legacy.md#bounded-hard-gaps) the tables must cover
  all representative energies.
- The sign of each seed eigenvector is fixed by a positive largest component, in `instantiate` and in `nrginit++`. Two files `data` of
  the same Hamiltonian can still differ by roundoff and by rotations within degenerate subspaces.

`instantiate(options)` calculates the coefficients itself. Templates of `nrginit` can then have one channel; templates
of `nrginit++` with `band=flat` can have several. The other two forms take the
coefficients of the chain as the second argument:

- `ChainCoefficients` for one or two channels that do not couple. `diagonal_coefficients(chain)` obtains them from a `WilsonChain` in the
  polar gauge: for channel $k$, `theta` $=V_{kk}^2$, `xi` $=T_n(k,k)$ and `zeta` $=E_n(k,k)$. All other
  elements and all imaginary parts must be exactly zero; otherwise the error names the element. A diagonal $\Gamma$ discretized with
  `split_blocks=true` (the default) gives such a chain. `nrgchain_coefficients(options)` calculates the coefficients from the
  `FSOL` tables, as `instantiate(options)` does.
- `WilsonChain` for a [two-orbital template](#two-orbital-qs-template) with coupled channels.

The coefficients must cover the sites `0..nmax` (a longer chain is cut), match the number of channels of the template,
and agree in `z`, `Lambda` and `bandrescale` with the parameter file to a relative accuracy of $10^{-12}$. The parameters of the
chain in the file (`dos`, `band`, `adapt`, `tridiag_method`, ...) are then
not used. A template of `nrginit++` still requires flat-band settings (`band=flat`, `tri=old` or `tri=rkpw`) and a single
channel. If its `data.in` lacks the line `# nrginit++ symbolic bath onsite`, the onsite energy
at site zero must vanish.

```cpp
// adapt and nrgchain: Delta.dat in each directory
discretize({directory, "param", Branch::positive});
discretize({directory, "param", Branch::negative});
auto coefficients = nrgchain_coefficients({directory, "param", "template", nmax});

// or mixchain: Gamma in memory, every twist at once
// auto chains       = discretize_hybridization(gamma, param, twists, nmax_all);
// auto coefficients = diagonal_coefficients(chains[i]);

instantiate({directory, "param", "template", nmax}, coefficients);
solve(directory, scratch);
```

### Two-orbital QS template

The template `two-orbital-qs` in
`share/nrgljubljana/workflow/templates` describes two impurity orbitals coupled to a real, unpolarized
two-channel bath. For uncoupled channels pass `diagonal_coefficients(chain)` to `instantiate`. For
coupled channels pass the polar `WilsonChain`, whose matrices
`V`, `E` and `T` must be finite, real and symmetric, and set `rungs=true` if `E` or `T` has off-diagonal elements.

The Hamiltonian contains the levels `eps1`, `eps2`, the
hybridization `V12` between the orbitals, the intraorbital interactions `U1`, `U2`, and the
interorbital interactions `U12`, `J12`:

- Kanamori interaction: `U1=U2=U`, `U12=U-2J`, `J12=J`, including spin flip and pair
  transfer.
- Two-orbital periodic Anderson model: `V12` is the local hybridization, `U12=J12=0`.

In the template, `bathCoupling(i,j)` is the hopping `V(i,j)/sqrt(pi)` between impurity orbital `i` and channel `j` at site zero, with
indices from 1, and `coefrung(1,0)` is the off-diagonal element of `E` at
site zero.

To regenerate the template with `nrginit` and Mathematica, copy `model.m`,
`modeloperators.m` and, as `param`, `generate.param` to an empty directory, run `nrginit`, and copy the
files `data.in`, `ham_*` and `op.*`.

## Solution

`solve(calculation_directory, scratch_directory)` runs the solver with `param` and `data` in the calculation directory
and writes the output there. The scratch directory must
exist and its path must be absolute. Each call uses its own subdirectory, which is removed at the end, also after an error; several
calculations can share a scratch directory.

`solve` runs serially, with threaded BLAS/LAPACK, and makes no MPI calls. A program that uses MPI can run
independent calculations on different ranks at the same time, each in its own calculation directory.

Differences from the program `nrg`:

- `resume=true` and `tdnrg=initial` throw an exception. Its text recommends `--checkpoint-dir`, which only the program has.
- Compiled hooks cannot be loaded, and `NRG_WORKDIR` is ignored.
- `diag_mode=MPI` is accepted but runs serially.

After an error, incomplete output files remain in the calculation directory. `solve` succeeded if it threw no exception. It deletes an old `DONE` at the start
and writes a new one at the end, unless `done=false`.

## Correlators and broadening

The functions of `solver_output.hpp` [read the text files](output-formats.md#reading-the-text-outputs) of the solver.
`solver_fdm.hpp` evaluates the unbroadened FDM spectra and `customfdm` (`fdm=true`, `fdmexpv=true`, `savebins=true`, `reim=false`) of real, spin-symmetric
calculations. `collect_fdm_correlators` averages the spectra over the given twists, broadens them on one
[symmetric mesh](#real-frequencies-and-poles) and calculates the retarded correlators. `collect_fdm` also calculates the matrix self-energy with the symmetric improved estimator. It
does not enforce causality: check $-\mathrm{Im}\thinspace\Sigma$ before you use the result in a lattice calculation.

**Set the broadening explicitly.** `BroadeningOptions` has the default `omega0_ratio=1e-9`, with which the spectrum at $\lvert\omega\rvert \lt T$ consists of narrow artificial
peaks and vanishes for $\omega\to0$. In a test (SIAM, $U=0.4$, $\Gamma=0.05$, $T=0.01$) $A(0)$ came out as 0 instead of 2.19. Start from the options for the self-energy, which
have suitable defaults except for `alpha` and `temperature`:

```cpp
auto broadening = NRG::Workflow::SelfEnergyOptions{}.broadening;  // omega0_ratio = 1, hybrid_peak_frequency
broadening.alpha = 0.2;
broadening.temperature = 0.01;                                    // T of the runs
broadening.jobs = 4;
const auto result = NRG::Workflow::collect_fdm(directories, operators, mesh, broadening);
```

**The directories are not compared with each other.** `collect_fdm`, `collect_fdm_correlators`, `calculate_self_energy` and `nrg-selfenergy` average them with equal weights. They
do not notice different values of `T`, `Lambda`, `keep` or of the Hamiltonian, a directory given twice, or a `temperature` that differs from `T` of the
runs. The runs must differ only in `z`, with equidistant values in $(0,1]$. Keep `param` in each directory: without it a run with `reim=true` cannot
be recognized, and its `.bin` files are misread.

**Computing time.** The Kramers–Kronig transformation dominates. Its time grows about as the square of the number of
mesh points. For 500 points on a logarithmic mesh one transformation took 13 s, and `collect_fdm_correlators` for one orbital 57 s, almost independently of the number of
twists. Set `jobs` (`nrg-selfenergy --jobs`), which is 1 by default and does not follow `OMP_NUM_THREADS`. The results do not depend on it.

## Self-energy extraction

The program `nrg-selfenergy` and the function [`calculate_self_energy`](#c-example) calculate the self-energy from
the unbroadened FDM spectra, one solver directory per twist.
By default (`ifg`, `continuous-averaged`) they average the correlators over the twists,
broaden them and evaluate the improved estimator with all four correlators (full IFG).
On the Matsubara axis use the [direct solver values](#matsubara-frequencies).
The [recommendations by observable](siam-self-energy.md#recommendations-by-observable)
compare the methods in benchmarks.

### Correlators and solver settings

For each twist $z$, use the electron operators $d_i$ and their interaction
commutators $q_i=[d_i,H_{\mathrm{int}}]$, $i=1,\ldots,n$. In the order
$(d_1,\ldots,d_n,q_1,\ldots,q_n)$ the retarded correlators at complex
frequency $\zeta$ have the representation

$$
\begin{pmatrix}G&F^R\cr F^L&I\end{pmatrix}
=\sum_j\frac{W_j}{\zeta-\epsilon_j},
\qquad \Sigma_{\mathrm{IFG}}=H+I-F^LG^{-1}F^R .
$$

All four blocks are $n\times n$. Full IFG uses the composite correlator
$I$ and adds the measured Hartree–Fock term $H$ once.
For the spin-symmetric SIAM use one spin,
$q=U n_{-\sigma}d_\sigma$ and $H=U\langle n_d\rangle/2$. See
[Kugler](https://arxiv.org/abs/2202.04063) and
[Zacinskis et al., Appendix C.3](https://arxiv.org/html/2605.04974v2).

Copy the [single-orbital QS template](https://github.com/rokzitko/nrgljubljana/tree/master/test/mixchain+nrgrun/templates/QS)
into `template/` in each twist directory. It provides `A_d`, `self_d` and
`SigmaHartree`. The built-in SIAM in `nrginit++` omits the last two.
Set `eps1` and `U1` in `[extra]` and `data_has_rescaled_energies=false`
in `[param]` because the template uses physical energies. Include these
settings in each twist's `[param]`:

```ini
ops=n_d SigmaHartree
specd=A_d-A_d A_d-self_d self_d-A_d self_d-self_d
fdm=true
fdmexpv=true
prec_custom=17
width_custom=25
savebins=true
reim=false
broaden=false
```

The `specd` entries give $G,F^R,F^L,I$, respectively. The directory
reader needs all four even for FG. Use real spin-symmetric weights.
To save the [direct correlators](#matsubara-frequencies) at the first
eight Matsubara frequencies in the same run, add `fdmmats=true`,
`mats=8` and `prec_xy=17`. Once the bath inputs are ready, run
`instantiate --template-dir template` followed by `nrg` in each directory.

### Real frequencies and poles

For the default spectrum, supply the physical temperature, broadening
width and a symmetric, strictly increasing mesh with an even number of
points and no zero. Only the first mesh column is used. For two runs at
$T=0.001$, the following command writes [the retarded self-energy](output-formats.md#self-energy-tables)
to `sigma.dat`:

```sh
nrg-selfenergy --mesh mesh.dat --temperature 0.001 --alpha 0.2 ../z1 ../z2
```

`--mesh` needs both `--temperature` and `--alpha`; without one of them the program reports `Broadening widths and temperature must be finite and positive.`
The input files must be those of single twists, not the output of `binavg`.

Add `--diagnostics` to inspect the inputs. `--nz 2` selects `1/` and
`2/` in place of explicit paths; a single calculation defaults to `.`.
Use `--hartree SigmaHd` for the Jamova Hubbard profile. For two orbitals
request all 16 ordered pairs and specify
`--electron A_d1,A_d2 --interaction self_d1,self_d2 --hartree SigmaHartree11,SigmaHartree12,SigmaHartree21,SigmaHartree22`.

#### Discrete pole expansion

For [Fermi-liquid curvature](siam-fermi-liquid.md#measuring-the-two-slopes),
extract full IFG at each twist before broadening the self-energy.
Discrete IFG requires Hermitian positive semidefinite joint residues.
Conventional truncated FDM can fail this check even with unit electron
weight.

> **Warning: the experimental [square-root contraction](parameter-reference.md#square-root-fdm)
> can create spurious peaks even in a causal self-energy.** Compare
> unbroadened positions and weights at several cutoffs and twists. Check
> electron lines against excitation energies and [self-energy poles](fdm-sqrt.md#a-spurious-pole-in-the-self-energy)
> against an independent self-energy calculation.

For a separate square-root calculation, set `fdm_sqrt=true` in each
twist's `[param]` section and rerun the solver in fresh directories.
Keep both trimming thresholds at zero (`discard_immediately=0` and
`discard_trim=0`, the defaults with this contraction). To check the
saved bins and extract full IFG poles at each twist:

```sh
nrg-selfenergy --diagnostics --estimator ifg --order discrete-per-z \
  --save-poles --jobs 2 ../sqrt/z1 ../sqrt/z2
```

This writes `poles.dat` with one full expansion per twist. Add
`--mesh mesh.dat --temperature 0.001 --alpha 0.2` to also write
the broadened mean. See the [table formats](output-formats.md#self-energy-tables)
for twist weights, constants and `--samples` input.

### Matsubara frequencies

`fdmmats=true` gives the [direct solver values](output-formats.md#matsubara-dat)
in `spec_FDMmats_dens_<pair>.dat`. Combine their complex values at
each frequency and twist, then average the self-energies. Keep the
direct $G$ to check a [Dyson reconstruction](siam-self-energy.md#the-self-energy-trick).

To evaluate the **saved bins** at those same frequencies, run in a
separate output directory:

```sh
awk '{print 0, $1}' ../z1/spec_FDMmats_dens_A_d-A_d.dat > probes.dat
nrg-selfenergy --estimator fg --order continuous-per-z --probes probes.dat \
  --out sigma-iw.dat ../z1 ../z2
```

`--probes` accepts pairs of real and imaginary frequency components
for `fg`, `fg-right` and `ifg`. It bypasses broadening and pole
extraction. Only the `per-z` or `averaged` part of the order matters.
Signed inputs can give finite probe values even when discrete extraction
fails. Comparing with the direct solver values tests binning and trimming.

### Estimators and order

`ifg`, `fg` and `fg-right` support all four orders. `fg` uses $F^LG^{-1}$
and `fg-right` uses $G^{-1}F^R$. Their constants follow from the input
moments. Each directory has equal weight. KK denotes Kramers–Kronig
reconstruction.

| `--order` | Operations |
| --- | --- |
| `continuous-averaged` (default) | Pool correlator bins, broaden, apply KK, form $\Sigma$. |
| `continuous-per-z` | Broaden and apply KK per twist, form $\Sigma_z$, average. |
| `discrete-per-z` | Extract poles per twist, average, broaden, apply KK. |
| `discrete-averaged` | Pool correlator bins, extract poles, broaden, apply KK. |

Two prescriptions require **continuous scalar** densities. Both
[lost spectral weight](siam-self-energy.md#why-the-imaginary-part-prescriptions-lose-weight)
in the SIAM benchmark:

- `ifg-im` computes $\mathrm{Im}\thinspace I-(\mathrm{Im}\thinspace F^L)(\mathrm{Im}\thinspace F^R)/\mathrm{Im}\thinspace G$
  and reconstructs the real part by KK plus $H$. A zero denominator is an error.
- `ifg-crossover` blends this low-frequency result into the imaginary part of
  `ifg` with a quintic smoothstep in log frequency, then applies KK plus $H$.
  The interval in absolute frequency is $[c/w,cw]$ with `--crossover` $c=0.01$
  and `--width` $w=3$ by default.

### Discrete input checks

Discrete IFG requires a Hermitian static term and positive semidefinite
Hermitian joint residues after merging exactly equal energies. Each residue
matrix, of dimension $2n$, is scaled to unit diagonal; its anti-Hermitian part and its negative eigenvalues
may then reach $128\cdot2n\thinspace\epsilon$ with $\epsilon=2.2\times10^{-16}$. FG checks the electron block and
the consistency of empty pivots; its self-energy weights can be signed.
A rejection stops extraction. The tool never switches order or
contraction automatically. Even with square-root FDM and zero trimming,
[underflow in a joint residue](fdm-sqrt.md#underflow-in-saved-residues)
can leave a nonzero mixed term next to a zero diagonal.

At a scalar pole with residue entries $(g,r;l,i)$ and $g>0$ the IFG
residue is $i-lr/g$. There are also poles at the interlacing zeros $x$
of $G$ with residues $-F^L(x)F^R(x)/G'(x)$. For instance the half-filled
$U=2$ atom has electron poles at $\pm1$ and $\Sigma=1+1/\zeta$.
Dividing bin weights would miss the pole at zero. Matrix extraction
eliminates the electron orbitals successively. The computing time per scalar elimination
is quadratic in the number of distinct poles; the memory is linear for a fixed
number of orbitals. `--jobs` sets the number of threads for the root searches and the mesh.

### Broadening

The default `--kernel peak` evaluates the log-Gaussian/Gaussian crossover
at the peak frequency with $\omega_0=T$ (`--omega0-ratio 1`). This gives
unit area on the full axis, including for a zero-energy pole. `--kernel output`
evaluates the crossover at the output frequency; `--kernel gaussian` uses
`--alpha` as a width in energy units (standard deviation $\alpha/\sqrt{2}$).
`--gamma` enables a final derivative-of-Fermi convolution of width $\gamma T$.
`--piecewise-thermal` integrates the piecewise-linear density as in `collect_fdm`;
the default uses the `broaden` quadrature. Check finite-window and mesh errors
separately. Self-energy poles have no sensitivity to $z$, so [adaptive broadening](adaptive-broadening.md) does not apply to them.

### C++ example

```cpp
#include <nrgljubljana/solver_self_energy.hpp>

NRG::Workflow::SelfEnergyResult sigma(const std::vector<double> &mesh) {
  using namespace NRG::Workflow;
  FdmOperators ops{{"A_d"}, {"self_d"}, {"SigmaHartree"}, {}};
  SelfEnergyOptions opt;
  opt.broadening.temperature = 0.001;
  opt.broadening.alpha = 0.2;
  return calculate_self_energy({read_fdm_spectrum("../z1", ops),
                                read_fdm_spectrum("../z2", ops)}, mesh, opt);
}
```

The default order requires a nonempty mesh. `values` contains the retarded
self-energy, indexed by frequency and then row-major orbital pair.
For [per-twist poles](#discrete-pole-expansion), set
`opt.order = ProcessingOrder::discrete_per_z` before the call. An empty
mesh then requests only the `expansions`; call `expansions.at(k).evaluate(zeta)`
for twist index `k` (zero-based).
For in-memory complex residues use `CorrelatorSpectrum` with row-major
matrices. `diagnose_spectrum`, `discrete_self_energy` and `evaluate_self_energy`
operate on one such spectrum. `estimate_self_energy` takes already reconstructed
`FdmResult` samples. The optional member `clip`, for scalar data and continuous orders, is a lower
bound on $-\mathrm{Im}\thinspace\Sigma$, applied before any final KK reconstruction.

## Log files

The functions with a calculation directory have a form with one more argument, the name of a log file:

```cpp
discretize({"/work/case"}, "discretize.log");
const auto initial = instantiate({"/work/case", "param", "template", 68}, "initialize.log");
solve("/work/case", "/work/scratch", "nrg.log");
```

The file receives everything that the call writes to the standard output and standard error. A relative name
starts from the calculation directory. An empty name means no redirection.

- The directory of the log must exist, and **the file must not exist**, not even as a symbolic link; otherwise the call throws an exception
  before the calculation starts. Use a new name for each call or delete the old file. The file is created with the permissions `0600`.
- After an error the log remains. It contains the messages up to the error, not necessarily the text of the exception.
- The redirection applies to the whole program: output of other threads during the call also goes to the
  log. Messages written through C and C++ streams can appear in a different order than they were written. The output is not
  captured if your program has replaced the stream buffer of `std::cout` or `std::cerr`.
- Afterwards the previous destinations of the standard output and standard error are restored, also after an exception.

The redirection does not change the output files or the parameters `log`, `logall` and `silent`.

## Errors, threads and global state

All functions report errors as exceptions derived from `std::exception`. After an exception during the preparation, do not call
`solve`: the `data` and `FSOL` tables of an earlier preparation remain in the directory, unlike with the program `instantiate`, which
[deletes old files](nrginit-workflow.md#files-of-an-earlier-run) at the start. The functions write complete files to a temporary subdirectory
of the calculation directory and then rename them. If the renaming fails with the adaptive mesh, a new `GSOL` can remain beside an old
`FSOL`. An output file that is a symbolic link is replaced by a regular file; the target of the link is not changed.

`discretize`, `discretize_hybridization`, `instantiate`, `nrgchain_coefficients`, `generate_seed`, `describe_model` and `solve`
run one at a time: a second call from another thread waits. **The library is not thread-safe beyond that.** While one of these calls runs, other
threads must not

- call the solver or GSL directly or through other libraries,
- change the current directory or open files with relative names,
- change the default precision of GMP or the format of `std::cout` and `std::cerr`.

The functions change the current directory, the GMP default precision, the GSL error handler and the format flags of `std::cout` and
`std::cerr`, and restore them, also after an exception. The original current directory must remain accessible. To run several calculations at the same
time, use separate processes, e.g. MPI ranks.

## Tests

```sh
cmake --build build --parallel 2
ctest --test-dir build -R '^solver_workflow_' --output-on-failure --no-tests=error
```

| Test | Comparison |
| --- | --- |
| `solver_workflow_chain` | `discretize_hybridization` and `write_chain_file` with the `chain.dat` files of `mixchain --Nz 2`: identical |
| `solver_workflow_vs_nrgchain` | One channel, with `adapt --integral` and `nrgchain`: flat bands, tabulated densities, a hard gap, a density on a logarithmic grid |
| `solver_workflow_instantiate_chain` | `instantiate` with and without the coefficients of `nrgchain_coefficients`: identical `data` |
| `solver_workflow_seed` | `generate_seed` with `nrginit++`: identical files |
| `solver_workflow_routes` | SIAM for two twists by three routes: `adapt` and `nrgchain`, `mixchain`, `chain_file`. `td`, `custom`, `customfdm` and the spectral function agree to $10^{-8}$; with `chain_file` also `E_fdm` and `F_fdm` after subtraction of the sum of $E_n$, `S_fdm` and `C_fdm` to $10^{-5}$ |
| `solver_workflow_matrix_seed` | The two-orbital model with off-diagonal `V`, `E` and `T`: `instantiate` with `rungs=true` against `chain_file` with `impuritybasis = {d[1], d[2]}` and the coupling [`Hc`](matrix-wilson-chains.md#seeds-from-the-chain), to $10^{-8}$ |
| `solver_workflow_contract` | `discretize` and `instantiate` with the programs: identical files, for both tridiagonalization methods and beyond `xmax`. Restoration of the global state after repeated and failed calls |
| `solver_workflow_solve`, `solver_workflow_solve_np2` | Two cases of `test/c++` (`mpitest1_qs` with FDM, `legacy_discretization_d1` without) from a program that initializes MPI, serially and with one case per rank under `mpiexec -n 2` |
| `solver_workflow_diagnostics`, `solver_workflow_diagnostics_unsynced` | Log files, including `sync_with_stdio(false)`; without the solver |
| `solver_workflow_preparation` | The functions of `solver_preparation.hpp`; without the solver |

`tools/solver_workflow/tests/consumer` is a minimal program for an installed library. To include it, or to test another
template, run `tools/solver_workflow/tests/contract.py` with `--driver`, `--tools`, `--template`, `--temporary-parent` and optionally `--consumer`.
`--current-input /path/to/calculation --nmax 68` also compares the preparation for copies of the `param` and `Delta.dat` in this directory; it requires `--consumer`.
