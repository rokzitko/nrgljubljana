# Native Solver Workflow

The C++20 library `nrgljubljana_workflow` provides file-backed preparation and a
sequential solver entry point through `<nrgljubljana/solver_workflow.hpp>`, in
namespace `NRG::Workflow`. In-memory preparation helpers are declared separately
in `<nrgljubljana/solver_preparation.hpp>`. The file-backed workflow invokes the
existing discretizer, initializer, chain generator and `NRG::run_nrg` directly;
it does not invoke executables, simulate `main`, or parse diagnostic output.
The native and standalone paths share the same numerical formulas and defaults.

## Which library to use

The installation has three CMake packages for C++20 programs:

| Package, target | Use | Header |
| --- | --- | --- |
| `nrgljubljana_workflow`, `nrgljubljana::workflow` | Prepare, run and evaluate NRG calculations; this page | `nrgljubljana/solver_workflow.hpp` and the headers below |
| `nrgljubljana_numerics`, `nrgljubljana::numerics` | Broadening, Kramers–Kronig and Hilbert transforms, integrals of tabulated functions, without the solver; see its [manual](https://github.com/rokzitko/nrgljubljana/blob/master/tools/numerics/README.md) | `nrgljubljana/numerics.hpp` |
| `nrgljubljana`, `nrgljubljana::nrgljubljana_c` | The solver itself and its data structures, e.g. for [compiled hooks](https://github.com/rokzitko/nrgljubljana/blob/master/hooks/README.md). `NRG::run_nrg(calculation_directory, scratch_directory)` in `nrg-lib.hpp` runs a calculation with existing `param` and `data`. The interface is not kept stable between releases. | `nrg-lib.hpp` |

`nrgljubljana_workflow` includes the numerical library.

## Consumer Setup

```cmake
find_package(nrgljubljana_workflow CONFIG REQUIRED)
target_link_libraries(my_application PRIVATE nrgljubljana::workflow)
```

The source-tree alias is also `nrgljubljana::workflow`. MPI, solver internals,
BLAS integer-ABI definitions, Eigen and other implementation headers remain
private. A consumer needs only the installed workflow headers and target.

Choose the minimum workflow API level by operation. Include the headers
below from `nrgljubljana/`. The API level is independent of the date-based
package version.

| Operation | Function | Header | Minimum API |
| --- | --- | --- | --- |
| Log [preparation](#preparation) or solver diagnostics to a file | `discretize`, `instantiate`, `solve` with a diagnostic path | `solver_workflow.hpp` | 2 |
| Determine `Nmax` from `Tmin`, or validate the preparation parameters | `resolve_chain_length`, `validate_preparation_parameters` | `solver_preparation.hpp` | 1 |
| List the symmetry, channels and operators of a template | `inspect_template_bundle` | `solver_preparation.hpp` | 1 |
| Parse sections or validate a selected chain source | `read_parameter_sections`, `validate_preparation_parameters` with `ChainSource` | `solver_preparation.hpp` | 3 |
| Discretize a matrix bath or obtain scalar coefficients | `discretize_hybridization`, `diagonal_coefficients`, `nrgchain_coefficients` | `solver_chain.hpp` | 3 |
| Instantiate a template with supplied coefficients | `instantiate` with `ChainCoefficients` | `solver_chain.hpp` | 3 for one channel, 4 for two |
| Read [solver output](output-formats.md) | `read_step_table`, `read_final_values`, `read_energy_flow`, `spectrum_file_name` | `solver_output.hpp` | 3 |
| Prepare a [two-orbital QS model](#two-orbital-qs-workflows) with channel mixing | `instantiate` with `WilsonChain` | `solver_chain.hpp` | 4 |
| Collect FDM results or form the symmetric improved estimator | `collect_fdm`, `symmetric_self_energy` | `solver_fdm.hpp` | 4 |
| Write a [chain file](#chains-for-the-solver) | `write_chain_file` | `solver_chain.hpp` | 5 |
| Generate a [native seed](#seeds-from-nrginit) | `generate_seed` | `solver_workflow.hpp` | 5 |
| Query model channels and impurity orbitals | `describe_model` | `solver_workflow.hpp` | 6 |
| Collect FDM correlators without estimating the self-energy | `collect_fdm_correlators` | `solver_fdm.hpp` | 7 |
| [Extract a self-energy](#self-energy-extraction) | `calculate_self_energy`, `evaluate_self_energy`, `discrete_self_energy` | `solver_self_energy.hpp` | 7 |

For example, require the diagnostic-routing overloads at compile time:

```cpp
#include <nrgljubljana/solver_workflow.hpp>
static_assert(NRG::Workflow::workflow_api_version >= 2);
```

At configure time, read the `WORKFLOW_API_VERSION` property (currently `7`)
of the build-tree or installed `nrgljubljana::workflow` target with
`get_target_property`. Link the matching library. The command-line tool
`nrg-selfenergy` is available with API 7.

Build in the upstream root using the same configuration as the core, especially
the BLAS/LAPACK integer ABI and MKL/OpenMP settings. An existing configured build
can be used without replacing these settings:

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=/absolute/prefix
cmake --build build --target nrg-selfenergy --parallel 2
cmake --install build --component workflow
```

Set `nrgljubljana_workflow_DIR` to
`/absolute/prefix/lib/cmake/nrgljubljana_workflow`, or the corresponding
`lib64` directory on platforms using that layout. The workflow component installs
the matching core binary in `lib[64]/nrgljubljana/workflow`; it does not import a
possibly older installed core package. The package supplies the private core's
link-time dependency path. On Linux, the workflow library uses an origin-relative
RPATH so this core precedes older same-SONAME libraries in `LD_LIBRARY_PATH`;
on macOS it uses the corresponding `@loader_path` `LC_RPATH`.
External runtime dependencies still need the environment used by the upstream
build. Do not link or preload a different NRG core into the same process: an
already loaded library with the same SONAME cannot be replaced by RPATH.

## Preparation

```cpp
#include <nrgljubljana/solver_workflow.hpp>

using namespace NRG::Workflow;
discretize({"/work/case"});
discretize({"/work/case", "param", Branch::negative});
const auto initial = instantiate({"/work/case", "param", "template", 68});
solve("/work/case", "/work/scratch");
```

`calculation_directory` must be nonempty and already exist. A relative
calculation directory is resolved from the caller's CWD. Relative
`parameter_file` and `template_directory` paths are resolved against the
calculation directory, not the parameter file's parent. Absolute paths are
accepted. Other input paths in the files, such as `dos`, retain the tools'
calculation-relative interpretation. Template matrix lookup retains the CLI's
template-directory-first, calculation-directory-fallback behavior.

Discretization requires a regular parameter file (symlinks to regular files are
accepted). Seek/read failures throw before any result is published; they are not
interpreted as missing parameters. An empty readable file or an absent exact
`[param]` block still selects the original tool defaults.

`DiscretizationOptions` defaults to `parameter_file="param"`, positive branch,
and `integral=true`. The latter forces the integral method even if `f_method=ode`
is present, just like `adapt --integral`. With `integral=false`, the parameter
file selects the method and the original ODE default applies if it is absent.
Results are `FSOL.dat` or `FSOLNEG.dat`, and `GSOL.dat` or `GSOLNEG.dat` when the
adaptive mesh is calculated. Both branches must be prepared before initializing
a file-backed bath. Analytic `band=flat` initialization does not require FSOL.

`InitializerOptions` defaults to `parameter_file="param"` and
`template_directory="template"`. **The caller must supply `nmax` in [1,998].**
Its default zero is deliberately invalid. Resolve `Nmax` before invoking the
initializer; the separate `resolve_chain_length` in-memory helper accepts the
selected `[param]` entries. DMFT iteration policy remains with the caller.
The supplied value overrides a copy of the chain parameter map before chain
configuration (including the default `mMAX=2*nmax`) is resolved. It also sets
the generated data header and coefficient lengths. An explicit `mMAX` is
preserved. The original solver parameter file is never edited.

For a native QS SIAM bundle, the workflow uses `mMAX=max(80, 2*nmax)`
by default and selects the backend with `tri`. It constructs the flat
Wilson band with the selected `discretization` and evaluates the seed with
the current model parameters. [Reusable templates](nrginit-workflow.md#reusable-templates)

`read_parameter_sections(text)` in the preparation header reads parameter-file
text into its sections, for example to select `[param]` for the helpers above.
It is strict: besides blank lines and whole-line `#` comments, only header lines
that are exactly `[name]` and `key=value` lines inside a section are accepted, and
a section or key given twice is an error naming the line. What it accepts, `nrg`
and the tools read the same way.

For the example above, use a real, one-channel, unpolarized QS template.
For [two-channel QS baths](#two-orbital-qs-workflows), you can supply the
chain directly. `instantiate` diagonalizes the seed Hamiltonians, transforms the
operator blocks, writes the ground energy and Wilson coefficients, and validates
the generated text with the solver's real `InputData<double>` reader before
publication. The settings for density interpolation, chain reconstruction,
flat bands, fixed or adaptive meshes, hard gaps and chain tables are the
same as for the [command-line tools](tools.md). For an ungapped bath,
FSOL interpolation holds its last value beyond `xmax`. For a nonzero
[hard gap](nrginit-legacy.md#bounded-hard-gaps), the tables must cover
all requested representative energies.

Both initializer paths fix each real seed eigenvector's sign by making its
first largest-magnitude component positive and normalize exact zeros to positive
zero. All operator blocks use this same basis. This removes arbitrary LAPACK
sign differences, not backend rounding or rotations within degenerate subspaces.

`instantiate` in the C++ library rejects complex templates, polarized or 2x2 spin coefficients,
substeps, Floquet mode, `tri=cpp`, rescaled Wilson coefficients and disabled
chain tridiagonalization. For `rungs=true`, supply a two-channel `WilsonChain`.
`InitializerResult.data_file` is the absolute published `data` path;
`ground_energy` is returned directly from seed diagonalization in the same
absolute units as the generated `e` block, not extracted from stdout.

## Seeds From nrginit++

```cpp
#include <nrgljubljana/solver_workflow.hpp>

using namespace NRG::Workflow;
const auto seed = generate_seed({"/work/case"});
solve("/work/case", "/work/scratch");
```

`generate_seed` does what `nrginit++` does when run in the calculation
directory: it reads `param` there, together with the model files it names
(`model=X.m`, `modeloperators.m`, `hook_basis`), and writes `data` (and
`dhdz.in` with `adaptive_broadening=true`), or `data.in` and its companion
matrices with `options=GENERATE_TEMPLATE`. Its scope is that of `nrginit++`
([nrginit workflow](nrginit-workflow.md#native-initialization)), and
the files are the executable's byte for byte (test `solver_workflow_seed`).
`SeedResult.data_file` is the absolute path of `data`, or of `data.in` for a
template. Errors are thrown as exceptions with the message `nrginit++` prints.

```cpp
const auto model = describe_model({"/work/case"});
// model.channels: 2, model.impurity_orbitals: {"d[1]", "d[2]"}
```

`describe_model` evaluates the model of `param` as `generate_seed` does, up to
the layout of the seed, and writes nothing. It returns the conduction channels
K of the band declaration (`defKch[n]`) and the impurity orbitals in the order
of the seed: the entries of `impuritybasis`, or the declared `d[]`, `a[]`,
`b[]` without it. The model's parameters need not be bound and the model need
not assign `H`, so a host can learn the structure of a model before it has the
values of its parameters; no observables are evaluated (`ops` is not read).
Errors of the declarations (an unknown symmetry type, `impuritybasis` with a
Wilson orbital or a repeated orbital) are thrown as by `generate_seed`.

## Discretization From Gamma In Memory

`discretize_hybridization` in `<nrgljubljana/solver_chain.hpp>` builds the
Wilson chain of a hybridization matrix Gamma(omega) for each twist, with
`mixchain`'s star and chain stages and no files. Gamma is given as
`HybridizationFunction` (row-major N x N per node, real or complex); the result
is one `WilsonChain` per twist, in the units of `chain.dat` (E and T times
`bandrescale`), with the diagnostics of its header as fields. The `[param]`
entries are read with `mixchain`'s names and defaults; `channels`, `dos_prefix`
and `z` are ignored, `Nmax` is replaced by the `nmax` argument (one length for
all twists, `mMAX` defaults to `2*nmax`), and `discretization` must be Z. Gamma
must be positive semidefinite: clipping or projecting it is the caller's. The
call runs under the workflow guard without a calculation directory; a
`diagnostic_file` receives `mixchain`'s log and is resolved against the caller's
working directory, which is not changed. The test `solver_workflow_chain`
compares the result exactly with `chain.dat` from `mixchain --Nz 2`.

**Check the normalization of the supplied bath.** The matrix returned as
`V` satisfies $V V^\dagger=\int\Gamma(\epsilon)d\epsilon$ in the units of
the input. If you supply $\Gamma=-\mathrm{Im}\thinspace\Delta^R=\pi\rho$
(the scalar width convention), the physical seed hopping for a model that
takes hoppings directly is $V/\sqrt{\pi}$. If you instead supply a
spectral-weight density $\rho$, the returned `V` is already the physical
seed hopping. Account for the same factor only once when a template converts
the integrated width to a hopping.
[`mixchain` normalization](https://github.com/rokzitko/nrgljubljana/tree/master/tools/mixchain#input)

`diagonal_coefficients` turns a chain whose channels do not couple into
`ChainCoefficients`: per channel k, `theta` = V_kk^2, `xi` = T_n(k,k) and `zeta` =
E_n(k,k), the coefficients `nrgchain` computes and the initializer reads. Every
element left out (off-diagonal elements, imaginary parts) must be exactly zero,
otherwise it is an error naming the element; a diagonal Gamma discretized with
`split_blocks=true` (the default) gives such a chain. The gauge must be polar.

The `instantiate` overload in `<nrgljubljana/solver_chain.hpp>` takes
`ChainCoefficients` instead of computing the chain with `nrgchain`. It accepts
real, unpolarized QS templates for one or two uncoupled bath channels.
The coefficients must cover the sites `0..nmax`
(a longer chain is cut), match the coefficient channels of the template, and have
the z, Lambda and bandrescale of the parameter file, to 1e-12 relative. The chain
keys of the file (`dos`, `band`, `adapt`, `tridiag_method`, ...) are
independent of the supplied chain for Mathematica templates. A native
QS SIAM bundle requires flat-band settings and a single scalar chain with
zero bath onsite energy at site zero.
`nrgchain_coefficients(options)` returns the coefficients the `instantiate` above
computes, from the `FSOL` files that `discretize` writes, so both routes give
coefficients to the same `instantiate`; with them it writes the same `data` byte
for byte (test `solver_workflow_instantiate_chain`). `instantiate(options)` is
short for `instantiate(options, nrgchain_coefficients(options))`.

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

The test `solver_workflow_routes` runs the SIAM through the SIAM/QS template by
both routes, from the same tabulated Gamma to `solve`, for two twists: the
coefficients agree to rounding, and `td`, `custom`, the FDM values and the
spectral function to 1e-8.

`validate_preparation_parameters(section, ChainSource::mixchain)` is the static
check of a `[param]` section for this route: `discretization` Z, the chain length
(`Nmax`, or `Tmin` and its keys), z, Lambda, bandrescale, `tri` other than `cpp`,
and the keys `discretize_hybridization` reads, as it reads them. The keys of
`adapt` and `nrgchain` are not read. `ChainSource::nrgchain` is the
one-argument check.

For one channel the chain agrees with `adapt --integral` followed by `nrgchain`
(test `solver_workflow_vs_nrgchain`: flat bands, tabulated densities, a hard gap, a
density on a logarithmic grid). It agrees to rounding when every `x = j + z`
is a node of `FSOL` (z a multiple of `outputstep`, as for Nz = 2 and 4 at the
default 1/64). Otherwise `nrgchain` interpolates `FSOL` linearly, and the two
differ by that interpolation error, quadratic in `outputstep` (up to 3e-5 at
1/64 in the test, at the first sites).

## Chains For The Solver

`write_chain_file(chain, path)` writes a `WilsonChain` as the `chain_file` that
`nrg` reads and from which `nrginit++` takes the seed
([matrix Wilson chains](matrix-wilson-chains.md)), with `mixchain`'s writer, so
the file is the `chain.dat` that `mixchain` writes for the same Gamma, byte for
byte (test `solver_workflow_chain`). The version follows the gauge:

- polar: version 1, the chain as built;
- nambu: version 2, in spin modes, the channels 2k-1 and 2k read as the
  particle and hole channels of one spin-up and one spin-down mode, as
  `mixchain` writes it with `chain_version=2`; `discretize_hybridization` builds
  a chain in the nambu gauge for this, with the pairs fixed and a block of the
  chain holding whole pairs. An anomalous hybridization, a particle-hole
  element of the integral of Gamma above `nambu_tolerance` (default 1e-8) of
  its largest element, is refused: the file cannot hold it. Below that, the
  particle-hole elements of `V` are the error of the discretization and are
  left out; their size, relative to the largest element of `V`, is
  `WilsonChain::anomalous_coupling` and `anomalous_coupling` in the file.

With `tri=none` and `chain_file` in `param`, `generate_seed` then builds the seed
from the same file and `solve` reads the chain from it, with no template and no
coefficient tables:

```cpp
auto chains = discretize_hybridization(gamma, param, twists, nmax);
write_chain_file(chains[i], directory + "/chain.dat");
generate_seed({directory});
solve(directory, scratch);
```

The seed takes Gamma as $\pi\rho|v|^2$, the convention of
`HybridizationFunction`, so the impurity hopping is $V/\sqrt{\pi}$.

**Absolute energies differ from the coefficient route by a constant.** The
coefficient route adds the on-site term of site $n>0$ as
$\zeta_n(n_n-1)$ in QS, subtracting the average occupancy, while `chain_file`
takes $E_n$ as it is, $E_n n_n$. The total energy and the absolute
thermodynamic energies (`E_fdm`, `F_fdm`) of the `chain_file` route are therefore
larger by $\sum_{n=1}^{N_{\max}} \mathrm{tr}\thinspace E_n$, the trace over the
channels of a polar `WilsonChain`; everything relative to the ground state
(`td`, expectation values, spectra) is the same.

The test `solver_workflow_routes` runs this route as a third one, with a model
file that has the Hamiltonian of the SIAM/QS template, and compares it with the
`mixchain` route: `td`, `custom` and `customfdm` (by column name), and the
spectral function to 1e-8; `E_fdm` and `F_fdm` to 1e-8 after subtracting the sum
of $E_n$; `S_fdm` and `C_fdm` to 1e-5. FDM computes entropy and heat
capacity from excitation energies relative to the final ground state;
`td` uses energies relative to each shell's ground state.

The test `solver_workflow_matrix_seed` does the same for the two-orbital model
of the `two-orbital-qs` template, from a two-channel chain with off-diagonal
`V`, `E` and `T`: the template with `instantiate` and `rungs=true` against
`write_chain_file`, `generate_seed` and `solve`, with a model file that lists
`impuritybasis = {d[1], d[2]}` and couples the orbitals with `Hc`, the seed's
matrix hybridization ([seeds from the chain](matrix-wilson-chains.md#seeds-from-the-chain)).

## Diagnostic Routing

Each file-backed entry point has an additional overload accepting a diagnostic
filename, without adding fields to the existing option or result structures:

```cpp
discretize({"/work/case"}, "discretize.log");
const auto initial = instantiate({"/work/case", "param", "template", 68}, "initialize.log");
solve("/work/case", "/work/scratch", "nrg.log");
```

An empty filename is exactly the original stream-routing behavior, as are calls
to the original overloads. Otherwise, the library creates one combined log for
C `stdout`/`stderr` and the descriptor-backed C++ `std::cout`/`std::cerr` streams.
Relative log paths are resolved against `calculation_directory`, not the caller's
CWD or the parameter file's parent. Resolution happens before any workflow CWD
change, including when the calculation directory itself is relative. Absolute
log paths are accepted unchanged.

The log's parent must already exist. Creation uses `O_EXCL` and mode `0600`
(subject to the host umask): an existing file, directory, or symlink, including a
dangling symlink, is rejected without truncating or following it. Use a fresh
filename for each call. A log created before a failed calculation is retained;
it contains diagnostics emitted up to failure, not an automatic rendering of
the thrown exception. Open/redirection failures throw before the backend runs.
No log-routing parameter, environment setting, or callback is introduced, and
physical output files and logging-verbosity parameters are unaffected.

Capture flushes C and C++ output before switching descriptors and again before
restoration, including during exception unwinding. It preserves the caller's
stdout/stderr destinations and descriptor flags. Normal stream buffering still
determines the ordering of interleaved diagnostic messages. Redirection is
**process-wide**, inside the existing workflow serialization and saved-state
guard. It is not per-thread logging or permission to run concurrent application
I/O; unrelated host output during the call can also enter the log. Custom C++
stream buffers installed by the host retain their own routing.

## State And Errors

All functions that read or write a calculation (`discretize`, `instantiate`,
`nrgchain_coefficients`, `generate_seed`, `describe_model`, `solve`) and
`discretize_hybridization` share one serialization mutex and a saved-state
guard, including quantum-number metadata restoration around `solve`. Preparation
restores the caller's CWD, GMP default precision, `std::cout`/`std::cerr`
formatting (flags, precision, width and fill), and quantum-number metadata on
success and exceptions. Scoped GSL handler changes are restored. Each chain
invocation resets its calculation state. Under the guard, `solve` calls the
hardened `NRG::run_nrg`, which provides CWD restoration and fresh `DONE` handling.

This is **not general thread safety**. The host must not overlap other solver
APIs, GSL operations, GMP-default changes, stream-format changes, CWD changes,
or CWD-dependent I/O while a workflow call runs. This includes calls through
other libraries with their own locks. The original CWD must remain accessible
until restoration. Diagnostics can be emitted; use the optional diagnostic-file
overloads to capture them without moving redirection outside the workflow guard.

Preparation uses unique staging directories inside the explicit calculation
directory. Intermediate chains and matrices are removed on return or exception.
Completed outputs replace destination symlinks rather than writing through them.
Numerical, template or validation errors leave previously published `data` and
FSOL outputs intact, unlike the program `instantiate`, which
[deletes old files](nrginit-workflow.md#files-of-an-earlier-run) at the start. Each output is published by rename; multiple adaptive
outputs are not a filesystem-wide transaction, so an I/O error during publication
may leave an already-published GSOL alongside the old FSOL. Callers must treat
any exception as a failed preparation and not proceed to solve.

For `solve`, the scratch directory must be absolute and already exist. A unique
temporary child is removed on success and failure. Solver physical outputs
remain in the calculation directory and are not transactional; inspect success
and the fresh `DONE` marker rather than assuming files imply completion.

`solve` makes no MPI calls: it runs the solver serially, with threaded
BLAS/LAPACK. A host may initialize MPI and run independent calculations on
different ranks at the same time, each in its own calculation directory; a shared
scratch directory is fine, since each call uses its own child. Forward-only runs
(`fdm=false`) are supported and write no FDM output.

## Verification

```sh
cmake --build build --target workflow_diagnostics workflow_preparation --parallel 2
ctest --test-dir build -R '^solver_workflow_(diagnostics(_unsynced)?|preparation)$' --output-on-failure --no-tests=error
cmake --build build --target workflow_contract workflow_solve_mpi adapt instantiate nrgchain adapt_high --parallel 2
ctest --test-dir build -R '^(solver_workflow_contract|solver_workflow_solve|adapt_high|adapt[0-9]|instantiate[0-9]|nrgchain[0-9])' --output-on-failure
```

Reconfigure after adding test sources. The focused diagnostics target compiles
the production routing and discretization sources with test-only initializer and
solver stand-ins; it neither links nor runs the full solver. It checks a real
discretization failure after logging, combined C/C++ output, buffered tails,
relative/absolute paths, exclusive creation and symlink rejection, empty-path
and original-overload behavior, and exact descriptor/stream-state restoration
on success and exceptions. Separate processes cover synchronized and
`sync_with_stdio(false)` C++ streams. The preparation target is also solver-free.

The workflow contract uses disposable copies of the QS template, compares both
FSOL branches and complete initializer output byte-for-byte against the CLIs,
exercises A/B/A and failed calls, checks CWD/GMP/GSL/stream/invariant restoration
and staging cleanup, and runs a small native solver calculation. It covers
directory parameter input, seek/read failures, and a solver exception after
symmetry initialization. Both chain backends
and an ungapped FSOL tail beyond `xmax` are exercised. To test another current
template without touching it, run `tools/solver_workflow/tests/contract.py` with
`--driver`, `--tools`, `--template` and `--temporary-parent` paths.
`solver_workflow_solve` and `solver_workflow_solve_np2` solve two cases of
`test/c++` (`mpitest1_qs` with FDM, `legacy_discretization_d1` forward-only)
from a driver that initializes MPI, serially and with one case per rank under
`mpiexec -n 2`, and compare them strictly with the references of the `nrg` tests.
`tools/solver_workflow/tests/consumer` is a minimal standalone installed-package
consumer requiring no internal headers or explicit MPI dependency.
Pass its executable as `--consumer` to the contract script to include the
installed-library solve check. Adding `--current-input /path/to/calculation
--nmax 68` also tests preparation using disposable copies of that directory's
`param` and `Delta.dat` plus the selected template. The supplied chain length is
explicit, not resolved by the test or library; this check does not run the full
production solver calculation.

## Two-orbital QS workflows

For a real, unpolarized two-channel bath, use `diagonal_coefficients(chain)`
with the `ChainCoefficients` overload for a diagonal bath, or pass the full two-channel polar
`WilsonChain` to `instantiate`. The latter checks that the retained `V`,
`E`, and `T` blocks are finite and real symmetric. Set `rungs=true` for
off-diagonal chain hopping or on-site terms. The initializer uses the
solver's existing real QS `z` and `X` coefficient blocks.

The installed `two-orbital-qs` bundle under
`share/nrgljubljana/workflow/templates` uses `bathCoupling(i,j)` for the
site-zero impurity–bath hopping, with 1-based indices and the factor
`1/sqrt(pi)` applied to `V(i,j)`. It uses `coefrung(1,0)` for the site-zero
off-diagonal `E` element. Both expressions also work in the diagonal
supplied-coefficient route.

The templates take the physical impurity levels `eps1`, `eps2`, the
local hybridization `V12`, intraorbital interactions `U1`, `U2`, and
interorbital interactions `U12`, `J12`. A Kanamori case uses
`U1=U2=U`, `U12=U-2J`, and `J12=J`, which includes spin flip and pair
transfer. A two-orbital PAM case uses the on-site hybridization and sets
`U12=J12=0`. The source model and generation parameters accompany the
generated files. To regenerate in an empty directory, copy `model.m` and
`modeloperators.m` and copy `generate.param` as `param`. Run `nrginit`
with Mathematica and stage its `data.in`, `ham_*`, and `op.*` outputs.

`solver_fdm.hpp` assembles the requested FDM bins for real spin-symmetric
runs. It averages the given twists, broadens on a common mesh, reconstructs
retarded correlators, and computes the matrix symmetric improved estimator.
It returns raw self-energy values so callers can inspect causality and
choose their lattice-specific completion and mixing policies.
`collect_fdm_correlators` omits this final step and leaves `self_energy` empty.

## Self-energy extraction

For a real-frequency spectrum, supply one solver directory per twist.
By default, `nrg-selfenergy` averages the FDM correlators over twists,
broadens them and evaluates full IFG. These defaults (`ifg`,
`continuous-averaged`) also apply to `SelfEnergyOptions`. Use
[direct solver values](#matsubara-frequencies) on the Matsubara axis.
See the [recommendations by observable](siam-self-energy.md#recommendations-by-observable)
for the benchmark results and limits of each method.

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
Hermitian joint residues after merging exactly equal energies. The tests
allow roundoff after diagonal scaling. FG checks the electron block and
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
eliminates the electron orbitals successively. Work per scalar elimination
is quadratic in the number of distinct poles; memory is linear for fixed
orbital count. `--jobs` controls independent root searches and mesh work.

### Broadening

The default `--kernel peak` evaluates the log-Gaussian/Gaussian crossover
at the peak frequency with $\omega_0=T$ (`--omega0-ratio 1`). This gives
unit area on the full axis, including for a zero-energy pole. `--kernel output`
evaluates the crossover at the output frequency; `--kernel gaussian` uses
`--alpha` as a width in energy units (standard deviation $\alpha/\sqrt{2}$).
`--gamma` enables a final derivative-of-Fermi convolution of width $\gamma T$.
`--piecewise-thermal` integrates the piecewise-linear density as in `collect_fdm`;
the default uses the `broaden` quadrature. Check finite-window and mesh errors
separately. Newly generated poles have no adaptive width or twist derivative.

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
`FdmResult` samples. The optional scalar `clip` floor is for continuous
compatibility calculations; it acts before any final KK reconstruction.
