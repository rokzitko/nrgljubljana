# Repository Guide

## Build And Run

Run from the repository root; CMake rejects a missing install prefix, but only in the first configuration of a build directory:

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/nrgljubljana/"
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure --timeout 3600 --no-tests=error
```

- Requires CMake >=3.25 and C++20, and for tests Python 3 and Perl. See `docs/docs/getting-started.md` for all prerequisites and configure options; CPM does not supply MPI, BLAS/LAPACK, Boost, GSL, GMP, or HDF5. Default configuration downloads other dependencies; `-DNRGLJUBLJANA_USE_SYSTEM_DEPS=ON` uses preinstalled packages instead.
- Tests use the build-tree library; no installation is needed. Use `build/c++/nrg` and `build/nrginit++/nrginit++`; an installed version earlier in `PATH` can be older.
- Threaded BLAS/LAPACK supplies normal parallelism; application OpenMP defaults OFF. Keep BLAS/LAPACK and `NRGLJUBLJANA_BLAS_ILP64` on the same integer ABI, and do not mix GNU, Intel, and LLVM OpenMP runtimes. See `docs/docs/parallelism.md`.
- `local_conda_build_test.sh` builds committed HEAD, excluding uncommitted edits; it is not a check of the working tree.

## C++ And Toolchain Compatibility

- Use `.github/workflows/build.yml` and `.github/workflows/conda.yml` as the compatibility baseline. Check the compiler, C++ standard library, and dependency versions together. For macOS, also check the SDK and package deployment target.
- In solver code, tools, and tests, use init-captures for structured bindings to support Clang 15. Give each capture a distinct name to avoid `-Wshadow`, e.g. `[&, &bra = I1]` for a reference or `[index = k]` for a copy.
- Reuse `range0`, `range1`, or `boost::irange` for integer ranges and range-v3's `ranges::views::keys` and `ranges::views::values` for map views. Before replacing these with `std::views`, compile the exact use with Ubuntu 22.04 Clang 15 and libstdc++ 12.
- When introducing a language feature, library API, or platform-dependent behavior, use a separate build directory with the flags from the oldest relevant CI job. Build the affected targets, including test executables and consumers of changed headers, then run the focused CTests. For macOS-sensitive changes, check the relevant macOS or Conda job. If a configuration is unavailable locally, record that gap and check its CI result for the changed revision.

## Code Paths

- Runtime flow: `c++/nrg.cc` -> `c++/nrg-lib.cc` -> `NRG_calculation` in `c++/nrg-general.hpp` -> iteration engine in `c++/core.hpp`. The shared library target is `nrgljubljana_c`; most solver implementation is in headers. Shared numerical changes must support both `double` and `std::complex<double>` instantiations.
- `nrginit++/` constructs model seeds and scalar Wilson chains in C++, including models written in its supported Wolfram Language and SNEG subset. `nrginit/` is the legacy Mathematica path. `instantiate --spin1-kondo` writes the native SP2K seed and Wilson chain. The solver reads `param` and `data` from the calculation directory. Parameter handling spans `c++/params.hpp`, `c++/read-input.hpp`, and the initializers.

## Focused Verification

Build the affected targets before CTest. For example, a single unit-test executable and matching CTest entry:

```sh
cmake --build build --target store --parallel 2
ctest --test-dir build -R '^store$' --output-on-failure --no-tests=error
```

- Unit tests under `test/unit/` get target/test names from their `.cpp` basenames. CMake globs them at configure time: reconfigure after adding files. Regression suites such as `test/c++/` register cases through `simple_tests` and `mpi_tests`; merely adding a directory does not register a test. Inputs are copied into the build tree during configuration.
- Tool-focused run: `ctest --test-dir build -R '^(adapt|nrgchain)' --output-on-failure --no-tests=error`. Native initialization tests use `ctest --test-dir build -L '^nrginit-cpp$' --output-on-failure --no-tests=error` after building the relevant targets. More focused groups and sanitizer/static-analysis commands are in `CONTRIBUTING.md`.
- `Build_Tests` defaults ON for a top-level build. Long suites require `-DTEST_LONG=ON` and `SYM_ALL`; Mathematica suites require detected Mathematica and `SYM_ALL`. Check enabled coverage rather than interpreting absent tests as passes.
- Validation against independent solutions is opt-in: `-DTEST_SCIENTIFIC=ON`, Python >=3.10 and NumPy >=1.26,<3 in the selected `Python3_EXECUTABLE`. Run `ctest --test-dir build -L '^scientific$' --output-on-failure --no-tests=error`. See `test/scientific/README.md`; prepared fixtures need no Mathematica, but regeneration does.

## Regression Contracts

- Follow `test/README.md`: solver runners clean physical outputs and `DONE`, run in the build-tree case directory, require a fresh `DONE`, then invoke `compare.pl --strict`. Running directly in source fixtures risks overwriting inputs/references or using stale results.
- Do not add golden `.bin`/`.h5` regression outputs; declare semantic validation in `ref/.physical-outputs`. HDF5 validation requires `h5dump` in `PATH`. New physical-output names require coordinated changes to `test/PhysicalOutput.pm` and cleanup/comparator contract tests.
- Keep the standard comparison tolerances unless a demonstrated numerical requirement justifies a narrow `FILENAME.tol` override. Run comparator contracts without a CMake build via `perl test/scripts/comparators.t test`.

## Generated Sources

- `c++/symmetries.def` defines the symmetry build sets, factories, and traits. Reconfigure after editing it. The recalculation routines in `c++/symmetry/nrg-recalc-*.hpp` are ordinary sources. `c++/table_terms.hpp` applies runtime coefficients to Hamiltonian blocks and global operators.
- The solver computes shell coefficients at run time with `c++/abelian_shell.hpp`, `c++/su2_shell.hpp`, or `c++/symplectic.cc` according to the symmetry. See `docs/docs/symmetry-framework.md` for the conventions. Mathematica tables in `c++/symmetry/coefnew/` are references for the `abelian_shell`, `su2_shell`, and `recalc` unit tests.
- For the matrix tool, edit `tools/matrix/parser.yy` or `matrix.ll`, then run `bash update` with working directory `tools/matrix/` (requires Bison/Flex). CMake compiles the checked-in generated parser/scanner rather than regenerating them.
- Numerical reference data under `test/reference/generated/` is generated with exactly `mpmath==1.3.0`; follow `test/reference/README.md`. `python3 test/reference/generate.py --check` checks committed bytes without rewriting. Normal CTest uses committed data and needs no generator environment.

## Style And Docs

- `.clang-format` uses 150 columns, two-space indentation, no include sorting, and no comment reflow. Its `Standard: Cpp11` setting does not describe the actual C++20 build requirement.
- Current docs belong in `docs/docs/`. Each fact has one home; other pages link to it. Prerequisites, build commands and configure options: `getting-started.md`; test suites, labels and gates: `testing.md`; test harness: `test/README.md`. New pages must be added to `docs/mkdocs.yml`. With `mkdocs` and `pymdown-extensions` installed, validate using `python3 -m mkdocs build --strict -f docs/mkdocs.yml`. `make -C docs upload` deploys via SCP; it is not a validation command.
- All `.md` files must render correctly on GitHub and in VS Code's built-in Markdown preview. Check changed pages in both renderers, including equations, tables, code blocks, images and links to headings.
- Use `$...$` on one line for inline math and `$$...$$` for display math. GitHub parses Markdown before math: prefer `\thinspace`, `\lbrace` and `\rbrace` to `\,`, `\{` and `\}`; avoid list markers at the start of equation lines. Keep math outside italicized captions: GitHub leaves `$...$` literal inside emphasis. In tables, use `\lvert` and `\rvert` in math and escape literal pipes as `\|`; inside code use `<code>` with `&#124;`, because MkDocs prints the backslash.
- Follow `docs/docs/developer-guide.md`. In the same change, update: `parameter-reference.md` for parameters, defaults, parsing or validation of `nrg`; `initializer-parameters.md` for `nrginit++`, `nrginit` and `instantiate`; `nrginit-differences.md` where the initializers differ; `model-catalogue.md` and `native-observables.md` for models and names in `ops`; `operator-conventions.md` for normalization and signs of operators; `data-format.md` for `data` and `data.in`; `output-formats.md` for file names, triggers, layouts, units, precision and binary formats; `hdf5-output.md` for HDF5 paths and shell labels; `troubleshooting.md` for log lines, warnings and error messages of `nrg`; `tools.md` and the tool's `README.md` for tools (all in `docs/docs/` except the last). Generation-locked semantic changes also update the first-run and initializer pages.
- Record feature removals in root-level `REMOVED_FEATURES.md`, newest first, with the removal date (`YYYY-MM-DD`), affected features, and relevant replacement guidance. Keep removal notices there, not in user guides or release summaries; update user guides only to describe current supported behavior.
