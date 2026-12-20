# Tools

Run each command in the directory containing its inputs. For examples
with numbered directories, run the command in their parent. The examples
use different inputs; choose the row for your task.

| Task | Required inputs | Example command | Output |
| --- | --- | --- | --- |
| Discretize a tabulated bath on a fixed mesh | `param` with `adapt=false`, density table `Delta.dat` | `adapt --integral P` then `adapt --integral N` | `FSOL.dat`, `FSOLNEG.dat` |
| Construct a scalar Wilson chain | `param`, density and discretization tables for a tabulated bath, or `band=flat` | `nrgchain param` | `xi.dat`, `zeta.dat`, `theta.dat` |
| Evaluate a [model template](nrginit-workflow.md#reusable-templates) | `param`, model bundle in `template/`, matching bath inputs | `instantiate --template-dir template` | `data` |
| Average and broaden [four spectra](getting-started.md#combining-spectra-from-several-z-runs) | Same unbroadened spectrum in `1/` through `4/`, $T=0.001$ | `broaden spec_FDM_dens_A_d-A_d.bin 4 0.25 0.001` | `spec.dat` |
| Average thermodynamics | `td.dat` made with `cat 1/td 2/td 3/td 4/td > td.dat` | `tdavg -c` | `td-avg.dat` |
| Extract a [real-frequency self-energy](solver-workflow.md#self-energy-extraction) | Symmetric frequency mesh, `customfdm` and four ordered FDM correlators in each of `1/` and `2/` | `nrg-selfenergy --nz 2 --mesh mesh.dat --temperature 0.001 --alpha 0.2` | `sigma.dat` |

`tdavg` automatically subtracts `td-ref.dat` if present. For impurity
thermodynamics, assemble this file from matching bath-only `td` blocks
in the same twist order. For an average without subtraction, run in a
directory without `td-ref.dat`.

The standalone Python companion [`nrg-bcft`](kondo-bcft.md) analyzes
symmetry-resolved spin Kondo spectra and is installed separately from the C++ tools.

## Tool Families

### `autotune`: observable convergence

`autotune expectation n_d --vary keep --keep-max 384 --tol 0.001 --max-runs 6`
reads `param` in the current directory and tests the FDM impurity occupation
at the physical temperature `T`. The verdict requires two consecutive
refinements within the absolute tolerance and applies only to the tested
parameter (`keep`, `keepenergy`, `Lambda`, `Nmax`, or `Nz`). `--vary Lambda` regenerates
the seed and chain at decreasing $\Lambda$, matching the terminal energy
scale and shell parity while respecting `Tmin` or `T*Tmin_ratio` when active.
`--vary Nmax` extends the chain by two Wilson sites; `--vary Nz` compares means
on nested twist grids anchored to the input `z` (`--jobs` limits concurrent runs).

`--vary auto` first measures one refinement in each available direction. It
resolves truncation before expanding twist grids, then tests `Nz`, chain
length, and $\Lambda$ at the refined truncation. Large twist grids advance
by at most `--jobs` samples per turn. From $\Lambda=2$ the default auto
sequence decreases by 0.1 down to 1.2, stopping after two consecutive
passes. `--values Lambda=...` sets an explicit range. Smaller
$\Lambda$ weakens scale separation and can increase truncation error. Auto
therefore rechecks truncation on the finest complete twist grid at fixed
$\Lambda$ and chain lengths. Stability requires two passes on each axis, on
this fixed grid, and under the joint refinements, all within the same budget.

For a superconducting `SPSU2` calculation,
`autotune splitting --from 1:0 --to 2:0 --vary Nmax --tol 0.001 --max-runs 5`
tests the signed physical energy difference between the lowest doublet and
the lowest singlet. A pass also requires agreement with the preceding
complete Wilson site within the same tolerance. Trial inputs, outputs, and the
convergence report are stored under `.autotune/`.

`autotune entropy --temperature-range LOW HIGH` compares the `td` entropy
curve over a closed interval. Add `--bath DIR` to subtract a matched bath-only
run at each twist. The test uses the largest pointwise change, including
interior shell temperatures. `autotune spectral-weight FILE.bin --omega LOW HIGH`
sums signed unbroadened weights inside the closed frequency window; omit
`--omega` for the whole spectrum. Both targets use the same refinement and
budget options as `expectation`.
[Spinless example and driver options](https://github.com/rokzitko/nrgljubljana/tree/master/tools/autotune)

## Input And Chain Preparation

### `adapt`

Supply a two-column table of energy and nonnegative hybridization density
on both sides of the Fermi level (`dos=Delta.dat`). Run both branches,
`P` for positive and `N` for negative energies. `--integral` computes
representative energies by integration. For an adaptive mesh set `adapt=true`
and use `adapt P` and `adapt N` with the default ODE method. This also
produces `GSOL.dat` and `GSOLNEG.dat`.

### `nrgchain`

For a tabulated bath, run `nrgchain param` beside the `adapt` tables,
using the same density, interpolation and mesh settings. For an analytic
flat band, `band=flat` needs only `param`. The outputs give hopping (`xi`),
onsite energy (`zeta`) and hybridization weight (`theta`). See
[manual scalar chains](nrginit-workflow.md#manual-scalar-chains) to use
these tables with `nrginit++`.

## Spectral Postprocessing

### Tools In This Family

- `broaden`
- `bw`
- `hilb`
- `kk`
- [`nrg-selfenergy`](solver-workflow.md#self-energy-extraction): FG and IFG from FDM data
- `resample`
- `specmoments`

### Shared Role

These tools operate on tabulated spectral or response data after the main `nrg` run. They are used to:

- broaden discrete spectral output into smoother curves
- perform Kramers-Kronig or Hilbert-transform-style conversions
- resample onto a new grid
- compute moments or summaries of spectral weight

### Spectral Conventions

- On a real-frequency mesh, `nrg-selfenergy` defaults to full IFG on the
  averaged, broadened correlators (`ifg`, `continuous-averaged`). It also accepts
  complex-frequency probes or a request for discrete poles. See the
  [recommendations by observable](siam-self-energy.md#recommendations-by-observable)
  for when to reverse this order and the [table formats](output-formats.md#self-energy-tables)
  for input and output conventions.
- For [native `.bin` files](output-formats.md#unbroadened-bin), `broaden`
  uses fixed-width broadening and expects two doubles per record by default. For files written with
  `reim=true`, select the real or imaginary weight with `-2` or `-3`,
  respectively. Either flag makes the reader expect three doubles per record.
- For [HDF5 spectra](output-formats.md#unbroadened-hdf5-spectra), `broaden`
  selects adaptive broadening from the file flag. Use `--fixed-width`
  to broaden the ordinary bins from the same runs.
- `binavg` averages ordinary weights from either format and writes native
  binary pairs. Check the record width before use.
- `broaden` uses the solver's output-frequency crossover by default. Use
  `broaden -n` with `omega0_ratio=1` to match the area-preserving
  peak-frequency kernel of `nrg-selfenergy` at $\omega_0=T$.
- `kk` returns
  $K[S] (\omega)=\pi^{-1}\mathrm{PV}\int S(\epsilon)/(\epsilon-\omega)\thinspace d\epsilon$
  on the input grid. To recover
  $\mathrm{Re}\thinspace G^R$ from a real NRG density $\rho=-\mathrm{Im}\thinspace G^R/\pi$,
  use $S=-\pi\rho$ as the second input column. Equivalently, multiply
  the output of `kk` on $\rho$ by $-\pi$. In either case supply two columns
  on a symmetric frequency grid.
- `hilb -G -d DOSFILE` evaluates
  $H_n(z)=\int \epsilon^n\rho(\epsilon)/(z-\epsilon)\thinspace d\epsilon$ and returns
  both components. The default `n=0` is the Green function transform. Use
  $\mathrm{Im}\thinspace z>0$ for a retarded Green function. In the DMFT
  self-energy file mode without `-G`, **both** components written to the
  output files are divided by $-\pi$. Include `-G` to obtain the Green
  function components in that mode.

### Shared Structural Traits

- heavy use of tabulated text-file parsing
- strong reliance on `tools/common/tabulated.hpp`
- a lot of command-line option parsing and validation
- frequent interaction with GSL-based interpolation or integration routines
- `hilb` defaults to adaptive QAG for both its built-in semicircular density
  and tabulated densities; tabulated QAG evaluates the selected interpolant as
  zero outside its support over the enclosing symmetric integration interval
- long-only `hilb --algorithm analytic` requires `-d`, uses the existing
  interval-polynomial transform, and silently ignores QAG numerical controls;
  `kk` also offers QAG and analytic algorithms
- `broaden`, `hilb`, and `kk` can evaluate independent output points in parallel
  with an explicit worker count or `OMP_NUM_THREADS` while preserving output
  order; Hilb and KK assign a separate GSL workspace to each QAG worker
- successful `broaden`, regular-file Hilb, and file-mode `kk` output report wall
  time after writing; verbose mode adds CPU use, effective parallelism,
  throughput, actual workers, and algorithm or kernel details, while numerical
  standard output remains free of timing reports

### Notable Distinctions

- `broaden` and `bw` are both broadening-oriented, but they represent different broadening strategies and input assumptions
- `hilb` and `kk` are transform tools rather than smoothing tools
- `resample` is focused on interpolation and grid conversion
- `specmoments` is summary-oriented rather than transformation-oriented

If you are changing common spectral-file parsing or interpolation behavior, this is the family most likely to be affected broadly.

## Matrix And Linear-Algebra Utilities

### Tools In This Family

- `diag`
- `matrix`
- `unitary`

### Shared Role

These tools operate closer to matrix-level structure than to full NRG workflows. They are useful for:

- inspecting matrices
- diagonalizing text-based matrix input
- composing or transforming matrices
- debugging or validating intermediate algebraic steps

### `diag`

`diag` is the simplest representative: it consumes matrix input and exposes basic diagonalization-related functionality.

### `unitary`

`unitary` applies chained unitary-style transformations to matrix inputs. It is used both as a real utility and as a testable linear-algebra helper.

### `matrix`

`matrix` is structurally different from the other tools because it includes generated parser sources. That makes it the most parser-like tool in the tree and the one most sensitive to lexer/parser regeneration or parser-adjacent code changes.

## Averaging And Integration Utilities

### Tools In This Family

- `binavg`
- `intavg`
- `integ`
- `mats`
- `tdavg`

### Shared Role

These tools work on already-produced numerical data and compute derived tables or aggregates:

- averages over bins or multiple runs
- integration over tabulated values
- Matsubara-oriented summaries
- temperature-dependent averaging helpers

### `integ`

`integ` accepts strict two-column data from standard input, one file, or
multiple files that are merged and sorted as one logical table. It constructs
one selected GSL interpolant and computes only the requested total, bounded,
sign-restricted, absolute, negative-absolute, first-moment, or Fermi-weighted
quantity.

The interpolant is represented as a polynomial of degree at most three on each
input interval. All modes except positive-temperature Fermi integration use
analytic polynomial antiderivatives; absolute modes first locate interval
roots. Positive-temperature Fermi integration alone uses stable, interval-wise
adaptive QAG with temperature-scaled breakpoints around zero, while `T=0` is
exactly the negative-domain integral.

The installed `integrate`, `integrateab`, `integratepos`, `integrateneg`,
`integrateabs`, `integratenegabs`, and `integrateeps` commands are
linear-interpolation front ends to `integ`. `integrateab` defaults to
`[-1,1]`.

### `tdavg`

`tdavg [-c] [-j] [-e] [input] [reference]` averages thermodynamics over the twist
parameter $z$. The input (default `td.dat`) holds one `td` block per $z$, for
example `cat z*/td > td.dat`. A new block starts at a `#` line that follows
data. The reference (default `td-ref.dat`, if present) holds the
conduction-band calculation with the same $z$ values in the same block order
and is subtracted block by block, which gives the impurity contribution. All
blocks are interpolated linearly in $T$ on the union of their temperatures
(values closer than a relative $10^{-6}$ are merged) and are held constant
beyond their ends.

The output is `td-avg.dat`, or `<input>.avg.dat`. `-c` copies the column
header of the input. `-j` also writes the provenance record `td-avg.json` (or
`<input>.avg.json`) described in
[the output formats](output-formats.md#averaged-thermodynamics-td-avgdat-and-td-avgjson).
The RG flow viewer reads both files, and it can also do the same averaging
itself from the individual `td` files.

`-e` also writes the spread over the blocks, with the reference subtracted,
in the same layout: `td-avg-std.dat` holds the standard deviation over $z$
(normalization $N_z-1$). This is the amplitude of the discretization
oscillations, i.e. the error for a single value of $z$. `td-avg-split.dat` holds
$|\bar f_{\rm odd}-\bar f_{\rm even}|/2$, half the difference between the
averages over the odd blocks ($z=1/N_z,3/N_z,\dots$) and the even blocks. It
estimates the error of the $N_z$-point average and is usually larger by a
factor of 2 to 5. `-e` needs an even number of blocks in the order
$z=1/N_z,2/N_z,\dots,1$. See
[`diagnostics/z_spread`](https://github.com/rokzitko/nrgljubljana/tree/master/diagnostics/z_spread).

### Common Characteristics

- line-oriented parsing of simple text or binary data
- small command-line interfaces
- straightforward failure modes that are heavily covered by regression tests

These are often the easiest tools to read when you want to understand the project's utility conventions because their data flow is linear and self-contained.

## File And Format Utilities

### `h5write`

Purpose:

- write scalar or matrix content into an HDF5 file at a named dataset path

Why it matters architecturally:

- it is the clearest standalone bridge between external text input and the repository's HDF5 helpers
- it reuses the same HDF5 support used by the main runtime

### `matrix`

Although grouped above as a matrix utility, `matrix` also belongs here conceptually because it acts as a parser-driven format conversion and inspection tool.

## Design Pattern

Most C++ tools have an entry point in `tools/<name>/<name>.cc`, an
implementation in the same file or the corresponding header, and
regression cases in `test/tools/<name>/`. For example, `adapt.cc` sets
the branch and parameter filename before calling `NRG::Adapt::Adapt`.
`broaden.cc` delegates to `NRG::Broaden::Broaden`. The `matrix` tool
also uses generated scanner and parser sources.

## Build Integration

`tools/CMakeLists.txt` defines `add_tool` for the standalone C++ programs,
including their warning settings, include paths, dependencies and installation.
`tools/solver_workflow/CMakeLists.txt` defines `nrg-selfenergy` and links
it to the workflow library.

## Shared Tool Infrastructure

`tools/common/` provides parameter block and key parsing (`parser.hpp`),
file opening and data-line handling (`io.hpp`), and two-column table
readers and branch selection (`tabulated.hpp`). Several tools also use
the solver's `misc.hpp`, `basicio.hpp`, `io.hpp`, `h5.hpp` and `traits.hpp`
from `c++/`.

## Relationship To The Main Runtime

The tools are not wrappers around `nrg`. Most are independent executables.

Still, they are tightly coupled to the rest of the project in three ways:

1. they share the same low-level helper code and numerical libraries
2. they operate on files generated by the main workflow
3. they are validated through repository-local regression tests that encode expected behavior and error messages

This means tool behavior is part of the project's compatibility surface.

## Testing

Tool tests live in `test/tools/`.

The usual pattern is:

1. copy minimal inputs into a test working directory
2. run the tool via a small `run` script
3. check produced output or expected failure text

That test style is especially useful for catching:

- argument parsing regressions
- error-message changes
- file-format handling mistakes
- differences in external-library behavior

## Suggested Reading Order For Tool Work

If you are about to change tool code, a good reading order is:

1. `tools/CMakeLists.txt`
2. the specific tool's `main()` file
3. the tool implementation header/source
4. the shared helpers in `tools/common/`
5. the corresponding tests under `test/tools/`

If the tool touches HDF5, matrix parsing, or numerical helpers, also inspect the reused code under `c++/`.

## Extending The Tool Layer

When adding a new tool, keep it aligned with the existing pattern:

- one directory per tool under `tools/`
- thin `main()`
- reusable parsing and I/O helpers where possible
- regression coverage under `test/tools/`
- minimal dependency footprint beyond what the repository already builds against

This keeps the tool layer coherent and prevents it from drifting into a collection of unrelated one-off programs.
