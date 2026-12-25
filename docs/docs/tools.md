# Tools

Run each command in the directory containing its inputs. For examples
with numbered directories, run the command in their parent. The examples
use different inputs; choose the row for your task.

| Task | Required inputs | Example command | Output |
| --- | --- | --- | --- |
| Discretize a tabulated bath on a fixed mesh | `param` with `adapt=false`, table of $\Gamma(\omega)$ in `Delta.dat` | `adapt --integral P` then `adapt --integral N` | `FSOL.dat`, `FSOLNEG.dat` |
| Construct a scalar Wilson chain | `param`, $\Gamma(\omega)$ and discretization tables for a tabulated bath, or `band=flat` | `nrgchain param` | `xi.dat`, `zeta.dat`, `theta.dat` |
| Evaluate a [model template](nrginit-workflow.md#reusable-templates) | `param`, model bundle in `template/`, matching bath inputs | `instantiate --template-dir template` | `data` |
| Average and broaden [four spectra](getting-started.md#combining-spectra-from-several-z-runs) | Same unbroadened spectrum in `1/` through `4/`, $T=0.001$, $\omega_0=T$ | `broaden spec_FDM_dens_A_d-A_d.bin 4 0.25 0.001 1` | `spec.dat` |
| Average thermodynamics | `td.dat` made with `cat 1/td 2/td 3/td 4/td > td.dat` | `tdavg -c` | `td-avg.dat` |
| Extract a [real-frequency self-energy](solver-workflow.md#self-energy-extraction) | Symmetric frequency mesh, `customfdm` and four ordered FDM correlators in each of `1/` and `2/` | `nrg-selfenergy --nz 2 --mesh mesh.dat --temperature 0.001 --alpha 0.2` | `sigma.dat` |

`tdavg` automatically subtracts `td-ref.dat` if present. For impurity
thermodynamics, assemble this file from matching bath-only `td` blocks
in the same twist order. For an average without subtraction, run in a
directory without `td-ref.dat`.

## List of programs

| Program | Purpose | Details |
| --- | --- | --- |
| `adapt` | Representative energies of a tabulated bath | [below](#adapt), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/adapt/README.md) |
| `nrgchain` | Scalar Wilson chain | [below](#nrgchain), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/nrgchain/README.md) |
| `mixchain` | Wilson chain of a matrix-valued hybridization | [Matrix Wilson chains](matrix-wilson-chains.md), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/mixchain/README.md) |
| `nrginit++` | Model initialization | [Model initialization](nrginit-workflow.md) |
| `instantiate` | Evaluation of templates, symplectic seeds | [Templates](nrginit-workflow.md#reusable-templates), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/instantiate/README.md) |
| `matrix` | Numerical values of the expressions in a template | [below](#matrix) |
| `autotune` | Convergence of an observable with the NRG parameters | [below](#autotune-observable-convergence), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/autotune/README.md) |
| `broaden` | $z$-averaging and broadening of spectra | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/broaden/README.md), [choice of `omega0`](parameter-reference.md#choosing-omega0) |
| `bw` | Broadening with a self-consistent frequency-dependent width | [below](#bw), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/bw/README.md) |
| `binavg` | $z$-averaging of unbroadened spectra | [below](#binavg) |
| `specmoments` | Moments of unbroadened spectra | [below](#specmoments) |
| `mats` | Matsubara Green function from unbroadened spectra | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/mats/README.md) |
| `kk` | Kramers–Kronig transformation | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/kk/README.md) |
| `hilb` | Hilbert transformation, lattice Green function of DMFT | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/hilb/README.md) |
| `nrg-selfenergy` | Self-energy from FDM correlators | [Self-energy extraction](solver-workflow.md#self-energy-extraction) |
| `resample` | Interpolation on a new grid | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/resample/README.md) |
| `integ`, `integrate`, … | Integrals of tabulated functions | [below](#integ), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/integ/README.md) |
| `intavg` | Average of text tables over runs | [below](#intavg) |
| `tdavg` | Average of the thermodynamic functions over $z$ | [below](#tdavg) |
| `diag`, `unitary` | Diagonalization and transformation of small matrices | [below](#diag-and-unitary) |
| `h5write` | Write a scalar or a matrix to an HDF5 file | [below](#h5write) |
| `nrgflow` | RG flow viewer | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/flowviewer/README.md) |
| `nrg-hook-build` | Build a compiled solver hook | [Hooks](https://github.com/rokzitko/nrgljubljana/blob/master/hooks/README.md) |
| `nrg-bcft` | Boundary conformal field theory of the Kondo model; Python package, [installed separately](kondo-bcft.md#installation-and-example) | [Conformal spectra](kondo-bcft.md) |

All C++ programs accept `-h`, `-v`, `-vv` and `-V`. The [options common to several
tools](https://github.com/rokzitko/nrgljubljana/blob/master/tools/README.md) (interpolation, quadrature tolerances, number of threads) are listed
together with their defaults.

## `autotune`: observable convergence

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

## Input and chain preparation

### `adapt`

Supply a two-column table of the energy $\omega$ and the hybridization function
$\Gamma(\omega)\ge0$ on both sides of the Fermi level (`dos=Delta.dat`), in the
energy units of the calculation. For a flat band with constant $\Gamma$ no table is
needed: `adapt --flat 0.02 P`. Run both branches,
`P` for positive and `N` for negative energies. `--integral` computes
representative energies by integration. For an adaptive mesh set `adapt=true`
and use `adapt P` and `adapt N` with the default ODE method. This also
produces `GSOL.dat` and `GSOLNEG.dat`. The [adapt guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/adapt/README.md#input)
lists the parameters and defines the file formats.

### `nrgchain`

For a tabulated bath, run `nrgchain param` beside the `adapt` tables,
using the same $\Gamma(\omega)$, interpolation and mesh settings. For an analytic
flat band, `band=flat` needs only `param`. The outputs give hopping (`xi`),
onsite energy (`zeta`) and hybridization weight (`theta`). `xi` and `zeta` are in
the energy units of the calculation: they already contain `bandrescale`, and
the initializers do not multiply them by it again. `theta` is
$\int\Gamma(\omega)\thinspace d\omega$ for a tabulated bath and 1 for `band=flat`. See
[manual scalar chains](nrginit-workflow.md#manual-scalar-chains) to use
these tables with `nrginit++`.

### `matrix`

`matrix param FILE` evaluates numerically the matrices of expressions in `FILE`,
such as `{{U, Sqrt[2]*gammaPolCh[1]}, {coefzeta[1,0], coefxi[1,0]}}`, with the parameters of the block
`[param]` of the first file and the Wilson-chain coefficients `xi.dat`,
`zeta.dat`, `theta.dat` (and `scdelta.dat`, `sckappa.dat`, `V11.dat`, … if they
exist) of the working directory. It prints one row per line. The accessors are
`coefxi[ch,n]`, `coefzeta[ch,n]`, `coefdelta[ch,n]`, `coefkappa[ch,n]`,
`coefV[i,j]` and `gammaPolCh[ch]`, which is $\sqrt{\theta/\pi}$. `-c K` reads the tables `xi1.dat`, …,
`xiK.dat` of $K$ channels. The
[templates](nrginit-workflow.md#reusable-templates) use the same expressions, and
`instantiate` evaluates them without this program.

## Unbroadened spectra

The programs in this section read the files `1/NAME`, …, `Nz/NAME` that `nrg`
writes with `savebins=true` and average over the $N_z$ runs. With `-o` and
`Nz=1` they read `NAME` in the working directory. `.bin` and `.h5` files are
accepted.

> **Warning.** `bw` and `specmoments` read records of two numbers (energy and weight). They
> do not detect files written with `reim=true`, which have three numbers per
> record, and print wrong values for them. For such files `broaden`, `binavg` and `mats` need the option `-2`
> (real part) or `-3` (imaginary part). HDF5 files describe their layout;
> `bw` and `specmoments` use the real part.

### `broaden`

```sh
broaden spec_FDM_dens_A_d-A_d.bin 4 0.25 0.001 1
```

averages four runs, broadens the result with $\alpha=0.25$ at the temperature $T=0.001$ and writes
`spec.dat` (columns $\omega$, $A$). The last argument is $\omega_0/T$. Without it the program uses
$\omega_0=10^{-9}T$, which is suitable only if a second convolution (`-x` or `-f`) follows; see
[choosing `omega0`](parameter-reference.md#choosing-omega0).

### `bw`

```sh
bw spec_FDM_dens_A_d-A_d.bin 0.3 4
```

broadens the average of four runs with the asymptotic width $b_0=0.3$ and a width
$b(\omega)$ that decreases where the spectrum changes rapidly. The result of the
last of the ten iterations is `a10.dat` (columns $\omega$, $A$).

### `binavg`

```sh
binavg spec_FDM_dens_A_d-A_d.bin 4
```

writes the averaged unbroadened spectrum under the same name in the working
directory. Weights at equal energies are added and divided by $N_z$. With `-o`
the output is `spec.bin` or `spec.h5`.

### `specmoments`

```sh
specmoments spec_FDM_dens_A_d-A_d.bin 4
```

prints the moments $M_n=\sum_j w_j\omega_j^n$, $n=0,\dots,4$, in one line. They are not divided by
$M_0$. For the impurity level of the Anderson model $M_0=1$ and, at particle–hole
symmetry, $M_2=V^2+U^2/4$ with $V^2=2D\Gamma/\pi$. With `-c` the numbers are
$M_0$, $M_1$ and the central moments $n=2,3,4$ divided by $M_0$. `-p` and `-n` restrict the sums to
positive or negative energies, `-l X` and `-h X` to
$\lvert\omega\rvert\ge X$ and $\lvert\omega\rvert\le X$.

### Spectral conventions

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

## Tables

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

### `intavg`

`intavg NAME NZ` averages the two-column text tables `1/NAME`, …, `NZ/NAME`.
The tables are interpolated linearly on the union of their abscissas; the
result is `NAME` in the working directory. Use `tdavg` for `td`, which has more
columns, and `broaden` or `binavg` for unbroadened spectra.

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

## Matrices and files

### `diag` and `unitary`

`diag -o val.dat -O vec.dat m.txt` diagonalizes the real symmetric matrix in the
text file `m.txt` and writes the eigenvalues in ascending order and the
eigenvectors, one per row. Without `-o` and `-O` it writes nothing. `-B` writes the
eigenvectors in binary form: two 32-bit integers with the dimensions, then the
elements in double precision by rows.

`unitary -o out.txt A.txt B.txt C.txt` writes the product $ABC$. `-t` and `-l`
transpose $A$ and $C$, so `unitary -l -o out.txt vec.dat m.txt vec.dat` transforms
`m.txt` to its eigenbasis. `-B` reads $A$ and $C$ in the binary format of
`diag -B`.

### `h5write`

`h5write file.h5 group/name m.txt` adds the matrix in the text file `m.txt` to an HDF5
file as a dataset of double precision numbers. `h5write -s file.h5 group/x 1.5` writes a scalar as an
array with one element. `-t` first deletes the content of the file.

## Helper scripts

The directory [`scripts/`](https://github.com/rokzitko/nrgljubljana/tree/master/scripts)
contains about 120 short Perl and shell scripts for text tables. Except for
`integrate`, `integrateab` and similar front ends to `integ`, `nrgflow` and
`nrg-hook-build`, they are not installed: add the directory to `PATH`. The first lines of each script
describe its use.

| Task | Scripts |
| --- | --- |
| Collect results from many runs | `gather`, `gatherfiles`, `gathertd`, `gatherlastlines`, `custparam` |
| Read or change `param` | `getparam`, `setparam`, `looper` (parameter sweeps) |
| Average tables | `average.pl`, `averagefiles`, `averagefiles_mc` (with error estimates), `mean` |
| Columns and blocks | `extractcolumn`, `extractcolumns`, `joincolumns`, `block`, `lastblock` |
| Arithmetic with tables | `scalex`, `scaley`, `shiftx`, `subtracty`, `multy`, `sumy`, `mapxy` |
| Symmetrization, cuts | `symmetrize`, `positivepart`, `negativepart`, `cutoutlow`, `cutouthigh` |
| Kondo temperature | `tk U Gamma`: $T_K=0.182\thinspace U\sqrt{\rho J}\thinspace e^{-1/\rho J}$, $\rho J=8\Gamma/\pi U$, for the symmetric Anderson model; [other definitions](#definitions-of-the-kondo-temperature) differ by constant factors |

### Definitions of the Kondo temperature

$T_K$ is a crossover scale without a unique definition. Before comparing values of $T/T_K$ from two
sources, convert them to the same definition. For the symmetric Anderson model with $U\gg\Gamma$ the definitions
used in this documentation differ only by constant factors. Example: $U=0.01D$, $\Gamma=0.0008D$.

| Definition | Used in | Example |
| --- | --- | --- |
| $T_K^\chi=1/[4\chi_{\rm imp}(T\to0)]$ with $\chi_{\rm imp}$ in units of $(g\mu_B)^2/k_B$ | [self-energy](siam-self-energy.md), [Fermi liquid](siam-fermi-liquid.md), [adaptive broadening](adaptive-broadening.md) | $1.67\times10^{-5}D$ |
| $\sqrt{\Gamma U/2}\thinspace\exp(-\pi U/8\Gamma+\pi\Gamma/2U)$ | comparison with [Nghiem and Costi (2017)](tdnrg-spectral-literature.md) | $1.67\times10^{-5}D$ |
| $\sqrt{\Gamma U/2}\thinspace\exp[\pi\epsilon_d(\epsilon_d+U)/2\Gamma U]$ | other calculations with TDNRG, [discarded weight](https://github.com/rokzitko/nrgljubljana/blob/master/diagnostics/discarded_weight/README.md) | $1.48\times10^{-5}D$ |
| Wilson: $\chi_{\rm imp}(0)=w/4T_K$, $w=0.4128$ | [flow viewer](https://github.com/rokzitko/nrgljubljana/blob/master/tools/flowviewer/README.md) | $6.90\times10^{-6}D$ |
| $0.182\thinspace U\sqrt{\rho J}\thinspace e^{-1/\rho J}$, $\rho J=8\Gamma/\pi U$ | script `tk` | $6.06\times10^{-6}D$ |

The first two agree for $U\gg\Gamma$. Wilson's value is smaller by the factor $w$. The script contains the
prefactor of Wilson's definition but not the correction $\pi\Gamma/2U$ in the exponent.

## For developers

`tools/CMakeLists.txt` defines `add_tool` for the standalone C++ programs,
including their warning settings, include paths, dependencies and installation.
`tools/solver_workflow/CMakeLists.txt` defines `nrg-selfenergy` and links
it to the workflow library. The entry point of a tool is `tools/<name>/<name>.cc`; the
implementation is in the same file or in the corresponding header.
`tools/common/` provides parameter parsing (`parser.hpp`), file opening and
data-line handling (`io.hpp`), and two-column table readers (`tabulated.hpp`).
Several tools also use `misc.hpp`, `basicio.hpp`, `io.hpp`, `h5.hpp` and
`traits.hpp` from `c++/`, so changes to these headers affect the tools too.

The scanner and the parser of `matrix` are generated: edit
`tools/matrix/parser.yy` or `matrix.ll` and run `bash update` in that directory.

Tests are in `test/tools/<name>/<case>/`. Each case has the inputs, a script `run`
and reference results in `ref/`. A new tool needs an entry in
`tools/CMakeLists.txt`, regression cases, a `README.md` and a row in the list of
programs on this page. Every program must exit successfully on `--help` and
`--version`; the tests `tool_help_*` and `tool_version_*` check this.
