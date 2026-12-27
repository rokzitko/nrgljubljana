# Tools

Run each command in the directory containing its inputs. If the inputs are in numbered
directories, one for each twist $z$, run it in their parent directory.

| Task | Required inputs | Example command | Output |
| --- | --- | --- | --- |
| Discretize a tabulated bath on a fixed mesh | `param` with `adapt=false`, table of $\Gamma(\omega)$ in `Delta.dat` | `adapt P` then `adapt N` | `FSOL.dat`, `FSOLNEG.dat` |
| Construct a scalar Wilson chain | `param`, $\Gamma(\omega)$ and discretization tables for a tabulated bath, or `band=flat` | `nrgchain param` | `xi.dat`, `zeta.dat`, `theta.dat` |
| Evaluate a [model template](nrginit-workflow.md#reusable-templates) | `param`, template files in `template/`, and the tables of a tabulated bath | `instantiate --template-dir template` | `data` |
| Average and broaden [four spectra](getting-started.md#combining-spectra-from-several-z-runs) | Same unbroadened spectrum in `1/` through `4/`, $T=0.001$, $\omega_0=T$ | `broaden spec_FDM_dens_A_d-A_d.bin 4 0.25 0.001` | `spec.dat` |
| Average thermodynamics, subtract the reference `td-ref.dat` if present | `td.dat` made with `cat 1/td 2/td 3/td 4/td > td.dat` ([more runs](#tdavg)) | `tdavg -c` | `td-avg.dat` |
| Extract a [real-frequency self-energy](solver-workflow.md#self-energy-extraction) | Symmetric frequency mesh, `customfdm` and four ordered FDM correlators in each of `1/` and `2/` | `nrg-selfenergy --nz 2 --mesh mesh.dat --temperature 0.001 --alpha 0.2` | `sigma.dat` |

## List of programs

| Program | Purpose | Details |
| --- | --- | --- |
| `adapt` | Representative energies of a tabulated bath | [below](#adapt), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/adapt/README.md) |
| `nrgchain` | Scalar Wilson chain | [below](#nrgchain), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/nrgchain/README.md) |
| `mixchain` | Wilson chain of a matrix hybridization function | [Matrix Wilson chains](matrix-wilson-chains.md), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/mixchain/README.md) |
| `nrginit++` | Model initialization | [Model initialization](nrginit-workflow.md) |
| `instantiate` | Evaluation of templates, symplectic seeds | [Templates](nrginit-workflow.md#reusable-templates), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/instantiate/README.md) |
| `matrix` | Numerical values of the expressions in a template | [below](#matrix) |
| `autotune` | Convergence of an observable with the NRG parameters | [below](#autotune-observable-convergence), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/autotune/README.md) |
| `paramupdate` | Update of `param` files of earlier versions | [below](#paramupdate-old-param-files), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/paramupdate/README.md) |
| `broaden` | $z$ averaging and broadening of spectra | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/broaden/README.md), [choice of `omega0`](parameter-reference.md#choosing-omega0) |
| `bw` | Broadening with a self-consistent frequency-dependent width | [below](#bw), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/bw/README.md) |
| `binavg` | $z$ averaging of unbroadened spectra | [below](#binavg) |
| `specmoments` | Moments of unbroadened spectra | [below](#specmoments) |
| `mats` | Matsubara Green function from unbroadened spectra | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/mats/README.md) |
| `kk` | Kramers–Kronig transformation | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/kk/README.md) |
| `hilb` | Hilbert transformation, lattice Green function of DMFT | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/hilb/README.md) |
| `nrg-selfenergy` | Self-energy from FDM correlators | [Self-energy extraction](solver-workflow.md#self-energy-extraction) |
| `resample` | Interpolation of a table on a new grid | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/resample/README.md) |
| `integ`, `integrate`, … | Integrals of tabulated functions | [below](#integ), [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/integ/README.md) |
| `intavg` | Average of text tables over runs | [below](#intavg) |
| `tdavg` | Average of the thermodynamic functions over $z$ | [below](#tdavg) |
| `diag`, `unitary` | Diagonalization and transformation of small matrices | [below](#diag-and-unitary) |
| `h5write` | Write a scalar or a matrix to an HDF5 file | [below](#h5write) |
| `nrgflow` | RG flow viewer | [guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/flowviewer/README.md) |
| `nrg-hook-build` | Build a compiled solver hook | [Hooks](https://github.com/rokzitko/nrgljubljana/blob/master/hooks/README.md) |
| `nrg-bcft` | Boundary conformal field theory of the Kondo model; Python package, [installed separately](kondo-bcft.md#installation-and-example) | [Conformal spectra](kondo-bcft.md) |

All C++ programs accept `-h`, `-v`, `-vv` and `-V`; in `broaden` and `specmoments` `-h` prints the help only if it is the sole argument. The [options common to several
tools](https://github.com/rokzitko/nrgljubljana/blob/master/tools/README.md) (interpolation, quadrature tolerances, number of threads) are listed
together with their defaults.

**Output files.** Existing files are replaced without a message. Most programs have a fixed output name, so rename the result before treating the next spectrum:

| Program | Output |
| --- | --- |
| `broaden` | `spec.dat`; no option for another name |
| `mats` | `spec.dat` too, or the file given with `-O` |
| `bw` | `a10.dat` |
| `tdavg` | `td-avg.dat`, or `<input>.avg.dat` |
| `intavg`, `binavg` | the name of the input, in the working directory |
| `nrg-selfenergy` | `sigma.dat`, or the file given with `--out` |

**Exit status.** All programs return 0 after a successful calculation, otherwise another value. Some end with status 134 (`Abort trap`, `terminating due to uncaught
exception`) after an unknown option or a wrong input file; this is an error of usage.

**Numbers on the command line** are not checked in `broaden`, `bw`, `mats`, `specmoments` and `h5write`: text is read as 0 and trailing characters are ignored. `-l abc` is `-l 0`. The order of the
arguments differs: `broaden NAME Nz alpha T [ratio]`, `bw NAME b0 Nz`, `mats NAME Nz T number`, `specmoments NAME Nz`.

## `autotune`: observable convergence

```sh
autotune expectation n_d --vary keep --keep-max 384 --tol 0.001 --max-runs 6
```

repeats the calculation of `param` in the current directory with increasing `keep` until the FDM impurity occupation at the
temperature `T` changes by at most 0.001 (absolute) in two consecutive refinements, with at most six runs. `--vary` can also select `keepenergy`, `Lambda`, `Nmax` or
`Nz`, or all of them in turn (`auto`). The result applies only to the tested parameters.

Instead of an expectation value you can test the energy difference of two multiplets (`splitting`), the entropy on a temperature
interval (`entropy`) or the spectral weight in a frequency window (`spectral-weight`). The runs and the report are stored in `.autotune/`. The
[autotune guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/autotune/README.md) has examples and describes how the parameters are changed.

## `paramupdate`: old `param` files

```bash
paramupdate -n
paramupdate
```

The first command shows how `param` has to be changed for the present version, the second one changes it and keeps the original as `param.orig`. `U`, `Gamma`, `delta` and `t`
move to `[extra]`, and settings that no longer exist are removed. The program then lists the missing required settings (`ERROR`), with
the default values of earlier versions, and changed defaults that affect the results (`warning`). `--reproduce` writes the earlier defaults
to the file, to repeat an old calculation. The
[paramupdate guide](https://github.com/rokzitko/nrgljubljana/blob/master/tools/paramupdate/README.md) describes the changes, the messages and the limits.

## Input and chain preparation

### `adapt`

```sh
adapt P
adapt N
```

calculates the representative energies for positive and for negative $\omega$. The input `Delta.dat` (parameter `dos`) has two columns, the energy $\omega$ and the hybridization function
$\Gamma(\omega)\ge0$ on both sides of the Fermi level, in the
energy units of the calculation. For a flat band with constant $\Gamma$ no table is
needed: `adapt --flat 0.02 P`. `adapt=true` selects an adaptive mesh and also
writes `GSOL.dat` and `GSOLNEG.dat`.

The default is the integral method. Tables calculated with the differential equation (`f_method=ode`, the default of older
versions) [can be inaccurate at large $x$](https://github.com/rokzitko/nrgljubljana/blob/master/tools/adapt/README.md#which-method-to-use).

### `nrgchain`

```sh
nrgchain
```

calculates the hopping coefficients $\xi_n$ (`xi.dat`), the onsite energies $\zeta_n$ (`zeta.dat`) and the hybridization weight (`theta.dat`). For a tabulated bath run it
beside the tables of `adapt`, with the same $\Gamma(\omega)$ and the same `param`. For an analytic
flat band, `band=flat`, only `param` is needed. `band` has no default value: set `band=asymode` for a tabulated bath. The coefficients are in
the energy units of the calculation and already contain `bandrescale`. To use
them with `nrginit++`, see [manual scalar chains](nrginit-workflow.md#manual-scalar-chains).

### `matrix`

`matrix param FILE` evaluates numerically the matrices of expressions in `FILE`,
such as `{{U, Sqrt[2]*gammaPolCh[1]}, {coefzeta[1,0], coefxi[1,0]}}`, with the parameters of the block
`[param]` of the first file and the Wilson-chain coefficients `xi.dat`,
`zeta.dat`, `theta.dat` (and `scdelta.dat`, `sckappa.dat`, `V11.dat`, … if they
exist) of the working directory. It prints one row per line. The coefficients are
written as `coefxi[ch,n]`, `coefzeta[ch,n]`, `coefdelta[ch,n]`, `coefkappa[ch,n]`,
`coefV[i,j]` and `gammaPolCh[ch]`, which is $\sqrt{\theta/\pi}$. `-c K` reads the tables `xi1.dat`, …,
`xiK.dat` of $K$ channels.

The program is a small calculator: `+ - * /`, parentheses, and the functions `Sqrt`, `sqrt`, `exp` and `log`. There are no powers, no constants `Pi` and `I` and no complex
numbers.

An error stops the program with a nonzero exit status and a message with the file and the line, e.g. `matrix: template:3: Gama is not defined`. Errors are undefined names, syntax errors, division by zero, unknown functions, missing tables, and
coefficients outside the tables.

`xi.dat` and `zeta.dat` must exist also if they are not used. In `param`, values that begin with a letter are skipped, so such a parameter is not defined; `c=2*U` is evaluated, and comments after a value are not
allowed. `instantiate` evaluates [templates](nrginit-workflow.md#reusable-templates) without this program and
with [other rules](https://github.com/rokzitko/nrgljubljana/blob/master/tools/instantiate/README.md#expressions-in-recipes).

## Unbroadened spectra

The programs in this section read the files `1/NAME`, …, `Nz/NAME` that `nrg`
writes with `savebins=true` and average over the $N_z$ runs. With `-o` and
`Nz=1` they read `NAME` in the working directory. `.bin` and `.h5` files are
accepted.

> **Warning.** `.bin` files have no header. `bw`, `specmoments`, and without an option also `broaden` and `binavg`, read records of two numbers (energy and weight). Files written with
> `reim=true` have three numbers per
> record. If the number of records is odd, the programs stop with an error; if it is even, they print wrong values. For such files `broaden`, `binavg` and `mats` need the option `-2`
> (real part) or `-3` (imaginary part). HDF5 files describe their layout;
> `bw` and `specmoments` use the real part.

**The programs do not check that the runs belong together.** They average the files in `1/`, …, `Nz/`, whatever they contain. Not compared are the values of `z`, `T`, `Lambda` and the model,
the number of existing directories, and the temperature in the command with that of the runs. Remove the directories of an earlier scan. Only adaptive broadening checks `T` and
the values of `z`.

### `broaden`

```sh
broaden spec_FDM_dens_A_d-A_d.bin 4 0.25 0.001
```

averages four runs, broadens the result with $\alpha=0.25$ at the temperature $T=0.001$ and writes
`spec.dat` (columns $\omega$, $A$). An additional last argument sets the ratio $\omega_0/T$. Without it the program uses
$\omega_0=T$, or $\omega_0=10^{-9}T$ if a second convolution (`-x` or `-f`) follows; see
[choosing `omega0`](parameter-reference.md#choosing-omega0). [Adaptive](adaptive-broadening.md) `.h5` files do not accept this argument.

**Range of frequencies.** The mesh extends on both sides from `-m` $10^{-7}$, or $T/10$ if this is lower, to `-M` 2, or to twice the highest frequency of the spectrum if this is larger, in the energy units
of the calculation. The mesh differs from [that of `nrg`](parameter-reference.md#broadening-and-execution-control).

- An explicit `-M` must be above the highest excitation energy. The weight at higher frequencies is lost without a message.
- An explicit `-m` must be well below `T`. Otherwise the curve lacks the thermal region, and the second convolution has no effect.
- Compare the printed `Estimated weight (trapezoidal rule)` with the sum of the weights (first number of `specmoments NAME Nz`).

**Weight at zero frequency.** The elastic part of the greater and lesser correlators (`FDMgt`, `FDMls`) of bosonic operators, e.g. $\langle n\rangle^2$, is saved in the
[lowest positive bin](output-formats.md#operator-order-and-spectral-sign). The default kernel gives such a peak only a part of its area. In a test with the total weight 1.077, `broaden` with
$\omega_0=T$ returned 0.82, and the `.dat` file of `nrg` 0.79. Use `-n`, or `-x 1` with `-m` at least two decades below the lowest bin; both conserve the
weight. Do not use `bw` for these spectra.

### `bw`

```sh
bw spec_FDM_dens_A_d-A_d.bin 0.3 4
```

broadens the average of four runs with the asymptotic width $b_0=0.3$ and a width
$b(\omega)$ that decreases where the spectrum changes rapidly. The result of the
last of the ten iterations is `a10.dat` (columns $\omega$, $A$).

`bw` has no temperature: the kernel is logarithmic at all frequencies. The result is meaningful only for $\lvert\omega\rvert\gg T$. For $\lvert\omega\rvert\lesssim T$ it shows
artificial structure; do not read the height of a Kondo peak or a conductance from it. The mesh extends from `-m` $10^{-7}$ to `-M` 2, or to twice the highest frequency of the spectrum if this is larger. Weight above an explicit `-M` is lost without a message.

### `binavg`

```sh
binavg spec_FDM_dens_A_d-A_d.bin 4
```

writes the averaged unbroadened spectrum under the same name in the working
directory. Weights at equal energies are added and divided by $N_z$. The output is always
a `.bin` file, also for `.h5` input; the sensitivities for adaptive broadening are lost. With `-o`
the output is `spec.bin`. `-2` and `-3` write the real or the imaginary part as a file with two numbers per record, both under the same name.

### `specmoments`

```sh
specmoments spec_FDM_dens_A_d-A_d.bin 4
```

prints the moments $M_n=\sum_j w_j\omega_j^n$, $n=0,\dots,4$, in one line. They are not divided by
$M_0$. For the impurity level of the Anderson model $M_0=1$ and, at particle-hole
symmetry, $M_2=V^2+U^2/4$ with $V^2=2D\Gamma/\pi$. With `-c` the numbers are
$M_0$, $M_1$ and the central moments $n=2,3,4$ divided by $M_0$. `-p` and `-n` restrict the sums to
positive or negative energies, `-l X` and `-h X` to
$\lvert\omega\rvert\ge X$ and $\lvert\omega\rvert\le X$. Weight at exactly zero is counted by both `-p` and `-n`.

At $T>0$ the sum over negative energies is not the occupation. `broaden -s` prints $\sum_jw_j/(1+e^{\omega_j/T})$, the
[thermal sums](https://github.com/rokzitko/nrgljubljana/blob/master/tools/broaden/README.md#options) of the spectrum.

### `mats`

```sh
mats spec_FDM_dens_A_d-A_d.bin 4 0.001 100
```

writes $G(i\omega_n)=\sum_jw_j/(i\omega_n-\omega_j)$ for the first 100 fermionic frequencies at $T=0.001$ to `spec.dat`; `-b` selects bosonic frequencies.

> **Warning.** With `-b` the value at $n=0$ is **not** the static susceptibility. The bins do not contain the contribution of degenerate states and the elastic part, i.e. the Curie term $\propto1/T$. In
> a test the program gave $-3.7$ instead of $-1003.7$. The values for $n\ge1$ are correct. For the static value use
> [`fdmmats=true`](output-formats.md#matsubara-dat) in `nrg`.

### Spectral conventions

- `nrg-selfenergy` broadens and averages the correlators first and then calculates the self-energy with the full IFG
  (`ifg`, `continuous-averaged`). It also accepts complex frequencies and can calculate discrete poles. For the choice of the order see the
  [recommendations by observable](siam-self-energy.md#recommendations-by-observable); the files are described in the
  [table formats](output-formats.md#self-energy-tables).
- `broaden` and `nrg-selfenergy` use different kernels by default. `broaden -n` gives the
  kernel of `nrg-selfenergy` with $\omega_0=T$, which conserves the area.
- `broaden` uses adaptive broadening if an [HDF5 file](output-formats.md#unbroadened-hdf5-spectra) contains the data for it. `--fixed-width` broadens
  the ordinary bins of the same runs.
- [`kk`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/kk/README.md) transforms $\mathrm{Im}\thinspace G^R$ to $\mathrm{Re}\thinspace G^R$. For a spectral function
  $\rho=-\mathrm{Im}\thinspace G^R/\pi$ multiply the result by $-\pi$; for a complex $\rho_{AB}$ do this for both parts. The frequency grid must be symmetric.
- [`hilb`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/hilb/README.md#dmft-self-energy-conversion) writes the Green function only with `-G`. Without it both components
  in the output files of the DMFT mode are divided by $-\pi$.

## Tables

### `integ`

```sh
integ spec.dat
integ -f -t 0.001 spec.dat
```

prints the integral of a two-column table and the integral weighted with the Fermi function at $T=0.001$. Other options select an interval, the positive or the
negative part, the absolute value or the first moment. Several files are merged into one table. The default interpolation `akima` can overshoot between the points; the commands
`integrate`, `integrateab`, `integratepos`, `integrateneg`,
`integrateabs`, `integratenegabs` and `integrateeps` use [linear interpolation](https://github.com/rokzitko/nrgljubljana/blob/master/tools/integ/README.md#commands-with-linear-interpolation).

### `intavg`

`intavg NAME NZ` averages the two-column text tables `1/NAME`, …, `NZ/NAME`.
The tables are interpolated linearly on the union of their abscissas; the
result is `NAME` in the working directory. Use `tdavg` for `td`, which has more
columns, and `broaden` or `binavg` for unbroadened spectra.

Each file must contain exactly two columns with at least two rows and different abscissas; the order of the rows is arbitrary. Other files, e.g. with three columns, are errors. Beyond
its ends each table is continued with its last value, so tables with different ranges
distort the average there.

### `tdavg`

`tdavg [-c] [-j] [-e] [input] [reference]` averages thermodynamics over the twist
parameter $z$. The input (default `td.dat`) holds one `td` block per $z$, in the order of increasing $z$:

```sh
for i in $(seq 1 $Nz); do cat $i/td; done > td.dat
```

`cat */td` and the script `gathertd_nosrt` sort the directories by name (1, 10, 11, …, 2), which is wrong for `-e` and for the pairing with the reference if there are ten or more. Do
not use the script `gathertd`: it sorts the rows of all runs by temperature into one block, and `tdavg` then averages nothing.

A new block starts at a `#` line that follows
data. The reference (default `td-ref.dat`, if present) holds the
calculation of the bath without the impurity, with the same $z$ values in the same block order,
and is subtracted block by block, which gives the impurity contribution. For an average without subtraction run `tdavg` in a directory without `td-ref.dat`. All
blocks are interpolated linearly in $T$ on the union of their temperatures
(values closer than a relative $10^{-6}$ are merged) and are held constant
beyond their ends. Only the number of columns of the reference is checked.

`tdavg` also averages other tables with a `#` header and the temperature in the first column, i.e. `custom`, `tdfdm` and `customfdm`:

```sh
for i in $(seq 1 $Nz); do cat $i/customfdm; done > customfdm.dat
tdavg -c customfdm.dat                 # writes customfdm.dat.avg.dat
```

The output file is opened first: after an error, e.g. a missing input file, it is empty and the earlier result is lost.

The output is `td-avg.dat`, or `<input>.avg.dat`. `-c` copies the column
header of the input. `-j` also writes `td-avg.json` (or
`<input>.avg.json`), which [records the input files and the method](output-formats.md#averaged-thermodynamics-td-avgdat-and-td-avgjson).
The RG flow viewer reads both files, and it can also average
the individual `td` files itself.

`-e` also writes the spread over the blocks, with the reference subtracted,
in the same layout: `td-avg-std.dat` holds the standard deviation over $z$
(normalization $N_z-1$). This is the amplitude of the discretization
oscillations, i.e. the error for a single value of $z$. `td-avg-split.dat` holds
$|\bar f_{\rm odd}-\bar f_{\rm even}|/2$, half the difference between the
averages over the odd blocks ($z=1/N_z,3/N_z,\dots$) and the even blocks. It
estimates the error of the $N_z$-point average from above: in the example of `diagnostics/z_spread` it is
3 to 4 times larger for $N_z=4$ and 8, and 10 times for $N_z=2$. `-e` needs an even number of blocks in the order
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
array with one element. The file must exist and the dataset must not. `-t` creates a new file or deletes the
whole content of an existing one.

## Helper scripts

The directory [`scripts/`](https://github.com/rokzitko/nrgljubljana/tree/master/scripts)
contains about 120 short Perl and shell scripts for text tables. Except for
`integrate`, `integrateab` and similar front ends to `integ`, `nrgflow` and
`nrg-hook-build`, they are not installed. Append the directory to `PATH`, as in `PATH=$PATH:/path/to/scripts`. Do not put it first: `split` and `column`
have the names of system programs. Do not copy single scripts, since many need `TableIO.pm` in the same directory or call other scripts and tools. The first
lines of most scripts describe their use.

> **Warning.** `delete_NRG_output` **deletes all numbered directories that contain `param`**, without asking. `looper` with `#OVERWRITE` deletes existing numbered directories. `symmetrize FILE` and
> `setparam` change the file in place. `nin` repeats `nrginit` until `data` exists, also after an error in `param`.

| Task | Scripts |
| --- | --- |
| Collect results from many runs | [`gather`](#collecting-results), `gatherfiles`, `gatherlastlines`, `gathertd_nosrt` |
| Read or change `param` | `getparam`, `setparam`, [`looper`](#parameter-sweeps-with-looper) (parameter sweeps) |
| Average tables | `averagefiles`, `averagefiles_mc` (with error estimates), `mean`, `mixfiles` (weighted sum of two tables) |
| Columns and blocks | `extractcolumn`, `extractcolumns`, `joincolumns`, `report` (one file for each column), `block`, `lastblock` |
| Levels in `annotated.dat` | `split`, `extract`; both require `dumpgroups=false`. [`nrgflow`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/flowviewer/README.md) does not. |
| Arithmetic with tables | `scalex`, `scaley`, `shiftx`, `subtracty`, `multy`, `sumy`, `mapxy` |
| Symmetrization, cuts | `symmetrize`, `positivepart`, `negativepart`, `cutoutlow`, `cutouthigh`, `invertx` (remove comment lines first) |
| Integrals of a table | `moments`, `normalize`, `interpolate` |
| Frequency meshes for `broaden -L` | `mesh_union`, `optimize_mesh` |
| Examples for DMFT loops; read them before use | `calc_mats_G`, `calc_mats_sigma`, `getiter`, `newiter`, `cpdelta`, `odesolv` |
| Kondo temperature | `tk U Gamma`: $T_K=0.182\thinspace U\sqrt{\rho J}\thinspace e^{-1/\rho J}$, $\rho J=8\Gamma/\pi U$, for the symmetric Anderson model; [other definitions](#definitions-of-the-kondo-temperature) differ by constant factors |

### Parameter sweeps with `looper`

`looper FILE` runs a command for every combination of parameters. The file contains the loops and the text of `param`. Example `param.loop`, for two values of $U$ and four twists:

```text
#PRELUDE: $Nz=4;
#AUTOLOOP: nrginit++ && nrg > log
@$U=0.1; $U<0.25; $U+=0.1
@$iz=1; $iz<=$Nz; $iz++
[extra]
U=$U
Gamma=0.01
delta=0
[param]
symtype=QS
model=SIAM
z=@{[$iz/$Nz]}
```

`looper param.loop` creates the directories `1` to `8`, writes `param` in each and runs the command there. The last loop is the innermost one.

| Line | Meaning |
| --- | --- |
| `@INIT; CONDITION; STEP` | Loop in the syntax of Perl. |
| `#PRELUDE: code` | Perl code before the loops. |
| `#AUTOLOOP: command` | Create the next free directory `1`, `2`, …, write `param` there and run the command in it. |
| `#LOOP: command` | Run the command in the current directory, with the text of `param` on standard input. |
| `#BEFORE: command`, `#AFTER: command` | Command before and after the loops. |
| `#CONTINUE` | Skip existing directories. |
| `#OVERWRITE` | **Delete** existing directories. |
| `#STOP` | Stop after the first combination. |

All other lines are written to `param` with the variables replaced; `@{[ ... ]}` inserts an expression. Write a backslash before `$`, `@` and `"` that belong to the text. Other lines with `#` are omitted.
Each of the commands can be given once.

- Without `#CONTINUE` and `#OVERWRITE` a second run **adds** directories: 9 to 16 in the example. `broaden ... 4` then still reads the old ones.
- If a command of `#LOOP` or `#AUTOLOOP` fails, `looper` prints the number of the combination and the directory, continues with the next combination, and ends with a nonzero status. An error in `#BEFORE` or in the Perl code
  stops it.
- `setparam KEY VALUE` replaces a value in an existing `param`. If the key does not exist, it is added at the end of the file, which can be the wrong
  block, e.g. `[extra]`. The output `nrsubst=0` shows this.

### Collecting results

`gather U` takes the last row of `custom` in each numbered directory with `DONE`, replaces the temperature by the value of `U` in `param` and writes `custom.dat`, a table of expectation values against $U$. These are
values of the last shell, not the [thermal expectation values](output-formats.md#customfdm) in `customfdm`. `gatherfiles FILE` does the same for directories with names such as `U=1_G=2`.

`gatherE`, `gettotalenergy` and `getxi_scaled` read the standard output of `nrg`, saved as `log`. With DM-NRG or FDM the energies are printed in both sweeps, so each value appears twice.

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
