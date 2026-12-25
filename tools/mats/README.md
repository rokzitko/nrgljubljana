# `mats`

`mats` calculates a thermal Green function at fermionic or bosonic Matsubara frequencies
directly from the unbroadened spectra of one or more NRG runs, without a broadening error.
Several spectra are averaged over the twist $z$.

## Examples

Evaluate 100 fermionic points at $T=0.1$ from one file and write the default `spec.dat`:

```sh
mats -o spec.bin 1 0.1 100
```

Evaluate 100 bosonic points and choose the name of the output file:

```sh
mats -o -b -O corr-mats.dat corr.bin 1 0.1 100
```

Average four spectra from `1/spec.bin` through `4/spec.bin`:

```sh
mats spec.bin 4 0.1 100
```

## Usage

```text
mats [options] <name> <Nz> <T> <nrmats>
```

Arguments:

- `<name>` is the name of the file with the unbroadened spectrum, `.bin` or `.h5`. The files
  `1/<name>`, …, `<Nz>/<name>` are read.
- `<Nz>` is the number $N_z$ of spectra to average and must be at least 1.
- `<T>` is the temperature, in the same energy units as the input frequencies, and must be positive. The formulas use $k_{\mathrm{B}}=1$.
- `<nrmats>` is the number $N_{\mathrm{mats}}$ of Matsubara points and must be at least 1.

Options:

- `-h`, `--help` prints command-line help.
- `-v` prints the parameters in use and details of the calculation to standard error.
- `-vv` increases verbosity further.
- `-V` or `--version` prints the project version and exits.
- `-o` reads `<name>` in the working directory when `<Nz>` is 1, instead of `1/<name>`.
- `-b` uses bosonic frequencies. The default is fermionic frequencies.
- `-O <file>` writes the result to `<file>`. The default is `spec.dat`.
- `-2` uses the real part of the weights of a file with three columns.
- `-3` uses the imaginary part of the weights of a file with three columns.

Lowercase `-o` controls the input, uppercase `-O` the output.

## Input format

HDF5 spectra supply ordinary frequencies and weights through the `/bins` dataset.

`.bin` files contain `double` values in the byte order of the computer that wrote them. `mats`
must run on a computer with the same byte order and floating-point representation. Without `-2`
or `-3`, every record contains two values:

```text
frequency  weight
```

With `-2` or `-3`, every record contains three values, as written by `nrg` with `reim=true`:

```text
frequency  real_weight  imaginary_weight
```

The file has no header. With the wrong option the numbers are misread, and the program stops
only if their count does not fit ([details](../../docs/docs/tools.md#unbroadened-spectra)).

## Output format

The output is a text file with one row per Matsubara point and three columns:

```text
omega_n  Re[G(i omega_n)]  Im[G(i omega_n)]
```

The first column contains the real number $\omega_n$, not $i\omega_n$. Values are written with 18 significant digits. An existing output file is replaced.

## Limitations

**The value at zero bosonic frequency is not the static susceptibility.** The bins of a
commutator spectrum do not contain the contribution of degenerate states and the elastic part,
which is proportional to $1/T$. In the greater and lesser spectra the elastic part is in the
lowest positive bin and gives a large wrong number. The values for $n\ge1$ are correct. The
solver calculates the static value with
[`fdmmats=true`](../../docs/docs/output-formats.md#matsubara-dat).

If the input contains nonzero weight at exactly $\epsilon=0$, the denominator of the bosonic
$G(0)$ vanishes; `mats` does not regularize this pole.

## Definition

Let run $q$ contain discrete frequencies $\epsilon_{qj}$ and weights $w_{qj}$. For $N_z$ runs,
`mats` adds the weights at equal frequencies and averages them,

$$
\overline{w}(\epsilon)
= \frac{1}{N_z}
  \sum_{q=1}^{N_z}
  \sum_{j:\thinspace\epsilon_{qj}=\epsilon} w_{qj}.
$$

The Green function is the discrete spectral representation

$$
G(z) = \sum_{\epsilon} \frac{\overline{w}(\epsilon)}{z-\epsilon}
$$

at $z=i\omega_n$. The fermionic frequencies, used by default, are

$$
\omega_n^{\mathrm{F}} = (2n+1)\pi T,
\qquad n=0,1,\ldots,N_{\mathrm{mats}}-1.
$$

With `-b`, the bosonic frequencies are

$$
\omega_n^{\mathrm{B}} = 2n\pi T,
\qquad n=0,1,\ldots,N_{\mathrm{mats}}-1.
$$

The first fermionic frequency is $\pi T$, the first bosonic frequency is zero.

## Building and testing

From the repository root:

```sh
cmake --build build --target mats
ctest --test-dir build --output-on-failure -R '^mats[12]$'
```
