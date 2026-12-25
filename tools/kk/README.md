# `kk`

`kk` calculates the Kramers–Kronig transform of a tabulated real
function $S(E)$ on $[a,b]$,

$$
K(z)=\frac{1}{\pi}\operatorname{PV}\int_a^b\frac{S(E)}{E-z}\thinspace dE,
$$

at the points $z$ of the input grid. $S$ is interpolated between the points and
is zero outside $[a,b]$.

With $S=\operatorname{Im}G^R$ the result is $\operatorname{Re}G^R$. For a
real NRG spectral density $\rho=-\operatorname{Im}G^R/\pi$, supply
$S=-\pi\rho$. Equivalently, multiply the transform of $\rho$ by $-\pi$.

## Example

The real part of the Green function from the broadened spectrum `spec.dat`:

```sh
awk '{print $1, -3.14159265358979*$2}' spec.dat | kk - > re.dat
```

## Usage

```text
kk [options] input output
kk [options] -
```

The second form reads from standard input and writes only the result to standard
output. The output has two columns, $z$ and $K(z)$, with 16 significant digits; $K$
has the unit of $S$.

With an output file, `kk` prints on standard output the range of the grid, the integral of
the interpolated $S$ (`Sum`) and the elapsed time, with `-v` also the
[performance](../README.md#threads-and-elapsed-time). Errors and warnings go to standard error.

## Input

Each row contains `x y`, two finite numbers. Blank lines and lines that begin with `#` are
skipped. Comments after the numbers, other numbers of columns, and values that overflow or
underflow to zero are errors reported with the file name and line number.

The rows are sorted by `x`. Then

- the coordinates must be strictly increasing, with a finite total span;
- the grid must be symmetric around zero, within a relative tolerance of $10^{-8}$;
- the number of points must be even, so the grid cannot contain zero. The generated two-sided
  mesh of [adaptive broadening](../../docs/docs/adaptive-broadening.md#conditions-for-broaden)
  does: remove this row with `awk '$1!=0'`.

## Options

| Option | Meaning |
| --- | --- |
| `-h`, `--help` | Print help. |
| `-a ALGORITHM`, `--algorithm ALGORITHM` | Select adaptive quadrature (`qag`) or the [analytic](#analytic-algorithm) transform (`analytic`). Default: `qag`. |
| `-i METHOD`, `--interpolation METHOD` | Select `linear`, `cspline`, `akima`, or `steffen` ([described here](../README.md#interpolation)). Default: `akima`. |
| `-j N`, `--jobs N` | Calculate the points with `N` threads. `N` must be positive. Default: first value of `OMP_NUM_THREADS`, or 1 ([rules](../README.md#threads-and-elapsed-time)). |
| `--epsabs VALUE` | Set the QAG absolute tolerance. Default: `1e-12`. |
| `--epsrel VALUE` | Set the QAG relative tolerance. Default: `1e-8`. |
| `--workspace-limit N` | Set the largest number of subintervals. Default: `1000` for each thread. |
| `--quadrature-rule RULE` | Select QAG rule `15`, `21`, `31`, `41`, `51`, or `61`. Default: `15`. |
| `--gsl-error-policy POLICY` | If the quadrature misses its tolerance: `ignore`, `warn`, or `fail`. Default: `warn`. [Meaning](../README.md#integration) |
| `-v` | Print the parameters in use to standard error. |
| `-vv` | Increase verbosity further. |
| `-V`, `--version` | Print the project version. |

The options from `--epsabs` to `--gsl-error-policy` apply to the default algorithm. Together with
`--algorithm analytic` they are an error.

## Limitations and errors

**The values at the first and last point are not principal values.** At $z=a$ and $z=b$ the
transform generally diverges logarithmically. `kk` writes the finite value

$$
K_{\mathrm{sub}}(z)=\frac{1}{\pi}\int_a^b
\frac{S(E)-S(z)}{E-z}\thinspace dE.
$$

The choice of the algorithm is a compromise between time and accuracy. The time of the
analytic algorithm grows about as the square of the number of points. For a Lorentzian of width
$10^{-3}$ on 500 logarithmically spaced points over five decades, `qag` took 0.1 s
and `analytic` about 15 s with one thread. The results differed by at most $1.4\times10^{-7}$ of
the maximum.

If the quadrature misses its tolerance, `kk` writes the result and prints one line, here

```text
kk: warning: the quadrature missed its tolerance (epsabs=1e-12, epsrel=1e-08) at 500 of 500 points. Largest estimated error of the output: 0.00690251 at z=-0.000218776 (roundoff error). Compare with --algorithm analytic.
```

The default tolerance is often below the rounding error of the integrand near $E=z$, so the message alone does not
mean that the result is inaccurate. Compare the estimated error with the accuracy that you need. The estimate is usually too
large: in this example it is $1.4\times10^{-5}$ of the maximum, a hundred times the difference from `analytic`.

Input and output must not be the same file, also through a symbolic or hard link. The
output is opened after the calculation, so an existing file survives an error in the
input or in the transform. An error while writing can leave an incomplete file.

## Numerical algorithms

### Adaptive quadrature (default)

The singularity is subtracted, and its contribution is added analytically:

$$
K(z)=\frac{1}{\pi}\left[\int_a^b\frac{S(E)-S(z)}{E-z}\thinspace dE
+S(z)\ln\frac{b-z}{z-a}\right].
$$

The integral is evaluated with the adaptive Gauss-Kronrod routine of GSL. On a grid with
$a=-b$ the contributions of $E$ and $-E$ are added before the integration. Nonfinite
values are errors for every `--gsl-error-policy`.

### Analytic algorithm

The interpolant is a polynomial on each interval of the grid, of degree one for `linear` and
three for the other methods. `kk` integrates each polynomial divided by $E-z$
with polynomial division and logarithms and combines the
intervals with compensated summation. There is no quadrature error. The contribution of an
interval far from $z$ is first calculated from a series with an error
bound in extended precision. If cancellation, overflow, underflow, or convergence cannot be
excluded, it is recalculated with logarithms and in wider or exact arithmetic.
