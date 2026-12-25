# `integ`

`integ` integrates a tabulated function $s(x)$, for example a spectral function: the total
integral, the integral over an interval, the first moment, or the integral with the Fermi
function. The table is interpolated between its points, and the interpolant is integrated
over its domain

$$
D=[x_{\min},x_{\max}].
$$

## Examples

The weight of a spectral function, its occupied part at $T=0.01$, and the weight in the
window $[-0.1,0.1]$:

```sh
integ spec.dat
integ -f -t 0.01 spec.dat
integ --lower-bound -0.1 --upper-bound 0.1 spec.dat
```

## Usage

```text
integ [options] [input ...]
```

Without an input argument, or with the argument `-`, `integ` reads
standard input. `-` may appear at most once. The rows of several inputs form one table.

Each row contains two finite numbers, $x$ and $s$. Blank lines and lines that begin with `#`
are skipped. Comments after the numbers, other numbers of columns, and values that overflow
or underflow to zero are errors reported with the file name and line number. The rows
are sorted by $x$; duplicate values of $x$ are rejected, and
$x_{\max}-x_{\min}$ must be finite.

The result is one number on standard output with 17 significant digits, in the unit of
$s\thinspace x$, or $s\thinspace x^2$ for the first moment. Diagnostics and errors are
written to standard error.

## Quantities

Select at most one quantity; two selectors are an error. The default is the total
integral.

| Selector | Quantity |
| --- | --- |
| default, `--total` | $\displaystyle \int_D s(x)\thinspace dx$ |
| `--lower-bound A --upper-bound B` | $\displaystyle \int_{D\cap[A,B]}s(x)\thinspace dx$; both finite bounds are required, $A\le B$, and an empty overlap gives zero |
| `-p`, `--positive` | $\displaystyle \int_{D\cap(0,\infty)}s(x)\thinspace dx$ |
| `-n`, `--negative` | $\displaystyle \int_{D\cap(-\infty,0)}s(x)\thinspace dx$ |
| `-a`, `--absolute` | $\displaystyle \int_D\lvert s(x)\rvert\thinspace dx$ |
| `--negative-absolute` | $\displaystyle \int_{D\cap(-\infty,0)}\lvert s(x)\rvert\thinspace dx$ |
| `-e`, `--energy-moment` | $\displaystyle \int_D x\thinspace s(x)\thinspace dx$ |
| `-f`, `--fermi` | $\displaystyle \int_D s(x)f_T(x)\thinspace dx$ |

The Fermi function is

$$
f_T(x)=\frac{1}{1+\exp(x/T)}
$$

for $T>0$, with the Fermi level at zero, and the step function at $T=0$.

## Options

| Option | Meaning |
| --- | --- |
| `-h`, `--help` | Print help. |
| `-v` | Print the parameters in use and the error estimate of the quadrature to standard error. |
| `-vv` | Also print the result and error estimate of each interval. |
| `-V`, `--version` | Print the project version. |
| `-i METHOD`, `--interpolation METHOD` | Select `linear`, `cspline`, `akima`, or `steffen` ([described here](../README.md#interpolation)). Default: `akima`. |
| `-t T`, `-T T` | Set the temperature $T\geq0$ of the Fermi function, in the unit of $x$. Default: `1e-99`. |
| `--epsabs VALUE` | Set the absolute QAG tolerance. Default: `1e-12`. |
| `--epsrel VALUE` | Set the relative QAG tolerance. Default: `1e-8`. |
| `--workspace-limit N` | Set the largest number of QAG subintervals. Default: `1000`. |
| `--quadrature-rule RULE` | Select QAG rule `15`, `21`, `31`, `41`, `51`, or `61`. Default: `15`. |
| `--gsl-error-policy POLICY` | If the quadrature misses its tolerance: `ignore`, `warn`, or `fail`. Default: `warn`. |
| `-w` | Same as `--gsl-error-policy ignore`. |

`-a` selects a quantity; it does not set `--epsabs`.

The default `akima` interpolation can overshoot between the points. With `linear` or
`steffen` nonnegative data have a nonnegative interpolant.

## Numerical algorithm

The interpolant is a polynomial of degree at most three on each input interval. All
quantities except the Fermi integral at $T>0$ are calculated from the antiderivative of
the polynomials. They have no quadrature error; what remains is the interpolation error and
roundoff. The absolute value is that of the interpolant: each interval is divided at the real roots
of the polynomial.

For $T>0$ the Fermi integral is calculated with adaptive Gauss-Kronrod quadrature (GSL QAG),
separately on every interval and with additional division points at multiples of
$16\thinspace T$ on both sides of zero, up to $4096\thinspace T$. Contributions beyond
$x=4096\thinspace T$ are zero in double precision. The default temperature, `1e-99`, is
positive and therefore also uses quadrature; for $T=0$ the integral over $x<0$ is calculated
analytically.

The error estimates of all intervals are summed and compared with
$\max(\mathtt{epsabs},\mathtt{epsrel}\thinspace\lvert I\rvert)$, where $I$ is the final
result, so a cancellation between intervals cannot hide a missed tolerance.
A miss is treated according to [`--gsl-error-policy`](../README.md#integration).
The tolerances, the workspace limit, the rule and the policy affect only this integral, but
invalid values are errors for all quantities.

## Commands with linear interpolation

The following commands call `integ --interpolation linear`:

| Command | Selected quantity |
| --- | --- |
| `integrate` | total |
| `integrateab filename [A B]` | bounded; the default is `[-1,1]` |
| `integratepos` | positive |
| `integrateneg` | negative |
| `integrateabs` | absolute |
| `integratenegabs` | negative-absolute |
| `integrateeps` | energy moment $\int_D x\thinspace s(x)\thinspace dx$ |

Results can differ from those of the scripts of the same names in older versions:

- absolute values are taken after linear interpolation, including roots inside a segment;
- segments that cross a boundary of the domain are clipped; the scripts dropped the crossing part;
- `integrateeps` integrates $x\thinspace s(x)$ exactly for the interpolant, without the
  trapezoidal rule for the product;
- the rules for the input above apply, and all rows form one sorted table;
- results have 17 significant digits.
