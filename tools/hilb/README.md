# `hilb`

`hilb` evaluates energy-weighted Hilbert transforms of a density of states,

$$
H_n(z)=\int_{-B}^{B}\frac{E^n\rho(E)}{z-E}\thinspace dE,
\qquad z=x+iy.
$$

For $n=0$ (default) and $y>0$ this is the retarded local Green function of a lattice
with the density of states $\rho$. In the DMFT mode the program reads a self-energy and
writes the local Green function. The power $n$ is a nonnegative integer selected with `-n`.

The denominator is $z-E$. For $y>0$ and a nonnegative
$E^n\rho(E)$ the imaginary part of $H_n$ is therefore negative. Odd powers on
a band containing negative energies do not satisfy this sign condition.

The density of states is real. It is read from a file (`-d`) or is the built-in
semicircular density. The arguments must have
$\lvert\mathrm{Im}\thinspace z\rvert\geq1.4917\times10^{-154}$; for the principal value on the real
axis use [`kk`](../kk/README.md).

## Examples

Local Green function of the Bethe lattice with $B=1$ at $z=0.2+0.01i$:

```sh
hilb -G 0.2 0.01
```

```text
(0.39591773856524842,-1.9396981055404177)
```

The energy-weighted transform $H_2$ at the same point:

```sh
hilb -G -n 2 0.2 0.01
```

Local Green function of a lattice with the tabulated density `dos.dat` for the chemical
potential $\mu=0.5$, from a self-energy on a mesh of real frequencies:

```sh
hilb -G -x 0.5 -d dos.dat resigma.dat imsigma.dat reg.dat img.dat
```

## Usage

The number of positional arguments, two, one or four, selects the mode. All energies,
including the shifts and `-c`, have the same unit. For a density of states in the inverse of
this unit, $H_n$ has the unit energy$^{n-1}$.

### One complex argument

```text
hilb [options] x y
```

This evaluates the transform at

$$
z=(x+\Delta_x)+i(y+\Delta_y),
$$

where $\Delta_x$ and $\Delta_y$ are set by `-x` and `-y`. Without `-G`, the
program prints one value, `Im H_n(z)`. With `-G`, it prints
`(Re(H_n),Im(H_n))`.

Use `--` before a negative `x`; otherwise it is read as an option:

```sh
hilb -n 1 -- -0.2 0.01
```

### File of complex arguments

```text
hilb [options] inputfile
```

Each row of the input consists of three numbers:

```text
label x y
```

The label is copied to the output, for example the frequency. Without `-G`, each output row is

```text
label Im(H_n)
```

With `-G`, each row is

```text
label Re(H_n) Im(H_n)
```

Option `-o FILE` writes these rows to a file instead of standard output.
The line `# hilb ...`, which identifies the program, remains on standard output.

### DMFT self-energy conversion

```text
hilb [options] resigma.dat imsigma.dat reaw.dat imaw.dat
```

The two input files contain rows of the form

```text
omega ReSigma
omega ImSigma
```

They must have the same number of rows, and the frequencies in corresponding rows
must agree within the tolerance set by `-f` (default $10^{-6}$); otherwise the
program stops. The transform is evaluated at

$$
z=\omega-\mathrm{Re}\thinspace\Sigma(\omega)
  +i[-\mathrm{Im}\thinspace\Sigma(\omega)],
$$

followed by any shifts requested with `-x` and `-y`. A chemical potential $\mu$ is
given as `-x mu`.

**The normalization of the output depends on `-G`.** Without it, both the real and the
imaginary part of $H_n$ are divided by $-\pi$ before being written to `reaw.dat` and
`imaw.dat`; for $n=0$ the second file then contains the spectral function. With `-G`, the
real and imaginary parts of $H_n$ are written.

The imaginary part of the self-energy is capped as

$$
\mathrm{Im}\thinspace\Sigma\leftarrow
\min(\mathrm{Im}\thinspace\Sigma,-c),
$$

where the positive clipping magnitude $c$ is set by `-c`. Positive values, which violate
causality, are replaced as well. If values
are changed, `hilb` writes to standard error
their number, the cap, and the first affected frequency and value. The default and
smallest allowed value is

$$
c_{\min}=\sqrt{m_{\mathrm{normal}}}
\simeq 1.4916681462400413\times10^{-154},
$$

where $m_{\mathrm{normal}} = 2.2250738585072014\times10^{-308}$ is the smallest positive normal
`double`, so that $c_{\min}^2$ does not underflow. The shifts are applied after
clipping; a shift that makes
$|\mathrm{Im}\thinspace z|$ smaller than $c_{\min}$ is an error.

## Density of states

### Built-in semicircular density

The default is the normalized semicircular, or Bethe-lattice, density

$$
\rho_B(E)=
\begin{cases}
\displaystyle\frac{2}{\pi B^2}\sqrt{B^2-E^2}, & |E|<B,\\
0, & |E|\ge B.
\end{cases}
$$

Set the half-bandwidth with `-B` or its inverse $s=1/B$ with `-s`. The default is $B=1$.

### Tabulated density

A file selected with `-d` contains two numeric columns:

```text
E rho(E)
```

The rows are sorted by energy. Duplicate energies are rejected, and the width
$E_{\max}-E_{\min}$ must be finite. **The data are not normalized**; `-v` prints the
integral of the interpolated density.

The density is interpolated with the method given by `-i` (`linear`, `cspline`, `akima` or
`steffen`, [described here](../README.md#interpolation)). The default `cspline` and `akima`
can overshoot between the points and give a negative density; `steffen` keeps a
nonnegative density nonnegative. Outside the tabulated interval
$[E_{\min},E_{\max}]$ the density is zero, and
$B=\max(|E_{\min}|,|E_{\max}|)$.

For $n>0$ the density is interpolated first and then multiplied by the power,

$$
g(E)=E^n S_\rho(E),
$$

where $S_\rho$ is the interpolant. This differs from an interpolant through
the weighted samples $E_i^n\rho(E_i)$.

## Options

| Option | Meaning |
| --- | --- |
| `-h`, `--help` | Print command-line help. |
| `-v`, `-vv` | Print the parameters in use, also with details of the setup, to standard error. |
| `-V`, `--version` | Print the project version. |
| `-d FILE` | Read a tabulated density of states from `FILE`. Otherwise use the built-in semicircular density. |
| `--algorithm ALGORITHM` | Select adaptive quadrature (`qag`) or the [analytic transform](#analytic-tabulated-algorithm) (`analytic`, requires `-d`). Default: `qag`. There is no short form. |
| `-i METHOD`, `--interpolation METHOD` | Interpolate a tabulated density with `linear`, `cspline`, `akima`, or `steffen`. Default: `cspline`. |
| `-j N`, `--jobs N` | Calculate the points with `N` threads. `N` must be positive. Default: first value of `OMP_NUM_THREADS`, or `1` ([rules](../README.md#threads-and-elapsed-time)). The results do not depend on `N`. |
| `-n N` | Multiply the density by $E^N$. `N` must be a nonnegative integer. Default: `0`. |
| `-G` | Write both parts of $H_n$, without the factor $-1/\pi$ of the DMFT mode. |
| `-s SCALE` | Set the positive scale $s$ of the built-in semicircular density, with $B=1/s$. |
| `-B B` | Set the positive half-bandwidth $B$ of the built-in semicircular density, with $s=1/B$. |
| `-o FILE` | Write results to `FILE` in the modes with one argument or a file of arguments. Invalid in the DMFT mode. |
| `-x DX` | Add `DX` to the real part of every transform argument. |
| `-y DY` | Add `DY` to the imaginary part of every transform argument. |
| `-c C` | Set the positive clipping magnitude for $\mathrm{Im}\thinspace\Sigma$ in DMFT mode. Default: $c_{\min}\simeq1.4917\times10^{-154}$. |
| `-t T` | Integrate directly for $\lvert\mathrm{Im}\thinspace z\rvert\geq T$ and subtract the singularity below. Default: $10^{-3}$. |
| `-a A`, `--epsabs A` | Set the absolute QAG tolerance. Default: $10^{-14}$. |
| `-r R`, `--epsrel R` | Set the relative QAG tolerance. Default: $10^{-10}$. |
| `--workspace-limit N` | Set the largest number of subintervals. Default: `1000` for each thread. |
| `--quadrature-rule RULE` | Select the Gauss-Kronrod rule `15`, `21`, `31`, `41`, `51`, or `61`. Default: `15`. |
| `--gsl-error-policy POLICY` | If the quadrature misses its tolerance: `ignore`, `warn`, or `fail`. Default: `warn`. [Meaning](../README.md#integration) |
| `-f F` | Set the absolute frequency-label tolerance in DMFT mode. Default: $10^{-6}$. |

Use either `-s` or `-B`; if both are present, the last one takes effect. They
configure only the built-in density and do not rescale data loaded with `-d`.
The shifts affect $z$, not the integration energy $E$ or the factor $E^n$.

The short option `-a` sets `--epsabs`; it does not select the algorithm as in `kk`.
With `--algorithm analytic` the quadrature options (`-t`, `-a`, `-r`, `--workspace-limit`,
`--quadrature-rule`, `--gsl-error-policy`) are ignored without a message, although an
invalid value is still an error.

## Input rules, output files and errors

- Input is read line by line. Each line that is not blank must contain exactly the
  stated number of finite numbers. Headers and comments are not allowed. Errors are reported with
  the file name and line number.
- Rows are written in the order of the input. Numbers have 17
  significant digits, which preserve a `double` exactly.
- An output file must differ from the input files, from the density of states and,
  in the DMFT mode, from the other output file. Symbolic links and hard links are
  recognized. Names in one directory that differ only in the case of ASCII letters count
  as the same file.
- The output files are opened after the calculation, so an existing file survives an
  error in the input or in the transform. An error while writing can leave an incomplete
  file; in the DMFT mode the first file may then be new and the second old.
- `-o /dev/stdout` writes to standard output.
- After writing regular files, `hilb` prints the elapsed time, with `-v` also the
  [performance](../README.md#threads-and-elapsed-time). No such lines are printed if the results
  go to standard output.
- The exit status is nonzero after an invalid option or number, a wrong number of
  positional arguments, or a failed calculation.

## Identities and limitations

If

$$
\mu_k=\int_{-B}^{B}E^k\rho(E)\thinspace dE,
$$

then

$$
H_{n+1}(z)=zH_n(z)-\mu_n,
$$

so $H_n$ differs from $z^nH_0$.

Limitations:

- Values with $|\mathrm{Im}\thinspace z|<c_{\min}$ are rejected. There is no
  principal-value mode for real $z$.
- Large powers can overflow or underflow in $E^n$ and can amplify cancellation
  in the integral.
- The clipping magnitude and the threshold `-t` are absolute
  energies and are not scaled with the bandwidth. The absolute tolerance
  has the unit of $H_n$; the relative tolerance is dimensionless.
- The subtraction of the singularity assumes that $g(E)$ is smooth near
  $E=x$. Discontinuous functions and tables whose first or last value is not zero are
  difficult cases.

## Numerical algorithm

Write the numerator, which can be complex in the C++ functions, as

$$
g(E)=E^n\rho(E)=g_r(E)+ig_i(E).
$$

### Analytic tabulated algorithm

With `--algorithm analytic -d FILE` the interpolant is a polynomial on every interval of
the table, and the transform of each polynomial, multiplied exactly by $E^n$, is
evaluated with polynomial division and complex logarithms. The value of the interpolant
at $\mathrm{Re}\thinspace z$ is subtracted on the whole support, which stabilizes
arguments close to the real axis. The intervals are combined with compensated
summation. This algorithm uses no quadrature and has no tolerances.

For $\lvert z-E_{\min}\rvert>2(E_{\max}-E_{\min})$ the logarithms of neighboring intervals
cancel, and the transform is calculated from its expansion in moments of the
density. If cancellation in the moments could affect the result, they are recalculated in
wider or exact rational arithmetic before rounding to `double`. The exact moments
(`exact_global_moment`) are integrals of powers of the global coordinate
`t = (E-Emin)/(Emax-Emin)`. For `N` intervals, at most `d` coefficients per interval, and
`K` moments, they need `O(N*d^2 + N*K*d)` operations and `O(N*d+N)` storage in
addition to the `O(K)` moments, not counting the growth of the rational
numbers. $H_1$ is calculated from the weighted polynomials and not from
$zH_0-\mu_0$, which loses precision by cancellation.

### Adaptive quadrature

The real and imaginary parts are integrated separately with the adaptive
Gauss-Kronrod routine `gsl_integration_qag`. The method depends on
$y=\mathrm{Im}\thinspace z$ and the threshold $T$ set by `-t`.

#### Direct quadrature

For $|y|\ge T$ the defining integral is evaluated directly. With $z=x+iy$, the two real
integrands are

$$
\mathrm{Re}\thinspace\frac{g(E)}{z-E}
=\frac{g_r(E)(x-E)+g_i(E)y}{(x-E)^2+y^2},
$$

$$
\mathrm{Im}\thinspace\frac{g(E)}{z-E}
=\frac{-g_r(E)y+g_i(E)(x-E)}{(x-E)^2+y^2}.
$$

The built-in density is integrated over `[-B,B]`. Direct integration is also used for
arguments so far outside the band that the logarithmic limits of the next section cannot be
represented.

#### Small imaginary part

For $|y|<T$ the integrand has a narrow structure near $E=x$. For the built-in density and
for C++ functions the numerator at this point is subtracted if $x$ is inside the band:

$$
H_n(z)=
\int_{-B}^{B}\frac{g(E)-g(x)}{z-E}\thinspace dE+g(x)Q(z),
$$

where

$$
Q(z)=\int_{-B}^{B}\frac{dE}{z-E}=Q_R+iQ_I,
$$

$$
Q_R=\frac{1}{2}\log\frac{(B+x)^2+y^2}{(B-x)^2+y^2},
$$

$$
Q_I=\arctan\frac{x-B}{y}-\arctan\frac{x+B}{y}.
$$

For complex $g(x)=a+ib$, the second term is

$$
\mathrm{Re}[g(x)Q]=aQ_R-bQ_I,
\qquad
\mathrm{Im}[g(x)Q]=aQ_I+bQ_R.
$$

The remaining integral is written in terms of

$$
W=\frac{E-x}{|y|},
$$

split into its positive and negative parts, and transformed with

$$
W=\pm e^r,\qquad dE=|y|e^r\thinspace dr.
$$

This logarithmic coordinate places more integration points near $E=x$. When $x$ is inside the
band, the lower limit $r=-\infty$ is replaced by `-36.8`, for which $e^r$ is
approximately $10^{-16}$.

#### Tabulated density

Each interval of the table is integrated separately in its own coordinate from 0 to 1, so
narrow intervals are not missed. For $|y|<T$ the numerator at the point of the interval nearest
to $\mathrm{Re}\thinspace z$ is subtracted, and its transform is added in terms of complex
logarithms. The error estimates of all intervals are summed separately for the real and the
imaginary part and compared with the tolerance for this part of the whole transform,
$\max(\mathtt{epsabs},\mathtt{epsrel}\thinspace\lvert\mathrm{Re}\thinspace H_n\rvert)$ for the
real part. Only a miss of this tolerance is a failure.

#### Tolerances and failures

Tolerances must be finite and nonnegative; if `epsabs` is zero, `epsrel` must be at least
$1.1\times10^{-14}$. A nonzero status of the quadrature or a nonfinite result or error
estimate is a failure. It is treated according to
[`--gsl-error-policy`](../README.md#integration). The default `warn` keeps the
result and writes one line to standard error with the number of failures and the first one.

### C++ functions

For DMFT codes use the [numerics library](../numerics/README.md), which contains the analytic
transform. The functions `hilbert_transform` in `hilb.hpp` also accept a complex density
$\rho(E)=\rho_r(E)+i\rho_i(E)$, as tables, which are transformed analytically, or as functions
of $E$, which are integrated with QAG. Their arguments `lim_direct`, `epsabs` and `epsrel`
correspond to `-t`, `-a` and `-r`. An overload with an `integrator&` selects the workspace,
rule and error policy and reuses the workspace. The overload with a `PiecewisePolynomial` and
an explicit $B$ requires that the support lies within `[-B,B]`.
