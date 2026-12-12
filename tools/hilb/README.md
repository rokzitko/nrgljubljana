# `hilb`

`hilb` evaluates energy-weighted Hilbert transforms of a density of states,

$$
H_n(z)=\int_{-B}^{B}\frac{E^n\rho(E)}{z-E}\thinspace dE,
\qquad z=x+iy.
$$

The power $n$ is a nonnegative integer selected with `-n`. Its default is
`0`, which gives the original transform $H_0(z)$. The denominator convention
is `z-E`, so for a positive imaginary part of $z$ and a nonnegative effective
density $E^n\rho(E)$, the imaginary part of $H_n$ is negative. Odd powers on
a band containing negative energies do not satisfy this sign condition.

The command-line tool uses a real density of states. The low-level C++
functions in `hilb.hpp` can also transform a complex function
$\rho(E)=\rho_r(E)+i\rho_i(E)$.

All transform-data numbers use `std::numeric_limits<double>::max_digits10`
significant digits so that finite `double` values can be read back without
losing precision. Timing and diagnostics are human-readable reports.

The command-line default is adaptive QAG for both the built-in and tabulated
densities. The alternative analytic algorithm is available only for a
tabulated density selected with `-d`.

## Usage

`hilb` has three positional-argument modes.

### One complex argument

```text
hilb [options] x y
```

This evaluates the transform at

$$
z=(x+\Delta_x)+i(y+\Delta_y),
$$

where $\Delta_x$ and $\Delta_y$ are set by `-x` and `-y`. Without `-G`, the
program prints one value, `Im H_n(z)`. With `-G`, it prints the complete
complex result in C++ complex-number format:

```text
(Re(H_n),Im(H_n))
```

Example:

```sh
hilb -G -n 2 0.2 0.01
```

Use `--` before a negative positional `x` so that `getopt` does not interpret
it as an option:

```sh
hilb -n 1 -- -0.2 0.01
```

### File of complex arguments

```text
hilb [options] inputfile
```

Each input record consists of three whitespace-separated numbers:

```text
label x y
```

Input is line-oriented: each nonblank physical line must contain exactly one
three-field record. Blank lines are skipped. Partial records, extra fields,
comments, nonnumeric fields, and nonfinite values are errors reported with the
filename and line number.

The label is copied to the output. Without `-G`, each output row is

```text
label Im(H_n)
```

With `-G`, each row is

```text
label Re(H_n) Im(H_n)
```

The `-o FILE` option writes these data to a file instead of standard output.
The program's `# hilb ...` identification line remains on standard output.
All argument records are read and staged before parallel transformation begins,
and output rows retain their input order.

### DMFT self-energy conversion

```text
hilb [options] resigma.dat imsigma.dat reaw.dat imaw.dat
```

The two input files contain rows of the form

```text
omega ReSigma
omega ImSigma
```

Each nonblank physical line must contain exactly one two-field record. Blank
lines are skipped, while comments, partial records, extra fields, nonnumeric
fields, and nonfinite values are errors. The two files must contain the same
number of data records; otherwise `hilb` reports the first unpaired record and
exits with failure.

The frequency labels in corresponding rows must agree within the tolerance set
by `-f`, whose default is $10^{-6}$. The imaginary self-energy is capped as

$$
\mathrm{Im}\thinspace\Sigma\leftarrow
\min(\mathrm{Im}\thinspace\Sigma,-c),
$$

where the positive clipping magnitude $c$ is set by `-c`. Define the smallest
positive normal `double` as

$$
m_{\mathrm{normal}} = 2.2250738585072014\times10^{-308}.
$$

The default clipping magnitude is

$$
c_{\min}=\sqrt{m_{\mathrm{normal}}}
\simeq 1.4916681462400413\times10^{-154}.
$$

Here $m_{\mathrm{normal}}$ is `std::numeric_limits<double>::min()`. The API uses
$c_{\min}$ as a conservative safety floor whose square remains a normal
nonzero `double`. Values of `-c` below $c_{\min}$ are rejected. The transform
is evaluated at

$$
z=\omega-\mathrm{Re}\thinspace\Sigma(\omega)
  +i[-\mathrm{Im}\thinspace\Sigma(\omega)],
$$

followed by any shifts requested with `-x` and `-y`. If one or more input
values are changed by the cap, `hilb` writes one summary to standard error with
the number changed, the cap, and the first affected frequency and value. Since
the shifts are applied after clipping, a shift that makes the final
$|\mathrm{Im}\thinspace z|$ smaller than the safe minimum is rejected.

Without `-G`, both real and imaginary results are divided by $-\pi$ before
being written to `reaw.dat` and `imaw.dat`. With `-G`, the raw real and
imaginary parts of $H_n$ are written. For `n=0` this is the usual local Green
function transform. For `n>0` it is the corresponding energy-weighted
transform. The `-o` option is invalid in this mode; the two output paths are
the final positional arguments.

Both self-energy files are read and paired in full before parallel
transformation begins. Results are nevertheless written in the original row
order.

## Output Safety

An output path must not refer to an input file or the tabulated density of
states. In DMFT mode, the two outputs must also differ from each other. These
checks recognize normalized paths, symbolic links, and hard links. For
portable behavior across case-sensitive and case-insensitive filesystems,
names that differ only in ASCII letter case within one directory are
conservatively treated as the same location.

`hilb` assembles complete output text in memory before opening a destination.
The tabulated density, argument file, or paired DMFT inputs are likewise staged
before worker threads start. An existing file therefore survives input parsing
and transform-calculation failures. Output open, write, flush, and close
failures are fatal, but writing is not an atomic replacement: a failure after
opening can leave a destination truncated or incomplete. The two DMFT outputs
are written sequentially, so the first can be updated if writing the second
fails. On systems that provide it, `-o /dev/stdout` sends the staged data to
standard output and does not enable a timing report.

## Options

| Option | Meaning |
| --- | --- |
| `-h`, `--help` | Print command-line help. |
| `-v` | Print the resolved configuration to standard error. |
| `-vv` | Also print detailed setup diagnostics to standard error. |
| `-V`, `--version` | Print the project version. |
| `-d FILE` | Read a tabulated density of states from `FILE`. Otherwise use the built-in semicircular density. |
| `--algorithm ALGORITHM` | Select `qag` or `analytic`. Default: `qag`. This option has no short form; `analytic` requires `-d`. |
| `-i METHOD`, `--interpolation METHOD` | Interpolate a tabulated density with `linear`, `cspline`, `akima`, or `steffen`. Default: `cspline`. |
| `-j N`, `--jobs N` | Request `N` positive workers. Otherwise use the first value of a fully valid `OMP_NUM_THREADS` list, or `1` when it is unset. |
| `-n N` | Multiply the density by $E^N$. `N` must be a nonnegative integer. Default: `0`. |
| `-G` | Print or write both parts of the raw complex transform instead of the mode-specific default. |
| `-s SCALE` | Set the positive scale $s$ of the built-in semicircular density, with $B=1/s$. |
| `-B B` | Set the positive half-bandwidth $B$ of the built-in semicircular density, with $s=1/B$. |
| `-o FILE` | Write results to `FILE` in the single-point and argument-file modes. |
| `-x DX` | Add `DX` to the real part of every transform argument. |
| `-y DY` | Add `DY` to the imaginary part of every transform argument. |
| `-c C` | Set the positive clipping magnitude for $\mathrm{Im}\thinspace\Sigma$ in DMFT mode. Default: $c_{\min}\simeq1.4917\times10^{-154}$. |
| `-t T` | Set the QAG direct/singularity-subtracted threshold. Default: $10^{-3}$. |
| `-a A`, `--epsabs A` | Set the absolute QAG tolerance. Default: $10^{-14}$. |
| `-r R`, `--epsrel R` | Set the relative QAG tolerance. Default: $10^{-10}$. |
| `--workspace-limit N` | Set each QAG worker's positive workspace subdivision limit. Default: `1000`. |
| `--quadrature-rule RULE` | Select QAG Gauss-Kronrod rule `15`, `21`, `31`, `41`, `51`, or `61`. Default: `15`. |
| `--gsl-error-policy POLICY` | Handle QAG failures with `ignore`, `warn`, or `fail`. Default: `warn`. |
| `-f F` | Set the absolute frequency-label tolerance in DMFT mode. Default: $10^{-6}$. |

Use either `-s` or `-B`; if both are present, the last one takes effect. They
configure only the built-in density and do not rescale data loaded with `-d`.
The shifts affect $z$, not the integration energy $E$ or the factor $E^n$.
Verbose diagnostics are written to standard error and never mix with numeric
standard output.

`--algorithm` is deliberately long-only. The short option `-a` remains an
alias for `--epsabs`, not an algorithm selector; `-r` remains an alias for
`--epsrel`. Explicit QAG controls (`-t`, `-a`/`--epsabs`,
`-r`/`--epsrel`, `--workspace-limit`, `--quadrature-rule`, or
`--gsl-error-policy`) are silently ignored with `--algorithm analytic`. Their
values are still parsed and must satisfy each option's individual constraints,
but QAG-specific combinations are not validated in analytic mode.

Malformed options, invalid numeric arguments, and positional argument counts
other than 1, 2, or 4 produce a nonzero exit status. Help and version requests
exit successfully without requiring positional arguments.

## Density Of States

### Built-in semicircular density

The default is the normalized semicircular, or Bethe-lattice, density

$$
\rho_B(E)=
\begin{cases}
\displaystyle\frac{2}{\pi B^2}\sqrt{B^2-E^2}, & |E|<B,\\
0, & |E|\ge B.
\end{cases}
$$

The default half-bandwidth is $B=1$. Internally, the scale is $s=1/B$ and the
same density is evaluated as

$$
\rho_B(E)=\frac{2s}{\pi}\sqrt{1-(Es)^2}.
$$

### Tabulated density

A file selected with `-d` contains two whitespace-separated numeric columns:

```text
E rho(E)
```

Each nonblank physical line must contain exactly one two-field record. Blank
lines are skipped. Headers, comments, partial records, extra fields,
nonnumeric values, and nonfinite values are rejected with a filename and line
number.

Records are sorted by energy after loading. The implementation constructs one
GSL interpolant through the supplied density values and materializes its
intervalwise polynomial coefficients. QAG evaluates the selected interpolant;
the analytic algorithm uses the coefficients directly, as does the reported
DOS integral. `linear` is piecewise linear and requires at least two points;
`cspline` is a natural cubic spline and requires at least three points; `akima`
is a local piecewise-cubic interpolant and requires at least five points;
`steffen` is a monotonicity-preserving piecewise-cubic interpolant and requires
at least three points. The default is `cspline`. The interpolant is zero outside
the tabulated interval `[Emin,Emax]`, which lies within the symmetric enclosing
interval

$$
[-B,B],\qquad B=\max(|E_{\min}|,|E_{\max}|).
$$

Under the default QAG algorithm, integration is performed over this full
`[-B,B]` interval and every evaluation outside `[Emin,Emax]` returns zero.
Each polynomial interval is integrated in its own normalized local coordinate,
so narrow intervals remain representable and are sampled independently. The
analytic algorithm integrates the same materialized interval polynomials,
which represents the same zero extension.

The data are not normalized automatically. In verbose mode, `hilb` reports the
analytic integral of the interval polynomials and checks that it is finite.
Energies must be finite and strictly increasing after sorting; duplicate
energies are rejected, and the overall width $E_{\max}-E_{\min}$ must be
finite. `cspline` and `akima` can overshoot between samples and do not preserve
positivity. `steffen` stays within each interval's endpoint range and therefore
preserves positivity of nonnegative samples, at the cost of a possibly
discontinuous second derivative and a more conservative shape near extrema.

For an energy-weighted transform, interpolation is performed first:

$$
g(E)=E^n S_\rho(E).
$$

The analytic algorithm forms this numerator by multiplying every interval
polynomial by the power exactly; QAG evaluates the same product at its sampling
points. Both are intentionally different from constructing a spline through
the weighted samples $E_i^n\rho(E_i)$.

## Numerical Algorithm

Write the effective, possibly complex numerator as

$$
g(E)=E^n\rho(E)=g_r(E)+ig_i(E).
$$

### Algorithm selection

The executable accepts `--algorithm qag|analytic`; there is no short algorithm
option. QAG is the default for both the built-in semicircular density and a
tabulated density. The analytic algorithm requires `-d` and is unavailable for
the built-in density. It uses the existing piecewise-polynomial transform
described below. QAG controls are valid for built-in and tabulated QAG alike,
and are accepted but silently ignored by the analytic algorithm.

### Analytic tabulated algorithm

With `--algorithm analytic -d FILE`, and in the tabulated C++ interfaces, the
selected GSL interpolant is represented as a polynomial on every input
interval. The transform of each weighted polynomial is evaluated analytically
using polynomial division and complex logarithms. A global subtraction of the
interpolant at $\mathrm{Re}\thinspace z$ stabilizes arguments close to the real axis;
compensated summation combines the intervals, and a moment expansion avoids
loss of precision far from the tabulated support. Ambiguous cancellation in
the moments is resolved with wider or exact arithmetic before the result is
narrowed to the public numeric type.

The exact far-field tier, `exact_global_moment`, prepares each interval
polynomial in the normalized global coordinate
`t = (E-Emin)/(Emax-Emin)` using exact-rational affine Horner substitution.
It then computes successive moments from exact endpoint-power integrals of
`t^(k+j)`, rather than repeatedly expanding the kth global power in each local
coordinate. Native/wide accumulation, promotion and fallback thresholds, and
tail-convergence criteria are unchanged. Physical H1 still directly transforms
the energy-weighted polynomial; it never subtracts mass from `z*H0`.

For `N` intervals, at most `d` coefficients per interval, and `K` moments,
exact-tier arithmetic work is `O(N*d^2 + N*K*d)` instead of `O(N*d*K^2)`.
Its auxiliary cache storage is `O(N*d+N)` instead of `O(N*K)`, in addition to
the unchanged `O(K)` moment prefix. These counts exclude rational bit-size
growth and do not promise a speedup for every high-degree input. The cache
still grows the same moment prefix under a mutex; polynomial copies share it,
while a newly energy-weighted polynomial starts with a fresh cache.

This path performs no adaptive quadrature and allocates no GSL integration
workspace. Explicit QAG threshold, tolerance, workspace, quadrature-rule, and
error-policy options are therefore silently ignored. The transform still
requires a nonzero imaginary part as described under
[Identities And Limitations](#identities-and-limitations).

### QAG for built-in, tabulated, and callable densities

For the built-in semicircular density, a tabulated density under the default
QAG algorithm, and arbitrary callable C++ interfaces, the real and imaginary
parts of the transform are integrated separately. The algorithm switches
between direct adaptive quadrature and a singularity-subtracted form according
to the magnitude of $y=\mathrm{Im}\thinspace z$.

A tabulated QAG calculation treats every polynomial interval as a separate
local-coordinate partition. For small $|y|$, the weighted polynomial value
nearest $\mathrm{Re}\thinspace z$ is subtracted on each interval and its constant
transform is restored with complex logarithms. This removes the narrow pole
before quadrature without converting close knots through a global coordinate.
Component error estimates are rescaled, summed across all intervals, and
compared with the requested tolerance for the final transform. Local QAG
statuses are included in diagnostics only when that global target is missed.

#### Direct quadrature

Normally, when $|y|\ge T$, the defining integral is evaluated directly, where
$T$ is set by `-t` and defaults to $10^{-3}$. The direct path is also used for
extremely far arguments outside the band when ordered logarithmic transformed
limits cannot be represented. With $z=x+iy$, the two real integrands are

$$
\mathrm{Re}\thinspace\frac{g(E)}{z-E}
=\frac{g_r(E)(x-E)+g_i(E)y}{(x-E)^2+y^2},
$$

$$
\mathrm{Im}\thinspace\frac{g(E)}{z-E}
=\frac{-g_r(E)y+g_i(E)(x-E)}{(x-E)^2+y^2}.
$$

Each is integrated over `[-B,B]` with GSL `gsl_integration_qag` using the
selected Gauss-Kronrod rule. The default is the 15-point rule. Tabulated QAG
instead maps each spline interval to `[0,1]`, includes its physical width in the
integrand, and combines the interval results with compensated summation.

#### Small imaginary part

For the built-in and callable paths, when $|y|<T$, direct quadrature would need
to resolve a narrow structure near $E=x$. The implementation instead subtracts
the complete weighted numerator at that point:

$$
H_n(z)=
\int_{-B}^{B}\frac{g(E)-g(x)}{z-E}\thinspace dE+g(x)Q(z),
$$

where the constant part is integrated analytically,

$$
Q(z)=\int_{-B}^{B}\frac{dE}{z-E}=Q_R+iQ_I,
$$

$$
Q_R=\frac{1}{2}\log\frac{(B+x)^2+y^2}{(B-x)^2+y^2},
$$

$$
Q_I=\arctan\frac{x-B}{y}-\arctan\frac{x+B}{y}.
$$

For complex $g(x)=a+ib$, the analytic contribution is assembled as

$$
\mathrm{Re}[g(x)Q]=aQ_R-bQ_I,
\qquad
\mathrm{Im}[g(x)Q]=aQ_I+bQ_R.
$$

The remaining integral is rescaled with

$$
W=\frac{E-x}{|y|},
$$

split into its positive and negative parts, and transformed again with

$$
W=\pm e^r,\qquad dE=|y|e^r\thinspace dr.
$$

This logarithmic coordinate supplies more integration points near the narrow
feature. When $x$ is inside the band, the lower limit $r=-\infty$ is truncated
to `-36.8`, for which $e^r$ is approximately $10^{-16}$.

### QAG settings

The executable uses these defaults for both built-in and tabulated QAG:

| Setting | Value |
| --- | ---: |
| GSL routine | `gsl_integration_qag` |
| Local rule (`--quadrature-rule`) | `15` |
| Workspace subdivision limit (`--workspace-limit`) | `1000` per worker |
| Absolute tolerance (`-a`, `--epsabs`) | $10^{-14}$ |
| Relative tolerance (`-r`, `--epsrel`) | $10^{-10}$ |
| GSL error policy (`--gsl-error-policy`) | `warn` |
| Direct/subtracted threshold (`-t`) | $\lvert\mathrm{Im}\thinspace z\rvert=10^{-3}$ |

The rule can be `15`, `21`, `31`, `41`, `51`, or `61`; its number is the number
of Kronrod points used on each adaptive subinterval. Higher-order rules can be
more efficient for smooth integrands, while lower-order rules can better focus
adaptive subdivision around local difficulties. The workspace limit bounds
the number of stored subintervals in each worker's workspace. Tolerances must
be finite and nonnegative and must form a combination accepted by GSL.

The callable C++ `hilbert_transform` interface exposes `lim_direct`, `epsabs`,
and `epsrel`. An overload accepting an `integrator&` lets callers select the
workspace, rule, and policy and reuse the workspace. The executable uses one
workspace per actual QAG worker for either density source. The overload taking
a `PiecewisePolynomial` and an explicit $B$ requires the polynomial support to
lie within `[-B,B]`.

The GSL global error handler is disabled. A nonzero QAG status or a nonfinite
result or error estimate is handled by `--gsl-error-policy`: `ignore` silently
retains GSL's returned result, `warn` retains it and writes at most one summary
line to standard error with counts and the first failure, and `fail` aborts
with a nonzero exit status. Input errors and unrelated runtime errors remain
fatal under every policy.

## Parallel Execution

Every command-line output point is independent. `-j N` or `--jobs N` requests
up to `N` positive workers. If neither form is present, `hilb` validates the
entire comma-separated `OMP_NUM_THREADS` value as a list of positive integers
and uses its first value. Thus `OMP_NUM_THREADS=8` and
`OMP_NUM_THREADS=8,4` both request eight workers, while a malformed or
nonpositive value anywhere in the list is an error. If the variable is unset,
one worker is requested. An explicit jobs option takes precedence over the
environment. The verbose configuration report shows the requested count and
whether it came from the option, environment, or built-in default.

The actual worker count is

$$
N_{\mathrm{workers}}=\min(N_{\mathrm{requested}},N_{\mathrm{points}}).
$$

Each actual QAG worker owns a separate GSL integration workspace; analytic
workers need none. Every selected input file, including a tabulated DOS, an
argument file, or paired DMFT files, is staged before workers start. Parallel
scheduling does not change output order: rows and labels are emitted
deterministically in input order.

The worker pool is an internal command-line implementation detail. No public
batch API is added. Existing scalar C++ APIs remain synchronous and emit no
CLI progress, timing, or performance reports; their existing numerical-error
policy behavior is unchanged.

## Timing

Only successful runs that write transform data to regular files report timing.
This comprises single-point and argument-file modes with `-o FILE`, and DMFT
mode when both output destinations are regular files. The report is written to
standard output after all required output writes have succeeded:

```text
Time elapsed: 1.234 s
```

The wall time includes command parsing, input staging, density/interpolant
setup, transformation, and output-file writing. With `-v` or `-vv`, a second
line reports wall time, process CPU time, effective parallelism (CPU time divided
by wall time), throughput, the actual worker count, and the selected algorithm:

```text
Performance: wall=1.234s cpu=2.100s effective_parallelism=1.70178x throughput=810.373 points/s workers=4 algorithm=qag
```

The `workers` field is the actual count after capping by the number of points,
not the requested count. If process CPU time is unavailable, the relevant
fields are `cpu=n/a effective_parallelism=n/a`. Effective parallelism describes
observed CPU use and is not a speedup measurement against a separate serial
run.

No timing is emitted when transform data go to standard output, including when
`-o` is omitted or `-o /dev/stdout` is used. A DMFT run involving
`/dev/stdout` likewise emits no timing report. Failed calculations or output
writes do not report timing.

## Identities And Limitations

If

$$
\mu_k=\int_{-B}^{B}E^k\rho(E)\thinspace dE,
$$

then the weighted transforms satisfy the useful recurrence

$$
H_{n+1}(z)=zH_n(z)-\mu_n.
$$

This also shows why $H_n$ is not simply $z^nH_0$.

Numerical limitations include:

- Values with $|\mathrm{Im}\thinspace z|<c_{\min}$ are conservatively rejected by the
  public API. `hilb` does not expose a real-axis principal-value mode.
- Large powers can overflow or underflow in $E^n$ and can amplify cancellation
  in the integral.
- The clipping magnitude and QAG direct/subtracted threshold are absolute
  energy scales and are not scaled with the bandwidth. The absolute QAG
  tolerance has the units of the transformed integral; the relative tolerance
  is dimensionless.
- QAG singularity subtraction assumes that $g(E)$ is sufficiently smooth near
  $E=x$. Discontinuous callable densities and zero-extension jumps at
  tabulated-support endpoints are difficult cases.
- Descriptive headers and comments are not part of the numeric input grammar.
