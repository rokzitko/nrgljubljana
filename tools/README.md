# Options common to several tools

The [tools guide](../docs/docs/tools.md) explains which program to use for a task, and the `README.md` in the directory of a program describes
its input and options. This page describes the options that have the same meaning in several programs, and their default values.

## Options

| Option | Tools | Meaning |
| --- | --- | --- |
| `-v` | C++ tools | Print the parameters in use and diagnostics to standard error. |
| `-vv` | C++ tools | Also print detailed diagnostics where available. |
| `-V`, `--version` | C++ tools | Print the version of NRG Ljubljana and exit. |
| `--algorithm ALGORITHM` | `hilb`, `kk` | Select adaptive quadrature (`qag`, default) or the analytic transform of the interpolant (`analytic`). `kk` has the short form `-a`; `hilb -a` instead sets `epsabs`. |
| `-i METHOD`, `--interpolation METHOD` | `hilb`, `kk`, `integ`, `resample` | Select the [interpolation](#interpolation) `linear`, `cspline`, `akima`, or `steffen`. |
| `-j N`, `--jobs N` | `broaden`, `hilb`, `kk` | Set the number of [threads](#threads-and-elapsed-time). |
| `--epsabs VALUE`, `--epsrel VALUE` | `hilb`, `kk`, `integ`, `adapt`, `mixchain` | Set the absolute and the relative tolerance of the [quadrature](#integration). |
| `--workspace-limit N` | `hilb`, `kk`, `integ`, `adapt`, `mixchain` | Set the largest number of subintervals. |
| `--quadrature-rule RULE` | `hilb`, `kk`, `integ` | Select the Gauss-Kronrod rule `15`, `21`, `31`, `41`, `51`, or `61`. |
| `--gsl-error-policy POLICY` | `hilb`, `kk`, `integ`, `adapt`, `mixchain` | Select `ignore`, `warn`, or `fail` for a quadrature that misses its tolerance. |

The C++ tools are `adapt`, `binavg`, `broaden`, `bw`, `diag`, `h5write`, `hilb`, `instantiate`, `intavg`, `integ`, `kk`,
`matrix`, `mats`, `mixchain`, `nrgchain`, `resample`, `specmoments`, `tdavg` and `unitary`. The options `-v`, `-vv` and
`-V` are not available in `nrg-selfenergy`, `autotune`, `paramupdate` and the scripts `integrate*`, which pass their arguments to
[`integ`](integ/README.md#commands-with-linear-interpolation).

With `-v`, `auto -> VALUE` marks a value derived from the input, from another parameter or from the environment. `-v` does not
change the numerical results.

## Default values

A dash means that the program does not have the option.

| Tool or mode | Interpolation | `epsabs` | `epsrel` | Workspace | QAG rule | Error policy |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| `hilb`, built-in density of states, `qag` (default) | - | `1e-14` | `1e-10` | `1000` per thread | `15` | `warn` |
| `hilb`, tabulated density of states, `qag` (default) | `cspline` | `1e-14` | `1e-10` | `1000` per thread | `15` | `warn` |
| `hilb`, tabulated density of states, `analytic` | `cspline` | - | - | - | - | - |
| `kk`, `qag` (default) | `akima` | `1e-12` | `1e-8` | `1000` per thread | `15` | `warn` |
| `kk`, `analytic` | `akima` | - | - | - | - | - |
| `integ` | `akima` | `1e-12` | `1e-8` | `1000` | `15` | `warn` |
| `resample` | `akima` | - | - | - | - | - |
| `nrgchain` | `linear` | - | - | - | - | - |
| `adapt` and `mixchain`, integral method | `linear` | `0` | `allowed_error` (`1e-10`) | `1000` | - | `fail` |

## Interpolation

| Method | Interpolant | Minimum number of points |
| --- | --- | ---: |
| `linear` | piecewise linear | 2 |
| `cspline` | natural cubic spline | 3 |
| `akima` | local piecewise cubic | 5 |
| `steffen` | piecewise cubic that preserves monotonicity | 3 |

`cspline` and `akima` can overshoot between the points, so the interpolant of a positive function can become negative. `steffen` stays between the
two values at the ends of each interval and keeps nonnegative data nonnegative, but its second derivative can be discontinuous, and it can flatten
an extremum between two points.

`adapt`, `nrgchain` and `mixchain` have no option `-i`. Set `density_interpolation` to `linear` or `steffen` in
the [parameter file](adapt/README.md#density-interpolation), with the same value for `adapt` and `nrgchain`: `adapt` calculates the
representative energies, and `nrgchain` the weights of the intervals. `nrginit` always interpolates linearly.

## Integration

`hilb`, `kk` and `integ` use the adaptive Gauss-Kronrod quadrature QAG of GSL, `integ` only for the Fermi integral at $T>0$. The rule is the number of
Kronrod points on each subinterval: a higher rule needs fewer subintervals for a smooth integrand. `adapt` and `mixchain`
use the CQUAD quadrature of GSL for the integral method, which has no choice of the rule. In `adapt`, `--epsrel` changes only the tolerance of
CQUAD, not the parameter `allowed_error` of the differential equation.

The tolerances must be finite and nonnegative. If `epsabs` is zero, `epsrel` must be at least $1.1\times10^{-14}$ for QAG and
$2.2\times10^{-16}$ for CQUAD. `--workspace-limit` must be at least 1 for QAG and 3 for CQUAD; each thread has its own subintervals.

`--gsl-error-policy` determines what happens if the quadrature misses its tolerance:

- `ignore` continues with the result without a message;
- `warn` continues with the result and prints a message to standard error, in `kk` one line for the whole grid;
- `fail` stops the program with a nonzero exit status.

Errors in the input, and results that fail a later check, stop the program for every choice.

## Threads and elapsed time

`broaden`, `hilb` and `kk` calculate the output points in parallel. `--jobs` takes precedence over `OMP_NUM_THREADS`. Without
`--jobs` the first value of `OMP_NUM_THREADS` is used; the variable must be a list of positive integers separated by commas, otherwise the program
stops. If it is not set, one thread is used. There are never more threads than output points. The results and their order do not depend on the number of threads.
In `broaden` the final convolutions are also parallel; the trapezoidal and cumulative integrals and the output are not.

After writing files, the three programs print `Time elapsed: ... s` to standard output. With `-v` a line `Performance:` follows, with the wall time, the
CPU time, their ratio (`effective_parallelism`), the number of points per second and the number of threads. `cpu=n/a effective_parallelism=n/a` means that the CPU time is not
available. Nothing is printed if the results themselves go to standard output.

## Parameter file

`adapt`, `nrgchain` and `mixchain` read `param` less strictly than `nrg`, `nrginit++` and `instantiate`:

- The line `[param]` must contain nothing else, not even a trailing blank or a Windows line ending. Otherwise the block is not found, and all parameters have their default values
  without a message.
- If a key is repeated, the last value is used. The other programs stop.
- Unknown keys are not reported. `Nmaxx=20` leaves `Nmax` at its default.
- `!expression` is not evaluated, and a comment after a value belongs to the value: `band=flat # test` selects a tabulated band.

`-v` prints the values in use.
