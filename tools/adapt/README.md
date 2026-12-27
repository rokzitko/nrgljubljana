# `adapt`

`adapt` calculates the representative energies of the logarithmic discretization for a tabulated hybridization function $\Gamma(\omega)$, on the usual fixed mesh or on a mesh adapted to $\Gamma(\omega)$. Positive and negative frequencies need separate calls. `nrgchain`, the initializers and `instantiate` calculate the Wilson chain from the resulting tables.

## Example

For the semicircular $\Gamma(\omega)=0.1\sqrt{1-\omega^2}$:

```sh
awk 'BEGIN { n = 2000
  for (i = -n; i <= n; i++) if (i != 0) {
    w = i / n; print w, 0.1 * sqrt(1 - w * w) } }' > Delta.dat
cat > param <<EOF
[param]
Lambda=2
band=asymode
dos=Delta.dat
EOF
adapt P && adapt N
```

The tables are `FSOL.dat` for $\omega>0$ and `FSOLNEG.dat` for $\omega<0$. Their last row is `30 0.72134752...`: if $\Gamma$ is constant near $\omega=0$, $f(x)$ tends to $(1-\Lambda^{-1})/\ln\Lambda$. Next run [`nrgchain`](../nrgchain/README.md#example) or [`nrginit++`](../../docs/docs/nrginit-workflow.md#tabulated-hybridization).

In scripts check the exit status, as with `adapt P && adapt N && nrgchain`, so that tables of an earlier calculation are not used.

## Input

The input is a text file with two columns, the energy $\omega$ and the hybridization function $\Gamma(\omega)\ge0$, both in the energy units of the calculation. The file name is the parameter `dos` (default `Delta.dat`). Here $\Gamma(\omega)=-\mathrm{Im}\thinspace\Delta(\omega+i0^+)=\pi\rho(\omega)\lvert V(\omega)\rvert^2$, without a factor $1/\pi$. Only the shape of $\Gamma$ enters the representative energies; its integral `theta` is computed by `nrgchain`.

One file contains both branches: `adapt P` uses the rows with $\omega>0$ and `adapt N` the rows with $\omega<0$. The band extends from $-D$ to $D$, where $D$ is the parameter `bandrescale`. Values beyond $\pm D$ are not used; inside the band the function is continued with its last tabulated value.

Format of the table:

- Two numbers per line, separated by blanks. Further columns are ignored. The order of the lines is arbitrary.
- Comments are whole lines with `#` in the first column. Empty lines are allowed, lines that contain only blanks are not.
- A line with $\omega=0$ is ignored. $\Gamma(0^\pm)$ is the value at the innermost energy of each side. For a pseudogap or a sharp structure at $\omega=0$ the table must therefore
  reach below the lowest energy of the chain, best on a logarithmic mesh.
- A negative $\Gamma$, however small, stops the program (`Negative y found.`). Set the values of the order $-10^{-12}$ that an analytic continuation or a DMFT loop
  produces to zero. Two equal energies, commas and Fortran exponents such as `1.0D-01` are also errors.
- Both sides need a positive weight (`Density must have positive finite spectral weight in [0,1].`). For a bath with states only above or only below the Fermi level use
  [`mixchain`](../mixchain/README.md) with `channels=1`, or `band=dmft` in the initializers.

`mixchain` and the symplectic modes of `instantiate` are stricter: exactly two columns and increasing energies.

## Output

`adapt P` writes `FSOL.dat`, and `adapt N` writes `FSOLNEG.dat`, with the columns $x$ and $f(x)$. With `adapt=true` the mesh $g(x)$ is written to `GSOL.dat` and `GSOLNEG.dat`. The tables contain these coefficients, not the energies. Without a [hard gap](#bounded-hardgap) the boundaries of the intervals and the representative energies are, in units of the half-bandwidth,

$$
\epsilon(x) = g(x)\Lambda^{2-x}, \qquad
E(x) = f(x)\Lambda^{2-x}.
$$

Here $x=j+z$, where $j=1,2,3,\ldots$ is the index of the interval and $z\in[0,1]$ is the twist, so one table serves all twists. The guiding function $\epsilon(x)$ defines the boundaries of the intervals; on the fixed mesh $g(x)=1$. $E(x)$, called `Eps` in the output of the program, is the energy assigned to an interval. Both are positive on both frequency branches.

The first line contains the parameters on which the table depends besides $\Gamma(\omega)$; `boundary` is zero without a hard gap:

```text
# Lambda=2 bandrescale=1 adapt=false boundary=0
```

`nrgchain`, the initializers and `loadg=true` compare this line with their own parameters and stop if a value differs. They accept a table without this line.

A table is written under a temporary name and renamed after the calculation has been completed. If `adapt` fails, it leaves no part of a table. An existing file from an earlier calculation remains, and
the program prints `adapt: the existing file FSOL.dat belongs to an earlier calculation`. A symbolic link at the destination is replaced, not followed.

## Parameters

`adapt` reads the block `[param]`, [less strictly](../README.md#parameter-file) than `nrg`:

| Parameter | Default | Meaning |
| --- | --- | --- |
| `Lambda` | `2` | Discretization parameter $\Lambda>1$. |
| `bandrescale` | `1` | Half-bandwidth $D$. |
| `dos` | `Delta.dat` | Table of $\Gamma(\omega)$. |
| `density_interpolation` | `linear` | `linear` or `steffen`; see [below](#density-interpolation). |
| `adapt` | `false` | `true` adjusts the mesh to the function $\Gamma(\omega)$. |
| `f_method` | `integral` | Method for the representative energies, `integral` or `ode`; see [which method to use](#which-method-to-use). |
| `hardgap`, `boundary` | `false`; required with `hardgap=true` | See [bounded hardgap](#bounded-hardgap). |
| `xmax` | `30` | Last value of $x$. The default is sufficient for a band without a gap: the following programs use the last value of $f$ also for larger $x$. A nonzero hard gap requires at least `z+mMAX+1` for the largest twist, where `mMAX` is the parameter of `nrgchain` (default `2*Nmax`). |
| `outputstep` | `1/64` | Step of $x$ in the output. |
| `loadg` | `false` | Read `GSOL.dat` or `GSOLNEG.dat` instead of computing the mesh. |
| `allowed_error` | `1e-10` | Error allowed in one step of the differential equation, and default relative tolerance of the integral method. |
| `dx_fine`, `dx_fast`, `xfine` | `1e-5`, `1e-4`, `5` | Integration step of the differential equations for $x<$ `xfine` and for larger $x$. Not used by the integral method on the fixed mesh. |
| `max_subdiv` | `10` | Largest number of halvings of the step. |
| `max_abs` | `100` | Stop if $\lvert f\rvert$ exceeds this value. The program prints `Terminating!`, keeps the shorter table and exits with status 0. With a nonzero hard gap this is an [error](#bounded-hardgap). |
| `secant_eps`, `secant_factor`, `secant_max_iter` | `1e-4`, `1e-7`, `10` | Shooting method for the adaptive mesh: tolerance, relative shift of the starting value, largest number of iterations. |

The parameter `z` is not used.

## Command line

```text
adapt [-h|--help] [-v|-vv] [--flat GG] [--integral] [--epsabs VALUE]
      [--epsrel VALUE] [--workspace-limit N]
      [--gsl-error-policy ignore|warn|fail] [P|N] [param_filename]
```

- `P`, `POS`, or `POSITIVE` selects positive frequencies. This is the default.
- `N`, `NEG`, or `NEGATIVE` selects negative frequencies. Lower case is also accepted, so a parameter file cannot be called `p` or `n`.
- `param_filename` selects the parameter file. The default is `param`.
- `--flat GG` uses the constant positive hybridization $\Gamma(\omega)=GG$ without reading `Delta.dat`.
- `--integral` selects the integral method for the representative energies, overriding `f_method`.
- `--epsabs VALUE` sets the absolute tolerance of the integral method. Default: `0`.
- `--epsrel VALUE` sets its relative tolerance. Default: `allowed_error`.
- `--workspace-limit N` sets the workspace of its quadrature routine; `N` must be at least `3`. Default: `1000`.
- `--gsl-error-policy POLICY` selects `ignore`, `warn`, or `fail` for [failures of the quadrature](../README.md#integration). Default: `fail`.
- `-v` writes the parameters in use to standard error.
- `-vv` additionally enables very verbose diagnostics.
- `-V` or `--version` prints the project version and exits immediately.
- `-h` or `--help` prints the command synopsis.

Options and positional arguments may be given in either order. Input and output paths are relative to the working directory. Examples:

```sh
adapt P
adapt N custom.param
adapt --flat 0.01 N custom.param
adapt --integral P
```

The tolerances must be finite and nonnegative; with `epsabs=0` the relative tolerance must be at least $2.2\times10^{-16}$. The four options for the quadrature do not affect the differential equations. `allowed_error` must be positive and finite even if `--epsrel` is given, because it still controls the differential equation for the adaptive mesh.

Sample parameter files are under `test/tools/adapt`.

## Which method to use

**Use the integral method**, the default. The differential equation (`f_method=ode`) reproduces tables of earlier versions. It has two limitations:

- **It cannot cross an interval with $\Gamma(\omega)=0$**: a gap, a hole inside the band, or a band that ends below `bandrescale`. `adapt` then prints
  `Tolerance criterium not satisfied.`, exits with status 1 and writes no table.
- **Its error is proportional to $\Lambda^x$ and depends on the shape of the band.** For $\Lambda=2$ and a semicircular band on the fixed mesh the relative error is
  $3\times10^{-4}$ at $x=30$ and 27 % at $x=40$; at $x=45$ the result is negative. If $\Gamma(\omega)$ has steps, the error is larger: for a band that ends at $\lvert\omega\rvert=0.2D$, with a negligible $\Gamma=10^{-10}$ beyond, it is 1 % at $x=10$, and $f(x)$ is negative from $x=17$, below the
  default `xmax`. On the adaptive mesh the two methods differ by $2\times10^{-5}$ at $x=30$ for $\Lambda=2$ and by 6 % for $\Lambda=2.5$ in the tests `adapt1` and `adapt5_Lambda`. `adapt` returns status 0 in all these cases. `nrgchain` and the initializers stop at a
  negative value with `Representative energies must be positive and finite`; none of them detects smaller errors.

With `adapt=true` the mesh $\epsilon(x)$ itself is the solution of a differential equation, also with the integral method. **The adaptive mesh therefore requires $\Gamma(\omega)>0$ in the whole band, including the band edge.**
Otherwise, e.g. for a semicircular band, `adapt` stops with `Density interpolation argument must be finite.` Use the fixed mesh, or [`mixchain`](../mixchain/README.md), whose adaptive mesh does not have this limitation. An error of
$\epsilon(x)$ only shifts the limits of the intervals: the integral method calculates $f(x)$ for the mesh that is written to `GSOL.dat`.

If the band ends below `bandrescale`, it is better to set `bandrescale` to the true half-bandwidth.

## Density interpolation

`density_interpolation` selects how $\Gamma(\omega)$ is interpolated between the tabulated points: `linear` (the default) or `steffen`, a piecewise cubic function that preserves the shape of the data. With both, $\Gamma$ remains nonnegative between nonnegative points. Cubic-spline and Akima interpolation are not accepted, because they can overshoot below zero. Outside the tabulated range $\Gamma$ keeps the value of the last point. The weights are the exact integrals of the interpolating function.

`steffen` requires at least three different energies on each frequency branch, including the point that the program adds at $\omega=0$.

Use the same `density_interpolation` for `adapt P`, `adapt N`, and `nrgchain`. Regenerate `GSOL*` and `FSOL*` after changing it, because those files do not record it. `nrginit` always interpolates linearly.

## Bounded hardgap

If $\Gamma(\omega)$ vanishes around $\omega=0$, set `hardgap=true` and `boundary`, the gap edge divided by $D$. Without them only the few intervals outside the gap have weight, and
`nrgchain` stops with `Lanczos breakdown at n=...: non-positive squared hopping`; a larger `preccpp` does not help.

```ini
adapt=false
hardgap=true
boundary=0.25
xmax=6
max_abs=100
```

`boundary` is a number $b\in(0,1)$ and not an energy: with $D$ = `bandrescale` the gap edges are at $\pm bD$ in the units of the table. `hardgap=true` with
`boundary=0` is the same as `hardgap=false`. A nonzero gap requires the fixed mesh and the integral method. With `adapt=true`, or with `f_method=ode` but without `--integral`, the program stops before it writes a file.

The intervals accumulate at the gap edge:

$$
\epsilon(x)=
\begin{cases}
1, & x\le2,\\
b+(1-b)\Lambda^{2-x}, & x>2.
\end{cases}
$$

The definition $E(x)=f(x)\Lambda^{2-x}$ does not change. $E(x)$ thus already contains the gap; do not add it again. In both tables it is a positive energy in units of $D$.

**Length of the table.** $E(x)$ tends to $b$, so $f(x)$ grows as $\Lambda^x$. For a constant $\Gamma$ outside the gap, with $C=(1-\Lambda^{-1})/\ln\Lambda$, the exact solution is

$$
E(x)=b+(1-b)\left[2-x+\frac{1-\Lambda^{1-x}}{\ln\Lambda}\right]
\quad (1\le x\le2), \qquad
f(x)=b\Lambda^{x-2}+(1-b)C \quad (x\ge2).
$$

Long chains therefore need a larger `max_abs`: for `boundary=0.2` and $\Lambda=2$ the default is exceeded at $x\approx11$. If $f(x)$ exceeds `max_abs` before `xmax`, `adapt` stops with an error that gives `x_last`, `xmax`, and
`max_abs`, and writes no table. Increase `max_abs` or reduce `xmax`.

**Conditions.** `adapt` stops with an error if one of these conditions is not satisfied for $x>1$:

- The edges of the interval satisfy $b<\epsilon(x+1)<\epsilon(x)\le1$ in double precision. For $1<x<2$ the upper
  edge is 1 and the lower edge is $b+(1-b)\Lambda^{1-x}$. For large $x$ the edges near $b$ become equal, so the table cannot be arbitrarily long: for $b=0.25$ and $\Lambda=2$ the limit is $x\approx50$. Reduce `xmax`.
- $E(x)$ is finite and strictly inside the interval. It may be on an edge only if the interval has exactly zero weight. A value outside the interval is not moved to its edge.

The first row, $f(1)=1/\Lambda$ or $E(1)=1$, is the starting value; the interval at $x=1$ has zero width.

## Method

In the formulas below $\rho$ denotes $\Gamma$ on one frequency branch; a constant factor cancels. Let

$$
W(\omega)=\int_0^\omega \rho(u)\thinspace du
$$

be the cumulative weight, and let

$$
w(x)=W(\epsilon(x))-W(\epsilon(x+1))
$$

be the weight of one discretization interval.

### Differential equation

The algorithm of the original paper solves

$$
\frac{dE(x)}{dx}=-\frac{w(x)}{\rho(E(x))}, \qquad E(1)=1.
$$

`adapt` integrates the equivalent equation for $f(x)$ with a fourth-order Runge-Kutta method and estimates the local error with a second-order Heun step. If the error exceeds `allowed_error`, it halves the step, at most `max_subdiv` times; then it accepts the step without a message.

### Integral method

The representative energy is also given directly:

$$
E(x)=W^{-1}\left[\int_x^{x+1}W(\epsilon(x'))\thinspace dx'\right].
$$

This follows from $\rho(E)dE/dx=dW(E)/dx=-w(x)$ and
$d[\int_x^{x+1}W(\epsilon(x'))dx']/dx=-w(x)$, because both sides have the same limit at the accumulation point of the mesh. Each $x$ is calculated independently, so errors do not accumulate.

$W$ is normalized by $W(1)$, which does not change the result. The integral is evaluated with the routine CQUAD of GSL, and $W^{-1}$ by bisection. Where $\rho$ is exactly zero in a range of energies, $W$ is constant and the inverse is not unique; the upper edge of this range is used. The program prints `max_error`, the largest estimated absolute error of the integral of the normalized $W$.

### Accuracy for a flat band

For a flat band, $\rho(\omega)=\rho_0$, the cumulative weight is $W(\omega)=\rho_0\omega$. On the fixed mesh, $\epsilon(x)=\Lambda^{2-x}$ for $x\ge2$, so the representative energy is known exactly and is independent of $\rho_0$:

$$
E_{\rm exact}(x)
= W^{-1}\left[\int_x^{x+1}W(\epsilon(x'))\thinspace dx'\right]
= \frac{1-\Lambda^{-1}}{\ln\Lambda}\Lambda^{2-x}.
$$

For $\Lambda=2$ this gives

$$
E_{\rm exact}(x)=\frac{2^{1-x}}{\ln 2}, \qquad
f_{\rm exact}(x)=\frac{1}{2\ln 2}=0.7213475204444817.
$$

The table compares `adapt --flat 1 P` with `f_method=ode` and `f_method=integral`, for `adapt=false` and the default values of `outputstep`, `xfine`, `dx_fine`, `dx_fast` and `allowed_error`.

| $x$ | Mesh scale $\epsilon(x)/D=2^{2-x}$ | Exact $E(x)/D$ | $E(x)/D$, `ode` | $E(x)/D$, `integral` | $\lvert E_{\rm ODE}-E_{\rm integral}\rvert/E_{\rm exact}$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| $10$ | $3.906250000000\times10^{-3}$ | $2.817763751736\times10^{-3}$ | $2.817763751453\times10^{-3}$ | $2.817763751736\times10^{-3}$ | $1.00567\times10^{-10}$ |
| $20$ | $3.814697265625\times10^{-6}$ | $2.751722413805\times10^{-6}$ | $2.751722130434\times10^{-6}$ | $2.751722413805\times10^{-6}$ | $1.02979\times10^{-7}$ |
| $30$ | $3.725290298462\times10^{-9}$ | $2.687228919731\times10^{-9}$ | $2.686945548992\times10^{-9}$ | $2.687228919731\times10^{-9}$ | $1.05451\times10^{-4}$ |
| $40$ | $3.637978807092\times10^{-12}$ | $2.624246991925\times10^{-12}$ | $2.340876252217\times10^{-12}$ | $2.624246991925\times10^{-12}$ | $1.07982\times10^{-1}$ |

At these points the integral method agrees with the exact result to the 16 digits of the output (relative error below $10^{-15}$). The differential equation has an approximately constant absolute error of $2.83\times10^{-13}D$. Relative to $E(x)$ it is negligible at $x=10$, but about 10.8 % at $x=40$.

## References

- Rok Zitko, "Adaptive logarithmic discretization for numerical renormalization group methods", *Computer Physics Communications* **180**, 1271-1276 (2009).
- Rok Zitko and Thomas Pruschke, "Energy resolution and discretization artefacts in the numerical renormalization group", *Physical Review B* **79**, 085106 (2009).

## Acknowledgements

The `adapt` solver was developed during the author's stay at the Institute for Theoretical Physics, University of Goettingen, Germany. Fruitful discussions with Prof. Thomas Pruschke, computer support by GWDG, and support by the German Science Foundation through SFB 602 are acknowledged.
