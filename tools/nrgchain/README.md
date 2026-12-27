# `nrgchain`

`nrgchain` calculates the scalar Wilson chain of one channel: the hopping coefficients `xi`, the onsite
energies `zeta`, and the hybridization weight `theta`. The bath is a tabulated hybridization function
$\Gamma(\omega)$ or a flat band. For a matrix-valued hybridization use [`mixchain`](../mixchain/README.md).

## Example

In a directory with `Delta.dat`, for instance that of the [`adapt` example](../adapt/README.md#example) with
$\Gamma(\omega)=0.1\sqrt{1-\omega^2}$:

```sh
cat > param <<EOF
[param]
Lambda=2
z=1
Nmax=30
band=asymode
dos=Delta.dat
EOF
adapt P && adapt N && nrgchain
```

`xi.dat` begins with 0.48774, 0.43402, and `theta.dat` contains 0.15708, i.e. $\int\Gamma(\omega)\thinspace d\omega=0.05\pi$.
For a flat band `adapt` is not needed: set `band=flat` and omit `dos`. The section on
[manual scalar chains](../../docs/docs/nrginit-workflow.md#manual-scalar-chains) uses the results in a calculation.

## Input

For a tabulated band `nrgchain` reads

- $\Gamma(\omega)$ from the file `dos` (default `Delta.dat`), in the energy units of the
  calculation and in the [format of `adapt`](../adapt/README.md#input);
- the representative energies `FSOL.dat` and `FSOLNEG.dat` calculated by `adapt`, and with `adapt=true` also the
  mesh `GSOL.dat` and `GSOLNEG.dat`.

[The first line of the tables](../adapt/README.md#output) contains `Lambda`, `bandrescale`, `adapt` and
`boundary`, and `nrgchain` stops if they differ from its own parameters. It does not contain the interpolation
method, and a change of $\Gamma(\omega)$ is not detected.

## Output

- `xi.dat`: hopping coefficients $\xi_0,\dots,\xi_{\mathtt{Nmax}}$, one per line; $\xi_n$ couples sites $n$ and $n+1$.
- `zeta.dat`: onsite energies $\zeta_0,\dots,\zeta_{\mathtt{Nmax}}$.
- `theta.dat`: hybridization weight of the intervals in the star, i.e. $\int\Gamma(\omega)\thinspace d\omega$ without $\lvert\omega\rvert \lt D\Lambda^{-(z+\mathtt{mMAX})}$.
- `de_pos.dat`, `de_neg.dat`, `du_pos.dat`, `du_neg.dat`: optional tables of the star. `de_pos` and `de_neg` contain the absolute values of its energies in units of the half-bandwidth, `du_pos` and `du_neg` the amplitudes.

`theta.dat` is written before `xi.dat` and `zeta.dat`. After an error in the tridiagonalization the latter can be those of an earlier run.

`xi` and `zeta` are in the energy units of the
calculation, i.e. they contain the half-bandwidth `bandrescale`. The initializers
read these files with `band=manual` and `tri=manual` and do not apply
`bandrescale` again. The hopping $V$ between the impurity and site zero follows
from $V^2=\Gamma_{\rm p}\theta/\pi$, where $\Gamma_{\rm p}$ is the parameter `Gamma`:

| Bath | `theta` | `Gamma` in `param` |
| --- | --- | --- |
| Table of $\Gamma(\omega)$ | $\int\Gamma(\omega)\thinspace d\omega$ | `1` |
| `band=flat` | 1 | $2D\Gamma$ |

See [imported coefficient tables](../../docs/docs/initializer-parameters.md#imported-coefficient-tables)
for baths with several channels.

## Usage

```text
nrgchain [options] [s|l] [parameter_file]
```

- `parameter_file` defaults to `param`.
- `s` calculates the star and saves it in the tables `de_*` and `du_*`, without tridiagonalization.
- `l` loads these tables and `theta.dat` and tridiagonalizes the star. It reads neither $\Gamma(\omega)$ nor the tables of `adapt`.
- `-v` writes the parameters in use and diagnostics to standard error.
- `-vv` increases verbosity further.
- `-V` or `--version` prints the project version.
- `-h` or `--help` prints the command synopsis.

`s` and `l` override `nrgchain_tables_save`,
`nrgchain_tables_load`, and `nrgchain_tridiag` in the parameter file. Without them,
`nrgchain_tables_save=true` and `nrgchain_tables_load=true` cannot be combined.

With `l`, each table must contain exactly `mMAX+1` finite values, the energies must be positive and the amplitudes
nonnegative, and the sum of the squared amplitudes must be 1 within $10^{-10}$. The interpolation and the mesh parameters have no effect.

## Parameters

`nrgchain` reads the block `[param]`:

| Parameter | Default | Meaning |
| --- | --- | --- |
| `Lambda` | `2` | Discretization parameter $\Lambda>1$. |
| `discretization` | | Ignored: `nrgchain` always uses the discretization `Z`. [Set `Z` also in the initializer](../../docs/docs/initializer-parameters.md#imported-coefficient-tables). |
| `z` | `1` | Twist parameter, $0<z\le1$. |
| `bandrescale` | `1` | Half-bandwidth $D$ in the energy units of the calculation. |
| `band` | required | `flat` needs no tables, and `dos` is then an error. `asymode` reads `dos` and `FSOL*.dat` in the working directory; `adapt` and `manual` have the same meaning. Not used if a saved star is read. |
| `dos` | `Delta.dat` | Table of $\Gamma(\omega)$. |
| `Nmax` | `0` | Index of the last site. The files have `Nmax+1` entries. `Tmin` is not used: set `Nmax` explicitly, otherwise the program stops with `mMAX must be greater than 0.` |
| `mMAX` | `max(80, 2*Nmax)`, with a hard gap `2*Nmax` | Index of the last interval of the star. Too small a value [gives a warning](../../docs/docs/initializer-parameters.md#number-of-intervals). For a band without a gap the `FSOL` tables may be shorter: their last value is used. If the calculation stops with "Representative energies must be positive and finite", the tables contain negative values, which `f_method=ode` of `adapt` produces at large $x$: [use `adapt --integral`](../adapt/README.md#which-method-to-use). |
| `xmax` | `30` | No effect: the extent of the tables is that of the files. |
| `adapt` | `false` | Adaptive mesh; reads `GSOL*.dat`. Must be `false` for `band=flat` and for a nonzero hard gap. |
| `density_interpolation` | `linear` | `linear` or `steffen`, [as in `adapt`](../adapt/README.md#density-interpolation). Use the same value in both programs, and run `adapt` again after a change. No effect for a flat band. |
| `hardgap`, `boundary` | `false`; required with `hardgap=true` | Required for a gapped band, otherwise `Lanczos breakdown`. See [bounded hard gaps](#bounded-hard-gaps). |
| `tridiag_method` | `rkpw` | `lanczos` or `rkpw`; see [tridiagonalization](#tridiagonalization). |
| `preccpp` | from `Nmax` and `Lambda` | Precision of the Lanczos method in bits. |
| `rescalexi` | `false` | Divide $\xi_n$ by the scale of the shell, $\Lambda^{1-z-n/2}(1-\Lambda^{-1})/\ln\Lambda$. The onsite energies are never divided. The solver and the initializers expect `false`. |
| `nrgchain_tables_save`, `nrgchain_tables_load`, `nrgchain_tridiag` | `false`, `false`, `true` | See [usage](#usage). `instantiate` requires `nrgchain_tridiag=true`. The old misspelling `nrgchains_tridiag` is read if `nrgchain_tridiag` is absent. |

The block is read [less strictly](../README.md#parameter-file) than by `nrg`: check the values with `-v`.

Before the tridiagonalization the program stops if a value of $\Gamma$ is negative or not finite, if two energies on one branch are equal, or if
`bandrescale`, the total weight or a representative energy is not positive and finite.

## Tridiagonalization

`tridiag_method` selects how the star is transformed to the chain. `instantiate` uses the same setting for its Wilson
chains, and `nrg` uses it with `tri=cpp`. Names are case-sensitive, and other values are errors also with `s`.

- `lanczos` uses GMP arithmetic with at least 4096 bits and [more for large `Nmax` and `Lambda`](../../docs/docs/initializer-parameters.md#precision-of-the-lanczos-method);
  `nrgchain -v` prints the precision as `gmp_precision`. `preccpp` replaces this value. It is a number of **bits** and must exceed `10`.
  If the method loses orthogonality or finds an invalid coefficient, check that enough intervals of the star have weight, and check
  `mMAX`; then increase `preccpp` or compare with `rkpw` before using the chain.
- `rkpw`, the default, uses the plane rotations of Rutishauser, Kahan, Pal and Walker, which are stable in double precision. `preccpp` has no effect, but must be a nonnegative integer.

To compare the methods on the same star, run `nrgchain s`, and then `nrgchain l` for both values of `tridiag_method`.

`rkpw` adds the levels from high to low energy, with alternating positive and negative energies. It omits levels with exactly zero amplitude and combines levels with exactly
equal energies. If `K` levels remain, `Nmax+1` must not exceed `K`; otherwise the program stops, rather than return a shorter chain. If the two are equal, the
last hopping is exactly zero.

Both methods calculate the chain in units of the half-bandwidth and multiply it by `bandrescale`. `rkpw` stops
if a coefficient is then not finite, or if a nonzero one is rounded to zero.

### Small shell amplitudes

For long chains the weight $w$ of an interval can be smaller than the smallest double precision number, while the amplitude
$\sqrt{w/\theta}$ is not. `nrgchain` calculates such amplitudes without forming $w$:

- An interval with exactly zero $\Gamma$ has exactly zero amplitude.
- An amplitude that is itself too small for double precision is an error, and so is a nonpositive average of a nonzero $\Gamma$.
- The relative accuracy of the smallest amplitudes is not guaranteed if the table does not resolve $\Gamma$ or its energies there.
- `theta` must be a finite positive double precision number.

In the C++ code, the third argument of `TabulatedDensity::normalized_amplitude(lower, upper, root_total_weight)` is the
**square root** of the total weight.

## Bounded hard gaps

For a gap $\lvert\omega\rvert<bD$ set `hardgap=true` and `boundary=b`, with $0\le b<1$ in units of the half-bandwidth. `hardgap=false` or `boundary=0` gives the mesh without a gap. For $b>0$ the
mesh on both branches is

$$
\epsilon(x)=
\begin{cases}
1, & x\le2,\\
b+(1-b)\Lambda^{2-x}, & x>2,
\end{cases}
$$

and `adapt=false` is required.

**Flat band.** The representative energies are $E(x)=b+(1-b)E_{\rm flat}(x)$, where $E_{\rm flat}$ is the
expression for the flat band without a gap. With the density $1/2$ on each branch the weight of the star is
$\theta=(1-b)(1-\Lambda^{-z-\mathtt{mMAX}})$.

**Tabulated band.** Calculate the tables with `adapt P` and `adapt N` and [the same gap](../adapt/README.md#bounded-hardgap). Both `FSOL.dat` and `FSOLNEG.dat` must have at least
two rows $(x_i,f_i)$ with strictly increasing $x_i$ and positive finite $f_i$, and must cover the range from $x=$ `z+1` to
`z+mMAX+1`. The rows in the file count; `xmax` in `param` does not extend them. `nrgchain` interpolates the energies
$E_i=f_i\Lambda^{2-x_i}$ linearly in $x$. It does not extrapolate and does not add the gap again.

The program stops if one of these conditions is not satisfied for an interval with the edges $\epsilon_-<\epsilon_+$:

- $b<\epsilon_-<\epsilon_+\le1$ in double precision. Reduce `mMAX`.
- $\epsilon_-<E<\epsilon_+$. $E$ may be equal to an edge only if the amplitude is exactly zero. Reduce `mMAX`, or calculate the tables with a smaller `outputstep`.

With `l` only $b\le E\le1$ is checked, besides the [general conditions](#usage). The program does not check that the saved star belongs to this mesh.

## Tests

`test/tools/nrgchain/nrgchain1/param` is a complete parameter file, and
`test/tools/nrgchain/nrgchain19_steffen` an example with Steffen interpolation.
`nrgchain20_rkpw_legacy` and `nrgchain20_rkpw_rkpw` compare the direct calculation with save and load, test the
scaling, and compare with `instantiate`, for one method each. The behavior for a star with too few levels is tested only for
`rkpw`. `nrgchain21_star_ranges_legacy` and `nrgchain21_star_ranges_rkpw`
test hard gaps with a flat band and with tables, and long stars with very small weights. See the
[test commands](../../test/README.md#scalar-star-contracts).
