# `bw`

`bw` averages the unbroadened spectra of several NRG runs over the twist $z$ and broadens
them with a width that depends on the frequency and is determined self-consistently from the
spectrum (A. Freyn, S. Florens, "Optimal broadening of finite energy spectra in the
numerical renormalization group: Application to dissipative dynamics in
two-level systems," Phys. Rev. B 79, 121102(R) (2009),
doi:10.1103/PhysRevB.79.121102).

Use it for a spectrum with sharp features (e.g. a narrow Kondo resonance or an in-gap
Andreev/Shiba peak) and broad structures (e.g. Hubbard satellites) at different
frequencies. A kernel of constant logarithmic width ([`broaden`](../broaden/README.md)) that is
narrow enough for the sharp feature leaves discretization oscillations elsewhere, and a wider
kernel broadens the sharp feature.

> **Warning.** The kernel is logarithmic at all frequencies; there is no temperature and no
> crossover to a Gaussian. Use the result only for $\lvert\omega\rvert\gg T$.

## Example

Average the files `1/NAME` through `4/NAME` with the asymptotic width $b_0=0.3$:

```sh
bw spec_FDM_dens_A_d-A_d.bin 0.3 4
```

The result is `a10.dat`.

## Command line

```
bw [-h] [-v|-vv] [-psSo] [-m min] [-M max] [-r ratio] [-n nr_iter]
   [-t trim] [-q q] [-x bmin] [-d dyn_mesh] <name> <b0> <Nz>
```

Positional arguments:

| Argument | Meaning |
| --- | --- |
| `name` | Name of the unbroadened spectral files produced by `nrg` with `savebins=true`. Accepts `.bin` files with one weight for each frequency ([warning](../../docs/docs/tools.md#unbroadened-spectra)) and the ordinary bins from `.h5`. |
| `b0` | Asymptotic broadening width used away from sharp features; must be positive. |
| `Nz` | Number of `z` values to combine (`z`-averaging), 1 or more. |

Options:

| Option | Meaning |
| --- | --- |
| `-h`, `--help` | Print help and exit. |
| `-v`, `-vv` | Print the parameters in use and (very) verbose diagnostics. |
| `-V`, `--version` | Print the NRG Ljubljana version and exit. |
| `-m MIN` | Lower limit of the frequency mesh (default `1e-7`). |
| `-M MAX` | Upper limit of the frequency mesh. Default: `2.0`, or twice the highest frequency of the spectrum if this is larger, [as in `broaden`](../broaden/README.md#options). Weight above an explicit `MAX` is lost without a message. |
| `-r RATIO` | Common ratio of the geometric frequency mesh (default `1.01`). |
| `-n NR_ITER` | Number of iterations for `b(omega)` (default `10`). |
| `-t TRIM` | Smallest `\|omega\|` in the output; the results below it are unreliable. Default: ten times `-m`, i.e. `1e-6`. |
| `-p` | Replace negative values of the broadened spectral function by `1e-16`. |
| `-q Q` | Regularization parameter `q` of [`b(omega)`](#width) (default `1.0`). |
| `-x BMIN` | Smallest `b(omega)` allowed at any frequency ([choice](#limitations)). Default: `ratio-1`, or 0 with `-d`. |
| `-s` | Save `a(omega)` and `b(omega)` from every iteration. |
| `-S` | Save the integrated spectra (`inta`, `intb`, `intc`), their logarithmic derivatives (`deriva`, `derivb`, `derivc`) and the widths on the mesh (`bpos`, `bneg`) from every iteration. |
| `-d DYN_MESH` | If positive, refine the mesh in each iteration: a point is added where the spectral function differs from the linear extrapolation of the two preceding points by more than the fraction `DYN_MESH`. Default: fixed geometric mesh. |
| `-o` | For `Nz=1`, read `name` directly from the current directory. |

## Output

The broadened spectrum is written to `aN.dat`, where `N` is the number of iterations, i.e.
`a10.dat` by default. It has two columns, $\omega$ and $A(\omega)$, in the energy unit of the
input and its inverse. `-s` writes also `a1.dat`,
`a2.dat`, … and the widths `b.dat`, `b1.dat`, … The files have six significant digits.

## Limitations

- The width follows from the logarithmic derivative of the integrated spectrum. It has no clear
  meaning for a spectrum that changes its sign.
- For very sharp features in the spectral function the smallest allowed width `bmin` (`-x`)
  should be large compared with the spacing of the mesh (`-r`):

  ```
  broaden_ratio - 1 << bmin
  ```

  The default `bmin = broaden_ratio - 1` is adequate (error of the order of `1e-4`).

## Width

Each delta peak at the energy `omega` is broadened by the modified log-Gaussian of
[`broaden`](../broaden/README.md#modified-log-gaussian), with the width

```
b(omega) = b0 * q * [ 1/(q + |d1(omega)|) + 1/(q + |d2(omega)|) ] / 2
```

`d1` and `d2` are the derivatives `d(log I)/d(log omega)` of two integrals `I` of the broadened
spectral function: for `omega > 0` over `[0, omega]` and `[omega, inf]`, for `omega < 0`
over `[-inf, omega]` and `[omega, 0]`. Where they are small, the width is `b0`. For a constant
spectral function at low frequencies `d1 = 1` and `d2 = 0`, i.e. `b = 3*b0/4` for `q = 1`.
Where the spectral function varies rapidly on a logarithmic scale (sharp peaks, edges, gap
boundaries), a derivative is large and the width smaller. The parameter `q` prevents
`b(omega)` from vanishing where a derivative diverges.

Since `b(omega)` depends on the spectrum that it broadens, the procedure is iterated. The
first iteration uses the constant width `b0`; each iteration broadens the spectrum
and calculates `b(omega)` for the next one.
