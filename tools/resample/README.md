# `resample`

`resample` interpolates a tabulated function to the `x` values of another file.

## Example

Interpolate the self-energy in `imsigma.dat` to the frequencies of `grid.dat`, with the
values at the ends of the table outside its range:

```sh
resample -e imsigma.dat grid.dat imsigma-new.dat
```

## Usage

```text
resample [options] input grid output
```

The input and grid files contain two numeric columns. Lines that begin with `#` are skipped.
The input is sorted by `x`; duplicate values of `x` are an error. The output contains the `x`
values of the grid in their original order and the interpolated values. The second column of
the grid file is not used, but it must be present: with only one column every second value is
used, or the program stops. Add a column with `awk '{print $1, 0}'`.

**Without `-e`, grid points outside the input domain get the value `nan`**, with exit status 0.

## Options

| Option | Meaning |
| --- | --- |
| `-h`, `--help` | Print help. |
| `-v` | Print the parameters in use and verbose diagnostics to standard error. |
| `-vv` | Increase verbosity further. |
| `-V`, `--version` | Print the project version and exit. |
| `-i METHOD`, `--interpolation METHOD` | Select `linear`, `cspline`, `akima`, or `steffen` ([described here](../README.md#interpolation)). Default: `akima`. |
| `-p N` | Write `N` significant digits. Default: `16`. |
| `-e` | Enable constant extrapolation outside the input domain. |
| `-a A` | With `-e`, use `A` below the input domain. Default: the first input `y`. Without `-e` an error. |
| `-b B` | With `-e`, use `B` above the input domain. Default: the last input `y`. Without `-e` an error. |

`akima` and `cspline` can overshoot between the points, so a positive function can become
negative. `steffen` and `linear` preserve the sign.
