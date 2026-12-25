# Discretization error of $z$-averaged results

How large is the discretization error that remains after averaging over $z$? With $N_z$ twist parameters $z=1/N_z,2/N_z,\dots,1$, the
average (`tdavg`) removes most of the log-periodic oscillations of the thermodynamic functions at fixed $z$. `tdavg -e` adds two error estimates to it:

```sh
for i in 1 2 3 4; do cat z$i/td; done > td.dat          # z = 1/4, 2/4, 3/4, 1
for i in 1 2 3 4; do cat z$i/ref/td; done > td-ref.dat  # band-only reference, same z
tdavg -c -j -e                                          # td-avg.dat, td-avg-std.dat, td-avg-split.dat
```

`-e` requires an even $N_z$ and the blocks in the order of $z$. `td-avg-std.dat` and `td-avg-split.dat` have the columns of `td-avg.dat`,
with the [reference](../../docs/docs/tools.md#tdavg) subtracted block by block.

## How to read the result

- **Error bar of the average:** `td-avg-split.dat`, $\vert\bar f_{\rm odd}-\bar f_{\rm even}\vert/2$, half
  the difference between the averages over $z=1/N_z,3/N_z,\dots$ and
  $z=2/N_z,4/N_z,\dots$. It is the error that the average would have with
  half as many $z$ values. In the example it exceeds the actual error by a factor of 3 to 4 for $N_z=4$ and 8. For $N_z=2$ it is a poor estimate, too large by a factor of 10.
- **Error of a single run:** `td-avg-std.dat`, the standard deviation over the $N_z$ blocks. This is the
  amplitude of the oscillations. It
  is not an error bar of the average: in the example it is too large by a factor of 14 ($N_z=2$) to 140 ($N_z=8$).
- **Acceptable value.** Compare the split with the accuracy you need. Below the truncation error of the individual runs
  ([`../td_truncation`](../td_truncation/README.md)), a smaller split does not improve the result.
- **If the split is too large,** double $N_z$: in the example the error of the average falls roughly as $N_z^{-2}$. The
  $\Lambda$ dependence is a separate error. It is not removed by $z$ averaging and needs runs at several $\Lambda$.
- **End of the chain.** The blocks end at different temperatures, and beyond its end a block is continued as a constant. All three files
  are affected there.

## Why the split estimates the error

A quantity $f(T,z)$ computed at fixed $z$ is periodic in $z$ with period 1, so

$$f(T,z)=f_0(T)+\sum_{k\ge1}\left[a_k(T)\cos 2\pi kz+b_k(T)\sin 2\pi kz\right].$$

The average over $N_z$ equally spaced $z$ keeps $f_0$ and the harmonics
$k=N_z,2N_z,\dots$. Its error is therefore dominated by the harmonic $N_z$,
which cannot be determined from the same $N_z$ runs. Each half-average keeps in addition the harmonics
$N_z/2,\thinspace3N_z/2,\dots$, with opposite signs, so the split measures the harmonic
$N_z/2$. If the harmonics decrease with their order, it bounds the error
of the full average from above.

## Example: SIAM, $\Lambda=4$, 16 values of $z$

Symmetric SIAM, $U=0.2$, $\Gamma=0.02$, $\Lambda=4$, $E_K=10$, with a band-only
reference, for $z=i/16$, $i=1\dots16$. Averages over $N_z=2,4,8$ use the
subsets $z=k/N_z$. The actual error is the difference from the $N_z=16$
average.

```sh
cd diagnostics/z_spread/examples
./run.sh 01_siam_lambda4 [bindir]     # 32 runs of a few seconds, nrginit++ and nrg from bindir or PATH
python3 plot.py [bindir]              # tdavg from bindir or PATH
```

![z spread](examples/01_siam_lambda4/figure.png)

Largest values of $\vert\Delta S_{\rm imp}\vert$ for $10^{-7}<T<10^{-2}$:

| $N_z$ | actual error of the average | split | std over $z$ |
|---|---|---|---|
| 2 | $7.9\times10^{-3}$ | $7.8\times10^{-2}$ | $1.1\times10^{-1}$ |
| 4 | $1.9\times10^{-3}$ | $6.2\times10^{-3}$ | $6.5\times10^{-2}$ |
| 8 | $3.7\times10^{-4}$ | $1.6\times10^{-3}$ | $5.2\times10^{-2}$ |

(a) Curves at fixed $z$ oscillate by $\pm0.07$ around the average in the
strong-coupling regime. The $N_z=4$ average with its split estimate as a band
is smooth.
(b) The standard deviation (dotted) barely changes with $N_z$, because it describes
single runs. The split (dashed) lies a factor of 3–4 above the actual error
of the average (solid) at most temperatures. It follows the actual error of
the average over $N_z/2$ values; compare the $N_z=4$ actual error with the
$N_z=8$ split. For $N_z=2$ the split is the difference of two single runs.

## Tests

`test/check_tdavg_errors.py`, registered with `ctest -L diagnostics`,
uses synthetic blocks
$f=c+a_1\cos2\pi z+a_2\cos4\pi z+a_4\cos8\pi z$ minus a $z$-dependent
reference with $N_z=4$. It checks the average ($c+a_4$), the split
($\vert a_2\vert$) and the standard deviation in both columns, the copied
header, the record `td-avg.json`, and the rejection of odd $N_z$.
