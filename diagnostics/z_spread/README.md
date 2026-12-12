# Discretization error of $z$-averaged results

With $N_z$ twist parameters $z=1/N_z,2/N_z,\dots,1$, the $z$-averaged
thermodynamics (`tdavg`) removes most of the log-periodic oscillations of a
calculation at fixed $z$. `tdavg -e` adds two error estimates to the average.

A quantity $f(T,z)$ computed at fixed $z$ is periodic in $z$ with period 1, so

$$f(T,z)=f_0(T)+\sum_{k\ge1}\left[a_k(T)\cos 2\pi kz+b_k(T)\sin 2\pi kz\right].$$

The average over $N_z$ equally spaced $z$ keeps $f_0$ and the harmonics
$k=N_z,2N_z,\dots$. Its error is therefore dominated by the harmonic $N_z$,
which cannot be determined from the same $N_z$ runs. `tdavg -e` writes:

- `td-avg-std.dat`: the standard deviation over the $N_z$ blocks. This is the
  amplitude of the oscillations, i.e. the error for a *single* value of $z$. It
  is not an error bar of the average, and it overestimates that error by one
  or two orders of magnitude.
- `td-avg-split.dat`: $\vert\bar f_{\rm odd}-\bar f_{\rm even}\vert/2$, half
  the difference between the averages over $z=1/N_z,3/N_z,\dots$ and
  $z=2/N_z,4/N_z,\dots$. Each half-average keeps the harmonics
  $N_z/2,\thinspace3N_z/2,\dots$ with opposite signs, so the split measures the harmonic
  $N_z/2$. When the harmonics decrease with their order, this bounds the error
  of the full average from above. It is the error the average would have with
  half as many $z$ values.

Both files have the columns of `td-avg.dat` and are written for every column,
with the reference subtracted block by block. `-e` requires an even $N_z$ and
the blocks in the order of $z$:

```sh
for i in 1 2 3 4; do cat z$i/td; done > td.dat          # z = 1/4, 2/4, 3/4, 1
for i in 1 2 3 4; do cat z$i/ref/td; done > td-ref.dat  # band-only reference, same z
tdavg -c -j -e                                          # td-avg.dat, td-avg-std.dat, td-avg-split.dat
```

The interpolation onto the merged temperature mesh is the same as for the
average (linear in $T$, constant beyond the ends of each block). Near the end
of the chain, where the blocks end at different temperatures, all three files
are affected by this extrapolation.

## Example: SIAM, $\Lambda=4$, 16 values of $z$

Symmetric SIAM, $U=0.2$, $\Gamma=0.02$, $\Lambda=4$, $E_K=10$, with a band-only
reference, for $z=i/16$, $i=1\dots16$. Averages over $N_z=2,4,8$ use the
subsets $z=k/N_z$. The actual error is the difference from the $N_z=16$
average.

```sh
cd diagnostics/z_spread/examples
./run.sh 01_siam_lambda4 [bindir]     # 32 runs of a few seconds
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
(b) The standard deviation (dotted) barely changes with $N_z$. It describes
single runs. The split (dashed) lies a factor of 3–4 above the actual error
of the average (solid) at most temperatures. It follows the actual error of
the average over $N_z/2$ values; compare the $N_z=4$ actual error with the
$N_z=8$ split. For $N_z=2$ the split is the difference of two runs at individual $z$ values
and is a poor estimate.

The averaging error falls roughly as $N_z^{-2}$ here. The split is therefore
a conservative error bar for production averages with $N_z\ge4$. The
truncation error of each run (`../td_truncation`) and the $\Lambda$ dependence
are separate. The latter is not removed by $z$-averaging and needs runs at
several $\Lambda$.

## Tests

`test/check_tdavg_errors.py`, registered with `ctest -L diagnostics`,
uses synthetic blocks
$f=c+a_1\cos2\pi z+a_2\cos4\pi z+a_4\cos8\pi z$ minus a $z$-dependent
reference with $N_z=4$. It checks the average ($c+a_4$), the split
($\vert a_2\vert$) and the standard deviation in both columns, the copied
header, the provenance record, and the rejection of odd $N_z$.
