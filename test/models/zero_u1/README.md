# Matsubara spectra of the ZERO model with U1

The model `ZERO` consists of two uncoupled, noninteracting Wilson chains. The
test uses `U1`, a flat band with the Z discretization, `Lambda=2`, `z=1`,
`Nmax=2`, and `T=0.01`. With `keep=5000`, all 4096 final many-body states are
kept. For each channel and spin, `nrg` must therefore give the exact Green
function at the end of a three-site chain with zero onsite energies.

`nrginit` and `nrginit++`, each with both tridiagonalization methods, generate
the input. Every output is compared strictly with the files in `ref/`, except
these two, which `validate_matsubara.pl` checks:

- `spec_FDMmats_dens_A_f_u-A_f_u.dat`
- `spec_FDMmats_dens_A_f_d-A_f_d.dat`

Each file must contain five rows of three finite numbers, in the order of
`ref/`, with:

- frequencies and imaginary parts that agree with `ref/` within the usual strict
  tolerances of spectra: absolute tolerance `1e-12`, relative tolerance `1e-5`
  for frequencies and `2e-2` for the spectrum;
- real parts that satisfy `abs(Re G) <= 1e-12`. They are zero by particle-hole
  symmetry, so the values are roundoff and depend on the method. For example,
  the first real part for spin down is `-9.594024077e-13` in `ref/` and
  `+2.161291979e-13` with RKPW, also at initializer precision 1000. Both satisfy
  the condition, but their difference is larger than `1e-12`;
- frequencies and imaginary parts that agree with the analytic result within a
  relative error of `5e-10`, which allows for the ten significant digits of the
  output:

```text
t0^2 = 1 / (7 log(2)^2)
t1^2 = 18 / (217 log(2)^2)
omega_n = (2 n + 1) pi T, n = 0,...,4
G(i omega_n) = -i (omega_n^2 + t1^2)
                 / (omega_n (omega_n^2 + t0^2 + t1^2))
```

The analytic hopping coefficients `t0`, `t1` do not come from the output of a
program, so the last condition checks the model and the normalization
independently of `ref/` and of both methods. The conditions are valid only for
this model.

The test `zero_u1_matsubara_contracts` checks `validate_matsubara.pl` itself
with analytic data, without an initializer or `nrg`. The script must reject real
parts above the bound, wrong frequencies and imaginary parts, mismatched or
reordered rows, wrong numbers of columns, nonfinite numbers, and nonzero numbers
too small for double precision.

```sh
perl test/models/zero_u1/test_validate_matsubara.pl
perl test/models/zero_u1/validate_matsubara.pl test/models/zero_u1/ref /absolute/run/directory
```
