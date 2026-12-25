# Scalar Mapping Qualification

These tests compare the hopping coefficients $\xi_n$ and the onsite energies $\zeta_n$ of a scalar Wilson
chain, calculated from a finite star with the Lanczos (`legacy`) or the RKPW (`rkpw`) method, with a separate
high-precision calculation. The error due to the finite number of star levels is measured separately, that of
the seed in the [scientific star tests](scientific/STAR.md).

Both methods pass the compact set of tests. In the extended set RKPW misses the target for one coefficient of
one star with a hard gap; the test reports this as an [advisory](#known-hard-gap-limit) and does not fail.
Passing the tests does not prove a universal bound of `2e-12`.

## Commands And Gates

The compact set belongs to the ordinary unit tests:

```sh
cmake --build build --target scalar_chain_qualification --parallel 2
ctest --test-dir build -R '^scalar_chain_qualification_(legacy|rkpw|report_(legacy|rkpw))$' \
  --output-on-failure --no-tests=error
```

`TEST_CHAIN_LEGACY` and `TEST_CHAIN_RKPW` select the methods. The extended set requires
`TEST_CHAIN_QUALIFICATION_EXTENDED=ON` (default OFF, independent of `TEST_LONG`):

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/nrgljubljana/" \
  -DTEST_CHAIN_QUALIFICATION_EXTENDED=ON
cmake --build build --target scalar_chain_qualification --parallel 2
ctest --test-dir build -R '^scalar_chain_qualification_extended_(report_)?(legacy|rkpw)$' \
  --output-on-failure --no-tests=error
```

The tests have the label `chain-qualification` and one of `chain-legacy` and `chain-rkpw`; the extended tests
also have `chain-qualification-extended`.

The scientific star tests have separate options: `TEST_SCIENTIFIC`, and `TEST_SCIENTIFIC_STAR_EXTENDED` for
additional combinations of units, temperature and solver scaling.

## Same-Star Contract

`test/unit/nrgchain/scalar_chain_qualification.cpp` defines hybridization functions in closed form on a
logarithmic mesh, calculates the weight of each shell and the representative energies of the Z discretization
in high precision, and rounds each energy and amplitude once to double precision. The same rounded values are
the input of

- `nrgchain`, through the function that loads tables
- `Tridiag<double>` of the solver
- `Tridiag<std::complex<double>>` of the solver, with real input

The text input of `nrgchain` has enough digits to recover each double exactly. The chains are shorter than the
number of star levels with nonzero weight, because the Lanczos implementation does not end the chain with an
exact zero. The coefficients are physical (`bandrescale=1`, `rescalexi=false`); the scientific tests cover
other bandwidths and the conventions for the impurity coupling.

The reference is a Krylov (Lanczos) construction for the diagonal star with Rayleigh quotients, residual norms
and two full reorthogonalization passes. It uses Boost multiprecision numbers with these **binary**
precisions:

| Quantity | Compact | Extended |
| --- | --- | --- |
| Pair of precisions of the reference | 256 / 512 bits | 512 / 1024 bits |
| Relative agreement of the two references: hopping, onsite energy (local scale) | `<1e-35` | `<1e-35` |
| Maximum deviation of the basis from orthogonality | `<1e-50` | `<1e-50` |
| Relative error of a hopping coefficient, target | `<=2e-12` | `<=2e-12` |
| Error of an onsite energy in units of the local scale, target | `<=2e-12` | `<=2e-12` |

The target `2e-12` was chosen for these tests; it does not follow from theory or from a physical requirement.
All coefficients must be finite and the hoppings positive. All must meet the target except the hopping with
index 19 calculated with RKPW for the star `gap_large_lambda`.

The two references are compared before rounding to double precision; if they disagree, the test fails. The
error of $\zeta_n$ is divided by `max(abs(zeta[n]), xi[n], xi[n-1])` of the reference, without `xi[n-1]` at
site zero. The error of $\xi_n$ is relative to $\xi_n$ itself, also in the tail of the chain. The Lanczos
method uses `512 + ceil(count^2 log2(Lambda))` bits of GMP precision, a conservative choice; RKPW does not use
this parameter.

The compact set has eight stars: a flat band with a known analytic chain, power laws with exponents `0.5`,
`1`, and `2`, a smooth asymmetric density, a case with `Lambda=1.05`, and symmetric and asymmetric hard gaps.
The ratio of the weights at positive and negative energies is up to 20:1, the twists are `0.05`, `0.37`, and
`1`, and the chains have 16 to 24 coefficients. The extended set adds ten stars, with up to 100 coefficients
and `Lambda` up to 12. All parameters are in the function `matrix()` of the test and in each report.

The power laws are `rho_+(E)=E^r`, `rho_-(-E)=Cminus*E^r`, the smooth densities `rho_+(E)=1+0.8E`,
`rho_-(-E)=Cminus*(1-0.4E)`. Hard gaps have a constant density for `boundary<abs(E)<1`, obtained by an affine
transformation of the flat band. The star levels are ordered from high to low energy in pairs of opposite
sign. The tests do not cover other orders or poles at a gap edge that the mesh does not resolve. They also do
not measure the error of the tables of `adapt` or of the integration of a tabulated density; these depend on
the resolution of the input, not on `preccpp`.

## Cutoff And Finite Resolvent

The error due to the finite number of star levels is calculated for `Lambda=1.05`, `z=0.37`, `r=2`,
`Cminus=0.05` and 16 coefficients, with `mMAX=80,160,320,640` in the extended set and the last two values in
the compact set. The chain of each star is first tested against its own reference, as above. The references
are then compared with the one for `mMAX=640`. The difference between the last two must be below `1e-10`; the
others are only reported, because the convergence need not be monotonic. The report also contains the omitted
fraction of the weight, from the analytic formula.

On the tested build the hopping coefficients for the last two values differ by about `4.91e-19`. For `mMAX=80`
the difference is about `7.93e-4`, although the chain of this star is accurate: the error comes from the
omitted shells, not from the tridiagonalization.

Another test compares the resolvent of the bath at the first site with the direct sum over the levels for a
star with eight poles. Both methods calculate `rank-1` coefficients; the last diagonal element follows from
the trace, and the last hopping is exactly zero. The test adds this last step itself, because the Lanczos
implementation cannot calculate the end of the chain; the reference calculation includes the last site. The
scientific tests compare the impurity Green function and treat the shorter Lanczos chain as a different
physical system.

## Reports

Each test writes `scalar_chain_qualification_<backend>_<compact|extended>.tsv` and `.tsv.status.json` in its
own directory under `build/test/unit/nrgchain/`. A row contains the parameters of the star, the precisions,
the program (`frontend`), the maximum errors and their indices, the omitted weight, the distance from the gap
edge, and the status. The column `metric` is one of `reference_precision`, `reconstruction`, `known_gap_hop`,
`analytic_anchor`, `cutoff`, and `bath_resolvent`.

`gated=1` marks results that decide whether the test passes; the differences for small `mMAX` have `gated=0`.
The exceptional hopping coefficient has its own row `known_gap_hop`, with `gated=0` and the status `advisory`
if it exceeds the target, `pass` otherwise. The `reconstruction` row of the same star contains all other
coefficients. An advisory is also printed on standard output (`ADVISORY`).

Check the exit status and the JSON file as well as the table: if the construction of a star or the reference
fails, the row is missing. The JSON file contains the numbers of tests that ran, failed and were skipped, and
of `advisories` (one for each row above the target, also in repeated runs). Its status is `running`, `passed`,
`passed-with-advisories` (no failed or skipped tests), `failed`, `incomplete` (skipped tests), or `not-run`
(no test ran, e.g. with an empty filter or zero repetitions).

`scalar_chain_qualification_report_<backend>` checks these rules, including `GTEST_REPEAT=0` in the
environment and repeated runs. `scalar_chain_qualification_extended_report_<backend>` also checks the
`known_gap_hop` rows, that all other coefficients still decide the result, the `ADVISORY` lines, and the
number of advisories in a new run of the extended set.

## Known Hard-Gap Limit

The parameters of `gap_large_lambda` are:

```text
Measure=gap, Lambda=4, z=1, r=0, Cminus=0.05, boundary=0.1, mMAX=13, count=20
```

The chain is sensitive to rounding of the star energies. With GCC 14.2 on x86-64, the hopping coefficient with
index 19 is:

```text
reference: 4.3519025361456866e-6
RKPW:      4.3519025361646171e-6
relative error: approximately 4.35e-12 (target 2e-12)
absolute error: approximately 1.89e-17
```

The references with 512 and 1024 bits agree to a relative difference of about `8.5e-151`. `nrgchain` and both
types of `Tridiag` give the same deviation; the Lanczos method meets the target. Changing one input energy to
an adjacent double can change this coefficient by about `7.56e-12` relative. Fused multiply-add instructions
or a different order of the operations can improve this case, but not consistently its neighborhood in
parameter space. On other platforms the coefficient may meet the target.

These results do not justify a larger tolerance for all stars with a gap; only the target for this one
coefficient is not enforced. The solver does not switch to higher precision for such stars.
