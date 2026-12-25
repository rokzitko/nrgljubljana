# End-to-end tests: a `mixchain` chain through a SIAM template

Each test discretizes a matrix hybridization function with `mixchain`, renames the resulting chain files to the names
that a SIAM template reads, builds `data` with the Perl script `instantiate` of the template, and runs `nrg`. The
templates are stored in `templates/`, so only the tests of `nrginit` need Mathematica.

```
Gamma_ij-re.dat -> mixchain -> V/E/T per element -> stage_<SYM>.pl -> the coefficient files of the template
                -> instantiate (matrix, diag, unitary) -> data -> nrg -> compared with ref/
```

There are two kinds of tests:

- `ref`: one run, compared with the stored files in `ref/` by the common script `runtest`.
- `pair`: the same physical system is calculated in two or more ways by the script `run` of the test, and the results
  are compared with each other. No results are stored, so these tests also detect errors that a renewed reference would
  contain.

| Test | Kind | Hybridization function | Runs when |
| --- | --- | --- | --- |
| `mixchain_qs` | ref | a flat scalar band, QS | always |
| `mixchain_qs_vs_nrgchain_legacy`, `mixchain_qs_vs_nrgchain_rkpw` | pair | the same band through `mixchain` and through `nrgchain band=flat` | the method is enabled |
| `mixchain_u1` | ref | `diag(1/2, 1/4)`, field along z, U1 with `pol2x2` | `SYM_ALL` |
| `mixchain_u1_rotated` | ref | two bands of different shape, rotated by pi/3, field rotated with them | `SYM_ALL` |
| `mixchain_u1_rotation` | pair | rotated and unrotated baths, related by the rotation of the spin | `SYM_ALL` |
| `mixchain_u1_chain_file` | pair | the rotated case through its template, and with the seed from `nrginit++` and the chain from `chain.dat`; `V 0` mixes the spins | `SYM_ALL` |
| `mixchain_spin_modes` | pair | Nambu chains in spin modes and the same SIAM without spinors: a normal bath (SPSU2 and QS), a spin-polarized bath in a field (SPU1 and QSZ), two orbitals mixed by the bath (SPSU2 and QS). `nrg` must refuse the polarized chain with SPSU2 | `SYM_ALL` |
| `mixchain_spsu2` | ref | an s-wave BCS bath in Nambu form, `chain_gauge=nambu`, SPSU2 | `SYM_MORE` |
| `mixchain_spsu2_chain_file` | pair | the same bath in three ways: the tables of the template, `chain.dat` in spin modes (`chain_version=2`), and the seed from `nrginit++` | `SYM_MORE` |
| `nrginit_cpp_mixchain_spsu2_nrginit_legacy`, `nrginit_cpp_mixchain_spsu2_nrginit_rkpw` | pair | the same bath, and a flat band with `bcsgap` initialized by `nrginit++` | the method is enabled, `SYM_MORE` |
| `mixchain_spsu2_nrginit_legacy`, `mixchain_spsu2_nrginit_rkpw` | pair | the same with `nrginit` | the method is enabled, `SYM_MORE` and Mathematica |

`TEST_CHAIN_LEGACY` and `TEST_CHAIN_RKPW` (both default ON) enable the tests with the suffixes `_legacy` and `_rkpw`
and the labels `chain-legacy` and `chain-rkpw`. The suffix is the method used by `nrgchain` or the initializer
(for the superconducting bath `tri=old` or `tri=rkpw` with constant `bcsgap`); `mixchain` has only one method,
plane rotations in double precision. Each test has its own working directory and does not use the output of another
test.

In `mixchain_u1` the sets `xi3`, `xi4`, which mix the spins, vanish: two flat bands of unequal height have the same
chain coefficients, and a rotation does not change a matrix proportional to the identity. The rotated cases therefore
use bands of different shape, for which `xi3` is a few percent of `xi1`. If a chain is written as its own transpose,
the two mixing sets are exchanged. This does not change the thermodynamics but reverses the sign of `SXd`, which
`mixchain_u1_rotation` detects.

In `mixchain_spsu2` only `pair_d` depends on the sign of the anomalous coefficients. The `mixchain_spsu2_nrginit` tests
check its sign and size against the initializers.

## What is compared

`ref/` contains the renamed coefficient files, so that a change of the chain is visible directly, and `td` and
`custom`. `runtest` compares them with `test/compare.pl --strict`: relative tolerance 1e-5, absolute tolerance 1e-9 for
`td` and `custom` and 1e-12 for the coefficients.

The `pair` tests use relative tolerances of 1e-6 or 1e-8 for observables. The `mixchain_spsu2_nrginit` tests
allow 0.02, because the gap is in the hybridization function in one calculation and in the chain in the other.

## Refreshing the references

```sh
test/mixchain+nrgrun/refresh "$PWD" "$PWD/build" [TEST...]
```

repeats the calculations with `NRG_REFRESH=1` and rewrites `ref/`; `pair` tests are skipped. It changes no other file
of the source tree and works in a scratch directory under the build tree. Read the diff before committing it.

## The templates

`templates/QS`, `templates/U1` and `templates/SPSU2` are copies of the SIAM templates from the separate
`nrgljubljana_templates` repository, without their `mmalog` files. `nrginit` generated them there with
`GENERATE_TEMPLATE`; change them in that repository, not here.

## Conventions the tests depend on

- The scripts `stage_<SYM>.pl` follow the meaning of the coefficient tables in `nrg`: `c++/coef.hpp` for the
  order of the sets and the `sym-*-impl.hpp` macros for the terms they multiply.
- The SPSU2 case assumes the Nambu basis phase in which the anomalous part of Gamma is negative above the gap, as
  written by `make_input.sh`; the other phase reverses `pair_d`. `stage_SPSU2.pl` does not change the sign of `E(1,2)`
  and checks that the chain is in the Nambu gauge.
- `channels` means the dimension of Gamma for `mixchain` and the number of physical channels for `nrg`, so each case
  has a `param` and a `param-mixchain`.
