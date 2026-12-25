# Regression comparison tools

This directory contains the runners of the regression tests, the reference results, and the comparison tools.
The [testing guide](../docs/docs/testing.md) describes the
suites, the labels, and the options of `cmake` that enable them. A regression test performs these steps:

```text
test runner
  -> clean-physical-output.pl
  -> program under test
  -> compare.pl
       -> mycomp.pl for text references
       -> validators for binary files, subspaces.dat and states.nrg
```

The comparison is numerical, with tolerances. Only runners that call `cmp` or `diff` require identical files.
The [scientific tests](scientific/README.md) compare with independent results and use their own tolerances;
the rules below do not apply to them.

Tests of the Mathematica initializer use `test/nrginit/run`, not an installed launcher or `nrginit.local`. It
sets `NRG_INIT_NO_USER_MODULES=1`, so that `nrginit` loads its own packages and the modules in the directory
of the test without searching `~` or `~/nrg`. The kernels run with `-noinit`; `HOME` is unchanged, because
Mathematica needs it to find the license. Place any required model, operator, or hook file next to the `param`
of the test.

## Components

| File | Purpose |
| --- | --- |
| `mycomp.pl` | Compare two nonempty text files field by field, with absolute and relative numerical tolerances. |
| `compare.pl` | Compare all files of a reference directory with the results, and check binary files and files without a reference. |
| `mycomp-ignoresigns.pl` | Run `mycomp.pl` with sign-insensitive comparison enabled. |
| `compare-ignoresigns.pl` | Run `compare.pl` with sign-insensitive comparison enabled. |
| `PhysicalOutput.pm` | Define which file names are physical or spectral results. |
| `clean-physical-output.pl` | Remove old results and `DONE` before a run. |
| `scripts/comparators.t` | Test the comparison tools. |

## Regression workflow

The runners of the solver tests

1. remove old results and the file `DONE`
2. run the program in the directory of the test in the build tree
3. require a new file `DONE`
4. compare the results with the `ref/` directory in the source tree, using `compare.pl --strict`

Tool tests usually invoke `compare.pl` without `--strict`. Initializer-only tests use
`compare-ignoresigns.pl`, because the signs of the basis vectors are arbitrary. Some tests call `mycomp.pl`,
`cmp`, or `diff` directly. The two-orbital `nrginit++` cases, the QSTZ and QSZTZ `A_d` cases, and the QSZTZ
case with indexed orbitals compare seed energies, chain coefficients, and the Frobenius norm of each operator
submatrix between degenerate eigenspaces. The norm is invariant under a change of basis within either
eigenspace. The tests use the standard numeric comparison tolerances.

The tests `dumpenergiesunscaled`, `keepall_even`, `keepall_odd` and `h5ops` in `test/c++/` use a prepared
seed. They check the shell scale in `energies.nrg` and `states.nrg`, the highest kept energy for
`keepall=even` and `odd`, and the `n_d` matrix of the last shell in `raw.h5`, compared with a run with
`h5raw=true` and `h5ops=false`.

## Text comparison

### Invocation

```sh
test/mycomp.pl [OPTIONS] EXPECTED ACTUAL
```

| Option | Meaning |
| --- | --- |
| `--atol VALUE` | Set the absolute tolerance for ordinary fields. Default: `1e-12`. |
| `--rtol VALUE` | Set the relative tolerance for ordinary fields. Default: `1e-5`. |
| `--first-atol VALUE` | Set a separate absolute tolerance for the first whitespace-separated field. By default it inherits `--atol`. |
| `--first-rtol VALUE` | Set a separate relative tolerance for the first whitespace-separated field. By default it inherits `--rtol`. |
| `--check-comments` | Compare comment records instead of ignoring them. |
| `--ignore-signs` | Permit the sign relaxations described below. |

All tolerance values must be finite, representable, and nonnegative.

### Records and fields

Blank lines are ignored. A line whose first non-whitespace character is `#`
is ignored unless `--check-comments` is active. Even when comments are checked,
each input must contain at least one noncomment data record.

Comparable records are paired in order. Each record is split into
whitespace-separated fields. The files must have the same number of records
and the paired records must have the same number of fields.

The supported field forms are:

| Form | Comparison |
| --- | --- |
| `1.25`, `-3e-8` | Finite real-number comparison. |
| `(1.25,-3e-8)` | Componentwise finite complex-number comparison. |
| `label=1.25` | The label must match exactly; the payload is compared numerically. |
| `label=(1,2)` | The label must match exactly; both components are compared numerically. |
| Other text | Exact text comparison after whitespace tokenization. |

NaN, infinity, overflow, nonzero values that underflow to zero, and recognized malformed numeric or complex
forms are input errors. They never compare equal, even if the same invalid spelling occurs in both files.
Tokens that do not match a recognized numeric or invalid-numeric form are treated as text and compared
exactly.

### Numerical rule

For expected value `e` and actual value `a`, define

```text
difference = abs(a - e)
scale      = max(abs(a), abs(e))
limit      = atol + rtol * scale
```

The values match when `difference <= limit`. The rule is symmetric: exchanging
the expected and actual operands does not change the result. Complex values use
the same rule independently for their real and imaginary components.

The absolute term handles zero and near-zero values. If the expected value is
exactly zero and `rtol < 1`, the largest accepted actual magnitude is

```text
atol / (1 - rtol)
```

This is slightly larger than `atol` because the relative term uses the larger
operand. For example, the generic defaults accept approximately
`1.0000100001e-12` against zero.

There is no separate rule saying that any two individually small values are
equal. Their difference must still satisfy the formula. Thus `8e-13` and
`-8e-13` fail with the generic defaults because their difference is `1.6e-12`.
References for quantities that mathematically must vanish should use a literal
zero when possible.

The [zero-U1 Matsubara test](models/zero_u1/README.md) is an exception for two fermionic Matsubara tables
whose real parts vanish analytically. It requires `abs(Re G) <= 1e-12` for both methods instead of the
roundoff in the reference. Frequencies and imaginary parts are compared with the reference as usual and also
with an independent analytic result.

### Sign-insensitive comparison

With `--ignore-signs`, real fields are compared using their absolute values.
For a complex field, either the original value or one whole-complex sign flip
may match:

```text
(real, imaginary) ~= (actual_real, actual_imaginary)
(real, imaginary) ~= (-actual_real, -actual_imaginary)
```

Independent component sign changes and arbitrary phase changes are not
accepted. Labels and textual fields still match exactly.

### Diagnostics and status

`mycomp.pl` reports at most the first ten differing fields, while retaining the
overall difference count.

| Status | Meaning |
| ---: | --- |
| `0` | The files match. |
| `1` | Valid inputs contain one or more differences. |
| `2` | Usage, file, or numeric-input error. |

## Directory comparison

### Invocation

```sh
test/compare.pl [OPTIONS] REF_DIR
```

| Option | Meaning |
| --- | --- |
| `--actual DIR` | Read actual results from `DIR`. Default: current directory. |
| `--exclude FILE` | Exclude one exact top-level file name. May be repeated. This is not a glob. |
| `--ignore-signs` | Forward sign-insensitive behavior to ordinary text comparisons. |
| `--strict` | Enable physical-output classification, strict comments, class-specific tolerances, and detection of unreferenced physical outputs. |

Reference directories are flat. Their entries must be regular files; nested directories are rejected. Hidden
files and file names containing spaces or shell metacharacters are supported.

Each ordinary reference file must have a same-named regular file in the actual directory. Ordinary text
references are passed to `mycomp.pl`. `.bin` and `.h5` files are not allowed as references; declare them for
[validation](#semantic-output-validation).

Without `--strict`, additional actual-side files are ignored. With `--strict`, an additional actual-side file
fails only if `PhysicalOutput.pm` classifies its name as a physical output. Inputs, logs, and other files are
ignored.

### Built-in tolerance policies

`compare.pl` selects the following text-comparison policy before applying an
optional per-reference override:

| Mode | Fields | `atol` | `rtol` |
| --- | --- | ---: | ---: |
| Generic or non-strict | All | `1e-12` | `1e-5` |
| Strict, unclassified file | All | `1e-12` | `1e-5` |
| Strict, nonspectral physical output | All | `1e-9` | `1e-5` |
| Strict spectral text output | First field | `1e-12` | `1e-5` |
| Strict spectral text output | Remaining fields | `1e-12` | `2e-2` |

For spectral tables, the first field is normally the frequency or temperature grid. It remains tightly checked
while dependent values may vary by two percent. "First" means the first whitespace-separated field, not the
first field recognized as numeric.

Compared with generic mode, strict mode has a larger absolute tolerance for nonspectral physical outputs and a
larger relative tolerance for the dependent values of spectra.

## Per-reference tolerance files

An ordinary text reference may have a companion named `FILENAME.tol` in the
same reference directory:

```text
ref/FILENAME
ref/FILENAME.tol
```

Only `compare.pl` reads this file; `mycomp.pl` called directly does not. It is not compared with a result.

### Format

A single number overrides only the absolute tolerance:

```text
# Permit platform-dependent residue around zero.
1e-9
```

Two numbers override the absolute and relative tolerances, in that order:

```text
# Absolute tolerance, then relative tolerance.
1e-11 5e-4
```

The two values may also occur on separate lines:

```text
# Absolute
1e-11

# Relative
5e-4
```

Blank lines and full-line comments whose first non-whitespace character is `#`
are ignored. Inline comments are not supported. After removing blank and
comment lines, the file must contain exactly one or two whitespace-separated
numeric tokens. The values obey the same finite, representable, nonnegative
requirements as command-line tolerances.

### Precedence

Tolerance policy is resolved in this order:

1. Start with the generic `mycomp.pl` defaults.
2. Apply strict physical or spectral defaults when applicable.
3. Replace `atol` with the first companion value.
4. Replace `rtol` only when the companion supplies a second value.

For a strict spectral text output, the companion applies to fields after the
first field. The first-field grid policy remains fixed at `atol=1e-12` and
`rtol=1e-5` and cannot be loosened by `FILENAME.tol`.

For generic and strict nonspectral physical comparisons, the effective
companion tolerances apply to every field. Sign-insensitive comparison and
strict comment checking remain active independently of tolerance overrides.

### Association and errors

The lowercase `.tol` suffix is reserved for comparison metadata in reference
directories. Every active companion must name an existing ordinary text
reference after removing one `.tol` suffix.

The following are configuration errors with status `2`:

- an empty or malformed companion;
- more than two values;
- invalid, negative, nonfinite, overflowing, or underflowing values;
- an orphan companion without a matching ordinary reference;
- a companion targeting an output declared in `.physical-outputs`;
- a companion targeting a `.bin` or `.h5` reference;
- recursive metadata names such as `FILENAME.tol.tol`.

A `.tol` file in the directory of the results has no effect.

`--exclude FILENAME` excludes both the reference and its companion. Explicitly
excluding only `FILENAME.tol` disables the override while leaving `FILENAME` to
be compared with the normal policy. Excluded companions are not parsed.

## Physical-output classification

`PhysicalOutput.pm` recognizes these exact basenames:

```text
absolute_energies.dat
annotated.dat
custom
customfdm
customfloquet
dhdz-states.dat
energies.nrg
impurity_entanglement.dat
raw-dm.h5
raw.h5
report.nrg
states.nrg
subspaces.dat
td
tdfdm
tdnrg_echo.dat
tdnrg_work.bin
```

It also recognizes case-sensitive spectral basenames with one of these
prefixes and a `.bin`, `.h5`, or `.dat` suffix:

```text
chit_ corr_ gt_ i1t_ i2t_ orbspin_ spec_ specq_ spin_
```

The classifier controls four behaviors:

1. Strict text-comparison tolerances and comment checking.
2. Detection of unreferenced physical outputs under `--strict`.
3. Which file names may be declared in `.physical-outputs`.
4. Which stale files `clean-physical-output.pl` removes.

## Semantic output validation

Binary files and files whose content depends on the platform cannot be compared with a stored reference. A
reference directory declares them in the file `.physical-outputs` together with a validator, which checks that
the content is well formed (semantic validation) without comparing the numbers with a reference. Each
nonblank, noncomment line has the form:

```text
VALIDATOR FILENAME
```

Example:

```text
# Native real spectral records and adaptive HDF5 spectral records
binary-real spec_FT_dens_d-d.bin
hdf5 spec_FDM_dens_d-d.h5

# HDF5 density-matrix output
hdf5 raw.h5
```

The file names must be physical outputs as defined above. A declaration cannot duplicate an ordinary reference
or another declaration. Excluded files are not validated. The declarations are used with or without
`--strict`.

| Validator | Compatible output | Validation performed |
| --- | --- | --- |
| `binary-real` | Spectral `.bin` | Nonempty native records of two `double` values; complete records and finite values. |
| `binary-complex` | Spectral `.bin` | Nonempty native records of three `double` values; complete records and finite values. |
| `tdnrg-work` | `tdnrg_work.bin` | Two finite text columns, nondecreasing signed work and nonnegative probabilities summing to one within `1e-8`. |
| `hdf5` | `.h5` | `h5dump` can decode the file, at least one dataset exists, and the dump contains no NaN or infinity tokens. |
| `subspaces` | `subspaces.dat` | Iteration grammar, increasing iterations, row counts, invariant arity and uniqueness, and `kept <= total`. |
| `states` | `states.nrg` | Iteration and subspace grammar, finite energies and vectors, dimensions, vector counts, coefficient kind, and orthonormality. |

The state validator requires the printed `norm-1` magnitude to be at most
`1e-8`. Recomputed squared norms may differ from one by at most `1e-4`, and
pairwise inner-product magnitudes may be at most `1e-4`.

When an ordinary `energies.nrg` reference is active, the state validator also
requires the actual state dump to cover the same actual energy-dump iterations,
subspaces, eigenvalue counts, ordering, and canonicalized energies. The
ordinary `energies.nrg` file is independently compared with its reference using
the selected text tolerances. Excluding `energies.nrg` disables this additional
state-to-energy correlation.

The HDF5 validator requires the program `h5dump` in `PATH`. If it is missing, the status is `2` (error), not
`1` (difference).

## Stale-output cleanup

```sh
test/clean-physical-output.pl
```

The cleaner accepts no arguments and operates in the current directory. It
removes `DONE` and regular entries classified by `PhysicalOutput.pm`. It does
not remove `data`, `param`, logs, reference metadata, or arbitrary unclassified
files. It refuses to recursively remove an output-like directory.

Running cleanup before the executable prevents stale results or a stale `DONE`
marker from making a failed calculation appear successful.

## Wrapper scripts

`mycomp-ignoresigns.pl` and `compare-ignoresigns.pl` run `mycomp.pl` and `compare.pl` with the additional
option `--ignore-signs` and accept the same arguments.

## Adding a regression reference

For an ordinary deterministic text output:

1. Add the expected file under the case's `ref/` directory.
2. Use the standard tolerance policy unless the output has a demonstrated,
   domain-specific numerical requirement.
3. If needed, add `FILENAME.tol` with the narrowest suitable absolute and
   optional relative tolerance.
4. Prefer a literal zero in the reference for quantities that mathematically
   vanish.
5. Run the individual regression and the comparator contract test.

For binary and HDF5 files, and text files whose content depends on the platform, add a `.physical-outputs`
declaration instead of a binary reference file. Add a new validator only if the existing ones cannot check the
required property.

When adding a new physical-output basename or spectral naming family, update
`PhysicalOutput.pm`, cleanup expectations, strict extra-output tests, and any
manifest compatibility rules together.

## Testing the comparison tools

The CTest name of the test is `comparator_contract`. From the repository root, run:

```sh
ctest --test-dir build -R '^comparator_contract$' --output-on-failure
```

It can also be run directly without a configured build tree:

```sh
perl test/scripts/comparators.t test
```

It covers text parsing, tolerance boundaries, nonfinite and unrepresentable inputs, sign handling, companion
tolerance files, strict-mode policies, special file names, exclusions, `.physical-outputs` declarations,
state-vector consistency, and the removal of old results.

Useful syntax checks are:

```sh
perl -c test/mycomp.pl
perl -c test/compare.pl
perl -c test/scripts/comparators.t
```

## Suite-local comparison helpers

`tools/integ/check_scalar.pl` is used by the tests of `integ`. It requires explicit absolute and relative
tolerances and exactly one finite numeric scalar in each input. It uses the same combined tolerance formula
but does not support several records or fields, `.tol` files, or directories.

Tests that call `cmp` or `diff` require identical bytes or text; the tolerances in this document do not apply.

## Independent Chain Backends

Tests that calculate a scalar chain are registered as `base_legacy` (Lanczos) and `base_rkpw`, each in its own
directory of the build tree. Both use the same input files and references. An RKPW test neither uses the
Lanczos method nor reads the output of another test, so it can be run alone. The labels and the options of
`cmake` are in the [testing
guide](../docs/docs/testing.md#independent-chain-backends).

Tests of parsers, symbolic templates, prepared `data` and default values do not calculate a chain and exist
only once. In particular, `nrginit_chain_defaults` checks which method is selected without calculating a
chain.

| Group | Cases and conditions |
| --- | --- |
| Initializers | `nrginit++`: [see below](#native-initializer); for `nrginit`, the directories `test/nrginit`, `test/nrginit_spsu2`, `test/nrginit+nrgrun`, `test/models` and their long versions, with Mathematica and `SYM_ALL`, long cases with `TEST_LONG`; `nrginit_pipeline_rkpw` for the complete calculation |
| Tools | `adapt`, `nrgchain`, `instantiate`, `nrgspawn`, and comparisons with `mixchain`; some need a symmetry option or Mathematica |
| Chain calculated by `nrg` from a stored seed | 17 cases with the label `chain-fixed-seed`; the seed does not depend on the method |
| Preparation from the original input | 9 cases `base_prepare_*` with `nrginit` (Mathematica), further ones with `nrginit++`; label `chain-preparation`; `data` is generated anew before the solver runs |
| Scientific SIAM input | 3 cases for each initializer; labels `scientific` and `chain-generation`; `TEST_SCIENTIFIC` and `SYM_ALL`, for `nrginit` also Mathematica |
| [Local AutoSym models](scientific/AUTOSYM.md) | 18 cases; `TEST_SCIENTIFIC`; with `nrginit++` for each enabled symmetry, with `nrginit` if a kernel is found and `SYM_ALL=ON` |
| [Longer AutoSym chains](scientific/AUTOSYM.md#longer-wilson-chains) | 3 cases under the same conditions; the basic symmetries suffice, `SYM_MORE` adds `ISO` to the comparison with truncation |

`ctest -N` lists the tests that the current configuration contains.

### Staging Contract

`add_chain_test` in `ChainBackendTests.cmake` defines a test for one method. It copies only the input files
listed in the call to the directory of the test, not whole result directories. A stored seed or a symbolic
template can be such an input, but not data generated by the other method. The `ref/` directories in the
source tree are shared and never written. `chain-backend.pl` sets the parameters that select the method inside
the `[param]` block and inserts missing ones there, not after an `[extra]` block. A parameter that occurs
twice or a repeated `[param]` block is an error.

| Mode | Parameters set |
| --- | --- |
| `initializer` | `tri=old` or `rkpw`, and `tridiag_method=lanczos` or `rkpw`; `tri=cpp` or `none` in the source is kept |
| `tool`, `runtime` | `tridiag_method` |

The parameter files are written during configuration, for inspection, and again before each run.
`chain-backend.pl` sets `CHAIN_TEST_BACKEND` for the test and refuses to run in the source directory of the
test. Because the method is written explicitly, copied tests do not depend on the defaults of the programs.

If the tests of one method are removed, keep the shared input files, the references and `chain-backend.pl`.
`chain_backend_contract` and `chain_registration_contract` check the copying and the definition of the tests.
A new test for the second method must not need new reference results or larger tolerances.

### Scalar Star Contracts

`nrgchain21_star_ranges_legacy` and `nrgchain21_star_ranges_rkpw` check analytic and tabulated hard gaps with
finite bounds, interpolation at energies between the table points, the retained weight, the mode that loads a
star, the scaling in `instantiate`, and the rejection of incomplete or unordered tables, energies outside
their shell, collapsed intervals, and unsupported mesh modes. Ungapped cases with a long chain use `mMAX=800`,
`Nmax=100`: flat densities, also scaled by `1e-200`, with linear and Steffen interpolation, and a linear
pseudogap down to the smallest positive normal number without a lower bound on the density in the mesh. A
separate case checks `theta=3*denorm_min`, where the contributions of the two branches are combined before the
final rounding.

The unit test `tabulated_density` checks the amplitudes calculated from the tabulated density, and
`adapt_high` the mapping of the integrated weight for hard gaps and the writing of `FSOL.dat` under a
temporary name. Build and run these groups with:

```sh
cmake --build build --target adapt_high tabulated_density adapt nrgchain instantiate --parallel 2
ctest --test-dir build -R '^(adapt_high|tabulated_density)$' \
  --output-on-failure --no-tests=error
ctest --test-dir build -R '^nrgchain(20_rkpw|21_star_ranges)_(legacy|rkpw)$' \
  --output-on-failure --no-tests=error
```

The `nrgchain20_rkpw_*` tests check for each method separately that calculating, saving and loading a chain
agree between the tools. Only the RKPW method can end the chain exactly at the last level of a finite star.
The corresponding tests of `nrginit` are:

- `nrginit_dmft_empty_*`: shells without weight in the `Y` and `C` discretizations, whose energies are set to
  the midpoint and have no effect, analytic moments, and the largest chain length for each method.
- `nrginit_hardgap_mapping_*`: weight at the cutoff, scaling with the bandwidth, interpolation in energy,
  range covered by the table, and rejected input.
- `nrginit_serialization_*`: files written with a full chain, `tri=cpp` and `tri=none` at bandwidths `1e-20`
  and `1e-305`, preservation of tiny coefficients, rejection of `CHOP`/`EPSCLIP` with RKPW, and clipping with
  the Lanczos method.

They require Mathematica and `SYM_ALL`, but not the C++ solver:

```sh
ctest --test-dir build -R '^nrginit_(dmft_empty|hardgap_mapping|serialization)_(legacy|rkpw)$' \
  --output-on-failure --no-tests=error
```

## Native initializer

The tests with the label `nrginit-cpp` generate seeds with `nrginit++`, compare them with stored references,
and run `nrg` on them. They do not need Mathematica (`NRGLJUBLJANA_ENABLE_MATHEMATICA=OFF`) and are named
`nrginit_cpp_<case>`. Cases that calculate a chain exist twice, with the suffixes `_legacy` and `_rkpw` for
the [two tridiagonalization methods](#independent-chain-backends). In cases with `_deferred` in the name `nrg`
calculates the chain from the star (`tri=cpp`).

```sh
cmake --build build --parallel 2
ctest --test-dir build -L '^nrginit-cpp$' --output-on-failure --no-tests=error
```

With `TEST_SCIENTIFIC=ON`, also build the [scientific test tools](scientific/README.md#running-tests).

The tables omit the prefix `nrginit_cpp_` and the suffix for the method. "Seed" means that `data` is compared
with a reference, "solver" that the results of `nrg` are compared too. (L) marks cases that need
`TEST_LONG=ON`. The tables do not name every case; `ctest --test-dir build -N -L '^nrginit-cpp$'` prints the
full list.

### Language, Options And Operators

| Cases | What is checked |
| --- | --- |
| `wolfram`, `sneg_primitives`, `legacy_sneg_hooks` | Interpreter of the Wolfram Language subset; operator algebra, hooks, observables defined in `nrginit++` |
| `legacy_parser` | Numeric Wolfram Language expressions in the model parameters, with a twisted Yoshida bath |
| `boolean_options` | Accepted spellings of `polarized` give the same coefficients; an invalid value leaves the previous seed unchanged |
| `chain_dispatch` | Full, deferred and seed-only generation; which parameter selects the method for a full chain |
| `custom_model` | Models defined in `.m` files and built-in Kondo models, see the list below |
| `nrginit3_QS_ops`, `nrginit4_QS_ops_more` | Singlet, doublet and triplet seed matrices in QS |
| `operator_definitions`, `total_observables`, `impurity_basis` | Operators in `modeloperators.m`: normalization of triplets, messages about definitions that do not fit the symmetry type; built-in totals such as `SZtot` against explicit sums; order and errors of `impuritybasis` |
| `settings_diagnostics`, `retired_settings` | Error messages and warnings for settings that would give wrong or missing results |
| `nrginit5_QSZ_ops`, `nrginit17_QSZ` | Seeds in QSZ. Solver cases in QSZ also cover the variant `MAGFIELD`, spin-resolved real-frequency and Matsubara spectra, and deferred tridiagonalization |
| `nrginit9_calcopq_d1`, `nrginit10_calcopq_d2`, `nrginit13_calcopq_d5`, `nrginit37_calcopq_d6` | Seeds: SPU1 normal and anomalous doublets; parts of the local Hamiltonian, spin-specific NONE doublets, SPU1 anomalous doublet `AC_d` |
| `nrginit11_calcopq_d3`, `nrginit12_calcopq_d4` | Seeds: an additional Wilson site and a self-energy operator defined by the model; double dot with normal and anomalous self-energy operators on both dots |
| `legacy_Himp`, `legacy_sigma_trick_siam_qs` | Expectation values of the impurity and hybridization energy; matrix of the composite operator `B_d` and self-energy spectra with both cross correlations with `A_d` |
| `test402*` (QSZ; DBLQSZ with (L) and `SYM_ALL`) | Two-channel Anderson model: spin-resolved spectra, self-energy doublets and their anticommutators |

`custom_model` checks

- `globalB` against an explicit spin term on site zero
- `solpath`, the ungapped tail, and the hybridization weights with and without a hard gap
- precedence of the hopping parameters and the field energy of two decoupled dots
- explicit parts of the local Hamiltonian and their `[extra]` substitutions
- a nonzero same-spin anomalous term in both parity sectors
- the reduced impurity spin matrix element, spin projections, and mirror parity of two-channel Kondo models;
  unequal exchange in two channels
- the Yoshida exchange correction from the spin-1/2 singlet energy
- the projection of the singly occupied model in QS and QSZ, with the occupation and creation matrices
- the signed `O_fxx` singlet transition against the matrix element of the chain-end fermion
- `jc2` against the derivative of the ground-state energy
- spin-1 anisotropy and the ground-state spin in a complex `FULLBY` field
- two unequal impurity spins in the conserved projection and in `SZtot`

### Bands, Chains And Templates

| Cases | What is checked |
| --- | --- |
| `test40_tri_deferred`, `test41_tri_mMAX40_deferred`, `legacy_spectral_gtls-qsz-T1e-10_deferred` | Deferred flat band: default and shortened star, GTLS spectra at low temperature |
| `nrginit40_polarized`, `nrginit106_flat_with_bulk_field` and other polarized cases | Spin-dependent coefficients and spectra, also deferred with nonzero `bulkh` |
| `asymode_step`, `asymode_step_bandrescale` | Spectra from tabulated densities with full and deferred chains, for the bands of `test33_Delta` and `test34_bandrescale`. `adapt` recalculates the representative energies, because the stored tables of these two cases contain negative values, which the initializer refuses. The references were calculated from a Mathematica seed. The solver tests use the stored `data` without changes |
| `test46_adapt_regenerate`, `test48_adapt_tri=old_prepare`, `test50_ref1_prepare`, `test52_ref2_prepare`, `test54_ref3_prepare` | `adapt` calculates the tables of representative energies from `Delta.dat`, then `nrginit++` the full chain |
| `bandrescale` | Multiplying all energies and `bandrescale` by $D$ changes only the unit of energy; coefficients imported from `nrgchain` contain `bandrescale` once |
| `template_hybridization` | `instantiate` with `band=flat` gives the seed energies and the chain of direct generation, and stops without `Gamma` |
| `test47_nrgchain`, `test47_nrgchain_prepare` | Import of stored `xi`, `zeta`, `theta` tables, QS seed and solver; the same with tables recalculated by `adapt` and `nrgchain` |
| `test49_template1`, `test51_template2`, `test53_template3` | `nrginit++` writes `data.in`, `instantiate` inserts the stored tables; seed and solver. `Gamma=-999` selects the hybridization weight from `theta.dat` |
| the same with `_prepare` | Tables calculated anew before `instantiate` |
| `nrginit-cpp-dmft` (label) | Yoshida discretization of asymmetric and semicircular densities, different channels and spins, interleaved iteration, real pairing; full and deferred chains |
| `legacy_discretization_d1cos`, `test30_cosine_band` | Semicircular density with Yoshida and Z discretization; seed of the full chain, solver with full and deferred chains |
| `nrginit42_discY`, `nrginit43_discC`, `nrginit43_discC_twist` | Yoshida and Campo–Oliveira seeds, Campo–Oliveira star at a fractional twist; twisted Yoshida cross-spectra from direct, deferred and template initialization |
| `nrginit45_Ninit=1`, `nrginit45_Ninit=2`, `test28_Ninit1`, `test29_Ninit2` | Larger initial clusters: seeds; solver with full and deferred chains |
| `test42_model_1orb`, `test43_model_2orb`, `test44_model_2orb_U`, `test45_model_2orb_JU` | Models written in Wolfram Language with deferred chains and the length derived from `Tmin`: independent impurities, density coupling, exchange coupling; seed and solver |
| `nrginit47_GENERATE_TEMPLATE`, `nrginit2_generate_template` | Layout of the template; `instantiate` and `nrg` before and after a change of model and chain parameters; identity, impurity doublet and spin triplet |
| `template49_ref`, `template50_template`, `template50_generate` | SPSU2 model with phonons: long chain from the local model; `instantiate` with the stored template; new template, solver, and comparison with a new direct seed after a change of parameters |

### Solver Settings With New Seeds

| Cases | What is checked |
| --- | --- |
| `test1_qs`, `test503_QS_ref` and the QS cases for solver options | Truncation and safeguard settings, annotated and absolute energies, shell averaging, eigensolvers, DM-NRG and FDM observables, thermodynamics of short chains, Matsubara and real-frequency algorithms, broadening, selection of states in the last shell, charge projection, HDF5 output with and without density matrices. The two QS cases with 100 sites use `preccpp=4096`, so that the Lanczos chain is accurate up to the last site |
| `mpitest1_qs` | FDM calculation with two MPI processes |
| `test_resume`, `test_resume_fdm`, `test_resume_generation` | Restart, reuse of density matrices, consistency of the checkpoint identifiers |
| `test208_absolute_minimal`, `test209_absolute_truncation` | Iteration and truncation with absolute energies, from the stored `PARAMPRE` input |
| `regr2*` (four cases) | Two-channel QS bath: DM-NRG spectra for different settings of the last shell and the density matrix |
| `test320_QS_ref` | `spinless=true` projection of a QS seed; occupations and density correlations |

### Superconducting, Complex And Driven Models

| Cases | What is checked |
| --- | --- |
| `nrginit-cpp-complex` (label) | Phase-dependent hopping, complex constant gaps, baths with up to three channels, local isospin observables, complex pairing with deferred reconstruction of the normal chain |
| `complex_U1_x`, `complex_U1_y`, `complex_SU2_*` (L) | SIAM in a field along $x$ and $y$; all single-axis fields and a mixed field, with the spin along the mixed field and spin-resolved spectra |
| SPU1 cases (`SYM_MORE`) | Spin sectors of the seed, common and channel-specific pairing, polarized chains, anomalous spectra. Deferred cases reconstruct the normal chain and take the pairing coefficients from the seed |
| SPSU2 cases | Reduced spin matrices, pairing of both signs, anomalous spectra, spin susceptibilities, projection on spin parity |
| `nrginit_delta1` | Seed of the paired bath with explicit `Nmax=0`, coefficient and observables of site zero |
| `test511_SPSU2_gap_more`, `legacy_spsu23`, `legacy_spsu25` (L) | Paired SIAM: anomalous spectra, observables at finite temperature |
| `spsu2_kappa*` (four cases), three complex SPSU2 cases, `conv_pairing_kappa*` (two cases) | Imported chain tables with anomalous hopping, for both signs and with onsite energies; effect of complex normal hopping and pairing |
| `phonons1_Nph=5`, `phonons2_Nph1=1_Nph2=2` | SPSU2 Anderson model with one phonon mode: displacement, number, occupation projectors; two modes with different cutoffs |
| `floquet_modes`, `floquet_spu1`, `floquet_spu1_runtime`, `floquet_spu1_runtime_complex` | Seeds with one and three modes against the analytic spectrum, invalid cutoffs; driven Anderson model with auxiliary factors of zero cutoff; drive harmonics rotated by conjugate phases (complex Floquet matrices) |
| `chain_file_seed` | Seed from `chain_file` against the seed with the same coefficients from manual tables; the thermodynamics of `nrg` for both |
| `floquet_period` (`SYM_MORE`) | `customfloquet` averages over one period: driven interacting level, two noninteracting levels, replicas with almost equal truncation cost |
| `mixchain_spsu2_nrginit` | `nrginit++` against `mixchain` for a BCS bath, including the sign of the pairing |
| `SDS_physical`, `SDS_gap_inputs` | `ONE/SDS` and a [local model](test_long/supercurrent_SDS_physical/model.m) at phases `0.3 Pi` and `0.5 Pi` with opposite gaps on every site: signed `jc2`, all 64 seed states, and all 1,024 states after one step against an independent noninteracting left/right-lead calculation; normal limit, rejection of inconsistent gaps |
| `supercurrent_SDS_0.3Pi`, `supercurrent_SDS_0.5Pi` (L) | Phase-dependent seeds, pairing tables with opposite gaps on every site, signed Josephson currents |
| `legacy_conductance_{qs,qsz,spu1}`, `legacy_conductance_i1_1`, `legacy_majorana` (L) | `MAJORANAUPDO` without anomalous hopping: conductance spectra; time-domain integrals of the SIAM; explicit SNEG fermions with nonzero anomalous hopping |

### Several Channels And Impurities

| Cases | What is checked |
| --- | --- |
| `conv_rungs*` (eight cases) | Imported diagonal and mixing coefficients for QS, QSZ and polarized QSZ Anderson models; seed and solver |
| `clean_*`, `nrginit102_ZERO`, `nrginit103_ZERO_COUPLED`, `legacy_substeps_one_siam_*` | Models `CLEAN`, `ZERO` and `ZERO/COUPLED`: seeds of the bath and observables; two-channel `ONE/SIAM`: regular and interleaved iteration with full and deferred chains |
| `zero_none`, `zero_p` (L) | Two-channel `ZERO` seeds; charge, pairing and spin observables |
| `legacy_p_p2` (L) | Two-channel Anderson seed with parity: occupation projectors, spin matrices. A separate solver test (L) iterates from the stored seed |
| `nrginit100_SIDE`, `nrginit101_SIDE_MAGFIELD` | Side-coupled dot in QS and QSZ: seeds, occupation and spin correlations |
| `legacy_globalop_Q1Q2-QS`, `legacy_globalop_Q1Q2-SPSU2` | Total and channel charge matrices, Fock-space correlations of the two-channel `ONE/SIAM`. The SPSU2 seed comparison groups the matrix weights within `3.7e-6`, because the small gap splits near degeneracies; individual energies use the standard tolerance |
| `legacy_chit-SC-spsu2` | Total charge and isospin susceptibilities with full and deferred chains; staggered isospin matrices in the seed |
| `legacy_qs_qs4ch-1` (L) | Four-channel QS bath and the matrices of the chain-end fermions |
| `legacy_qsz2`, `su4_polarized` | Two-orbital `SU4` model: spin-resolved spectra of both impurities, spin and occupation correlations; four different bath weights against analytic levels and ground-state energy |
| `conv_3ch_*` and other spinful three-channel Anderson models in QS, QSZ, ISOSZ | Hybridization with one channel and different hybridization with all three, operator `SZdz` from `modeloperators.m`, deferred chains |
| `legacy_sl3`, SL and SL3 cases with one to three channels | Seeds, occupations, real-frequency and time-domain spectra of `A_d`; coupled baths, global charges, deferred chains. A local SL3 model checks the grouping of the orbitals and that a rejected interchannel hopping leaves the previous seed unchanged |

### Other Symmetry Types

| Cases | What is checked |
| --- | --- |
| ISO, ISO2, ISOSZ | Seeds: energies and magnitudes of the reduced matrix elements by sector. Solver: phases of the staggered two-channel bath, `B_d` self-energy correlator, spin-resolved spectra in a local field. The explicit impurity `nnop` of the two-orbital ISO2 model is also used. The two long Yoshida SIAM cases use `preccpp=4096` |
| `iso_spin` | Response of the sum of the two site-zero spins along $z$ in QS, QSZ, ISO, ISO2 and ISOSZ, with `SYM_ALL` also ISOLR, ISO2LR and ISOSZLR. Two independent, identical channels are compatible with both isospin sign conventions. One step without truncation gives two free dimers with analytic signed FDM weights, Matsubara Green functions and `T*chi` of the shell |
| `conv_iso2lr_2ch_QS`, `conv_iso2lr_2ch_ISO2`, `legacy_iso2` | QS and QSZ counterparts of the isospin and mirror cases: doublet operator and its sublattice phase in the even impurity spectrum; charge and spin correlations between the dots |
| U1, NONE, P, PP (`SYM_ALL`) | Spin-specific and creation/annihilation blocks of the chain, real pairing, parity of each channel |
| QSZ4, SPZ4 (`SYM_ALL`) | Spectral components between the modulo-four spin sectors. `SZtot` is checked in U1 and QSZ4, and with the same local-field model in `conv_globalop_1ch_QSZ`. Deferred cases use the same sectors and operator conventions |
| LR types | Seeds of bath and impurity with mirror parity; `lrchain`, `nnop` and the even doublet `A_lr` in ISO2LR; equal gaps in the two channels, also with a deferred normal chain. `legacy_spsu1lr4_ref=spsu1` generates the paired two-channel bath for the spin-projection reference |
| SU2, DBLSU2, DBLQSZ, DBLISOSZ | Two spin-specific isospinors in each channel; separate charges and isospins of the channels. `lrchain` assigns the orbitals to the channels; invalid assignments and charge transfer between channels leave the previous seed unchanged |
| QSTZ, QSZTZ (`nrginit107` to `nrginit109`, three-channel convention cases) | Orbital sectors, combined blocks of the chain fermion, thermodynamics of the bath, impurity spectra; `mtTzDoubletOp` for `d[1]`; deferred chains |
| `qsztz_one_step` | Ladder blocks and signed transverse spectra against the free dimer at zero field and under field reversal; spin-resolved doublet operator |
| `qstz_spin_T02`, `qstz_spin_T07` (`TEST_SCIENTIFIC`) | Spin response against the independent free-fermion result |
| `conv_orbital_3ch_QST`, `conv_orbital_3ch_QJ` | Bath seeds: reduced fermion matrices, thermodynamics |
| `qst_tensor_spectrum`, `qj_tensor_spectrum` (`TEST_SCIENTIFIC`) | Orbital-triplet and fermionic quadruplet peaks against the free two-site bath |
| `legacy_qst_benchmark1_seed` | QST seed with spin-1 and orbital-1 impurity states |

### Kondo Models

| Cases | What is checked |
| --- | --- |
| `legacy_model_kondo_*`, `conv_aniso*`, `legacy_chit_*xyz-*` and longitudinal-field cases | `KONDO`: seeds; transverse spectra in QSZ4 and SPZ4, spin observables in U1 and P |
| `legacy_sigma_trick_kondo`, `legacy_aniso-xz`, `legacy_su2_aniso3` | Anisotropic Kondo seeds and solver. The two SU2 cases set `options=COMPLEX` and use the stored `modeloperators.m`; the seeds are compared by matrix norms within each pair of energy eigenspaces |
| `sp2k_couplings` (`SYM_MORE`) | Symplectic seeds of `instantiate` against models of `nrginit++`; with `discretization=Y` the factor $A_\Lambda$ multiplies the exchange and $\sqrt{A_\Lambda}$ the hopping |
| `nrginit105_bcsgap12`, `test300_QS_ref`, `test305_SPSU2LR`, `test308_QSLR`, `legacy_spsu2lr_gap`, `legacy_spsu2lr_nogap` | Two-channel Kondo seeds, the first with unequal gaps; solver for the other five |
| eight two-channel cases in U1, DBLSU2, DBLISOSZ, P, PP, SPU1LR, SU2, QSZLR | Seed and solver, with the longitudinal impurity operator where present |
| `legacy_one_jkondonew`, `legacy_one_jkondonew_substeps`, `legacy_iso_iso2`, `test310_QS_ref`, `test311_ISOLR` | Singly occupied `ONE` model |
| `legacy_qs_nrg3ch`, `legacy_qsz3`, `legacy_iso_iso3` | Projected three-channel exchange in QS, QSZ and ISO. The `legacy_qsz3` seed comparison groups levels within `2e-8` for the matrix norms and compares each energy with the standard tolerance |
| `legacy_iso2_kondo1`, `legacy_O_fxx` | One-channel projected model and the spectrum of its composite fermion |
| `legacy_spsu2-3ch-*` (five cases) | Exchange models with spin 0 and 1/2, with and without pairing; seed and solver |
| `legacy_dblsu2_2`, `legacy_dblisosz2` | `KONDO2CH` with separate isospins of the channels |
| `legacy_isosz_isosz1`, `legacy_globalop_SZtot1`, `complex1`, `test304_PP_more` (L) | `O_f` spectra in ISOSZ, longitudinal global spin, complex spin response in a mixed-axis field, spin-1 `PP` model |
| `test401*_model=ONE`, `legacy_spsu1lr3` | `ONEKONDO2CH` in QS, QSZ, DBLQSZ and SPU1LR, the last with equal gaps and mirror symmetry |
| `legacy_model_twokondo1`, `legacy_su2_su2_3`, `legacy_su2_su2_4` | Seeds with two impurity spins; `TWOKONDO2CH` seeds and solver with the composite-fermion spectra of the first impurity. The seed comparison groups levels within `3.6e-6` for the matrix norms because of the small splittings in the transverse field; each energy is compared with the standard tolerance |

### Related Tests Outside This Label

| Tests | What is checked |
| --- | --- |
| `pairing_uniform_gaps` (`test/pairing`) | NRG without truncation from both initializers against exact diagonalization of a chain with the same gap on every site: `bcsgap` and `bcsgap1` for one channel, two channels with gaps of opposite sign, complex gaps, `ONE/SDS` with `bcsgap2=-bcsgap1` against the junction in the lead basis. Input that must be refused (no `data`): `SDS` with equal nonzero gaps, `bcsgap` with `bcsgap1`, ..., an incomplete set, and `SDSCORRECT` |
| `nrginit_complexsds`, `nrginit_sds` | Seeds of `nrginit` with `COMPLEXSDS` and `SDS` (opposite gaps): ground-state energy and excitations at each nonnegative spin projection against an independent finite cluster |
| `legacy_lrspin`, `legacy_hook_basis`, `legacy_manual_v_*` | Seeds of `nrginit`: exchange parity and singlet–triplet splitting (`LRSPIN`), dimensions of the sectors after a spin is added (`hook_basis`), scalar and spin-mixing hybridization (`band=manual_V`) |
| `nrginit47_GENERATE_TEMPLATE` and three SPSU2 template cases | `data.in` of `nrginit` and the Hamiltonian files it refers to; default layout and both options for external matrices |
| `test46_adapt_prepare_*` to `test54_ref3_prepare_*` | The preparation cases above with `GENERATE_TEMPLATE` of `nrginit` and `instantiate`. In `test53_template3` the template is generated before the tables of the bath |
| `test49_template1_archived_*` | `instantiate` with the stored template and coefficients |
| `supercurrent_SDS_0.5Pi_prepare_*` (L) | Tables of `nrginit` with opposite gaps on every site |
| `nrginit_su4_*` | The `SU4` check for `nrginit`, with the additional variant `MIXING` |

With `TEST_SCIENTIFIC=ON`, the `nrginit_cpp_scientific_adaptive_*` tests check the adaptive broadening of
`nrginit++`: calibration for the SIAM, line shape of the resonant level, and derivatives from direct
initialization and from templates.
