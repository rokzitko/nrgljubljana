# Asymmetric Finite-Star Tests

These tests check every program that calculates the Wilson chain of a scalar
bath. The bath consists of four poles, asymmetric in energy, coupled to a
noninteracting impurity. `nrg` solves the resulting chain without truncation.
The chain coefficients, many-body spectra, thermodynamics and impurity Green
function are compared with the exact solution.

`TEST_SCIENTIFIC` enables the tests. They need Python and NumPy as described in
the [suite guide](README.md#running-tests), and Mathematica only for the tests
of `nrginit`. The tests of one tridiagonalization method do not use results of
the other.

## Tests And Commands

These tests exist for each method enabled by `TEST_CHAIN_LEGACY` and
`TEST_CHAIN_RKPW`:

| Name before `_legacy` or `_rkpw` | Calculation of the chain |
| --- | --- |
| `scientific_star_nrgchain` | `nrgchain l`; its coefficients are combined with the stored seed of the same method |
| `scientific_star_runtime` | `nrg` itself (`tri=cpp`) from the `T` block of a stored seed |
| `scientific_star_instantiate` | `instantiate`, including the diagonalization of the seed and the transformation and output of the operators |
| `scientific_star_nrginit_cpp` | `nrgchain`; `nrginit++` then builds the seed with two bath sites |
| `scientific_star_nrginit` | `nrginit` with the star supplied by a hook used only in this test |

The test of `nrginit++` requires `SYM_ALL`, that of `nrginit` also Mathematica
(`Mathematica_FOUND`). All tests have the labels `scientific`,
`chain-qualification`, and `chain-legacy` or `chain-rkpw`. Those of `nrginit++`
and `nrginit` also have `chain-generation`, and that of `nrginit` `mathematica`.

With both methods and `SYM_ALL` enabled, there are eight tests without
Mathematica and two tests of `nrginit`. They use `D=2`, `T=0.05`,
`absolute=false`. The CMake option `TEST_SCIENTIFIC_STAR_EXTENDED=ON` (default
`OFF`) adds the other seven combinations of `D={1,2}`, `T={0.05,0.2}`, and
`absolute={false,true}` for each program and method. This gives 64 tests without
Mathematica, or 80 with `nrginit`. The names of the additional tests contain,
e.g., `_D1_T005_absolute`, and they have the label `scientific-extended`. The
option is independent of `TEST_CHAIN_QUALIFICATION_EXTENDED`, which adds cases
to the [accuracy tests of the chain coefficients](../CHAIN_QUALIFICATION.md).

After configuring, run from the repository root:

```sh
cmake --build build --target nrg nrginit++ nrgchain instantiate --parallel 2
ctest --test-dir build -R '^scientific_star_' --output-on-failure --no-tests=error
ctest --test-dir build -R '^scientific_star_.*_rkpw$' \
  -LE '^mathematica$' --output-on-failure --no-tests=error
```

A direct command must use the shared library of the build tree, as CTest does,
and preferably one thread in the numerical libraries. For example, on Linux:

```sh
LD_LIBRARY_PATH="$PWD/build/c++:${LD_LIBRARY_PATH:-}" \
  python3 -B test/scientific/validate_star.py \
  --backend rkpw --lane instantiate --nrg build/c++/nrg \
  --instantiate build/tools/instantiate --D 2 --temperature 0.2 --mode absolute \
  --work-root build/star-validation
```

`--lane` selects the row of the table. `nrgchain` needs
`--nrgchain build/tools/nrgchain`, `runtime` no other program, and `nrginit`
`--kernel /path/to/WolframKernel`. `nrginit_cpp` needs
`--nrgchain build/tools/nrgchain` and `--initializer build/nrginit++/nrginit++`.
Each run creates a new directory under `--work-root` with a subdirectory `run`;
the files are kept after success and failure. If the stored input is changed or
incomplete, the test stops before it creates a directory or starts a program.

`scientific_unit` checks the exact solution, and the stored seeds of the enabled
methods only. CMake passes the list of methods to it in the variable
`NRG_TEST_CHAIN_BACKENDS`, separated by commas. Without this variable both
methods are checked; to select one, use, for example,
`NRG_TEST_CHAIN_BACKENDS=rkpw python3 -B -m unittest discover -s test/scientific`.
With an empty list no stored seed is checked.

## Physical Reference

`fixtures/asymmetric_star/star.json` contains the physical parameters:

```text
E = {0.9, -0.7, 0.4, -0.2}       order: (+0,-0,+1,-1)
v = {0.06, 0.12, 0.12, 0.24}
epsilon_d = -0.17, U = B = 0
V = ||v|| = 0.3, sum(v^2) = 0.09
normalized amplitudes = {0.2, 0.4, 0.4, 0.8}
```

`finite_star.py` calculates the tridiagonal (Jacobi) matrix of the chain in
physical units by the Lanczos recursion with two full reorthogonalization
passes. It does not read any calculated coefficients. The first onsite energy is
`-0.14` and the first hopping `sqrt(0.1424)`. `xi[0]` is the **f0-f1 hopping**,
not the impurity hybridization `V`.

For the complete four-site bath, the reference Green function follows directly
from the poles, without the chain:

```text
Delta(s) = sum_k v_k^2 / (s - E_k)
G_d(s) = 1 / (s - epsilon_d - Delta(s))
```

The legacy algorithms cannot calculate the chain of a finite star up to its last
site. The legacy tests therefore use `Nmax=2`: the first three sites of the
exact four-site chain. Their reference is the Green function of this **shorter
chain**, not of the full star or of a star without one of the poles. The RKPW
tests use `Nmax=3`: all four sites, with `xi[3]=0` exactly. Both methods must
supply `Nmax+1` hopping coefficients and onsite energies, including the unused
last hopping of the shorter chain.

All calculations start at `Ninit=1`, the impurity plus two bath sites (64 physical
states). The final legacy and RKPW systems have 256 and 1024 states.
`keep=1024`, full diagonalization and the check `kept == total` in each sector
exclude truncation. In the output the seed has index 0 and the first added site
index 1. The spectrum of each chain length is compared with `ed_siam.solve`,
including absolute energies and excitation energies. The reference includes the
bath constant `-sum(zeta)` from the centered onsite terms `zeta*(n-1)`.

Final thermodynamics, identity and impurity occupancy are checked with exact
diagonalization (ED). The real and imaginary parts of the Green function per
spin from `FTmats`, `DMNRGmats` and `FDMmats` are checked at 64 Matsubara
frequencies; because of the asymmetry the real part is not zero. The self-checks
of the reference compare the full star with the direct inversion of the
one-particle matrix, with many-body spectra from occupation numbers, and with
finite-temperature Lehmann Green functions for each chain length.

## Units In Each Test

- The stored tables contain positive energies `abs(E)/D` and normalized `du`.
- `theta.dat` is the **physical** value `pi*0.09`, independent of `D`.
- For `nrginit`, the hook sets `thetaCh=theta`, `df=thetaCh*du_pos^2`, and
  `dfminus=thetaCh*du_neg^2`. `Gamma=1/D` gives
  `theta0=D*Gamma*thetaCh=theta`, hence `sqrt(theta0/pi)=V`.
- `nrginit++` reads the files `xi.dat`, `zeta.dat` and `theta.dat`
  of `nrgchain` with `band=manual`, `tri=manual`. These tables are already in
  the energy units of the calculation, so here `Gamma=1`.
- `import_star.m` runs through `hook_pre_lanczosinit` and replaces only the
  star. `nrginit` still performs the normalization, tridiagonalization,
  construction of the model, diagonalization of the seed and generation of the
  operators.
- The imported double-precision numbers are converted exactly with
  `SetPrecision[..., Infinity]` before the working precision is set to 80
  digits. Each run of `nrginit` first executes `check_star_import.m` with the
  same hook: `0.5` and the next double `0.5000000000000001` must remain distinct
  and equal to the imported binary values. This check uses its own directory
  `import-check/`.
- `band=flat` has no effect: the tables or the hook replace the star. These
  tests do not check the discretization of a continuous band.
- `instantiate` runs with `tri` other than `cpp`, `nrgchain_tables_load=true`,
  and `rescalexi=false`. Its `data` must contain only the `z` block with the
  coefficients, not a `T` block for a later tridiagonalization.
- The stored seeds of `scientific_star_runtime` contain physical `z` entries
  through `Ninit` and the normalized `T` block. For `D=1` only the normalized
  star is converted; the seed is the same. `nrg` prints its coefficients
  **before** multiplication by `D`; the test includes this factor.

All available coefficients are checked: `data/z`, `xi.dat`, `zeta.dat`, the
additional files `xi1.dat`/`zeta1.dat` and copies of theta written by
`instantiate`, or the output of `nrg`. Coefficients use `atol=rtol=5e-15`;
physical results use the tolerances `atol=1e-11, rtol=1e-10` of the scientific
suite. No energy offset or normalization is fitted.

## Fixture Generation

The stored input consists of a symbolic QS template (23 text files: `data.in`,
10 Hamiltonians, 12 impurity-operator matrices) and one seed for each
method, each with its own `provenance.json`.

The template was generated with `GENERATE_TEMPLATE`, `Ninit=1`, `SCALE=1`,
`data_has_rescaled_energies=false` and the operators `I A_d n_d`. It keeps `eps` and
`U` as symbols. `GENERATE_TEMPLATE` calculates no chain; `tri=old` only
avoids checks of the numerical output, and `backend=rkpw` in `provenance.json`
is the method used to check the template afterwards.

`prepare_star.py` runs `sneg.m` and `initial.m` of the repository with
`PACKAGEPATH={NRGDIR}` in separate directories, so that model and operator files
of the user cannot replace those of the repository. The Wolfram kernel finds its
license as usual.

`provenance.json` records the kernel version, the source revision, the hashes of
all initializer `.m` files (without the paths `mix*`) and of their sorted JSON
list, of the preparation, hook, start and import-check scripts, of the input
files and `star.json`, and the precision and complete parameters. Each test
checks this record before it starts a program:

- No template file is missing, changed or unrecorded, and all fields, paths and
  SHA-256 formats are valid.
- The hashes of the five input files agree with the star at `D=2`.
- Seeds have `tri=cpp` and the matching method; templates have
  `GENERATE_TEMPLATE`. Both have `Ninit=1`, `mMAX=1`,
  `prec=80`, physical energies, `bandrescale=2` and `Gamma=0.5`.

The present initializer sources can differ from the recorded ones. A new input
is accepted if its physical results agree with the reference; the phases of
eigenvectors can differ.

To generate and check an input without changing the stored one:

```sh
LD_LIBRARY_PATH="$PWD/build/c++:${LD_LIBRARY_PATH:-}" \
  python3 -B test/scientific/prepare_star.py \
  --backend rkpw --kernel /path/to/WolframKernel \
  --nrg build/c++/nrg --instantiate build/tools/instantiate \
  --work-root build/star-preparation --check
```

Add `--template` to generate the symbolic template instead of a seed with
`tri=cpp`; use `--backend legacy` for the legacy seed. Each input is checked at
both temperatures and with both values of `absolute`. `--write` in place of
`--check` then copies it to the fixture. It updates an existing directory only
if this contains the same set of files as the new input. To inspect a new input
first, use `--check`, or a separate `--fixture` directory that contains
`star.json`.

`validation.json` records the method, the program, the type of reference, the
chain length, the number of omitted bath sites, state counts, numerical checks
and errors. `generation.json` and `initialization.log` describe the run of the
initializer.

## Limits

The tests cover a small, real, scalar, noninteracting system. They do not test
the continuum limit, truncation, interactions with a nonflat bath, complex or
matrix chains, or broadening. The extended tests change the units, temperature
and scaling of the solver, not the star. NumPy and `nrg` may use the same LAPACK
library; the construction of the chain and the Green function from the poles are
independent of it.
