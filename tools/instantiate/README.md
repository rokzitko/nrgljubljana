# Instantiate

`instantiate` generates solver `data` from symbolic template inputs and the
selected Wilson-chain backend. `--diag-seed-only` stops after generating and
diagonalizing the seed; `--wilson-only` generates chain files without a seed.
Create native templates with `nrginit++` and `options=GENERATE_TEMPLATE`, then
point `instantiate --template-dir DIR` at the bundle. For supported models and
settings, see [native templates](../../docs/docs/nrginit-workflow.md#reusable-templates).

## Implementation gaps

Native templates are real and single-channel. Generate `data` directly with
`nrginit++` (which supports both) for:

- **Several channels.** `nrginit++` writes one `hybridization` and one `zeta0`
  symbol for all channels and only the `f 0` operator; `instantiate` generates
  one Wilson chain from `Gamma`. Needed: per-channel bath symbols, `Gamma1`,
  `Gamma2` (and `bcsgap1`, `bcsgap2`) with one chain per channel, and tests of
  the mirror (LR), channel-symmetry and two-channel models.
- **Complex models** (`options=COMPLEX`). The recipes hold real numbers, the
  expression evaluator is real, and the seed is diagonalized and written as
  real. Needed: complex recipe entries and arithmetic (including symbolic
  phases), a complex Hermitian diagonalization, and complex `data` and
  `seed.vec` output.

Neither restriction is physical. The direct route covers both, including
TDNRG preparation (`tdnrg/quench.py` uses it by default).

`instantiate --spin1-kondo` builds a native reduced seed for `SP2KSU2`
or `SP2KSZ`. Use `--bath-only` with the same settings in a separate
directory to prepare the thermodynamic reference. See the
[multichannel example](../../docs/docs/howto-multichannel.md#spin-1-kondo-model-with-symplectic-symmetry).

Seed-producing modes fix each real eigenvector's sign by making its first
largest-magnitude component positive. Exact zero components are written as
positive zero. The same vectors are used for all operator transformations and
optional `vec*` files, including through the native workflow API. This removes
arbitrary LAPACK sign choices without changing energies or physical observables;
it does not fix rotations within degenerate eigenspaces or backend rounding.

`--seed-vectors` (full template instantiation only) also writes `seed.vec`: for
each seed subspace, in the order of `data`, the quantum numbers, the dimension,
the eigenvalues as written to `data`, and the eigenvectors, one per row, in the
template's seed basis. The header records a fingerprint of the seed basis (the
quantum numbers, dimensions and Hamiltonian recipes) and of the generated
`data`. Two instantiations of one template with different `[extra]` values have
the same basis fingerprint, and their eigenvectors give the seed overlap
\(V_fV_i^T\) of a quench for [time-dependent NRG](../../docs/docs/tdnrg.md).

## Scalar Star Inputs

Wilson generation uses the shared [`nrgchain` pipeline](../nrgchain/README.md),
including root-normalized small-shell amplitudes and bounded hard gaps.
With `hardgap=true`, `boundary=b` is finite in `[0,1)` and gives a physical
gap magnitude `bandrescale*b`. Generated nonzero-gap or analytic `band=flat`
stars require `adapt=false`. Tabulated hard-gap stars require both FSOL
branches to cover `z+1` through `z+mMAX+1`; interpolation is linear in the
converted energies, without extrapolation or a second gap shift. Generated
shells and representatives must pass the same in-shell checks as `nrgchain`.

With `nrgchain_tables_load=true`, density/FSOL/GSOL inputs and `adapt` are
inactive. Saved stars still undergo normalization and declared gap-band
validation. The physical `theta` must remain a positive finite `double`,
even when root-space normalization recovers underflowed shell masses.
These rules apply independently of `tridiag_method`; its production default
remains `lanczos`.

## Wilson Coefficient Scaling

Full instantiation and `--diag-seed-only` require `rescalexi=false` in `[param]`
(the default). Seed Hamiltonians and solver `data` require unrescaled Wilson
coefficients; the rescaled hopping convention is not supported in these modes.
With `rescalexi=true`, both modes fail before configuration reporting, chain
generation, seed diagonalization, or creating/publishing any output files.
Existing `data`, parameter-section sidecars, and temporary artifacts are left
unchanged, including when `--generate-temporaries` is requested.

`instantiate --wilson-only` still accepts `rescalexi=true` for rescaled chain
output. This restriction is specific to seed-producing `instantiate` modes;
standalone `nrgchain` behavior, output names, and coefficient conventions are
unchanged for both `tridiag_method=lanczos` and `tridiag_method=rkpw`.

The `instantiate1_u1_perchannel_legacy` and `instantiate1_u1_perchannel_rkpw`
regressions cover rejection without modifying caller-owned artifacts,
default/false acceptance in both seed modes, and rescaled Wilson-only output.
After the affected target and test inputs have been rebuilt/staged, run:

```sh
ctest --test-dir build -R '^instantiate1_.*_(legacy|rkpw)$' --output-on-failure --no-tests=error
```
