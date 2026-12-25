# Instantiate

`instantiate` generates solver `data` from symbolic template inputs and the
selected Wilson-chain backend. `--diag-seed-only` stops after generating and
diagonalizing the seed; `--wilson-only` generates chain files without a seed.
Create native templates with `nrginit++` and `options=GENERATE_TEMPLATE`, then
point `instantiate --template-dir DIR` at the bundle. For supported models and
settings, see [native templates](../../docs/docs/nrginit-workflow.md#reusable-templates).

## Implementation gaps

Native templates cover real and complex (`options=COMPLEX`) models with one
or several channels, for every symmetry type except the symplectic types (see
`--sp2k-kondo` below). Generate `data` directly with `nrginit++` for:

- several channels without a flat band (`instantiate` uses one flat-band
  chain in every channel);
- mirror-related terms with separate parameters under a mirror (LR)
  symmetry, such as `model=ONE` with `Jkondo1` and `Jkondo2` (each term of a
  template must conserve the mirror parity on its own);
- `model=ONE` with `variant=SDS` (`nrginit++` checks its opposite gaps
  `bcsgap2=-bcsgap1`; `instantiate` does not);
- a model parameter inside an operator function, such as
  `pow[number[d[]] - phi, 2]` (`model=SU4`), and observables that substitute
  the numerical `params`;
- a complex gap (`bcsgap=!...`), a parameter given as an expression in
  `[extra]`, and, for complex templates, `--generate-temporaries`,
  `--diag-seed-only`, adaptive broadening and the workflow API.

None of these restrictions is physical. The direct route covers them,
including TDNRG preparation (`tdnrg/quench.py` uses it by default).

A complex template writes the Hamiltonian $H=\sum_k f_kO_k$, with symbolic
coefficients $f_k$, as its Hermitian part
$H=\sum_k[\mathrm{Re}f_k\thinspace(O_k+O_k^\dagger)/2+\mathrm{Im}f_k\thinspace i(O_k-O_k^\dagger)/2]$,
in which each recipe term is Hermitian. `nrginit++` checks that $H$ is
Hermitian for generic parameter values. The seed is
diagonalized with `zheev`; each eigenvector's first largest component is
made real and positive.

`instantiate --sp2k-kondo` (alias `--spin1-kondo`) builds a native reduced seed
for equivalent or grouped symplectic channels. Set `[extra] channels` from one to six and specify
`spin` as an integer or half-integer (`1` by default, e.g. `3/2` or `1.5`).
All native SP2K seeds accept the same [flat, power-law or symmetric tabulated bath](../../docs/docs/howto-multichannel.md#structured-baths).
The axial seed accepts independent `jz` and `jperp`, the local terms
$D S_z^2 + B S_z + D_4 S_z^4$ (`anisotropy`, `B`, `D4`) and the singlets
`ops=Sz_imp Qzz_imp`. For `SP2KSU2`, `ops=f0 T_imp` generates the local
electron and the exchange vertex for the T-matrix. For `SP2KGSU2` or `SP2KGSZ`, set
`groups` and `exchange` in `[extra]`, e.g. `groups=3 2`, `exchange=0.404 0.394`
for five channels. Request `f0_A`, `T_imp_A`, `f0_B`, `T_imp_B` separately.
`SP2KGSZ` also accepts `anisotropy`, `B` and `D4` and provides `Sz_imp` and `Qzz_imp`.
The exchange constants and hoppings of all SP2K seeds are physical values: with
`discretization=Y` `instantiate` multiplies them by $A_\Lambda$ and $\sqrt{A_\Lambda}$,
respectively ([rule](../../docs/docs/sp2k-impurities.md#couplings-to-the-bath-and-the-discretization)).
Use `--bath-only` with
the same chain settings in a separate directory, omitting operator and correlator requests,
to prepare the thermodynamic reference. See the
[multichannel example](../../docs/docs/howto-multichannel.md#kondo-model-with-symplectic-symmetry).

`instantiate --sp2k-fundamental-kondo` builds a fixed fundamental Sp(2k)
moment with isotropic exchange `jsp`. Its SU(2) label denotes charge isospin.
See the [Sp(6) example](../../docs/docs/sp2k-impurities.md#fundamental-symplectic-kondo-impurity)
for operator normalization and the `--bath-only` reference.

`instantiate --sp2k-anderson-hund` builds a charge-fluctuating `SP2KSU2`
impurity with `channels` equivalent orbitals, Hund coupling `JH` and
orbital-diagonal hybridization `V`. See the [two-orbital example](../../docs/docs/sp2k-impurities.md#multiorbital-andersonhund-impurity).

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
$V_fV_i^T$ of a quench for [time-dependent NRG](../../docs/docs/tdnrg.md).

## Templates of nrginit

In a template of `nrginit` the coupling to the bath has the form `gammaPolCh[1]`. With `band=flat` it is
calculated from `Gamma` (in `[extra]` or `[param]`; required), and the chain and the coupling follow `discretization`, as in
direct generation. For a tabulated $\Gamma(\omega)$ the table contains the strength: `Gamma` is not used, and a warning is
printed if it is given. `--wilson-only` always calculates the chain like `nrgchain`, i.e. for
`band=flat` with `discretization=Z` and $\theta=1$.
[Details](../../docs/docs/nrginit-differences.md#templates-and-the-hybridization-strength)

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
Parameter-section sidecars and temporary artifacts are left
unchanged, including when `--generate-temporaries` is requested.
Full instantiation deletes `data`, `seed.vec` and `dhdz.in` of an earlier run at the start
([reason](../../docs/docs/nrginit-workflow.md#files-of-an-earlier-run)); `--diag-seed-only` and
`--wilson-only` keep them.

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
