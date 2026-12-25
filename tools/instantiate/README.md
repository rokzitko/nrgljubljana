# `instantiate`

`instantiate` evaluates a template, i.e. a model with symbolic parameters, for the parameters in `param` and writes the input file `data` of
`nrg`: the diagonalized seed Hamiltonian, the operators and the Wilson chain. Use it to repeat a calculation for many parameter sets without
a new run of the initializer, for quenches, and for the [models with symplectic symmetry](#symplectic-impurities), which need no template.

## Example

A template of the Anderson model:

```sh
cat > param <<EOF
[param]
model=SIAM
symtype=QS
options=GENERATE_TEMPLATE
band=flat
tri=rkpw
Lambda=3
Nmax=25
Ninit=0
substeps=false
keep=200
ops=n_d
[extra]
U=0.1
delta=0
Gamma=0.01
EOF
nrginit++                     # writes data.in, ham_* and op.n_d
instantiate --template-dir .  # writes data
nrg
```

`instantiate` prints the coefficients of the chain and the ground-state energy of the seed (`E_gs=`). For other values of `U`, `delta`, `Gamma`, `Lambda`,
`z` or `Nmax` change `param` and run only the last two commands.
[Reusable templates](../../docs/docs/nrginit-workflow.md#reusable-templates) lists the supported models and settings, and what
`instantiate` does not check: after a change of `model` or `ops` without a new template it writes the old model without a message.

## Usage

```text
instantiate [options]
```

| Option | Meaning |
| --- | --- |
| `--param FILE` | Parameter file (default `param`). |
| `--template-dir DIR` | Directory of the template (default `template`). |
| `--diag-seed-only` | Generate and diagonalize the seed, and print its ground-state energy, without writing `data`. The matrices and the chain are written to the files of `--generate-temporaries`. |
| `--wilson-only` | Write only the chain, without a template: `xi.dat`, `zeta.dat`, `theta.dat` and the same tables as `xi1.dat`, `zeta1.dat`, `theta1.dat`. Requires `Nmax` or `mMAX`. |
| `--seed-vectors` | Also write [`seed.vec`](#seed-eigenvectors). Only with a template, and not with the two options above. |
| `--generate-temporaries` | Also write the chain, the sections of the parameter file (`param.param`, `param.extra`) and the matrices (`ham`, `val`, `vec`, `ham.*`, `vec.*`). |
| `--sp2k-kondo`, `--sp2k-fundamental-kondo`, `--sp2k-anderson-hund`, `--sp2k-impurity FILE`, `--bath-only` | [Symplectic impurities](#symplectic-impurities). |
| `-v`, `-vv` | Print the parameters in use to standard error. |
| `-V`, `--version`; `-h`, `--help` | Print the version or the list of options. |

Without `--diag-seed-only` and `--wilson-only`, `instantiate` first deletes `data`, `seed.vec` and `dhdz.in` of an earlier run
([reason](../../docs/docs/nrginit-workflow.md#files-of-an-earlier-run)).

### Wilson chain

`instantiate` calculates the chain as [`nrgchain`](../nrgchain/README.md) does, with the same parameters. This includes the
[bounded hard gaps](../nrgchain/README.md#bounded-hard-gaps), where `hardgap=true` and `boundary=b` give a gap of magnitude `bandrescale*b`, and the
[small shell amplitudes](../nrgchain/README.md#small-shell-amplitudes). For a template of `nrginit++` the method of tridiagonalization follows from
`tri` (`old` is the Lanczos method); otherwise `tridiag_method` selects it, with the default `lanczos`.
With `nrgchain_tables_load=true` a saved star is read. The tabulated $\Gamma(\omega)$, the `FSOL` and `GSOL` tables and `adapt` then
have no effect, but the star is still normalized and checked against the gap.

The seed and `data` contain the physical hopping coefficients. `rescalexi=true` in `[param]` is therefore an error, except with `--wilson-only`, which
then writes the rescaled coefficients of `nrgchain`. The message for a template of `nrginit` is

```text
rescalexi=true is not supported for full instantiation or --diag-seed-only: seed generation requires unrescaled Wilson coefficients. Use rescalexi=false (the default), or --wilson-only for rescaled chain output.
```

`nrgchain_tridiag=false` stops the program with `instantiate requires nrgchain_tridiag=true.`

### Seed eigenvectors

The first component of largest magnitude in each eigenvector is made positive, or real and positive in a complex calculation. This removes the arbitrary
sign of the LAPACK routines, so that the matrix elements of the operators are reproducible. It does not fix rotations within degenerate
levels.

`--seed-vectors` writes `seed.vec`. For each subspace of the seed, in the order of `data`, it contains the quantum numbers, the dimension,
the eigenvalues as in `data`, and the eigenvectors, one per row, in the seed basis of the template. The header has two fingerprints: one of the basis (the
quantum numbers, the dimensions and the recipes of the Hamiltonian) and one of `data`. Two runs with the same template and different
values in `[extra]` have the same basis fingerprint, and their eigenvectors give the overlap
$V_fV_i^T$ of the seeds for a quench in [time-dependent NRG](../../docs/docs/tdnrg.md).

## Restrictions

Templates of `nrginit++` can be real or complex (`options=COMPLEX`) and have one
or several channels, for every symmetry type except the [symplectic ones](#symplectic-impurities). In the following cases generate `data` directly with `nrginit++`:

- several channels without a flat band (`instantiate` uses one flat-band
  chain in every channel);
- terms related by a mirror (LR) symmetry that have separate parameters, such as `model=ONE` with `Jkondo1` and `Jkondo2`: each term of a
  template must conserve the mirror parity on its own;
- `model=ONE` with `variant=SDS`: `nrginit++` checks its opposite gaps
  `bcsgap2=-bcsgap1`, `instantiate` does not;
- a model parameter inside an operator function, such as
  `pow[number[d[]] - phi, 2]` (`model=SU4`), and observables that substitute
  the numerical `params`;
- a complex gap (`bcsgap=!...`) and a parameter given as an expression in
  `[extra]`;
- complex templates with `--generate-temporaries`,
  `--diag-seed-only`, adaptive broadening or the [workflow library](../../docs/docs/solver-workflow.md).

These are restrictions of the templates, not of the models. Quenches, too, can be prepared directly; `tdnrg/quench.py` does so by default.

A complex template contains the Hamiltonian $H=\sum_k f_kO_k$, with symbolic
coefficients $f_k$, as its Hermitian part
$H=\sum_k[\mathrm{Re}f_k\thinspace(O_k+O_k^\dagger)/2+\mathrm{Im}f_k\thinspace i(O_k-O_k^\dagger)/2]$,
in which each term is Hermitian. `nrginit++` checks that $H$ is
Hermitian for generic parameter values. The seed is
diagonalized with the LAPACK routine `zheev`.

## Templates of nrginit

In a template of `nrginit` the coupling to the bath has the form `gammaPolCh[1]`. With `band=flat` it is
calculated from `Gamma` (in `[extra]` or `[param]`; required), and the chain and the coupling follow `discretization`, as in
direct generation. For a tabulated $\Gamma(\omega)$ the table contains the strength: `Gamma` is not used, and a warning is
printed if it is given. `--wilson-only` always calculates the chain like `nrgchain`, i.e. for
`band=flat` with `discretization=Z` and $\theta=1$.
[Details](../../docs/docs/nrginit-differences.md#templates-and-the-hybridization-strength)

Supported templates of `nrginit` have one channel, no spin polarization and `Nmax` in `param` (not `Tmin`). With pairing only `symtype=SPSU2`, `band=flat` and `bcsgap` or
`bcsgap1` are possible; write `bcsgap=0` for zero gap. `band` defaults to a tabulated band, so set `band=flat` for a flat one. Other cases stop with one of the messages
`The data.in channel count does not match the Wilson coefficients.`, `Spin-polarized coefficient tables are not supported in this instantiate slice.` or
`Unsupported function coefdelta with 2 argument(s).`

## Expressions in recipes

The recipes `ham_*` are text files with matrices of expressions and can be edited. Allowed are

- numbers, `+ - * /`, parentheses, `Pi`, `I`, and the parameters in `[extra]` and `[param]` that the template uses;
- `Sqrt`, `Exp`, `log`, `Cos`, `Sin`, `Power[a,b]`, `Re`, `Im`, `Conjugate`, `Complex[re,im]`;
- `gammaPolCh[ch]`, `coefxi[ch,n]`, `coefzeta[ch,n]`, `bathCoupling[i,j]`, `coefrung[1,n]`, and with a gap `coefdelta[ch,n]` and `coefkappa[ch,n]`.

`^`, implicit multiplication and `Log` are not allowed. An unknown name is an error with the file, line and column. The program [`matrix`](../../docs/docs/tools.md#matrix) has
other rules for functions and constants.

If a recipe named in `data.in` does not exist in `--template-dir`, `instantiate` takes the file of this name in the working directory, without a message. Remove old
recipes there. Matrix elements smaller than $10^{-14}$ are set to zero.

## Symplectic impurities

These options build the seed from reduced matrix elements in the $\mathrm{Sp}(2k)$ symmetry of $k$ equivalent
channels, $1\le k\le6$. They need no template and always write a complete `data`.

| Option | Impurity | `symtype` | `[extra]` |
| --- | --- | --- | --- |
| [`--sp2k-kondo`](../../docs/docs/howto-multichannel.md#kondo-model-with-symplectic-symmetry), alias `--spin1-kondo` | Spin `spin` (integer or half-integer, e.g. `3/2` or `1.5`; default `1`) with exchange `jz`, `jperp` and the terms $DS_z^2+BS_z+D_4S_z^4$ | `SP2KSU2`, `SP2KSZ` and [lower symmetries](../../docs/docs/howto-multichannel.md#rhombic-anisotropy-and-transverse-fields) | `channels`, `spin`, `jz`, `jperp`, `anisotropy`, `B`, `D4` |
| the same with [groups of channels](../../docs/docs/howto-multichannel.md#groups-of-equivalent-channels) | The same with one isotropic exchange per group | `SP2KGSU2`, `SP2KGSZ` | `groups` and `exchange`, e.g. `groups=3 2`, `exchange=0.404 0.394`, instead of `jz`, `jperp`; `anisotropy`, `B`, `D4` only with `SP2KGSZ` |
| [`--sp2k-fundamental-kondo`](../../docs/docs/sp2k-impurities.md#fundamental-symplectic-kondo-impurity) | Fundamental $\mathrm{Sp}(2k)$ moment with isotropic exchange; the SU(2) label is the charge isospin | `SP2KSU2` | `channels`, `jsp` |
| [`--sp2k-anderson-hund`](../../docs/docs/sp2k-impurities.md#multiorbital-andersonhund-impurity) | $k$ equivalent orbitals with Hund coupling and orbital-diagonal hybridization | `SP2KSU2` | `channels`, `JH`, `V` |
| [`--sp2k-impurity FILE`](../../docs/docs/sp2k-impurities.md) | Any multiplets and reduced tensors given in `FILE` | see [model records](../../docs/docs/sp2k-impurities.md#model-records) | `channels`, optional; must agree with `FILE` |

The linked pages have complete examples and the operators available for `ops`. All these seeds accept the same
[flat, power-law or symmetric tabulated bath](../../docs/docs/howto-multichannel.md#structured-baths).
The exchange constants and hoppings are physical values: with
`discretization=Y` `instantiate` multiplies them by $A_\Lambda$ and $\sqrt{A_\Lambda}$,
respectively ([rule](../../docs/docs/sp2k-impurities.md#couplings-to-the-bath-and-the-discretization)).

For the thermodynamic reference add `--bath-only` to `--sp2k-kondo` or `--sp2k-fundamental-kondo`, in a separate directory with the same chain
settings and without operators and correlators.

## Tests

The tests `instantiate1_u1_perchannel_legacy` and `instantiate1_u1_perchannel_rkpw` check the treatment of `rescalexi` for both methods of tridiagonalization:

```sh
ctest --test-dir build -R '^instantiate1_.*_(legacy|rkpw)$' --output-on-failure --no-tests=error
```
