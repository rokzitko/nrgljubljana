# Differences Between nrginit And nrginit++

`nrginit++` (C++, no external program) and `nrginit` (Mathematica with SNEG)
read the same `param`, construct the same Hamiltonians and write the same
format of `data`. For models and settings that both support, the results of
`nrg` agree to numerical accuracy. The programs differ in the checks they
make, in the models and settings they support, and in some conventions of the
local model files. How to run `nrginit` is described in
[Legacy initializer](nrginit-legacy.md).

**Use `nrginit++` for new calculations**, also to test a model that you
intend to run with `nrginit`: it stops in many cases in which `nrginit`
prints `Success!` and writes a wrong seed.

## Cases in which nrginit gives a wrong seed without an error

> **Warning.** In the following cases `nrginit` finishes with
> `Success!`. `nrginit++` stops with an error message.

| Case | `nrginit` | `nrginit++` |
| --- | --- | --- |
| The Hamiltonian breaks the symmetry `symtype`: a field $BS_z$ with `QS`, a transverse field or the anisotropy $E(S_x^2-S_y^2)$ with `QSZ`, `delta` different from zero with `ISO` | The matrix elements between the symmetry sectors are omitted. The calculation runs with a different Hamiltonian. | `H does not conserve …` |
| A condition on a model parameter in a local model, such as `If[eps<0, H1=…]` | `eps` is a symbol, the condition is not evaluated and **the statement is skipped** | `If condition must evaluate to True or False`, with the advice to use `extraeps` |
| The operator `self_d` in a model that does not define `selfopd`, with `options=GENERATE_TEMPLATE` | Unevaluated Mathematica expressions are written to the template. Without this option `nrginit` stops with `The matrix elements of operator self_d are not numbers` | `unsupported observable` |
| A misspelled `variant` of a model that also exists without a variant, e.g. `variant=MAGFELD` with `SIAM`, `KONDO`, `TWOKONDO` or `SIDE` | The model without a variant is used | Error |
| An unknown word in `options` | Ignored | Error |

The results of `nrginit` also change without a message through
[files in other directories and of earlier runs](#files-read-from-other-directories),
[exchange constants](#exchange-constants-and-the-yoshida-discretization) of local models with `discretization=Y`, and
[`density_interpolation=steffen`](#supported-models-and-settings).

The built-in models of `nrginit` check some of these cases (for example
`variant=MAGFIELD` with `QS`), but custom models and custom terms are not
checked. If you must use `nrginit`:

- verify the symmetry by a second calculation with a lower symmetry,
  for example `QSZ` or `U1` in place of `QS`, and compare the energies and expectation values,
- write each line of a sum so that it [ends with the operator](#a-hamiltonian-on-several-lines),
- read `mmalog`, which contains the Hamiltonian and the matrices.

Both programs stop with `unsupported observable` if a name in `ops` is not defined for the symmetry
type, for example `A_d` with `P`, where the operators are `A_d_u` and `A_d_d`. The exceptions are
components of a localized spin that the symmetry type does not resolve, e.g. `SZ` in the model
`KONDO` with `QS`: `nrginit` prints `WARNING: not calculated for symtype=QS: SZ` and omits it. `nrginit++` omits `SZ` and `SZ2`
[without a message](native-observables.md#native-observables).

Both programs also stop if a singlet is not a scalar of the symmetry type, for example `n_d` with an
[isospin symmetry](native-observables.md#occupations-and-charge): `Operator n_d does not conserve the SU(2) quantum numbers`.
`nrginit` does not check operators that contain an impurity spin, and operators of an orbital on which the model
projects with `BASISRULE`.

## A Hamiltonian on several lines

The two programs read the following model differently:

```mathematica
def1ch[1];
H = H0 + H1 + Hc
  + v number[f[0]];
```

In Mathematica a line break ends an expression that is complete. The
second line is a separate statement without effect, and the term $v\thinspace n_{f_0}$ would be missing in the
Hamiltonian. `nrginit` therefore stops with the message `statement without effect`. It checks all statements of
the local files that consist only of a sum or a product. `nrginit++` treats a line break as a space and includes the term. End
the line with the operator, or put the sum in parentheses. Both programs then accept the file:

```mathematica
H = H0 + H1 + Hc +
  v number[f[0]];
```

`nrginit++` in turn requires a semicolon after every statement.

## Templates and the hybridization strength

For a template of `nrginit++`, `instantiate` calculates the chain and the coupling to the bath as in direct
generation, with `Gamma`, `band` and the correction for `discretization=Y`. A template of `nrginit` contains the coupling
in the form `gammaPolCh[1]`, and `band` determines its value:

- With `band=flat` the chain and the coupling are those of direct generation, with `Gamma` and the correction $A_\Lambda$ for
  `discretization=Y`. `instantiate` stops if `Gamma` is missing.
- Otherwise `instantiate` calculates the chain like `nrgchain` and sets the coupling to
  $V=\sqrt{\theta/\pi}$, where $\theta$ is the integral of the tabulated
  [hybridization function](initializer-parameters.md#tabulated-hybridization-functions) $\Gamma(\omega)$ in the `dos` file.
  The table contains the strength. `Gamma` is not used, and `instantiate` prints a warning if it is given.
  This also applies to saved tables (`nrgchain_tables_load=true`).

There is no default: `instantiate` stops if `band` is not set. Set `band=asymode` for a tabulated function. The parameters of the Hamiltonian in a template of `nrginit`, also
`U` and `delta`, are read from `[extra]`. The seed energies are divided by the
[energy scale](data-format.md) of the current `Lambda`, `z`, `discretization` and `bandrescale`, not by that of the template.

## Exchange constants and the Yoshida discretization

With `discretization=Y` exchange constants must be multiplied by $A_\Lambda$ (4 % for $\Lambda=2$, 16 % for $\Lambda=4$, see
[the rule](initializer-parameters.md#correction-factor-of-the-yoshida-discretization)). In built-in models both programs do this. In a **local model file**:

- `nrginit` multiplies the parameters with the names `Jkondo`, `JkondoP`, `JkondoZ`, `Jkondo1`, `Jkondo2`, `Jkondo3`, `Jkondo1P`, `Jkondo1Z`, `Jkondo2P`, `Jkondo2Z`,
  `Jkondo1ch2`, `Jkondo2ch2`, `JkondoDM`, `Jspin`, `Jcharge`, `Jcharge1` and `Jcharge2`, and no others. For another name define the rule in the
  file: `params = Join[{Jx -> gammaA extraJx}, params]`. `gammaA` cannot be used directly in the Hamiltonian.
- `nrginit++` multiplies none of them. Write the factor `gammaA` in the Hamiltonian: `gammaA Jkondo spinspin[d[], f[0]]`.

The same file therefore gives different exchange constants. With `C` or `Z` there is no difference, since $A_\Lambda=1$.

## Files read from other directories

> **Warning.** `nrginit` looks for its modules, for the files named in `param` (`model=NAME.m`, `band=NAME.m`, hooks, `[dmft] run`) and for the optional files
> `custommodels.m`, `customoperators.m` and `modeloperators.m` in the
> directories `~`, `.`, `..` and `~/nrg`, in this order, before its installation directory. A
> forgotten file in the home directory or in the parent directory changes
> the calculation. The files that were found are listed in the output
> (`Loading module …`).

`nrginit++` reads the model file, `modeloperators.m` and the hook from the
paths relative to the calculation directory and has no other search path.
Set `NRG_INIT_NO_USER_MODULES=1` to exclude the home directory from the search of `nrginit`.

The options `READBASIS`, `READHAM` and `READOPS` of `nrginit` reuse files from
earlier runs without checking that they belong to the present model. See
[how to start from clean files](nrginit-legacy.md#working-directory-and-results).

## Supported models and settings

| | `nrginit++` | `nrginit` |
| --- | --- | --- |
| Program required | none | Mathematica or Wolfram Engine |
| Built-in models | [table](model-catalogue.md#models-of-nrginit-and-nrginit) | the same without `SL3`, and [many older models](model-catalogue.md#models-available-only-in-legacy-nrginit) |
| Local models | [subset of the Wolfram Language and SNEG](native-models.md) | complete Wolfram Language and SNEG |
| Channels | up to 4 | up to 5 |
| `Ninit` | 0, 1, 2 | any, limited by the size of the matrices |
| Bands | [table](initializer-parameters.md#values-of-band); expressions in `[dmft] gamma` | also `manual_V`, `name.m`, `[dmft] run` |
| Bulk magnetic field `bulkh` | `QSZ` | `QSZ`, `SPU1`, `QSZ4`, `SPZ4` |
| Spin-mixing bath `pol2x2` | no; use a [matrix chain](matrix-wilson-chains.md) | `U1` |
| Alternating onsite energy `gap` | no | yes |
| `density_interpolation=steffen` for `asymode` | yes | no: **the setting is ignored** and the table is interpolated linearly |
| Hooks | `hook_basis` | also `hook_pre_lanczosinit`, `hook_post_lanczosinit`, `hook_bcs`, `Hcsimpl` |
| Term `perturb` in `param` | no | yes |
| Seed from a matrix chain (`tri=none`, `chain_file`) | yes | no |
| `seed.vec` for [time-dependent NRG](tdnrg.md) with `tdnrg=initial` or `final` | yes | no |
| `impurity_entanglement` | yes | no |
| Adaptive broadening (`dhdz.in`) | `QS`, `QSZ`; `flat`, `asymode` | Scalar chains with `Ninit=0`; the symmetry type and the band are not checked |

`nrginit++` stops with a message if it does not support a setting.

## Differences in local model files

A model file that works in one program may need changes for the other.

| Topic | `nrginit++` | `nrginit` |
| --- | --- | --- |
| Values of `[extra]` parameters | symbols in the Hamiltonian; use `extraeps` or `eps /. params` for the number | the same, but a [condition](#cases-in-which-nrginit-gives-a-wrong-seed-without-an-error) on the symbol is skipped |
| `U`, `Gamma`, `delta` | numbers (symbols in a template) | symbols |
| New operators in `modeloperators.m` | separate statements `mtSingletOp["name", expression];` or the list of `nrginit` | the file must return the list `Join[mtSingletOp[…], mtDoubletOp[…]]` or assign it to `texportable`. Separate statements do not define the operators, and `nrginit` stops with `unsupported observable` |
| Orbitals that are not in the basis, e.g. `n_d` in the Kondo model or in a model with `impuritybasis={d[1]}` | error | error with the list of the orbitals in the basis |
| Unknown functions | error | remain unevaluated |
| Several matching definitions of a function, equally specific | the last one is used | the first one is used |
| Triplet of an orbital, `mtTripletOp["Sloc", d[]]`, in `QSZ` and `ISOSZ` | the three components, [normalized as in `QS`](native-observables.md#declaring-operators) | empty, with a warning: its correlators are zero. Use `SZd`. `SPd` is also empty in `QSZ` and `SPU1`, with a warning; calculate the correlators of $S_\pm$ with `nrginit++` |
| Entries of `[extra]` that nothing reads | warning | no message |
| `Himp` and `Hhyb` if the model does not assign them | the variables `H1` and `Hc` | the terms of `H-H0` without and with operators of the Wilson chain |
| `SZtot`, `Qtot`, `Q1`, `Q2` and the total isospin | built in | define with `mtGlobalOp` in `modeloperators.m` |
| Operators only in `nrginit` | | currents (`cur`, `curUD`, `jIU`, …), `hop0^2`, `hops`, `hopa`, two-orbital projectors `P00`, `Puu`, …, isospin of the orbitals $a$ and $b$, operators of the orbitals $e$ and $g$, `Hinit`, `Hloc`; see `nrginit/operators.m` |

The complete list of operators of `nrginit++` is on the page
[Observables in nrginit++](native-observables.md).

## Numerical differences

- **Precision.** With `tri=rkpw`, the default, both compute the chain in double precision. With `tri=old`, the default of `nrginit` for
  [pairing and other chains that are not scalar](nrginit-legacy.md#wilson-chain-reconstruction), `nrginit` uses `prec` decimal digits
  (default 1000) and `nrginit++` `preccpp` bits (default at least 4096, i.e. about 1200 digits). `nrginit++` accepts `prec` but does not use it.
- **`mMAX`.** Both use `max(80, 2*Nmax)`. With a hard gap `nrgchain` and
  `instantiate` in the symplectic modes, or for a template of `nrginit` with a tabulated band, use `2*Nmax`.
- **Eigenvectors.** The order and the signs or phases of degenerate
  eigenstates in `data` can differ. Matrix elements in `data` are then different although
  all physical results agree. Compare the output of `nrg`, not `data`.
- **Output.** `nrginit` writes its messages to `mmalog`; `nrginit++` writes
  them to the terminal and leaves only `data` (and `dhdz.in` or `seed.vec`).
