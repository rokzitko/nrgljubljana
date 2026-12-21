# Parameter Reference

Save `param` in the calculation directory and run both stages there:

1. `nrginit++` reads the model, discretization and operator settings and writes
   the initial Hamiltonian, operators and Wilson chain to `data`. For models
   requiring Mathematica, use `nrginit` for this step.
2. `nrg` reads `data` and the solver and output settings in `param`.

Defaults in the tables apply when a key is absent. See
[what to rerun after an edit](input-and-configuration.md#what-to-rerun-after-an-edit)
when reusing a calculation.

## Portable File Syntax

`[param]` holds the initialization and solver settings. `[extra]` supplies
model-specific values. For example, a local field term $+B S_z$ on an
Anderson impurity breaks spin rotation symmetry but preserves total spin
projection and charge (`QSZ`). Save this as `param` and run `nrginit++`
followed by `nrg`:

```ini
[param]
model=SIAM
variant=MAGFIELD
symtype=QSZ
band=flat
U=0.5
delta=0
Gamma=0.1
Lambda=2.0
Nmax=4
keep=100
ops=n_d SZd

[extra]
B=0.03
```

Check `custom` for the occupation `n_d` and spin projection `SZd`. Positive
`B` favors negative `SZd`. For `U`, `Gamma` and `delta`, a value in `[extra]`
takes precedence over one in `[param]`. Specify each value in just one place.

- Put one `key=value` assignment on each line.
- Block names and keys are case-sensitive.
- Leading and trailing ASCII spaces around a key or value are ignored. Do not
  use tabs: the `nrginit` parser does not strip them.
- Blank lines and lines whose first character after stripping ASCII spaces is
  `#` are ignored. Tab-indented comments are not portable.
- Inline comments are not supported. For example, `T=0.1 # kelvin` is not a
  valid numeric assignment.
- Do not quote strings. Quotes become part of the value.
- Do not repeat a key. The C++ parser rejects duplicates, while the Mathematica
  parser can overwrite them.
- Write a block header as exactly `[name]`, with nothing else on the line. `nrg`
  also finds an indented header or one followed by spaces or a CR (Windows line
  ending), but the preparation tools do not and keep their defaults. The
  workflow's `read_parameter_sections` checks all of the above.
- Boolean values are case-insensitive and accept `yes`, `true`, or `1` and
  `no`, `false`, or `0`.
- List-valued parameters such as `ops` and `specd` use whitespace-separated
  tokens unless their entry below states otherwise.

Use literal values for solver settings. The `nrginit` launcher evaluates
initializer values beginning with `!` as Mathematica expressions.
`nrginit++` accepts `!` expressions for documented
fields such as `U`, `Gamma`, `delta`, `bcsgap`, and numeric `[extra]`
bindings, using its [supported Wolfram subset](nrginit-workflow.md#models-and-local-operators).
The legacy `perturb` expression and initializer hook files are code inputs.

## Ownership And Diagnostics

The preparation tools' shared parameter-block reader distinguishes a missing
`[param]` block (which retains tool defaults) from seek/read failures (which
throw). `adapt`, including native workflow discretization, requires a regular
parameter file; directories and other nonregular inputs are rejected. Symlinks
to regular files remain supported.

The initializers read settings such as `model`, `band`, `U`, and `Gamma`.
The solver lists unused `[param]` keys under `Unused settings`
and lists `[extra]` keys under `Extra params`. With `chain_file` set, the
solver also reads `Nmax`, `Tmin`, and `Tmin_ratio` to select the run length.

Several settings are read by both stages. Regenerate `data` after changing any
of these generation-locked values:

`symtype`, `Lambda`, `z`, `discretization`, `bandrescale`, `polarized`,
`pol2x2`, `rungs`, `tri`, `Ninit`, `floquet`, `ops`, `impurity_entanglement`, and
`data_has_rescaled_energies`.

For scalar chain input, the initializer stores the resulting chain length in
`data`, and `nrg` obtains it from that file. When `Tmin_ratio` is used, `T`
and `Tmin_ratio` also determine that generated chain length.

`tridiag_method` selects the C++ scalar backend and the initializer's seed
backend for `tri=cpp`/`none`. Regenerate `data` after changing it so the seed
and chain use the same method. With `tri=cpp`, the runtime reads the saved
star and applies `tridiag_method` and (for Lanczos only) `preccpp`; changing
only `preccpp` does not require regenerating that star. When `nrgchain` or
`instantiate` generates coefficient files or `data`, changing
`tridiag_method` requires regenerating those outputs. It does not require
regenerating `adapt` tables.

Physical energies, temperatures, and frequencies are normally expressed in
units of the half-bandwidth `D`, with `k_B=1`. `keepenergy` is a dimensionless
shell cutoff. Degeneracy thresholds act in the current eigenspectrum
convention: shell-rescaled units normally and unscaled physical units when
`absolute=true`. Patching always uses the physical Wilson scale.

## Initializer Parameters

These settings define the model and the `data` file generated by the initializer.
Shared settings also appear in the runtime tables because `nrg` validates or
uses them again.

### Model And Initialization

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `symtype` | string | required | Symmetry implementation. It must also be available in the selected build. |
| `model` | string | `SIAM` | Built-in model name or a local Wolfram Language file ending in `.m`. |
| `variant` | string | empty | Model-specific variant selector. Calculation-local Wolfram models can read it as `VARIANT`. |
| `options` | string list | empty | Advanced initializer options. See [Initializer options](#initializer-options). |
| `perturb` | Mathematica expression | empty | Legacy `nrginit` adds the expression to the Hamiltonian after its normal check. |
| `ops` | string list | empty | Operators to encode in the seed. |
| `impurity_entanglement` | boolean | `false` | Include the bare impurity and its required operators in direct `nrginit++` generation. See [Bare impurity operators](nrginit-workflow.md#bare-impurity-operators). |
| `U` | number | `0.1` | Common model interaction. `[extra] U` takes precedence. |
| `Gamma` | number | `0.1` | Scalar hybridization width $\Gamma=\pi\rho_{\rm bath}V^*V$ for a flat band. `[extra] Gamma` takes precedence. |
| `delta` | number | `0` | Particle-hole asymmetry in the standard Anderson model, $\epsilon_d+U/2$. `[extra] delta` takes precedence. |
| `t` | number | `0` | Common hopping parameter. `[extra] t` takes precedence. |
| `spinless` | boolean | `false` | Use the spinless initializer basis where supported. |
| `checkHc` | boolean | `true` | Legacy `nrginit` uses this switch to check the Hamiltonian before applying `perturb`. |
| `mmadebug` | integer | `1` | Initializer diagnostic verbosity. In `nrginit++` it sets the threshold for `MyVPrint`. |
| `readdir` | path | `.` | First directory searched for saved basis, Hamiltonian, and operator expressions; `..` is a fallback. |
| `writedir` | path | empty | Prefix for saved Mathematica expressions; it does not relocate `data` or `mmalog`. |

The [native `nrginit++` workflow](nrginit-workflow.md#native-initialization)
accepts finite numeric literals and `!` expressions for `U`, `Gamma`, and
`delta` with the same `[extra]` precedence and defaults. Local models also accept numeric
expressions prefixed with `!` in `[extra]`, such as `phi=!Pi/4`.
See [models and local operators](nrginit-workflow.md#models-and-local-operators)
for the model language, including matrix hopping, pairing, list indexing,
and `Simplify` for scalar coefficients and fermion operators.

Direct generation supports
`symtype=QS` or `QSZ` with a flat band or a tabulated
`asymode` band. QSZ also supports
`polarized=true` and the spin-split `band=flat_with_bulk_field`.
Builds with `SYM_MORE=ON` also support real SPU1 and SPSU2 with a flat
band and constant pairing, and ISO, ISO2, and ISOSZ with a
particle-hole-symmetric flat band. SPSU2 and the isospin symmetries
require `polarized=false`. The isospin symmetries also require
`substeps=false` and use `delta=0` for the built-in SIAM.
Builds with `SYM_ALL=ON` also support U1, NONE, P, PP, QSZ4, and SPZ4
with real flat bands. PP needs two channels, zero impurity orbitals,
`Ninit=0`, and `substeps=false`.
QSLR, QSZLR, ISOLR, ISO2LR, ISOSZLR, SPSU2LR, and SPU1LR also
use `SYM_ALL=ON`. They require matching flat bands with
`polarized=false` and `substeps=false`. SPU1LR accepts one or two
channels, and the other LR variants use two channels. The two
pairing coefficients in a superconducting LR seed must agree.
Native SU2, DBLSU2, DBLISOSZ, and DBLQSZ seeds also use `SYM_ALL=ON`
with `band=flat`, `polarized=false`, and `substeps=false`. The DBL types
need two channels and apply each charge or isospin to its own
orbital group. Use `delta=0` for the built-in SU2 Anderson seeds.
Native `QSTZ` and `QSZTZ` use `SYM_ALL=ON` with three flat-band
channels, `Ninit=0`, `polarized=false`, and `substeps=false`.
Set `model` to a local `.m` file with the
[orbital charge declaration](nrginit-workflow.md#native-orbital-projection-models)
for zero or one impurity.
Native `QST` and `QJ` use the same build and band settings with a
bath model such as `model=ZERO3CH`.
[Native QST and QJ baths](nrginit-workflow.md#native-qst-and-qj-baths)
Native models can include spin and orbital impurity kets via a local
`model` with `Ninit=0`, `band=flat`, and zero fermionic impurity
orbitals. Use `ops=S` in total-spin symmetries or `ops=SZ` in models
that expose the longitudinal component.
[Native spin and orbital impurity states](nrginit-workflow.md#native-spin-and-orbital-impurity-states)
Native `model=KONDO` uses one channel and a neutral spin at `Ninit=0`.
Its `[extra]` keys are `spin`, `Jkondo`, and `B` for the default
variant. `ANISONEW` also uses `anD` and `anE`. `FIELDXYZ` uses
`Bx`, `By`, and `Bz` for the field.
`KONDO2CH` uses two channels with `Jkondo1` and `Jkondo2` in place
of `Jkondo` and supports the default and `ANISONEW` variants.
[Magnetic anisotropy](howto-anisotropy.md)

Native `ONEKONDO2CH` uses `variant=FULL` or `FULLBY` at `Ninit=0`.
Set `spin1`, `Jkondo1`, and `Jkondo1ch2` in `[extra]`. Both variants
scale `B` and `Bx` by `g1` and use `an1x`, `an1y`, and `an1z` for the
squared-spin anisotropies. `FULLBY` also uses `g1*By`. Set unused field
and anisotropy coefficients to zero.
[Native spin and orbital impurity states](nrginit-workflow.md#native-spin-and-orbital-impurity-states)

Native `TWOKONDO` uses `spin1`, `spin2`, `Jkondo1`, `Jkondo2`, and `B`
in `[extra]` with an omitted `variant`. `TWOKONDO2CH` uses `variant=FULL`
with a symmetry without channel reflection. It also reads `Jkondo1ch2`
and `Jkondo2ch2` for the second bath, `J12` for the inter-impurity
exchange, `Bx` for the transverse field, `g1` and `g2` for the field
couplings, and `an1x`, `an1y`, `an1z`, `an2x`, `an2y`, and `an2z`
for the squared-spin anisotropies. Both models use `Ninit=0`.
[Native spin and orbital impurity states](nrginit-workflow.md#native-spin-and-orbital-impurity-states)

Spinless `SL` and `SL3` also use `SYM_ALL=ON`, `band=flat`,
`polarized=false`, and `substeps=false`. Both select the spinless
basis by symmetry. `SL3` requires exactly three channels.
In QS, `spinless=true` selects the legacy seed projection onto states
with only spin-up electrons. The seed uses labels `(n, n+1)` for `n`
retained electrons and is iterated with QS symmetry.
The built-in `model=SL3` uses `symtype=SL3`, `Ninit=0`, and an omitted
variant. Set `eps1`, `eps2`, `eps3`, `Gamma1`, `Gamma2`, `Gamma3`, and
the common interorbital repulsion `V` in `[extra]`. When present,
`[extra] tpp` must be zero to conserve the three independent charges.
For direct native generation, `U`, `delta`, and `Gamma` accept real
Wolfram Language expressions prefixed with `!`, such as `delta=!1/10`.
The same syntax is available for the local field `B` and the interdot
hopping `t` in models that use those parameters.
With `model=SIAM` and `symtype=QSZ`, `SPU1`, `SPU1LR`, `ISOSZ`, `SU2`, `U1`,
`NONE`, `P`, `QSZ4`, or `SPZ4`, `variant=MAGFIELD` requires a finite
numeric `B` in `[extra]`. In QS, SPSU2, ISO, and ISO2 that variant requires
`B=0`. `SIAM` with `variant=MAGFIELDXYZ` takes `Bx`, `By`, and `Bz`
in `[extra]`. Supply zero for unused components and select a symmetry
that conserves the chosen Hamiltonian, such as U1 or SU2. A nonzero
`By` requires `options=COMPLEX`.
`SIAM` with `variant=MAJORANAUPDO` takes `majdeltaup`, `majdeltado`,
and `anodelta` in `[extra]`. These dimensionless factors scale the
anomalous hopping by the SIAM hybridization. Supply zero for unused
terms and select a compatible symmetry such as P.
The flat band supports
`discretization=Y`, `C`, and `Z` and uses
`tri=old` or `tri=rkpw` to select the full-chain backend. With `tri=cpp`,
`tridiag_method` selects the backend for the seed prefix and the solver
reconstruction. `preccpp` sets the native Lanczos precision in bits.
With `tri=none`, `tridiag_method` selects the backend through `Ninit`,
and the native initializer exports only the seed energies and operators.
With `discretization=Yoshida` or `Z`, `band=cosine` selects the
semicircular hybridization $\sqrt{1-\epsilon^2}$ and supports full and
deferred chains.
Direct SIAM generation supports `Ninit=0`, `1`, or `2`. The built-in
`CLEAN`, `ZERO`, and `ZERO3CH` models have zero impurity orbitals and
one, two, and three channels, respectively. `ZERO` with
`variant=COUPLED` uses `t` for hopping between the site-zero orbitals,
and `ONE` with `variant=SIAM` couples one impurity to both channels.
For QSZ, SPU1, ISOSZ, their LR variants, SU2, U1, NONE, P, QSZ4, and SPZ4,
`ONE` with `variant=SIAMFIELD` also takes a finite `B` in `[extra]`.
`SIDE` uses one channel and two dots. The `t` parameter sets the hopping
between the dots and defaults to zero. A `t` in `[extra]` takes precedence
over `[param]`. With QSZ, ISOSZ, SPU1, SPU1LR, SU2, U1, NONE, P, QSZ4,
or SPZ4, `variant=MAGFIELD` uses a finite `B` from `[extra]` for the
field on both dots.
`SU4` uses two channels and two dots at `Ninit=0`. Set `B`, `Borb`,
and `phi` in `[extra]` for the common spin field, opposite level
shifts, and offset of the total charging energy. The `U` and `delta`
parameters set the charging interaction and common level shift.
Use `ONE` with `variant=KONDO` or `JKONDONEW` at `Ninit=0` for a
singly occupied impurity with two exchange couplings `Jkondo1` and
`Jkondo2` in `[extra]`.
With `variant=KONDO`, `SIAM` uses the single coupling `Jkondo`, and
`3CH1` uses `Jkondo1`, `Jkondo2`, and `Jkondo3` at `Ninit=0`.
Both models retain one electron on the impurity.
`ONE` with `variant=SDS` uses an unpolarized flat band and a pairing
symmetry such as `SPSU2`. Set the phase in radians using `phi` in
`[extra]`. For example, `phi=!0.3 Pi` uses the expression evaluator.
Set opposite real gaps, e.g. `bcsgap1=0.05`, `bcsgap2=-0.05`, without a scalar
`bcsgap`. Use `ops=jc2` to request the native current operator.
[Models and local operators](nrginit-workflow.md#models-and-local-operators)

Local models can declare up to four channels. For example, a four-channel
spinful QS seed requires `Ninit=0` and can include up to two impurity orbitals.
Spinful models can declare up to three impurity orbitals and include up
to six orbitals total with Wilson sites zero through `Ninit` in each
channel. Spinless models can declare up to three impurity orbitals and
include up to eight orbitals total.
With `tri=cpp`, the saved normal coefficient tables end at `Ninit`.
Native SPU1, SPSU2, their LR variants, SPZ4, P, PP, and NONE write pairing
through `Nmax` with either full or deferred normal-chain reconstruction. A finite
`bcsgap` applies to all physical channels; otherwise specify one value per
physical channel with `bcsgap1`, ..., `bcsgapK`. The initializers reject
mixed scalar and numbered gaps, incomplete sets, and gaps supplied with
the pairing tables of `tri=manual_nambu_new`. An out-of-range numbered
key is an error unless it is literal numeric zero, even when `bcsgap` is
present. In a polarized two-channel run the serialized gaps are ordered
`[gap1, gap2, gap1, gap2]`. Omitting the gap settings selects zero pairing.
The physical coefficient is the configured gap times `bandrescale`, the
same on every Wilson site.
For direct complex seeds, add `COMPLEX` to `options` and prefix a
gap expression with `!`, as in `bcsgap=!0.1+0.1I`. See
[complex seeds](nrginit-workflow.md#complex-seeds).
The initializer and `instantiate` with a native SIAM template accept
`Nmax`, `Tmin`, and `Tmin_ratio` with the chain-length rules below.
`mMAX` defaults to `max(80, 2*Nmax)` with range `1..998` in both cases.
For the names accepted by `ops` and their tensor ranks, see the
[native observable list](nrginit-workflow.md#native-observables).

In the standard SIAM the impurity term is
$\delta n_d+U(n_d-1)^2/2$. Thus `delta=0` is the particle-hole-symmetric
level and $\epsilon_d=\delta-U/2$ in the $\epsilon_d n_d+U n_{d\uparrow}n_{d\downarrow}$ convention.
The constant energy offset matters for absolute energies. The `EPS` and
`MAGFIELDEPS` variants take `eps` directly from `[extra]` with either
initializer. `MAGFIELD` and `MAGFIELDEPS`
add $+B S_z$, so a positive `B` lowers the spin-down level.

See [Symmetry capabilities](choosing-symmetry.md#capabilities) for built-in
symmetry names and their build sets.

The number of channels supported by the solver depends on the symmetry type:

| Channels | Symmetry types |
| --- | --- |
| any | `NONE`, `P`, `U1`, `QSZ`, `SPU1`, `QSZ4`, `SPZ4`, `QS`, `SPSU2`, `ISO`, `ISOSZ`, `SU2`, `SL` (coefficient tables generated at run time; `nrginit` provides up to five channels; without `substeps`, each step adds 4^K states, for `SL` 2^K) |
| 1–2 | `ISO2`, `SPU1LR` |
| 1–6 | `SP2K`, `SP2KX4`, `SP2KY4`, `SP2KZ4`, `SP2KSU2`, `SP2KSZ`, `SP2KGSU2`, `SP2KGSZ` (native Kondo initializer) |
| 2 | `PP`, `DBLQSZ`, `DBLSU2`, `DBLISOSZ`, `ISOLR`, `ISO2LR`, `ISOSZLR`, `QSLR`, `QSZLR`, `SPSU2LR` |
| 3 | `QST`, `QSTZ`, `QSZTZ`, `QJ`, `SL3` |

Custom models select the number of channels with `def1ch[n]` ... `def5ch[n]`
(`nrginit/hamiltonian.m`), where `n` is the number of impurity sites. Constant
pairing can be set for all channels with `bcsgap`, or per physical channel with
a complete set `bcsgap1`, ..., `bcsgapK`.

`instantiate --sp2k-kondo` (alias `--spin1-kondo`) generates `data` for the symplectic Kondo symmetries.
Set `Nmax` to the number of sites beyond site zero and supply the model settings in
`[extra]`. Regenerate `data` after changing them.

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `channels` | integer | required | Total number of spinful channels, from one to six. |
| `spin` | integer or half-integer | `1` | Nonnegative impurity spin $S$, e.g. `2`, `1.5` or `3/2`. |
| `jz` | number | required for ungrouped impurity runs | Longitudinal exchange to each channel in physical energy units. |
| `jperp` | number | `jz` | Transverse exchange to each channel in the same units (ungrouped). |
| `groups` | integer list | required for grouped symmetries only | Ordered positive group sizes summing to `channels`, e.g. `3 2`. |
| `exchange` | number list | required for grouped impurity runs only | One finite isotropic exchange per group, in physical energy units, e.g. `0.404 0.394`. |
| `anisotropy` | number | `0` | Impurity anisotropy $D$ multiplying $S_z^2$. |
| `B` | number | `0` | Local Zeeman energy multiplying $+S_z$ on the impurity. |
| `D4` | number | `0` | Quartic impurity anisotropy $D_4$ multiplying $S_z^4$ in the same energy units. |
| `E` | number | `0` | Rhombic anisotropy multiplying $S_x^2-S_y^2$. |
| `Bx`, `By` | numbers | `0` | Local Zeeman energies multiplying $+S_x$ and $+S_y$; `B` is the $z$ component. |
| `spinmatrix` | matrix entries | absent | Additional Hermitian impurity Hamiltonian in the energy units of `jz`. Supply $(2S+1)^2$ whitespace-separated real or `(real,imag)` entries in row-major order. |

Use the last three rows with `SP2K` or a [single conserved pi rotation](howto-multichannel.md#rhombic-anisotropy-and-transverse-fields).
The basis of `spinmatrix` is in ascending $m$ along $z$ for `SP2K` and along the selected axis for a rotation symmetry.
`E`, `Bx`, `By`, `B`, `anisotropy`, `D4` and exchange always refer to the physical $x,y,z$ axes.

All native SP2K initializers use one particle–hole-symmetric scalar bath of
half-width $D$ (`bandrescale`), identical in every channel. Run with
`Ninit=0`, `tri=old`, `rescalexi=false`, and `adapt=false`.

| `[param] band` | Inputs and discretization |
| --- | --- |
| `flat` (default) | `Y` at `z=1` gives the analytic Yoshida chain; `Z` accepts $0<z\le1$. |
| `powerlaw` | Set the real `[param] exponent` $r>-1$. The DOS per spin and channel is $(1+r)\lvert\omega/D\rvert^r/(2D)$ inside the band. Both `Y` (shell first moment) and `Z` accept $0<z\le1$. |
| `asymode` | `Z` with a single two-column `dos` file (default `Delta.dat`) and `FSOL.dat`, `FSOLNEG.dat` under `solpath` (default `..`). Supply mirrored nonzero energy knots with identical nonnegative densities; the two representative-energy tables must agree numerically row for row. |

`powerlaw` integrates shells analytically without sampling $\rho(0)$.
The finite star retains the fraction $1-\Lambda^{-(1+r)(\mathtt{mMAX}+z)}$
of the continuum weight and normalizes its site-zero orbital to unity.
The SP2K default is `mMAX=2*Nmax`. Check convergence in `mMAX` for
exponents close to $-1$; the star poles and amplitudes must remain
representable at the chosen mesh depth.
`asymode` uses the [scalar interpolation and endpoint conventions](#discretization-and-wilson-chain),
including constant continuation below the innermost nonzero frequency.
It also supports the fixed-mesh `hardgap` construction with the integral
`adapt` method. The shape of a tabulated DOS determines the normalized
chain; multiplying the DOS by a constant does not rescale the impurity
couplings. Set the physical exchange or hybridization explicitly.
Both structured bands default to `tridiag_method=rkpw`; `lanczos` selects
GMP with `preccpp` bits. Regenerate `data` after changing the band,
exponent, tables, or mesh. See the [two-channel benchmark](sp2k-pseudogap.md).

`options=COMPLEX` emits data for the
complex solver. An `SP2KSU2` impurity requires `jperp=jz`, `anisotropy=0`, `D4=0`, and `B=0`.
With `SP2KSZ`, `[param] ops` can request `Sz_imp` and `Qzz_imp` in the seed;
`specs` selects correlator pairs of these singlets with `finite`, `finitemats`,
`fdm`, `fdmgt`, `fdmls`, or `fdmmats`. With `SP2KSU2`, `ops` selects
`S_imp`, `Q_imp`, `X_imp`, `Channel_imp` (at least two channels) and
`Potential_0` as [boundary probes](howto-multichannel.md#boundary-perturbations-at-isotropy).
Use `spect` with `finite` or `finitemats` for their autocorrelators and
the rank-2 pairs `Q_imp-X_imp` and `X_imp-Q_imp`. The `SP2KSU2` fermions `f0` and `T_imp`
represent the local electron and the Kondo scattering vertex. Request their
pairs with `specd` (`finite` or `finitemats`) or `specgt` (thermal average).
Use unsuffixed names, e.g. `specgt=T_imp-T_imp`. Regenerate `data` after
adding operators to `ops`.
Follow the [multichannel workflow](howto-multichannel.md#kondo-model-with-symplectic-symmetry)
for longitudinal responses, shell thermodynamics and the separate bath reference.

For [grouped exchange](howto-multichannel.md#groups-of-equivalent-channels)
use `SP2KGSU2` with whitespace-separated `groups` and `exchange` in place
of `jz` and `jperp`. It requires `anisotropy=0`, `D4=0`, `B=0`, identical
scalar chains, and `substeps=false`. Groups are named A through F in order,
including repeated sizes. In `ops` select `E_A`, `E_B`, … and, for two groups,
`Channel_imp` for `specs`; `S_imp` and `Q_imp` for `spect`; and `f0_A`,
`T_imp_A`, … for `specd` or `specgt`. Both fermions in each pair must belong
to the same group. Use `finite` or `finitemats` for spectra. The bath-only
reference requires `groups` and omits operator and response requests.

`SP2KGSZ` takes the same `groups` and `exchange` and permits local `anisotropy`,
`B` and `D4`. Use `ops=Sz_imp Qzz_imp` with `specs` for longitudinal spin
responses. The exchange observables and group fermion names stay the same;
the fermion has fixed spin transfer $+1/2$. Grouped symmetries support
shell thermodynamics, `finite`, `finitemats` and `specgt`.

`instantiate --sp2k-fundamental-kondo` uses `SP2KSU2` and the same scalar chain.
In `[extra]` set `channels` (required integer, 1–6) and `jsp` (required finite
exchange in physical energy units; positive is antiferromagnetic). `jsp` is
optional and ignored for `--bath-only`. Regenerate `data` after changing
these settings, the chain or `ops`. See the [fundamental moment example](sp2k-impurities.md#fundamental-symplectic-kondo-impurity)
for the generator, complementary and scattering responses.

`instantiate --sp2k-anderson-hund` uses `SP2KSU2` and the same scalar chain.
Its `[extra]` settings are `channels` (integer, 1–6), `JH` (coefficient of
$-\mathbf S_d^2$) and `V` (real impurity–site-zero hopping for each spin
and orbital). All three are required; both couplings are in physical energy
units and may be zero. Regenerate `data` after changing them or `ops`.
See the [two-orbital example and probes](sp2k-impurities.md#multiorbital-andersonhund-impurity).

`instantiate --sp2k-impurity FILE` uses the same chain settings. The
[model file](sp2k-impurities.md) owns the number of channels, impurity
Hamiltonian, interactions and operator definitions. Omit the Kondo settings
in `[extra]`; an optional `channels` must agree with the file. `ops` selects
the operators to write, including [ordered products](sp2k-impurities.md#coupled-observables)
in `SP2KSU2`. Regenerate `data` after changing these inputs.
Use unsuffixed pairs of operators with matching tensor labels and grading:

| Request | `SP2KSU2` | `SP2KSZ` |
| --- | --- | --- |
| `specs` | Hermitian scalars | Even tensors at the specified spin component |
| `spect` | Other even tensors | Unavailable |
| `specd` | Odd tensors | Odd tensors at the specified spin component |
| `specgt` | Odd spin doublets in the symplectic fundamental | Unavailable |

Use `finite` or `finitemats` for spectra. `SP2KSZ` also supports FDM
for `specs`. Both operators in a pair must belong to the same
[storage family](output-formats.md#general-symplectic-tensors).

The bundled `QSTZ` and `QSZTZ` basis adapters support three spinful channels
with `Ninit=0`. Models must use the boundary labels `f[+1],f[0],f[-1]` and
declare `qstzImpurityCharges` for [QSTZ](nrginit-workflow.md#qstz-basis) or
`qsztzImpurityCharges` for [QSZTZ](nrginit-workflow.md#qsztz-basis).
Neither adapter supports auxiliary kets, spinless projection, or `READBASIS`.
Calculation-local basis modules still participate in normal module lookup.

The bundled [QJ basis adapter](nrginit-workflow.md#qj-basis) uses three spinful
bath orbitals `f[1],f[0],f[-1]` with `Ninit=0`. Define `qjImpurityTriplets`
to list each impurity triplet in decreasing order of orbital projection.

`QST`, `QSTZ`, `QSZTZ`, and `QJ` use channel zero's bath-chain coefficients for
all three orbitals. Before iteration, the solver checks that loaded or
`tri=cpp`-generated `xi` and `zeta` tables have matching lengths and finite
entries. It compares each channel to channel zero with a relative tolerance
of `1e-12` on the local coefficient scale. For onsite energies the scale
also includes the incoming hopping. Errors identify the channel and coefficient
using zero-based indices. `QSTZ` and `QSZTZ` permit different impurity
hybridization amplitudes when the normalized bath chains coincide.

### Discretization And Wilson Chain

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `Lambda` | number | `2.0` | Logarithmic discretization parameter; must be finite and greater than `1`. |
| `z` | number | `1.0` | Twist of the logarithmic mesh. |
| `band` | string | `flat` | Band construction method. See the values below. |
| `bandrescale` | number | `1` | Support and energy rescaling factor. |
| `hardgap` | boolean | `false` | Enable the gap-edge mesh; a nonzero boundary is supported only for `band=asymode`, `adapt=false` in the scalar initializer. |
| `boundary` | number | `0` | Normalized gap edge `b`, finite and in `[0,1)` when `hardgap=true`; physical gap magnitude is `bandrescale*b`. Inactive when `hardgap=false`. |
| `discretization` | string | `Z` | `Y`, `C`, or `Z`; only the first uppercase character is used. |
| `polarized` | boolean | `false` | Generate spin-dependent coefficients; supported by `QSZ`, `U1`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `PP`, and `NONE`. |
| `pol2x2` | boolean | `false` | Generate a full spin-space `2x2` Wilson chain for `U1` with `substeps=false`. Leave `polarized=false` for this initializer mode. |
| `rungs` | boolean | `false` | Include channel mixing for two-channel `QS` or `QSZ` with `substeps=false`. For polarized `QSZ`, coefficient sets 1 and 2 of `xiR` and `zetaR` are spin up and sets 3 and 4 are spin down. |
| `Ninit` | non-negative integer | `0` | Highest Wilson orbital included in the initial Hamiltonian. |
| `Nmax` | integer | required unless derived | Requested chain length, normally positive. Direct native generation accepts zero with `Ninit=0`. `Nmax` is mutually exclusive with an explicit `Tmin`. |
| `Tmin` | number | unset | Derive `Nmax` from the lowest retained energy scale; must be finite and positive. |
| `Tmin_ratio` | number | unset | If positive and `T` is also explicitly present, finite, and positive, set `Tmin=T*Tmin_ratio`; the product must also be finite. An explicit `Tmin` takes precedence. |
| `tri` | string | `old` | Tridiagonalization implementation. |
| `wilsonchain` | string | `legacy` | Coefficient-table interface. `matrix` is an experimental initializer output not consumed by a normal build. |
| `prec` | integer | method-dependent | Mathematica decimal precision for discretization and legacy tridiagonalization; RKPW reconstruction always uses machine arithmetic. Defaults to `30` with RKPW. |
| `tridiag_method` | string | `lanczos` (`rkpw` for structured SP2K baths) | Scalar backend, `lanczos` or `rkpw`; used at runtime for `tri=cpp`, by `nrgchain`/`instantiate`, and for the initializer's `cpp`/`none` seed. |
| `preccpp` | non-negative integer | automatic, at least `4096` | C++ Lanczos precision in GMP **bits**; unused by `rkpw`. |
| `mMAX` | integer | derived | Maximum star-shell index, giving `mMAX+1` values per branch. The initializer defaults to `max(80, 2*Nmax)` using the resolved chain length. The supported range is `1..998`. |
| `dos` | path | `Delta.dat` | Tabulated density of states for methods that require one. |
| `xmax` | number | `30` | Solver-table extent setting; a nonzero hard gap requires actual FSOL coverage through `z+mMAX+1`, regardless of this value. |
| `solpath` | path | `..` | Directory containing the `FSOL*` files for `band=asymode`. |
| `floquet` | boolean | `false` | Generate input for Floquet quasi-energies; runtime use also requires `[extra] Omega` and `ops=m`. See [Floquet model construction](floquet-nrginit.md). |
| `data_has_rescaled_energies` | boolean | `true` | Compatibility switch for the seed-energy convention in `data`. |

Recognized `tri` values are `old`, `rkpw`, `cpp`, `none`, `manual`,
`manual_nambu`, and `manual_nambu_new`. Manual methods need
coefficient files in the working directory. `none` emits a seed without iterative coefficients. Supply those coefficients
with [`chain_file`](matrix-wilson-chains.md) or an external preparation tool.
For native QS and QSZ scalar chains, use `tri=manual` together with
`band=manual`. Supply real `xi.dat` and `zeta.dat` values through `Nmax`
in units of the half bandwidth, and a nonnegative `theta.dat` weight.
Number all three sets starting at one for multiple coefficient sets,
with spin-up channels before spin-down channels.
In the legacy `SPU1` initializer path with `tri=manual_nambu` and
`rungs=true`, `zetaR` supplies the on-site pairing table. For explicit pairing
tables use `tri=manual_nambu_new` with `scdelta` and `sckappa` files.
Native SPU1 and SPSU2 accept these pairing tables with `band=manual`.
Use the same coefficient indices and half-bandwidth units as for `xi` and
`zeta`. With `options=COMPLEX`, write a single real value or two columns
for the real and imaginary parts on each line. Onsite energies `zeta`
and the hybridization weight `theta` are real.

**Mixing table order.** With `pol2x2=true`, the coefficient blocks are up-up,
down-down, up-down, down-up, with all channels within each block. For
$\xi_{n,\sigma\sigma'}$ the first spin labels the creation operator on
the previous site, $f^\dagger_{n\sigma}f_{n+1,\sigma'}$. Supply a Hermitian
on-site $\zeta$ so the two spin-mixing elements are complex conjugates.
For `rungs` in `QS` or `QSZ`, `xiR` is likewise indexed by the previous
site's channel. The on-site mixing uses the first channel's `zetaR` for
each spin block, with the reverse element fixed by Hermiticity.
Native direct generation accepts `rungs=true` with `tri=manual`, two
channels, and `substeps=false`. With `band=flat`, the hybridization uses
the flat-band weight and the chain uses the input tables.

Automatic `Nmax` derivation stops with an error if the requested scale would
require a value greater than `998`.

For the standard flat band with half-width $D$ (`bandrescale`) and
nonnegative `Gamma`, the hopping from the impurity to the first normalized
Wilson site is $V_0=\sqrt{2D\Gamma A_\Lambda/\pi}$.
$A_\Lambda=(1+\Lambda^{-1})\ln(\Lambda)/[2(1-\Lambda^{-1})]$ for Yoshida
discretization (`Y`) and $1$ for `C` and `Z`. Use the width $\Gamma$ in
`param` and the hopping $V_0$ when writing this matrix element yourself.
[Native bath normalization](solver-workflow.md#discretization-from-gamma-in-memory)

The [native workflow](solver-workflow.md) helper `resolve_chain_length` parses
scalar inputs as decimal tokens in the classic locale. Finite nonzero subnormal
values are accepted; overflow and nonzero values that round to zero are rejected.
Literal zero remains zero even with an extreme exponent, such as `0e-9999`;
parameter-specific positivity rules still apply.

With `tri=rkpw`, the initializer uses RKPW to write the full scalar chain.
The implementation runs in C++ for `nrginit++` and Mathematica for `nrginit`.
The default `tri=old` selects the initializer's original backend, which is
Lanczos for `nrginit++`. With `tri=cpp`, the initializer writes coefficients
through `Ninit` and supplies the star for runtime reconstruction. Set
`tridiag_method=rkpw` to use RKPW at both stages of that workflow. The default
runtime backend is `lanczos`. The example selects deferred RKPW.

```ini
tri=cpp
tridiag_method=rkpw
```

The native initializer requires `gap=0` or omission for all backends.
This setting controls a staggered Wilson onsite shift. Constant pairing
uses `bcsgap`, and a tabulated hard gap uses `hardgap` and `boundary`.

For deferred `tri=cpp` reconstruction, `gap` must be
absent or a literal numeric zero. The same rule applies to `globalh` when
`polarized=true` and `symtype` is `SPU1`, `SPZ4`, `P`, `PP`, or `NONE`. Both the
initializer and runtime reject unsupported settings, including when running
an existing `data` file. Write zero as a portable literal such as `0`, `-0.0`,
or `0e-20`; Mathematica expressions such as `!1-1` are not evaluated by this
handoff validation. Tiny nonzero values are rejected without first rounding
them to machine zero. For a nonzero all-site correction supported by the
selected initializer, use full reconstruction and regenerate `data`.

An active `globalB` term affects only site zero. The initializer includes
it in the seed. `bulkh` in `flat_with_bulk_field` changes the star itself.
`gap` and `globalh` are initializer-owned settings.

For standalone `nrgchain` and `instantiate` with a Mathematica template,
set `tridiag_method=rkpw` to select RKPW. With a native SIAM template,
`instantiate` uses `tri=old` or `tri=rkpw` as `nrginit++` does. Unknown
`tridiag_method` names are rejected, including when the setting is inactive.
`preccpp` remains a parsed nonnegative integer for RKPW but is unused, so
`preccpp=0` is accepted there. Lanczos requires `preccpp>10` in the tools and
in runtime `tri=cpp`. The tools parse it through a signed C++ `int`, while the
runtime uses `size_t`. RKPW does not use GMP; increasing `preccpp` has no
effect. Mathematica's separate `prec` parameter uses decimal digits.
`nrginit++` accepts a positive integer `prec` in legacy inputs and
uses `preccpp` for native Lanczos.

When `preccpp` is omitted, the C++ Lanczos routines use the following
estimate in bits, with $N$ the largest requested hopping index:

$$
\max\left(4096,\left\lceil N(N+1)\log_2(\Lambda)/4+2(N+1)+256\right\rceil\right).
$$

The quadratic term estimates error growth from successive divisions by
$t_n\propto\Lambda^{-n/2}$. An explicit value overrides the estimate.
The routines stop on a zero vector, nonpositive squared hopping, invalid
coefficient or absolute overlap above $10^{-8}$ between normalized Lanczos
vectors. These checks detect breakdown, but cannot certify convergence.
For long or strongly structured chains, compare the last hoppings and onsite
energies at higher precision or with `rkpw` on the same star.

In Mathematica `nrginit`, RKPW for superconducting symmetries uses full `tri=rkpw`, `band=flat`,
and `SPSU2`, `SPU1`, `SPU1LR`, `SPZ4`, `P`, `PP`, or `NONE`, with an explicit finite
real constant `bcsgap` (zero allowed), or a complete set of finite real
`bcsgap1`, ..., `bcsgapK` for the K physical channels.
It reconstructs the normal scalar chain and adds the prescribed pairing tables.
Custom pairing hooks and deferred `cpp`/`none`
pairing handoff are unsupported. Matrix/Nambu/rung/`pol2x2` chains remain
unsupported by RKPW. See the [initializer restrictions](nrginit-workflow.md#constant-pairing-in-superconducting-symmetries).

The C++ kernel consumes normalized scalar star amplitudes in interleaved
positive/negative shell order, removes exactly zero amplitudes, and combines
exactly equal energies. `Nmax+1` coefficients are requested; this cannot
exceed the number of distinct supported energies. At equality, the final
`xi` is exactly zero. Complex runtime builds retain the real-only star-input
restriction. Both arrays are multiplied by `bandrescale`; only the tools
additionally support `rescalexi`, which rescales hoppings but not on-site
energies. `theta`, coefficient layouts, and output precision are unchanged.
Full `instantiate` and `--diag-seed-only` require `rescalexi=false`: their
Hamiltonians and solver coefficient blocks consume physical, unrescaled
hoppings. `rescalexi=true` is rejected before output creation in those modes;
it remains available in `instantiate --wilson-only` and standalone `nrgchain`.
RKPW requires positive finite `bandrescale` and rejects nonfinite scaled
coefficients or scaling that turns a nonzero coefficient into zero; exact
terminal zero hoppings remain valid.

Built-in `band` branches include `flat`, `cosine`, `dmft`, `nambu`, `manual`,
`manual_V`, `asymode`, and `flat_with_bulk_field`. The legacy initializer
also loads a custom band from a `.m` file. Non-flat branches can require additional
files and parameters such as `hardgap`, `boundary`, `gap`, `bcsgap`,
`bcsgap1`, `bcsgap2`, ..., `globalB`, `globalh`, or `bulkh`; consult the
documentation supplied with that band implementation before using it.
Native SP2K initializers also accept `powerlaw`; see
[structured baths](howto-multichannel.md#structured-baths).

The `nambu` band branch is currently a placeholder. `asymode` and
`flat_with_bulk_field` require `discretization=Z`; the bulk-field branch also
requires `polarized=true` and `SPU1`, `QSZ`, `SPZ4`, or `QSZ4`.
For native QSZ bulk-field initialization, `bulkh` is the spin splitting
in units of the half bandwidth, defaults to zero, and must satisfy
`|bulkh| < 2`. Native polarized QSZ also supports `globalB` in both
flat bands. It adds `globalB/2` to the normalized spin-up onsite energy
at Wilson site zero and subtracts it from the spin-down onsite energy.
For a native polarized flat band, QSZ4 uses the same shift and U1
reverses both signs. With full chains, `globalh` shifts all spin-up
onsite coefficients by `bandrescale * globalh / 2` and applies the
opposite shift for spin down in SPU1, SPZ4, P, PP, and NONE.
`band=dmft` requires a `[dmft]`
block containing either `gamma=<value>` or `run=<path>` and can additionally
use `[dmft] discchecksum=<value>`. Normal DMFT chains require
`discretization=Y` or `C`.
Native `nrginit++` supports `discretization=Yoshida` and `C` and reads the scalar
Wolfram Language expression in `[dmft] gamma`. The expression can
use normalized energy `eps` and the one-based coefficient set `ch`.
It supports `tri=old`, `rkpw`, and `cpp`. The integrals use machine
arithmetic, and `preccpp` selects the GMP Lanczos precision.
[Yoshida DMFT bands](nrginit-workflow.md#yoshida-dmft-bands).
Exactly zero-mass shells in normal scalar DMFT `Y`/`C` retain zero amplitudes
and finite, inert midpoint energies, avoiding division by zero. This applies
to `wilsonchain=legacy` with `tri=old`, `rkpw`, `cpp`, or `none`, not
superconducting, matrix, Nambu, rung, or `pol2x2` constructions. Nonzero shell
weights are not clipped to zero.

For `band=asymode`, each one-sided density is extended to zero using that
branch's own innermost tabulated value. Positive and negative endpoint
densities need not match. This affects shell weights and total hybridization
weight independently of the selected reconstruction backend.

Native `asymode` uses `polarized=false`,
`adapt=false`, and `discretization=Z`. It reads `dos` (default
`Delta.dat`) in the calculation directory and `FSOL.dat` and
`FSOLNEG.dat` in `solpath` (default `..`). SP2K uses the same symmetric
bath in every channel. For independent scalar channels two and higher
append the one-based channel number to all three names. The DOS file supplies
physical energies and densities. Use the same `density_interpolation`
(`linear` by default) as for table generation. For an ungapped band,
`xmax` defaults to 30 and caps the argument of the representative-energy
coefficient at `xmax-1`. The positive and negative shell tables contribute
signed star energies `ep` and `-em`. Either can cross zero while carrying
the amplitude from its original shell. A scalar hybridization seed uses $\sqrt{\theta/\pi}$ for
hybridization, with $\theta$ the integrated DOS within the half bandwidth
`bandrescale` or the retained weight for a nonzero hard gap.

A nonzero `hardgap` is a bounded scalar discretization contract, distinct
from the post-reconstruction onsite correction `gap`. Both `nrginit`
and `nrginit++` require `band=asymode`, `discretization=Z`, and
`adapt=false`. Each positive/negative FSOL table must contain positive finite
coefficients at finite strictly increasing abscissas and cover `z+1` through
`z+mMAX+1`. The initializer converts nodes to `E_i=f_i*Lambda^(2-x_i)` and
interpolates **energies** linearly within the actual table, without
extrapolation or another gap shift. Shells must resolve
`b < lo < up <= 1`; energies must be strictly inside for positive mass,
with endpoints allowed only for zero mass. Normalization uses the retained
weight above the finite cutoff, excluding the gap and discarded tails.
`hardgap=false` or `boundary=0` preserves the ungapped mapping. Regenerate
tables and `data` after changing these discretization inputs; see the
[bounded hard-gap workflow](nrginit-workflow.md#bounded-hard-gaps).

The C++ `nrgchain`/`instantiate` pipeline additionally supports analytic
`band=flat` hard-gap stars, also only with `adapt=false`. Generated flat-band
stars reject `adapt=true` even without a gap. For tabulated nonzero gaps,
`adapt` requires its integral method (`--integral` or `f_method=integral`)
on a fixed mesh; ODE and adaptive-mesh paths are rejected. Loading saved stars
instead checks the declared gap band without requiring FSOL tables or using
`adapt`. These tool allowances do not extend the initializer's supported bands.

`polarized=true` and `pol2x2=true` are mutually exclusive.

**Physical background.** Logarithmic discretization of the continuum
conduction band into a semi-infinite tight-binding (Wilson) chain, with
hopping matrix elements decaying geometrically along the chain, is the
foundation of the NRG method (Wilson 1975; Krishna-murthy, Wilkins & Wilson
1980a,b — see [References](#references)). `discretization` selects how the
continuous hybridization function is converted into a discrete mesh and then
into Wilson-chain coefficients:

- `Y` — the original Yoshida, Whitaker & Oliveira nonuniform-bath scheme
  (1990).
- `C` — the Campo & Oliveira scheme (2005), which improves the accuracy of
  dynamical quantities obtained for a given `Lambda`.
- `Z` (default) — the Žitko & Pruschke scheme (2009), which removes
  systematic artifacts that otherwise survive z-averaging, especially as
  `Lambda` approaches `1`. This is the scheme used in the calculations of the
  project's method paper (see the `README.md` Citation section) and is
  recommended for production runs.

`z` sets the twist of the logarithmic mesh (Yoshida, Whitaker & Oliveira
1990). A single calculation at `z=1` recovers the conventional discretization;
running several `z` values spread over `(0,1]` and averaging the results
("z-averaging") cancels the pseudo-periodic oscillations of period
`log(Lambda)` that any single discretization mesh introduces into
thermodynamic and spectral quantities — see [Parallelism](parallelism.md) for
running a `z`-averaged batch. The `adapt` tool (see [Tools](tools.md))
implements an alternative, self-adapting discretization mesh (Žitko 2009).

When `mixchain` runs with `adapt=true`, `adapt_fixed_below` controls the low-frequency part of its mesh. It defaults
to `0` for full adaptivity. A fraction in `(0, 1)` of the band edge uses constant mesh weights below that level and
introduces adaptive weights above it. With linear interpolation this recovers the fixed logarithmic spacing for the
lowest frequencies.

### Advanced Initializer Hooks

These settings control initializer diagnostics and extension points.

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `disccheck` | presence flag | absent | Print Wilson-coefficient checks when the key is present. |
| `Hcsimpl` | Mathematica file | empty | Legacy `nrginit` loads code while simplifying and checking the conduction Hamiltonian. |
| `hook_basis` | Wolfram Language file | empty | Load code during basis construction. For native direct seeds, see [native basis hooks](nrginit-workflow.md#native-basis-hooks). |
| `hook_pre_lanczosinit` | Mathematica file | empty | Legacy `nrginit` loads code before Wilson-chain initialization. |
| `hook_post_lanczosinit` | Mathematica file | empty | Legacy `nrginit` loads code after Wilson-chain initialization. |
| `hook_bcs` | Mathematica file | empty | Legacy `nrginit` loads code while applying superconducting coefficient changes. |

Hook files execute in the initializer process and must be treated as trusted
code.

### Initializer Options

`options` is a whitespace-separated list. Native direct generation accepts
`PARAMPRE`, `COMPLEX`, and `SCHUR`, as well as `Nph`, `Nph1`, and `Nph2`
cutoffs for phonons and `Ncut` for [Floquet models](floquet-nrginit.md).
Supported native templates use `GENERATE_TEMPLATE` as described below.
The legacy `nrginit` launcher accepts the following tokens.

```text
PARAMPRE WRITE READBASIS READHAM READOPS EPSCLIP
LRTRICK COMPLEX GENERATE_TEMPLATE GENERATE_TEMPLATE_ALL
GENERATE_TEMPLATE_F LRSPIN NOGSSHIFT CHOP NOSCHUR
```

`READHAM`, `READOPS`, and `READBASIS` reuse files by name without checking
which model or basis produced them. For a changed model or sign convention,
follow the [clean regeneration procedure](nrginit-workflow.md#working-directory-and-results).

Some Mathematica models accept valued tokens such as `Nph=value`. Both
initializers require exactly one `Ncut=value` token with a non-negative
decimal integer for Floquet models.
The native Floquet `hook_basis` supports basis conversion and zero-cutoff
phonon factors before the final Floquet coordinate.
Other native direct seeds accept `basisSpectatorSpin[j]`,
`basisChargeLadder[cutoff]`, or `basisParityMatch[orbital]` in the hook.
These operations preserve the solver's sector labels. See the
[native basis hooks](nrginit-workflow.md#native-basis-hooks) for their input and
operator conventions.
Native local phonon models accept `Nph=value` for one occupation cutoff
or `Nph1=value Nph2=value` for two independent cutoffs. The model reads
each value by name with `optionvalue`, such as `optionvalue["Nph1"]`.

A local `model` file can assign an operator expression or string to
`BASISRULE` for direct seed generation. The fermionic projector must
preserve the chosen symmetry. Operators named in `ops` can be defined
in `modeloperators.m` using the native operator declarations or
supported irreducible export tables. See
[models and local operators](nrginit-workflow.md#models-and-local-operators)
and [native observables](nrginit-workflow.md#native-observables).

With an archived real single-channel SPSU2 template, set `band=flat` and `bcsgap` or `bcsgap1` so
`instantiate` resolves the current hybridization and pairing coefficients.
For native templates of a local model, options such as `Nph=value` follow
`GENERATE_TEMPLATE` and are fixed in the bundle. The numerical model
parameters are read when the bundle is instantiated.

With Mathematica, `GENERATE_TEMPLATE` writes `data.in` and the Hamiltonian
recipes referenced by its `DIAG` lines. Add `GENERATE_TEMPLATE_ALL` to
externalize operator matrices and `GENERATE_TEMPLATE_F` to externalize the
irreducible boundary-fermion matrices. `WRITE` adds standalone debugging dumps.

With `PARAMPRE`, the native initializer resolves model parameters before
constructing the numerical Hamiltonian.

Use `GENERATE_TEMPLATE` (with `COMPLEX` for a complex model and model
options such as `Nph=value`) for a built-in or local model at `Ninit=0` with
`substeps=false`;
see [reusable templates](nrginit-workflow.md#reusable-templates) for the
supported symmetry types and models. Choose a flat band with `tri=old` or `tri=rkpw`,
or (one channel) `band=manual` with `tri=manual`. The bundle stores the requested `ops`.
When creating `data` from the bundle, `instantiate` resolves the model
parameters from `[extra]` (`U`, `delta`, and `Gamma` also from `[param]`),
the pairing gap `bcsgap` (or `bcsgap1`, `bcsgap2`, ... per channel), and uses the current Wilson-chain and
energy-scaling settings.

A local single-channel QS model with one spinful impurity orbital and one
localized spin accepts `options=GENERATE_TEMPLATE GENERATE_TEMPLATE_ALL`.
Use `Ninit=0` and provide its numerical model coefficients in `[extra]`
when preparing the bundle. This bundle fixes the local parameters, spin and
observable definitions. It leaves the site-zero bath coefficients symbolic
and can be instantiated with a flat, manual, or fixed-mesh `asymode` chain.

`CHOP` and `EPSCLIP` are rejected at `maketable` whenever RKPW is active,
including `tri=cpp`/`none` with `tridiag_method=rkpw`. Clipping would invalidate
the representability checks for physical seed, chain, and star coefficients.
Legacy-backend option behavior is unchanged.

### The `[extra]` Block

`[extra]` contains model-specific values. Built-in models and custom `.m`
models can introduce arbitrary keys, so there is no finite global table for
this block. Initializer model code can read entries with `param[name, "extra"]`.
The native initializer also binds numeric entries and adds them to `params`.
The runtime normally preserves these entries as strings. With `floquet=true`,
it requires `Omega` in `[extra]` and an operator named `m`
in generated input (`ops=m`). `Omega` must round to a finite positive C++
`double` and accepts decimal-literal syntax rather than `!expression`. The
complete input contract is described in [Floquet model construction](floquet-nrginit.md).

For reproducibility, document the model name and all `[extra]` keys alongside
published results. Do not assume that an unknown `[extra]` key is validated.

## Runtime Parameters

The following tables contain all active `param<T>` settings read by `nrg`.
An empty string default means that the feature or list is disabled.

### Chain, Iteration, Truncation, And Temperature

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `symtype` | string | empty, but required | Symmetry name; it must match the header in `data`. |
| `Lambda` | number | `2.0` | Logarithmic discretization; must be finite and greater than `1`. |
| `discretization` | string | `Z` | `Y`, `C`, or `Z`; legacy names beginning with that uppercase character are accepted. |
| `z` | number | `1.0` | Logarithmic-mesh twist. |
| `bandrescale` | number | `1.0` | Band and energy rescaling factor. |
| `polarized` | boolean | `false` | Use spin-dependent Wilson coefficients. |
| `pol2x2` | boolean | `false` | Use the full `2x2` spin structure for `U1` with `substeps=false`. |
| `rungs` | boolean | `false` | Enable channel mixing for two-channel `QS` or `QSZ` with `substeps=false`. Also accepted for legacy `SPU1` input with `tri=manual_nambu`. |
| `chain_file` | path | empty | Load the iterative Hamiltonian from a [matrix Wilson chain](matrix-wilson-chains.md). |
| `tri` | string | `old` | Coefficient source; exact `cpp` selects C++ tridiagonalization. |
| `tridiag_method` | string | `lanczos` | C++ scalar backend for `tri=cpp`: `lanczos` or `rkpw`, case-sensitive; unknown names are always rejected. |
| `preccpp` | non-negative integer | automatic, at least `4096` | GMP precision in bits for `tri=cpp` with `tridiag_method=lanczos`, where it must exceed `10`; parsed but unused by `rkpw`. |
| `diag` | string | `default` | Eigensolver. See [Eigensolvers and backends](#eigensolvers-and-backends). |
| `saveram` | boolean | `false` | Request minimal documented LAPACK workspace sizes. |
| `diag_fallback` | boolean | `true` | If `dsyevd` or `zheevd` fail to converge, diagonalize the block again with `dsyev` or `zheev`. See [Eigensolvers and backends](#eigensolvers-and-backends). |
| `cuda_min_dim` | non-negative integer | `512` | With `diag=cuda`, `cuda_dsyevd`, or `cuda_zheevd`, blocks of smaller dimension are diagonalized on the CPU with `dsyevd` or `zheevd`. |
| `mult` | string | `blas` | Matrix multiplication backend, `blas` or `cuda`; case-insensitive. |
| `diagratio` | number | `1.0` | Fraction of eigenpairs computed by `dsyevr` and `zheevr` in each subspace, or more if truncation or ground-state diagnostics require them; must be finite and in `(0,1]`. |
| `keep` | non-negative integer | `100` | Maximum retained states; must be greater than `1`. |
| `keepenergy` | number | `-1.0` | Positive values enable a shell-rescaled energy cutoff; retention extends through the first state above the cutoff, subject to `keep`. |
| `keepmin` | non-negative integer | `0` | Minimum retained states with energy-cutoff truncation; cannot exceed `keep`. |
| `keepall` | string | empty | `even`, `odd`, or comma-separated zero-based iteration numbers. Whitespace around numbers is ignored. Retains all computed states on matching iterations. |
| `safeguard` | number | `1e-5` | Near-degeneracy tolerance in current eigenspectrum units; non-positive disables it. |
| `safeguardmax` | non-negative integer | `200` | Maximum extra states retained by `safeguard`. |
| `fixeps` | number | `1e-15` | Threshold in current eigenspectrum units for correcting floating-point eigenvalue splitting. |
| `floquet` | boolean | `false` | Interpret energies as Floquet quasi-energies; requires `[extra] Omega` and an operator named `m` in `data`. See [Floquet truncation](floquet-truncation.md). |
| `T` | number | `0.001` | Physical temperature, finite and strictly positive. |
| `betabar` | number | `1.0` | Inverse-temperature factor for shell thermodynamics, finite and strictly positive. |

`Lambda`, `discretization`, and `z` reprise the discretization physics
described under [Discretization and Wilson chain](#discretization-and-wilson-chain)
above; they must match the values used to generate `data`.

**Truncation.** After each Wilson-chain site is diagonalized, the spectrum is
truncated to the `keep` (or `keepenergy`-selected) lowest-energy states. This
is the approximation that makes the exponentially growing many-body Hilbert
space tractable, and its validity rests on the energy-scale separation
between successive NRG shells (Wilson 1975). `safeguard`/`safeguardmax` avoid
truncating in the middle of a near-degenerate multiplet — cutting through one
would break the symmetry of the discarded spectrum and can produce
unphysically asymmetric spectral functions or level flows. Žitko (2011)
quantifies how `keep`, `Lambda`, and the broadening width jointly set the
discretization and truncation error bars of a computed spectral function, and
describes a practical procedure for estimating them by varying `keep`; see
also `discard_trim`/`discard_immediately` under
[Spectral binning, patching, and formatting](#spectral-binning-patching-and-formatting)
below.

**Effective temperature for thermodynamics.** Thermodynamic averages at shell
`N` are evaluated at `Teff = energyscale(N)/betabar` in both energy
conventions. Here `energyscale(N)` is the physical Wilson scale of the
current shell. `Teff` is the value printed in the `T`
column of `td` (see [Output formats](output-formats.md)). `betabar` is
discussed by Krishna-murthy, Wilkins & Wilson (1980a), p. 1009: the value
`0.46` used there is closer to a single shell's own temperature, but it
requires a correspondingly larger `keep`/`keepenergy` to converge, which is
why this project defaults to the more conservative `betabar=1.0`.

### Operators And Algorithms

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `ops` | string list | empty | Operators requested during input generation. With an impurity entropy seed, distinguishes user observables from automatically added operators. |
| `impurity_entanglement` | boolean | `false` | Write the [bare impurity entropy](output-formats.md#bare-impurity-entropy) and spectrum for the final ground space. Requires a native seed with one orbital or spin, `QS`, `QSZ`, `SPSU2` or `SPU1`, `floquet=false`, and empty `project`. |
| `specs` | string list | empty | Singlet correlator pairs. |
| `specd` | string list | empty | Doublet spectral-function pairs. |
| `spect` | string list | empty | Spin-triplet response pairs; also the spin-quadrupole autocorrelator in `SP2KSU2` and `SP2KGSU2`. |
| `specq` | string list | empty | Fermionic quadruplet spectral-function pairs in `QJ`, from custom `q` operator blocks. |
| `specot` | string list | empty | Bosonic orbital-triplet response pairs in `QST`, from `mtOrbTripletOp` operator blocks. |
| `doublet_transfer_mask` | boolean | `false` | Recalculate each doublet operator only for the quantum-number transfers present in its seed; supported by `QSTZ` and `QSZTZ`, ignored by other symmetry types. |
| `specgt` | string list | empty | Operator pairs for the zeroth temperature-dependent transport moment used for conductance. |
| `speci1t` | string list | empty | Operator pairs for first transport moments. |
| `speci2t` | string list | empty | Operator pairs for second transport moments. |
| `gtp` | number | `0.7` | Temperature factor for transport moments, finite and strictly positive when any of them is requested. |
| `specchit` | string list | empty | Scalar or spin-triplet operator pairs for `k_B*T*chi(T)`, emitted with the `chit` prefix. |
| `chitp` | number | `1.0` | Temperature factor for susceptibility, finite and strictly positive after any ratio override when `specchit` is set. |
| `chitp_ratio` | number | `-999` | If positive, overrides `chitp` with `chitp_ratio/betabar`. |
| `finite` | boolean | `false` | Enable the finite-temperature Costi-Hewson-Zlatic algorithm. |
| `dmnrg` | boolean | `false` | Enable DM-NRG real-frequency spectra. |
| `cfs` | boolean | `false` | Enable complete-Fock-space spectra. |
| `cfsgt` | boolean | `false` | Enable CFS greater correlators. |
| `cfsls` | boolean | `false` | Enable CFS lesser correlators. |
| `fdm` | boolean | `false` | Enable full-density-matrix NRG spectra and thermodynamics. |
| `fdm_sqrt` | boolean | `false` | **Experimental.** [Square-root FDM](#square-root-fdm) can create spurious peaks. Requires `fdm`, `fdmgt`, `fdmls` or `fdmmats`. Sets unspecified trimming thresholds to zero. |
| `fdm_cutoff` | number | `1e-16` | Non-negative shell-weight cutoff for FDM thermodynamics. The retained shells (`w_n > fdm_cutoff`) are renormalized. At least one must remain. |
| `fdmgt` | boolean | `false` | Enable FDM greater correlators. |
| `fdmls` | boolean | `false` | Enable FDM lesser correlators. |
| `fdmexpv` | boolean | `false` | Calculate FDM expectation values. |
| `fdmexpvn` | non-negative integer | `0` | Iteration at which to write [`customfdm`](output-formats.md#customfdm). Global operators extend through this shell. Local observables include all shells. |
| `finitemats` | boolean | `false` | Enable finite-temperature Matsubara output. |
| `dmnrgmats` | boolean | `false` | Enable DM-NRG Matsubara output. |
| `fdmmats` | boolean | `false` | Enable FDM Matsubara output. |
| `mats` | non-negative integer | `100` | Number of Matsubara frequencies. |
| `dm` | boolean | `false` | Internal second-phase/storage switch automatically enabled by algorithms that need density matrices; setting it alone does not prepare one. |
| `checkrho` | boolean | build-dependent | Check density-matrix trace normalization; default is `true` in debug and `false` in release builds. |

Spectrum lists contain whitespace-separated operator pairs. The usual token is
`operator1-operator2`; polarized variants can add `-u` or `-d`. Every named
operator must have been included in the generated `data` file. For symmetry
types that conserve $S_z$ but not total spin (for example `QSZ`, `SPU1`, and
`QSZTZ`), doublet spectra exist only per spin: request
`specd=A_d-A_d-u A_d-A_d-d`; `nrg` stops with an error for a name without
the suffix. This applies to `specd`, `specgt`, `speci1t`, and `speci2t`.
Check that the requested file was written in the current run. The solver
matches pair names against the operator blocks in `data`, so a misspelled
name or an operator of the wrong type can leave the requested output absent
even after a successful run. [Output locations and lifecycle](output-formats.md#locations-and-lifecycle)

**Optional QSTZ doublet optimization.** With `doublet_transfer_mask=true`,
`QSTZ` skips the orbital transfers absent from a named doublet. The default
`false` uses the usual dense recalculation. Other symmetry types ignore the
parameter.

For each name, the solver reads the set of `TZ_bra - TZ_ket` values from
exactly nonzero seed matrix elements. For example, an operator with transfers
`0` and `+1` skips only `-1`. Both reduced-spin branches are kept for each
allowed transfer, even if an individual seed block is zero. There is no
amplitude cutoff. This does not change `data`, the initial `calc0` matrices,
or the Wilson-chain operators; no `nrginit` rerun is needed.

**Optional QSZTZ doublet optimization.** With `doublet_transfer_mask=true`,
`QSZTZ` skips absent *joint* spin and orbital transfers of each named doublet. In
`QSZTZ`, spin projection is additive: the transfer labels are the pair of
bra-minus-ket differences in `2*Sz` and `Tz`, not reduced-spin branches.
For example, a sum of spin-up creation at `Tz=0` and spin-down creation at
`Tz=+1` retains `(+1,0)` and `(-1,+1)`, not all four combinations of those
spin and orbital labels. A name with all six pairs stays dense. As in `QSTZ`,
support comes from exactly nonzero seed elements, not the operator name or
individual zero blocks. The default `false` keeps the usual dense behavior. This
switch does not affect triplets, Wilson-chain operators, or other symmetries.

For both optimizations the solver keeps dense recalculation for `h5ops`, `checksumrules`, logging
letters `f`, `r`, or `R`, and nonempty `specgt`, `speci1t`, or `speci2t`
requests, where explicitly stored zero blocks can affect diagnostic output
or which temperature rows are written.

For `QSTZ`, local spin dynamics uses a spin-triplet operator and `spect`,
including `fdm=true` and/or `fdmmats=true`. With the usual `mtTripletOp`
normalization, the response is one Cartesian component, not the sum over
three components. The bosonic zero-frequency Matsubara Green function is
minus the static susceptibility when the mean spin vanishes. `specchit`
also accepts spin-triplet pairs, using the same Cartesian-component spin
factor, to obtain a shell-by-shell local-spin `T*chi(T)` curve. This uses
the CHIT algorithm, not an FDM temperature sweep; `fdm` is not required.
The existing scalar/global-scalar pairings are unchanged. In `QSZTZ`, a longitudinal
local `Sz` operator can instead be declared explicitly with `mtSingletOp`
and requested through `specs`; do not assume the stock `SZd` initializer
operator is enabled for that symmetry.
For explicit QSZTZ ladders, request the desired names in `ops` and use their
same-name pairs in `spect` or in `specchit` for shell susceptibilities.
Both initializers accept these declarations.
[Transverse spin operators](nrginit-workflow.md#transverse-spin-operators)

**`gtp` and `chitp`.** In the default rescaled mode, the transport and CHIT
response temperatures are `gtp * energyscale(N)` and
`chitp * energyscale(N)`. Setting `chitp_ratio=1` then matches the
temperature printed in `td`. With `absolute=true`, the response
temperatures are fixed at `gtp` and the effective `chitp` for every
shell, even while `td` follows the Wilson scale.
[Temperature-dependent output](output-formats.md#temperature-dependent-dat)

**`finite`/`dmnrg`/`cfs`/`fdm`.** These select among the available methods for
computing finite-temperature dynamical (spectral, correlation) quantities,
which differ in how the density matrix used to weight matrix elements is
constructed:

- `finite` — the finite-temperature Lehmann-sum approach of Costi,
  Hewson & Zlatic (1994). Each shell uses its own kept-state partition
  function evaluated at the fixed physical input temperature `T`. The
  solver patches frequency ranges from the different shells.
- `dmnrg` — density-matrix NRG (Hofstetter 2000), which propagates a reduced
  density matrix down the chain from the final shell so that spectra are
  evaluated at the physical temperature `T` rather than a shell-dependent one.
- `cfs`/`cfsgt`/`cfsls` — the complete-Fock-space construction (Anders &
  Schiller 2005, 2006; Peters, Pruschke & Anders 2006), which sums
  transitions in the complete basis of discarded states using the reduced
  density matrices propagated from the last shell.
- `fdm`/`fdmgt`/`fdmls`/`fdmexpv` — full-density-matrix NRG (Weichselbaum & von
  Delft 2007; Costi & Zlatic 2010; Zhang, Xie & Sun 2010), which builds the
  density matrix from the complete Fock space at a single, fixed physical
  temperature `T`. The complete-basis formulation conserves the zeroth
  spectral moments before binning, trimming, and broadening. `fdm_cutoff` affects
  thermodynamic functions only. The density matrix, expectation values and
  spectra use the full distribution of shell weights.

**Warning: CFS sum rules.** Keep `lastalloverride=false` for ordinary CFS
calculations. With `lastalloverride=true` and `lastall=false`, truncation
can remove final-shell transitions from `cfs`, `cfsgt` and `cfsls`. Even
states with negligible Boltzmann weight can carry appreciable spectral
weight as transition endpoints. Reserve the override for calculations
that deliberately restrict the last shell.

FT and CFS thermal factors, the final DM-NRG density matrix, transport
moments and CHIT use the same `fixeps`-corrected energies as their partition
functions. FDM uses the shell eigenvalues before clustering for both its
discarded-state populations and its transition energies. All `td` traces
also use the shell eigenvalues before clustering, including symmetry moments.

**Parity projection.** `project=evenQ` or `oddQ` in `QS` selects the parity
of the total charge relative to half filling. In `SPSU2`, `even` selects
integer total spin and `odd` half-integer total spin, corresponding to
even and odd electron number for an electronic impurity. `trivial` leaves
the ensemble unrestricted.

The projector acts on the statistical ensemble of the entire chain used
by each method. For `td`, `custom`, FT and temperature-dependent responses,
this is the finite chain at the current iteration. DM-NRG and CFS project
the final thermal density matrix before tracing out sites. FDM counts
the compatible environment configurations for every discard. With $r>0$
sites remaining, each shell state has $d^r/2$ compatible copies, where $d$
is the dimension of one added site. At $r=0$ only the selected sector is
populated. Projected runs recompute reduced density matrices on resume.
FT and temperature-dependent responses require kept states of the selected
parity. Increase `keep` if truncation removes the entire sector.

Intermediate states of both parities enter the spectral sums. For an
electron operator the two orders of the correlator can no longer be related
by the usual grand-canonical detailed balance relation. The fermionic
Matsubara tables evaluate the projected retarded spectral representation
at imaginary frequencies. Transport moments integrate this spectrum
against the usual Fermi derivative.

See [Output formats](output-formats.md) for how these methods differ in
what they write to `td`/`tdfdm` and the `spec_*`/`corr_*` families.

**Time-dependent NRG (quench).** Compute $O(t)$ for each singlet in `ops`
after a change of Hamiltonian (two runs) or a
[local operator quench](tdnrg.md#local-operator-quenches) (one run).

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `tdnrg` | string | empty | `initial` for the run with $H_i$, `final` for the run with $H_f$. Both need `seed.vec` from `nrginit++` or `instantiate --seed-vectors`. `local` applies an operator at $t=0$ and evolves with the same Hamiltonian. All three modes enable the DM sweep and keep all states at the last shell. |
| `tdnrg_initial` | string | empty | `tdnrg=final`: the checkpoint directory of the initial run. |
| `tdnrg_state` | string | `ground` | `tdnrg=local` only. `ground` mixes the final shell's ground states equally within `grouptol`; `thermal` uses the full density matrix at `T`. |
| `tdnrg_apply` | string | empty | Required for `tdnrg=local` only. Local operator $A$ in $A\rho A^\dagger/\langle A^\dagger A\rangle$, e.g. `P1`, `A_d-u` or `adjoint:A_d-d` (`QSZ`). Include the seed name (`P1` or `A_d`) in `ops`. `1` selects the identity. |
| `tdnrg_tmin`, `tdnrg_tmax` | double | `0.1`, `0` | Time range of `tdnrg_*.dat`, in units of $\hbar/\text{energy unit}$. `tdnrg_tmax=0` means $100/\omega_{N}$ of the last shell. |
| `tdnrg_ppd` | integer | `20` | Output times per decade. |
| `tdnrg_bins` | integer | `1000` | Bins per decade (at least 10) for singlet frequencies and for the distance of signed work from the nearer of zero and $\Delta E_0$. The phase error of a frequency displaced by $\delta\omega$ is $t\thinspace\delta\omega$. |
| `tdnrg_work` | boolean | `false` | In `tdnrg=final`, compute the [work distribution and Loschmidt echo](tdnrg.md#work-distribution-and-loschmidt-echo) from the thermal initial state. Writes `tdnrg_work.bin` and `tdnrg_echo.dat`; no `ops` required. Uses `tdnrg_bins` and the TDNRG time mesh. Resolves transitions between all pairs of discard shells. |
| `tdnrg_alpha` | double | `0` | Damping $e^{-\alpha\thinspace\omega_m t}$ of the oscillating terms of shell $m$ in `tdnrg_<op>.dat`, with $\omega_m$ the energy scale of the shell (Anders and Schiller 2006, Eq. 42). It imitates the continuum of the bath, but it also damps physical oscillations. The static part and $O(0)$ are not changed, and the weights in `tdnrg_*.bin` and the Loschmidt echo are undamped. |
| `tdnrg_spec` | string | empty | Spectral functions $A(\omega,t)$ after the quench, for $t>0$: correlators of doublet operators, named as in `specd` (e.g. `A_d-A_d`; per spin, e.g. `A_d-A_d-u`, for symmetry types with a field). Written to `tdnrg_spec_<name>.bin` ([formalism](tdnrg.md#spectral-function-after-the-quench)). |
| `tdnrg_spec_bins` | integer | `100` | Bins per decade of `tdnrg_spec_<name>.bin`, both in the excitation energy and in the frequency of the time dependence (10 to $10^6$). The phase error of a cell grows as $t\thinspace\lvert\Omega\rvert$ times the relative bin width. |

The `tdnrg=initial` run needs `nrg --checkpoint-dir DIR` with `resume=true`; it
computes the full density matrix at `T` and leaves its unitaries and density
matrices in `DIR`. A local preparation needs no `seed.vec` or second run
and excludes `tdnrg_initial` and `tdnrg_work`. Real and complex calculations are supported, but not
`project`, `floquet`, `substeps` or partial diagonalization.

### Square-Root FDM

For transitions from a discarded state to the kept space, conventional
FDM uses $P_k\rho$, where $P_k$ projects onto a kept energy and $\rho$
is the reduced density matrix. The experimental fermionic contraction
(`fdm_sqrt=true`) replaces this product with
$\sqrt{\rho}\thinspace P_k\sqrt{\rho}$.

> **Warning: `fdm_sqrt=true` can create spurious electron peaks and
> self-energy poles.** Positive residues and correct normalization
> can coexist with [large low-energy errors](fdm-sqrt.md#a-positive-peak-inside-an-empty-interval).

The solver forms the positive Hermitian square root once per block
and shell. Summing over $k$ preserves the integrated weights.
When $\rho$ mixes states with different energies, the redistribution
can change higher moments and Matsubara correlators.

This setting affects fermionic `FDM`, `FDMgt`, `FDMls` and `FDMmats`.
Bosonic contractions, thermodynamics and expectation values use the
usual density matrices. Changing the contraction requires a new solver run.

For [discrete full IFG](solver-workflow.md#discrete-pole-expansion),
the square root gives positive semidefinite joint residues in exact
arithmetic before trimming. Keep `discard_immediately=0` and `discard_trim=0`.
These are the defaults for the entire run with `fdm_sqrt=true`; explicit
values take precedence. Trimming entries independently can destroy
positivity. Even with zero trimming, [underflow](fdm-sqrt.md#underflow-in-saved-residues)
can cause extraction to fail. Check the saved residues and compare weak
lines with independent results at several cutoffs and twists.

### Broadening And Execution Control

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `broaden_max` | number | `10` | Largest positive frequency on the broadening mesh. |
| `broaden_min` | number | `-99` | Lower cutoff in frequency magnitude; non-positive selects `broaden_min_ratio` times the final shell scale. |
| `broaden_min_ratio` | number | `3.0` | Multiplier for the automatic `broaden_min`. |
| `broaden_ratio` | number | `1.05` | Ratio of consecutive geometric mesh points; must be finite and greater than `1`. |
| `alpha` | number | `0.3` | Width of logarithmic-Gaussian broadening; must be positive when used. |
| `omega0` | number | `-1.0` | Low-frequency crossover; negative selects `omega0_ratio*T`, while zero is invalid when broadening is used. |
| `omega0_ratio` | number | `1.0` | Multiplier used by the automatic `omega0`. |
| `diagth` | integer | `1` | Threads for the application OpenMP loop over independent diagonalization tasks; ignored without application OpenMP and separate from BLAS threading. |
| `taskth` | non-negative integer | `1` | Threads for the application OpenMP loops over operators (recalculation), subspaces (DMNRG and FDM density matrices), and spectra; BLAS/LAPACK runs single-threaded inside these loops. Ignored without application OpenMP and with `mult=cuda`. Results do not depend on `taskth`. |
| `substeps` | boolean | `false` | Enable interleaved diagonalization for supported `QS`, `QSZ`, `SPSU2`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `NONE`, or `U1` calculations. |
| `strategy` | string | `kept` | Recalculate `kept` states or `all` states; CFS/FDM can force `all`. |
| `Ninit` | non-negative integer | `0` | Highest Wilson site included in the seed problem; must be below `Nmax` from `data`. |
| `reim` | boolean | `false` | Add an imaginary column for real-frequency and temperature-dependent spectra. Matsubara text always includes both components. |
| `clip_tol_imag` | number | `1e-10` | Non-negative relative tolerance for clipping imaginary values in text output. |

`substeps` is implemented for `QS`, `QSZ`, `SPSU2`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `NONE`, and `U1`,
including spin-polarized chains (`polarized=true`) for all but `QS` and `SPSU2`; other symmetry
types are rejected when the symmetry is initialized from `data`. With many channels,
interleaved diagonalization adds the four states of one site at a time instead of
4^K states per step. Channel mixing (`rungs` in `QS` or `QSZ`) and spin mixing
(`pol2x2` in `U1`) require `substeps=false`. The solver checks this combination
when it reads the symmetry and channel count from `data`.

For global operators the active channel is $N\bmod K$ at substep $N$ of
a $K$-channel run (zero-based). The added Wilson site has index
$1+\lfloor N/K\rfloor$. Channel charges change only on their own substeps;
the staggered transverse isospin sign changes once per physical site.

Direct `nrginit++` generation accepts `substeps=true` at `Ninit=0`.
Specify the physical chain length in `Nmax`.

**Broadening kernel.** For a delta peak at $\epsilon$, the log-Gaussian
on the same-sign half-axis has prefactor $1/(\alpha|\omega|\sqrt{\pi})$
and exponent $-[\ln(|\omega/\epsilon|)/\alpha-\alpha/4]^2$.
The ordinary Gaussian is
$\exp[-((\omega-\epsilon)/\omega_0)^2]/(\omega_0\sqrt{\pi})$,
with standard deviation $\omega_0/\sqrt{2}$. The solver weights the
log-Gaussian by $h(\omega)=\exp[-(\ln(|\omega|/\omega_0)/\alpha)^2]$
for $0<|\omega|<\omega_0$, with $h(0)=0$ and $h(\omega)=1$ for
$|\omega|\ge\omega_0$. The ordinary Gaussian gets weight $1-h(\omega)$.
Using the **output frequency** in this blend can change a peak's area.
The peak-frequency crossover in the paper, available in
`broaden -n`, preserves area on the full axis for the unshifted kernel.
[Weichselbaum & von Delft, Eq. (14)](https://arxiv.org/pdf/cond-mat/0607497)

The discretization parameter `Lambda` limits how small `alpha` can
usefully be. Too small an `alpha` leaves
discretization oscillations and individual delta peaks visible; too large an
`alpha` over-broadens genuine spectral features (such as the Kondo
resonance). Žitko (2011) gives a quantitative procedure, based on varying
`keep`, for estimating the discretization and truncation error bars of a
broadened spectral function and choosing `alpha` accordingly; see also
`keep`/`safeguard` under
[Chain, iteration, truncation, and temperature](#chain-iteration-truncation-and-temperature)
above.

### Spectral Binning, Patching, And Formatting

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `dumpannotated` | non-negative integer | `0` | Emit at least this many low-energy states per iteration to `annotated.dat`. |
| `dumpabs` | boolean | `false` | Add the accumulated ground-state energy to diagnostic energies. |
| `dumpscaled` | boolean | `true` | Report diagnostics in shell-energy units rather than bandwidth units. |
| `dumpEscale` | number | `1.0` | Final divisor applied to diagnostic energies. |
| `dumpprecision` | non-negative integer | `8` | Significant digits in `annotated.dat`. |
| `dumpgroups` | boolean | `true` | Group degenerate entries in `annotated.dat`. |
| `dumpflow` | non-negative integer | `0` | Write at least this many low-energy levels per iteration to `flow.jsonl` (and the metadata to `flow.json`) for the RG flow viewer; `0` disables the output. |
| `grouptol` | number | `1e-6` | Degeneracy tolerance in current eigenspectrum units for diagnostic grouping and ground-state selection with `discarded_weight`, `entanglement_flow`, `tdnrg=local` or `impurity_entanglement`. Ground-state selection requires a finite, non-negative value. |
| `dumpdiagonal` | non-negative integer | `0` | Print diagonal singlet matrix elements to standard output. |
| `reportdiagonal` | non-negative integer | `0` | Emit this many states per sector to `report.nrg`. |
| `reportdiagonallast` | boolean | `true` | Limit `report.nrg` to the final iteration. |
| `savebins` | boolean | `false`, or `true` with adaptive broadening | Save unbroadened real-frequency spectra as native `.bin` files, or as `.h5` files for spectra with z sensitivities. An explicit `false` conflicts with `adaptive_broadening=true`. |
| `adaptive_broadening` | boolean | `false` | Track physical z derivatives and save the sensitivity bins for real-frequency FDM, CFS, and DMNRG. Requires `dhdz.in` from the initializer or a matching prepared run. Use [version 2](nrginit-workflow.md#matrix-chain-derivatives) with `chain_file`. Requires a static Hamiltonian and `accumulation=0`. |
| `adaptive_dz` | number | `0.0001` | Finite-difference step in z for derivative preparation. The scalar initializer and spinless matrix runner require `(0, 0.25]`. |
| `broaden` | boolean | `true` | Save broadened real-frequency text spectra. |
| `emin` | number | `-1.0` | Explicit lower binning limit; non-positive selects a chain-derived limit. |
| `emax` | number | `-1.0` | Explicit upper binning limit; non-positive selects a chain-derived limit. |
| `bins` | positive integer | `1000` | Spectral bins per energy decade; zero is rejected when binning is used. |
| `accumulation` | number | `0.0` | Shift logarithmic-mesh accumulation points away from zero. |
| `linstep` | number | `0` | Linear bin width near a nonzero accumulation point. |
| `discard_trim` | number | `1e-16` | Relative final peak-trimming threshold. Defaults to zero with `fdm_sqrt=true`. |
| `discard_immediately` | number | `1e-16` | Relative on-the-fly peak-trimming threshold. Defaults to zero with `fdm_sqrt=true`. |
| `goodE` | number | `2.0` | Lower edge of an interior FT/DM-NRG patching window in units of the physical Wilson scale. |
| `NN1` | boolean | `false` | Use N/N+1 rather than N/N+2 patching. |
| `NN2even` | boolean | `true` | Use even iterations for N/N+2 patching. |
| `NN2avg` | boolean | `false` | Average even and odd N/N+2 results. |
| `NNtanh` | number | `0.0` | Positive values select a smooth tanh patching window. Values near zero use the linear limit. |
| `width_td` | integer | `16` | Minimum column width in `td` and `tdfdm`. |
| `width_custom` | integer | `16` | Minimum column width in `custom` and `customfdm`. |
| `prec_td` | integer | `10` | Significant digits in `td` and `tdfdm`. |
| `prec_custom` | integer | `10` | Significant digits in custom expectation-value output. |
| `prec_xy` | integer | `10` | Significant digits in spectral text output. |
| `resume` | boolean | `false` | Save and reuse per-iteration checkpoints. Requires `nrg --checkpoint-dir DIR`; cached iterations are replayed to rebuild outputs and in-memory state. |

`dumpabs=true` and `dumpscaled=true` are mutually incompatible. Widths are
minimum padding widths, not fixed field boundaries; parse output as
whitespace-separated text.

**Accumulation and linear mesh.** `accumulation` shifts the logarithmic
binning mesh's accumulation point away from `omega=0`. A positive
`linstep` adds a linear mesh inside the shifted window. This
is intended for resolving sharp sub-gap features, such as Andreev or Shiba
bound-state peaks in superconducting calculations (Hecht, Weichselbaum,
von Delft & Bulla 2008).

**Check the bin range for narrow or zero-frequency features.** The standard
grid rounds its endpoints out to whole decades. Weights below `emin`,
including exact zero, go to the innermost bin on the appropriate side
(the positive side for zero). High-energy weights beyond the grid go to its
outermost bin. With `accumulation>0`, weights outside the constructed grid
are discarded. Its smallest representative energy is strictly positive, so
this also discards exact zero.

**Peak trimming.** `discard_trim` and `discard_immediately` clip spectral
bins whose weight magnitude falls below a threshold set relative to the bin
width or peak energy, respectively. Because spectral density is weight *per interval*,
overly aggressive trimming can shift the zeroth moment reported in the spectral
summary (see [Output formats](output-formats.md)). The discretization and
truncation error analysis of Žitko (2011) is the relevant reference for choosing
these thresholds together with `keep` and `alpha`.

**Patching.** FT and DM-NRG combine shells according to the magnitude of
the frequency. In an interior shell $N$ with physical Wilson scale $\omega_N$,
let $p=\mathtt{goodE}\times\omega_N$. The weight rises from zero at $p$ to
one at $pr$ and falls to zero at $pr^2$. The ratio of successive selected
scales is $r=\Lambda^{s/(2m)}$. The stride $s$ is 1 for `NN1=true` and 2
otherwise. Simultaneous channels use $m=1$; interleaving uses $m$ equal to
the number of channels. These scales also apply with `absolute=true`.

The first selected shell extends with unit weight above its peak and the
last below its peak. Adjacent windows sum to one for both linear and
normalized tanh interpolation. With stride 2, `NN2even` selects the parity
or `NN2avg=true` averages the two sequences, each with its own endpoints.
A single available shell covers all frequencies. `NN1=true` uses every
shell and ignores the parity options. With `calc0=true`, FT includes the
seed one step before the first iteration (normally $N=-1$); DM-NRG starts
at the first iteration.

Real-frequency spectra use the bin centres. `finitemats` and `dmnrgmats`
weight each unbroadened transition before evaluating the Matsubara sum.
When no state was truncated, the Matsubara result is the final finite-chain
Lehmann sum. With truncation, patching is an approximation and need not
preserve the exact spectral moments.

With the default `resume=false`, `nrg` does not hash `param` or `data`, scan
files for provenance, look for a prior chain, or generate random checkpoint
IDs. DM and FDM runs still write and read the workdir files needed between
sweeps and check their structure on read.

To make a run resumable, set `resume=true` before its first invocation and use
the same exact checkpoint directory each time:

```sh
nrg --checkpoint-dir /scratch/my-calculation
```

The directory is created if necessary, exclusively locked while `nrg` owns it,
and never recursively removed by `nrg`. Exact checkpoint directories reject
runs with `resume=false`. Unitary checkpoints must form a contiguous chain
beginning at `Ninit`; every discovered unitary archive is validated before
result files are opened. Restart requires the same build and matching 64-bit
hashes of both `param` and `data`. For `tri=cpp` with automatic Lanczos
precision, the `param` hash includes the effective bit count. A resumed run replays cached
shells rather than appending to partial result files, so statistics, operators,
and outputs are rebuilt consistently. Resumable artifacts are retained after
both failed and successful runs, independently of `removefiles`; remove the
checkpoint directory explicitly when it is no longer needed.

Only a complete unitary restart in an unrestricted ensemble can reuse
matching density files. See [State and persistence](state-and-persistence.md#workdir-owned-state)
for the chain checks.

### Logging, Diagnostics, HDF5, And Compatibility

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `log` | string | empty | Character tokens selecting diagnostic logging categories. |
| `logall` | boolean | `false` | Enable every logging category. |
| `silent` | boolean | `false` | Reduce standard-output verbosity. |
| `done` | boolean | `true` | Create `DONE` after requested phases return. |
| `calc0` | boolean | `true` | Calculate observables for the seed iteration. |
| `lastall` | boolean | `false` | Keep all last-step states for DM-NRG. |
| `lastalloverride` | boolean | `false` | Prevent CFS/FDM from automatically enabling last-step retention. **Warning:** truncating the last shell can violate CFS spectral sum rules. |
| `dumpsubspaces` | boolean | `false` | Write `subspaces.dat`. |
| `dump_f` | boolean | `false` | Print irreducible Wilson-chain `f` matrix elements after recalculation on nonfinal forward NRG steps. |
| `dumpenergies` | boolean | `false` | Write all diagonalized energies to `energies.nrg`. |
| `dumpcorr` | boolean | `false` | Add corrected energies to `energies.nrg`; requires `dumpenergies`. |
| `dumpcrit` | boolean | `false` | Add truncation criteria to `energies.nrg`; requires `dumpenergies`. |
| `dumpstates` | boolean | `false` | Write energies and all computed vector diagnostics to `states.nrg`. |
| `dumpenergiesunscaled` | boolean | `false` | Convert energy/state dumps from shell units to bandwidth units. |
| `dumpabsenergies` | boolean | `false` | Write `absolute_energies.dat`. |
| `removefiles` | boolean | `true` | Remove temporary phase files as they are consumed. Resumable artifacts are retained when `resume=true`. |
| `checksumrules` | boolean | `false` | Report operator sum rules during the forward NRG sweep. |
| `discarded_weight` | boolean | `false` | Estimate the truncation error from reduced density matrices (Weichselbaum 2011) after the NRG sweep and write `discarded_weight.dat`. Stores the unitary checkpoints, but does not start a DM-NRG sweep. Not available for symplectic symmetry types. |
| `discarded_weight_n0` | positive integer | `6` | Number of later shells traced out. Use $n_0 \gtrsim \lceil \ln M_K / \ln d \rceil$ ($M_K$ kept states, $d$ states per site); a warning reports shells where the kept space exceeds the rank bound $g d^{n_0}$. |
| `discarded_weight_chi` | number in $(0,1)$ | `0.05` | Window of the highest kept energies, $E_r \ge (1-\chi) \max E_r$, over which the weights are averaged. |
| `entanglement_flow` | non-negative integer | `0` | Write at least this many entanglement levels $-\ln\rho_r$ per shell of the reduced density matrices $\rho^{[n;n_0]}$ (`discarded_weight_n0`) to `entanglement/flow.json` and `entanglement/flow.jsonl` for the RG flow viewer; `0` disables the output. Runs the discarded-weight sweep, also without `discarded_weight`. Not available for symplectic symmetry types. |
| `td_truncation` | boolean | `false` | Estimate the truncation error of the shell thermodynamics `td` and write `td_truncation.dat`: the multiplets discarded at shell $N-1$ are restored approximately in the partition function of shell $N$. |
| `absolute` | boolean | `false` | Run without the usual NRG energy rescaling; generated input must also use `data_has_rescaled_energies=false`. |
| `diag_mode` | string | `default` | Scheduling mode: `default`, `MPI`, `OpenMP`, or `serial`. |
| `h5raw` | boolean | `false` | Enable `raw.h5` and, when needed, `raw-dm.h5`. |
| `h5all` | boolean | `false` | Store HDF5 data at every iteration. |
| `h5last` | boolean | `true` | Store HDF5 data at the final iteration. |
| `h5ham` | boolean | `false` | Include Hamiltonian matrices in HDF5 output. |
| `h5ops` | boolean | `false` | Include iteration operator matrices in HDF5 output; a seed group written by `h5all` includes operators independently. |
| `h5vectors` | boolean | `false` | Include iteration eigenspectrum vectors in HDF5 output, reconstructing them from blocks after dense-vector release; a seed group written by `h5all` can include vectors independently. |
| `h5U` | boolean | `false` | Include block transformation matrices in HDF5 output. |
| `h5struct` | boolean | `false` | Include ancestor/subspace structure in HDF5 output. |
| `project` | string | empty | Thermal ensemble parity: `evenQ` or `oddQ` in `QS`, `even` or `odd` in `SPSU2`. Empty or `trivial` retains everything. |
| `data_has_rescaled_energies` | boolean | `true` | Interpret seed energies using the current rescaled convention; set it to `false` during generation and runtime for `absolute=true`. |

Common `log` combinations are `@0` for high-level flow, `is` for
matrix-construction diagnostics, `eAt` for diagonalization, and `fr` for
irreducible operator recalculation. Wilson-chain `f` recalculation and its
logging occur during the forward NRG sweep. Logging text is diagnostic and not
a machine-readable interface.

The [native workflow diagnostic-file overloads](solver-workflow.md#diagnostic-routing)
route console output to an exclusively created combined stdout/stderr log.
The filename is an API argument, not a `param` key or environment variable;
relative names are calculation-directory-relative. Routing does not change
`log`, `logall`, `silent`, or any physical-output parameter.

### Eigensolvers And Backends

`diag=default` selects `dsyevd` for real data and `zheevd` for complex data.
Real-data choices are `dsyev`, `dsyevd`, `dsyevr`, `cuda`, and `cuda_dsyevd`.
Complex-data choices are `zheev`, `zheevd`, `zheevr`, `cuda`, and
`cuda_zheevd`. CUDA choices require a CUDA-enabled build and a usable device.

The divide-and-conquer solvers `dsyevd` and `zheevd` (also used by
`default`, for the first pass of partial diagonalization, and for the CPU
blocks with `cuda_min_dim`) occasionally fail to converge (LAPACK
`INFO>0`). This has been seen with Apple Accelerate for the highly degenerate
spectra of noninteracting models with many kept states. With
`diag_fallback=true` (the default) the block is then diagonalized again with
`dsyev` or `zheev`, and a line `dsyevd failed to converge ... Retrying with
dsyev` is printed. The retry needs the original matrix, so a copy of each
block is kept while it is diagonalized: the memory of the largest block is
doubled. `diag_fallback=false` avoids the copy, and a convergence failure then
stops the calculation. Invalid-argument errors (`INFO<0`) are never retried.

`diagratio` applies to the partial `dsyevr` and `zheevr` solvers. With
`diagratio<1`, each step first computes all eigenvalues (without eigenvectors)
to determine the truncation, then computes in each subspace the fraction
`diagratio` of the eigenpairs, or all states that the truncation retains if
there are more. For `discarded_weight` and `entanglement_flow` the solver
also computes all eigenvectors within `grouptol` of the ground state on
shells that initialize the backward trace. These extra vectors do not
raise the truncation cutoff. The thermodynamics in `td` use all eigenvalues from the first
pass, so they are the same as with full diagonalization. CFS, FDM, and
Floquet calculations require `diagratio=1`; the Floquet runtime sequence is
described in [Floquet truncation](floquet-truncation.md).

## Effective Defaults And Interactions

Several declared defaults are sentinels rather than literal runtime values:

| Setting | Effective behavior |
| --- | --- |
| `broaden_min<=0` | Use `broaden_min_ratio` times the final shell scale. |
| `omega0<0` | Use `omega0_ratio*T`. |
| `emin<=0`, `emax<=0` | Derive the binning interval from Wilson-chain scales. |
| `keepenergy<=0` | Use fixed-count truncation controlled by `keep`. |
| `safeguard<=0` | Disable extra near-degenerate-state retention. |
| `NNtanh<=0` | Use the linear patching window. |
| positive `chitp_ratio` | Replace `chitp` with `chitp_ratio/betabar`. |
| any DM-NRG/CFS/FDM algorithm | Enable `dm` automatically. |
| `discarded_weight=true` or `entanglement_flow>0` | Store unitary checkpoints in the workdir without enabling `dm`. |
| CFS or FDM algorithm | Keep all states at the last step unless `lastalloverride=true`. |
| [`fdm_sqrt=true`](#square-root-fdm) | Set `discard_immediately` and `discard_trim` to zero unless specified individually. |
| positive `Tmin_ratio` with explicit positive `T` and no explicit `Tmin` | Regenerate the chain length from `T*Tmin_ratio`, replacing an explicit `Nmax`. |
| `absolute=true` | Use `data_has_rescaled_energies=false` in both generation and runtime so seed and iterative energies use one convention. |

Validation is partly feature-dependent. For example, mesh and broadening bounds
are checked only when spectra are actually produced. An accepted startup
configuration can therefore still fail when a selected algorithm first uses
one of its parameters.

See [Output format reference](output-formats.md) for the files controlled by
the output parameters and [Getting started](getting-started.md) for a complete
minimal calculation.

## References

The parameters above implement specific numerical schemes from the NRG
literature. This list collects the papers cited by name above; it is not a
general NRG bibliography (see [Research using NRG Ljubljana](publications.md)
for applications).

- K. G. Wilson, "The renormalization group: Critical phenomena and the Kondo
  problem," *Rev. Mod. Phys.* **47**, 773 (1975),
  [doi:10.1103/RevModPhys.47.773](https://doi.org/10.1103/RevModPhys.47.773).
- H. R. Krishna-murthy, J. W. Wilkins, K. G. Wilson, "Renormalization-group
  approach to the Anderson model of dilute magnetic alloys. I. Static
  properties for the symmetric case," *Phys. Rev. B* **21**, 1003 (1980),
  [doi:10.1103/PhysRevB.21.1003](https://doi.org/10.1103/PhysRevB.21.1003).
- H. R. Krishna-murthy, J. W. Wilkins, K. G. Wilson, "...II. Static
  properties for the asymmetric case," *Phys. Rev. B* **21**, 1044 (1980),
  [doi:10.1103/PhysRevB.21.1044](https://doi.org/10.1103/PhysRevB.21.1044).
- M. Yoshida, M. Whitaker, L. N. Oliveira, "Renormalization-group calculation
  of excitation properties for impurity models," *Phys. Rev. B* **41**, 9403
  (1990),
  [doi:10.1103/PhysRevB.41.9403](https://doi.org/10.1103/PhysRevB.41.9403).
- V. L. Campo Jr., L. N. Oliveira, "Alternative discretization in the
  numerical renormalization-group method," *Phys. Rev. B* **72**, 104432
  (2005),
  [doi:10.1103/PhysRevB.72.104432](https://doi.org/10.1103/PhysRevB.72.104432).
- R. Žitko, T. Pruschke, "Energy resolution and discretization artifacts in
  the numerical renormalization group," *Phys. Rev. B* **79**, 085106
  (2009),
  [doi:10.1103/PhysRevB.79.085106](https://doi.org/10.1103/PhysRevB.79.085106).
- R. Žitko, "Adaptive logarithmic discretization for numerical
  renormalization group methods," *Comput. Phys. Commun.* **180**, 1271
  (2009),
  [doi:10.1016/j.cpc.2009.02.007](https://doi.org/10.1016/j.cpc.2009.02.007).
- R. Žitko, "Quantitative determination of the discretization and truncation
  errors in numerical renormalization-group calculations of spectral
  functions," *Phys. Rev. B* **84**, 085142 (2011),
  [doi:10.1103/PhysRevB.84.085142](https://doi.org/10.1103/PhysRevB.84.085142).
- R. Bulla, T. A. Costi, T. Pruschke, "Numerical renormalization group method
  for quantum impurity systems," *Rev. Mod. Phys.* **80**, 395 (2008),
  [doi:10.1103/RevModPhys.80.395](https://doi.org/10.1103/RevModPhys.80.395).
- T. A. Costi, A. C. Hewson, V. Zlatic, "Transport coefficients of the
  Anderson model via the numerical renormalization group," *J. Phys.:
  Condens. Matter* **6**, 2519 (1994),
  [doi:10.1088/0953-8984/6/13/013](https://doi.org/10.1088/0953-8984/6/13/013).
- W. Hofstetter, "Generalized numerical renormalization group for dynamical
  quantities," *Phys. Rev. Lett.* **85**, 1508 (2000),
  [doi:10.1103/PhysRevLett.85.1508](https://doi.org/10.1103/PhysRevLett.85.1508).
- F. B. Anders, A. Schiller, "Real-time dynamics in quantum-impurity systems:
  A time-dependent numerical renormalization-group approach," *Phys. Rev.
  Lett.* **95**, 196801 (2005),
  [doi:10.1103/PhysRevLett.95.196801](https://doi.org/10.1103/PhysRevLett.95.196801);
  "Spin precession and real-time dynamics in the Kondo model: Time-dependent
  numerical renormalization-group study," *Phys. Rev. B* **74**, 245113
  (2006),
  [doi:10.1103/PhysRevB.74.245113](https://doi.org/10.1103/PhysRevB.74.245113).
- H. T. M. Nghiem, T. A. Costi, "Generalization of the time-dependent
  numerical renormalization group method to finite temperatures and general
  pulses," *Phys. Rev. B* **89**, 075118 (2014),
  [doi:10.1103/PhysRevB.89.075118](https://doi.org/10.1103/PhysRevB.89.075118).
- R. Peters, T. Pruschke, F. B. Anders, "Numerical renormalization group
  approach to Green's functions for quantum impurity models," *Phys. Rev. B*
  **74**, 245114 (2006),
  [doi:10.1103/PhysRevB.74.245114](https://doi.org/10.1103/PhysRevB.74.245114).
- A. Weichselbaum, J. von Delft, "Sum-rule conserving spectral functions from
  the numerical renormalization group," *Phys. Rev. Lett.* **99**, 076402
  (2007),
  [doi:10.1103/PhysRevLett.99.076402](https://doi.org/10.1103/PhysRevLett.99.076402).
- A. Weichselbaum, "Discarded weight and entanglement spectra in the numerical
  renormalization group," *Phys. Rev. B* **84**, 125130 (2011),
  [doi:10.1103/PhysRevB.84.125130](https://doi.org/10.1103/PhysRevB.84.125130).
- T. A. Costi, V. Zlatic, "Thermoelectric transport through strongly
  correlated quantum dots," *Phys. Rev. B* **81**, 235127 (2010),
  [doi:10.1103/PhysRevB.81.235127](https://doi.org/10.1103/PhysRevB.81.235127).
- H. Zhang, X.-C. Xie, Q. Sun, "Scaling feature of magnetic field induced
  Kondo-peak splittings," *Phys. Rev. B* **82**, 075111 (2010),
  [doi:10.1103/PhysRevB.82.075111](https://doi.org/10.1103/PhysRevB.82.075111).
- T. Hecht, A. Weichselbaum, J. von Delft, R. Bulla, "Numerical
  renormalization group calculation of near-gap peaks in spectral functions
  of the Anderson model with superconducting leads," *J. Phys.: Condens.
  Matter* **20**, 275213 (2008),
  [doi:10.1088/0953-8984/20/27/275213](https://doi.org/10.1088/0953-8984/20/27/275213).
- M. Yoshida, A. C. Seridonio, L. N. Oliveira, "Universal zero-bias
  conductance for the single electron transistor. II: Comparison with
  numerical results," *Phys. Rev. B* **80**, 235317 (2009),
  [doi:10.1103/PhysRevB.80.235317](https://doi.org/10.1103/PhysRevB.80.235317).
