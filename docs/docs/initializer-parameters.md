# Initializer Parameters

These settings in `param` define the model, the discretization of the bath and
the contents of `data`. `nrginit++`, `nrginit` and `instantiate` read them;
`nrg` checks the shared ones. Regenerate `data` after changing any of them.
The [parameter reference](parameter-reference.md) gives the file syntax, the
[parameters to set first](parameter-reference.md#parameters-to-set-first), the
[energy units](parameter-reference.md#energy-units) and the settings of the solver.
The [model catalogue](model-catalogue.md) lists the built-in models with their
Hamiltonians and `[extra]` parameters. The two initializers do not support the
same models and settings: see
[Differences between nrginit and nrginit++](nrginit-differences.md).

## Model And Initialization

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `symtype` | string | required | Symmetry type, e.g. `QS`. See [Choosing a symmetry type](choosing-symmetry.md). |
| `model` | string | `SIAM` | Name of a [built-in model](model-catalogue.md), or a local Wolfram Language file ending in `.m`. |
| `variant` | string | empty | [Variant of the model](model-catalogue.md). Local models can read it as `VARIANT`. |
| `options` | string list | empty | Advanced initializer options. See [Initializer options](#initializer-options). |
| `perturb` | Mathematica expression | empty | Legacy `nrginit` only: expression added to the Hamiltonian after its normal check. |
| `ops` | string list | empty | Operators written to `data`. See [Observables in nrginit++](native-observables.md). |
| `impurity_entanglement` | boolean | `false` | Write the additional operators required for the [bare impurity entropy](native-observables.md#bare-impurity-operators) (`nrginit++`, direct generation). |
| `U` | number | `0.1` | Electron repulsion on each impurity orbital. `[extra] U` takes precedence. |
| `Gamma` | number | `0.1` | Hybridization strength. For a flat band $\Gamma=\pi\rho V^2$; for the other bands see [below](#meaning-of-gamma-for-each-band). `[extra] Gamma` takes precedence. |
| `delta` | number | `0` | Asymmetry $\delta=\epsilon_d+U/2$ of the Anderson model. `[extra] delta` takes precedence. |
| `t` | number | `0` | Hopping between orbitals in the models that use it. `[extra] t` takes precedence. |
| `spinless` | boolean | `false` | QS only: keep the seed states with spin-up electrons. `SL` and `SL3` are always spinless. |
| `checkHc` | boolean | `true` | Legacy `nrginit` only: check the Hamiltonian before adding `perturb`. |
| `mmadebug` | integer | `1` | Verbosity of the initializer. In `nrginit++` it sets the threshold for `MyVPrint`. |
| `readdir` | path | `.` | Legacy `nrginit` only: first directory searched for saved basis, Hamiltonian and operator expressions; `..` is a fallback. |
| `writedir` | path | empty | Legacy `nrginit` only: prefix for saved Mathematica expressions; it does not relocate `data` or `mmalog`. |

`U`, `delta` and `Gamma`, and in `[extra]` also the other model parameters, accept
a number or an expression prefixed with `!`, such as `delta=!1/10` or `phi=!Pi/4`.

In the standard SIAM the impurity term is
$\delta n_d+U(n_d-1)^2/2$. Thus `delta=0` is the particle-hole-symmetric
level and $\epsilon_d=\delta-U/2$ in the $\epsilon_d n_d+U n_{d\uparrow}n_{d\downarrow}$ convention.
The constant energy offset matters for absolute energies. A local field is
added as $+BS_z$, so a positive `B` lowers the spin-down level.

### Meaning of `Gamma` for each band

The hybridization function of one channel and spin is
$\Gamma(\omega)=\pi\rho(\omega)V(\omega)^2$, and the hopping $V_0$ from the
impurity to Wilson site zero follows from its integral over the band:

$$
V_0^2=\frac{A_\Lambda}{\pi}\int_{-D}^{D}\Gamma(\omega)\thinspace d\omega .
$$

$D$ is the half-bandwidth (`bandrescale`) and $A_\Lambda$ the
[Yoshida correction](#discretization-and-wilson-chain), different from one
only for `discretization=Y`. The parameter `Gamma` is the hybridization itself
only for a flat band. In the other cases it multiplies a function that already
contains the hybridization, or it is not used at all:

| `band` | $\Gamma(\omega)$ | $\int\Gamma\thinspace d\omega$ | Role of `Gamma` |
| --- | --- | --- | --- |
| `flat`, `flat_with_bulk_field` | `Gamma` inside the band | $2D\thinspace$`Gamma` | the hybridization strength $\Gamma$ |
| `cosine` | `Gamma` $\sqrt{1-(\omega/D)^2}$ | $(\pi/2)D\thinspace$`Gamma` | the value at $\omega=0$ |
| `dmft` | `Gamma` $\gamma(\omega/D)$, where $\gamma$ is the expression `[dmft] gamma` | $D\thinspace$`Gamma` $\int_{-1}^{1}\gamma(\epsilon)\thinspace d\epsilon$ | a dimensionless **multiplier** |
| `asymode` | the function in the `dos` file (`Delta.dat`) | the integral of this function | **not used** |
| `manual` | defined by the imported chain | `Gamma` $\theta$ with $\theta$ from `theta.dat` | a **multiplier** of the imported weight |
| chain from `chain_file` | defined by the block `V` of the file | contained in $VV^\dagger$ | not allowed in `param` |

> **Warning.** `Gamma` has the default value 0.1 also when it is a multiplier.
> If the expression `[dmft] gamma` or the weight in `theta.dat` is already the
> physical hybridization, set `Gamma=1`. A negative value of `Gamma` has the
> same effect: the magnitude is ignored and the multiplier is one. For a flat
> band a negative `Gamma` therefore gives $\Gamma=1$, not $\lvert\mathtt{Gamma}\rvert$.

For example, `band=dmft` with `gamma=0.2` and no `Gamma` in `param` is the
model with $\Gamma=0.02$; with `Gamma=1` it is the model with $\Gamma=0.2$,
identical to `band=flat` with `Gamma=0.2`.

The models with exchange coupling (`KONDO` and the variants `KONDO`) use the
density of the flat band $\rho=1/2D$ and do not depend on `Gamma`. The models
with several orbitals or channels state in the [catalogue](model-catalogue.md)
whether `Gamma` is the hybridization of each channel or their sum, and which
of them use `Gamma1`, `Gamma2`, … from `[extra]`.

### Bands and symmetries supported by nrginit++

`nrginit++` stops with an error naming the setting if a combination is not
supported. For direct generation of `data`:

| Symmetry type | `band` | `polarized=true` | `substeps=true` |
| --- | --- | --- | --- |
| `QS` | `flat`, `cosine`, `dmft`, `asymode`, `manual` | no | yes |
| `QSZ` | the same and `flat_with_bulk_field` | yes | yes |
| `U1`, `QSZ4` | `flat`, `cosine`, `dmft` | yes | yes |
| `SPSU2` | `flat`, `cosine`, `dmft`, `manual` with pairing tables | no | yes |
| `SPU1` | the same as `SPSU2` | yes | yes |
| `NONE`, `P`, `SPZ4` | `flat`, `cosine`, `dmft` | yes | yes |
| `PP` | the same, two channels, no impurity orbitals, `Ninit=0` | yes | no |
| `ISO`, `ISO2`, `ISOSZ`, `SU2`, DBL types, LR variants, `SL`, `SL3` | `flat` | no | no |
| `QST`, `QSTZ`, `QSZTZ`, `QJ` | `flat`, three equal channels, `Ninit=0` | no | no |

- `asymode` requires `discretization=Z` and `polarized=false`,
  `flat_with_bulk_field` requires `Z` and `polarized=true`, `dmft` requires `Y`
  or `C`, and `cosine` requires `Y` or `Z`.
- `Ninit` can be 0, 1 or 2; `substeps=true` requires `Ninit=0`.
- Isospin symmetries (`ISO`, `ISO2`, `ISOSZ`, `SU2`, `DBLSU2`, `DBLISOSZ`)
  require particle-hole symmetry: `delta=0` in the built-in models.
- A model can have up to four channels and up to three impurity orbitals. With
  the Wilson sites up to `Ninit` the seed can contain six orbitals with spin,
  or eight without.
- The symplectic types use [`instantiate`](#symplectic-kondo-and-impurity-models).
- All symmetry types are included in a default build. A build with
  `-DSYM_ALL=OFF` or `-DSYM_MORE=OFF` lacks some of them, see the column
  "Build" of the [table of capabilities](choosing-symmetry.md#capabilities).

For pairing gaps and complex phases, see
[superconducting baths](howto-superconducting.md) and
[complex seeds](native-models.md#complex-seeds). For localized spins and
local operators, see [models and local operators](native-models.md#models-and-local-operators).

### Number of channels

The number of channels supported by the solver depends on the symmetry type:

| Channels | Symmetry types |
| --- | --- |
| any | `NONE`, `P`, `U1`, `QSZ`, `SPU1`, `QSZ4`, `SPZ4`, `QS`, `SPSU2`, `ISO`, `ISOSZ`, `SU2`, `SL` (coefficient tables generated at run time; `nrginit` provides up to five channels; without `substeps`, each step adds 4^K states, for `SL` 2^K) |
| 1–2 | `ISO2`, `SPU1LR` |
| 1–6 | `SP2K`, `SP2KX4`, `SP2KY4`, `SP2KZ4`, `SP2KSU2`, `SP2KSZ`, `SP2KGSU2`, `SP2KGSZ` (native Kondo initializer) |
| 2 | `PP`, `DBLQSZ`, `DBLSU2`, `DBLISOSZ`, `ISOLR`, `ISO2LR`, `ISOSZLR`, `QSLR`, `QSZLR`, `SPSU2LR` |
| 3 | `QST`, `QSTZ`, `QSZTZ`, `QJ`, `SL3` |

Local models select the number of channels with `def1ch[n]` ... `def4ch[n]`,
where `n` is the number of impurity orbitals. Legacy `nrginit` also has `def5ch[n]`.

The bundled `QSTZ` and `QSZTZ` basis adapters support three spinful channels
with `Ninit=0`. Models must use the boundary labels `f[+1],f[0],f[-1]` and
declare `qstzImpurityCharges` for [QSTZ](nrginit-legacy.md#qstz-basis) or
`qsztzImpurityCharges` for [QSZTZ](nrginit-legacy.md#qsztz-basis).
Neither adapter supports auxiliary kets, spinless projection, or `READBASIS`.
Calculation-local basis modules still participate in normal module lookup.

The bundled [QJ basis adapter](nrginit-legacy.md#qj-basis) uses three spinful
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

## Symplectic Kondo And Impurity Models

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

The exchange constants `jz`, `jperp`, `exchange` and `jsp` and the hopping `V` are
the physical values. With `discretization=Y` the initializers multiply the
exchange constants by $A_\Lambda$ and the hoppings by $\sqrt{A_\Lambda}$; see
[couplings to the bath](sp2k-impurities.md#couplings-to-the-bath-and-the-discretization).

Use the last three rows with `SP2K` or a [single conserved pi rotation](howto-multichannel.md#rhombic-anisotropy-and-transverse-fields).
The basis of `spinmatrix` is in ascending $m$ along $z$ for `SP2K` and along the selected axis for a rotation symmetry.
`E`, `Bx`, `By`, `B`, `anisotropy`, `D4` and exchange always refer to the physical $x,y,z$ axes.

All native SP2K initializers use one particle–hole-symmetric scalar bath of
half-width $D$ (`bandrescale`), identical in every channel. Run with
`Ninit=0`, `tri=old`, `rescalexi=false`, and `adapt=false`.

| `[param] band` | Inputs and discretization |
| --- | --- |
| `flat` (default) | `Y` at `z=1` gives the analytic Yoshida chain; `Z` accepts $0<z\le1$. |
| `powerlaw` | Set the real `[param] exponent` $r>-1$. The DOS per spin and channel is $(1+r)\lvert\omega/D\rvert^r/(2D)$ inside the band. Both `Y` (shell first moment) and `Z` accept $0<z\le1$; for `Y` the factor $A_\Lambda$ [depends on the exponent](howto-multichannel.md#structured-baths). |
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
[storage family](operator-conventions.md#general-symplectic-tensors).

## Discretization And Wilson Chain

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `Lambda` | number | `2.0` | Logarithmic discretization parameter; must be finite and greater than `1`. |
| `z` | number | `1.0` | Twist of the logarithmic mesh. |
| `band` | string | `flat` | [Shape of the band](#values-of-band). |
| `bandrescale` | number | `1` | Half-bandwidth $D$. The band extends from $-D$ to $D$ and the energies of the chain and of the output are in the same units as `U`, `Gamma` and `T`. See [energy units](parameter-reference.md#energy-units). |
| `hardgap` | boolean | `false` | Enable the gap-edge mesh; a nonzero boundary is supported only for `band=asymode`, `adapt=false` in the scalar initializer. |
| `boundary` | number | `0` | Normalized gap edge `b`, finite and in `[0,1)` when `hardgap=true`; physical gap magnitude is `bandrescale*b`. Inactive when `hardgap=false`. |
| `discretization` | string | `Z` | [Discretization scheme](#choice-of-the-discretization) `Y`, `C`, or `Z`; only the first uppercase character is used. |
| `polarized` | boolean | `false` | Generate spin-dependent coefficients; supported by `QSZ`, `U1`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `PP`, and `NONE`. |
| `pol2x2` | boolean | `false` | Generate a full spin-space `2x2` Wilson chain for `U1` with `substeps=false`. Leave `polarized=false` for this initializer mode. |
| `rungs` | boolean | `false` | Include channel mixing for two-channel `QS` or `QSZ` with `substeps=false`. For polarized `QSZ`, coefficient sets 1 and 2 of `xiR` and `zetaR` are spin up and sets 3 and 4 are spin down. |
| `Ninit` | non-negative integer | `0` | Highest Wilson orbital included in the initial Hamiltonian. |
| `Nmax` | integer | required unless derived | Requested chain length, normally positive. Direct native generation accepts zero with `Ninit=0`. `Nmax` is mutually exclusive with an explicit `Tmin`. |
| `Tmin` | number | unset | Derive `Nmax` from the lowest retained energy scale; must be finite and positive. |
| `Tmin_ratio` | number | unset | If positive and `T` is also explicitly present, finite, and positive, set `Tmin=T*Tmin_ratio`; the product must also be finite. An explicit `Tmin` takes precedence. |
| `tri` | string | `old` | Tridiagonalization implementation. |
| `wilsonchain` | string | `legacy` | Coefficient-table interface. `matrix` is an experimental initializer output not consumed by a normal build. |
| `prec` | integer | `1000` for `tri=old`, otherwise `30` | Legacy `nrginit` only: number of decimal digits in the discretization and tridiagonalization. `nrginit++` accepts and ignores it. |
| `tridiag_method` | string | `lanczos` (`rkpw` for structured SP2K baths) | Scalar backend, `lanczos` or `rkpw`; used at runtime for `tri=cpp`, by `nrgchain`/`instantiate`, and for the initializer's `cpp`/`none` seed. |
| `preccpp` | non-negative integer | automatic, at least `4096` | C++ Lanczos precision in GMP **bits**; unused by `rkpw`. |
| `mMAX` | integer | derived | Largest index of the logarithmic intervals, giving `mMAX+1` intervals on each side of the Fermi level. The default is `max(80, 2*Nmax)` in the initializers and `2*Nmax` in `nrgchain`, `mixchain` and the symplectic modes of `instantiate`. The supported range is `1..998`, so set `mMAX` explicitly for `Nmax>=500`. |
| `dos` | path | `Delta.dat` | Tabulated [hybridization function](#tabulated-hybridization-functions) $\Gamma(\omega)$ for `band=asymode`, `adapt` and `nrgchain`. |
| `density_interpolation` | string | `linear` | Interpolation of the `dos` table: `linear` or `steffen` (monotone cubic). Use the same setting in `adapt` and in the initializer. |
| `adapt` | boolean | `false` | Use the mesh adapted to the density in `nrgchain`, `mixchain` and `instantiate`. The initializers require `false`. |
| `rescalexi` | boolean | `false` | `nrgchain` and `instantiate --wilson-only`: divide the hoppings by the scale of the shell. The solver requires unrescaled hoppings. |
| `xmax` | number | `30` | Solver-table extent setting; a nonzero hard gap requires actual FSOL coverage through `z+mMAX+1`, regardless of this value. |
| `solpath` | path | `..` | Directory containing the `FSOL*` files for `band=asymode`. |
| `floquet` | boolean | `false` | Generate input for Floquet quasi-energies; runtime use also requires `[extra] Omega` and `ops=m`. See [Floquet model construction](floquet-nrginit.md). |
| `data_has_rescaled_energies` | boolean | `true` | Compatibility switch for the seed-energy convention in `data`. |

`polarized=true` and `pol2x2=true` are mutually exclusive. If `Nmax` is derived
from `Tmin`, the run stops when the result exceeds 998.

For a flat band with half-width $D$ (`bandrescale`) and
nonnegative `Gamma`, the hopping from the impurity to the first normalized
Wilson site is $V_0=\sqrt{2D\Gamma A_\Lambda/\pi}$, with

$$
A_\Lambda=\begin{cases}
\dfrac{1}{2}\dfrac{1+\Lambda^{-1}}{1-\Lambda^{-1}}\ln\Lambda & \text{Yoshida discretization},\cr
1 & \text{discretizations C and Z}.
\end{cases}
$$

The factor $A_\Lambda$ (1.040 for $\Lambda=2$, 1.155 for $\Lambda=4$) corrects the
reduction of the hybridization by the Yoshida discretization. All initializers apply it
themselves: to $V_0^2$ and, in Kondo models, to the exchange constants, which
are of second order in the hopping. Always set the physical values of `Gamma` and of
the exchange in `param`. Multiply by $\sqrt{A_\Lambda}$ only if you write the
matrix element of the hopping in your own code.
[Native bath normalization](solver-workflow.md#discretization-from-gamma-in-memory)

### Values of `band`

| `band` | Band | Input | Available in |
| --- | --- | --- | --- |
| `flat` | constant density of states | | all |
| `flat_with_bulk_field` | flat bands for spin up and down shifted by `bulkh` | | `nrginit++`, `nrginit` |
| `cosine` | semicircular hybridization | | `nrginit++`, `nrginit` |
| `dmft` | hybridization given by an expression | `[dmft] gamma`; legacy also `[dmft] run=<path>` | `nrginit++`, `nrginit` |
| `asymode` | tabulated hybridization | `dos` file and the tables `FSOL.dat`, `FSOLNEG.dat` of [`adapt`](tools.md#adapt) in `solpath` | `nrginit++`, `nrginit`, symplectic `instantiate` |
| `manual` | imported Wilson chain | `xi.dat`, `zeta.dat`, `theta.dat` | `nrginit++`, `nrginit` |
| `powerlaw` | $\lvert\omega\rvert^r$ | `exponent` | symplectic [`instantiate`](#symplectic-kondo-and-impurity-models) |
| `manual_V` | imported chain with the hopping instead of the weight | tables | `nrginit` |
| `adapt` (default of the tools) or `flat` | tabulated or flat density | `dos`, `FSOL*` | `nrgchain`, `mixchain`, `instantiate --wilson-only` |
| `name.m` | custom band script | | `nrginit` |

The allowed combinations with the symmetry type and the discretization are in the
[table above](#bands-and-symmetries-supported-by-nrginit). The branch `nambu` of
`nrginit` is a placeholder without function.

### Imported coefficient tables

With `band=manual` and `tri=manual` (QS and QSZ) the initializer reads the
hoppings `xi.dat`, the on-site energies `zeta.dat` for the sites
$0,\dots,\mathtt{Nmax}$ and the weight `theta.dat`. For several coefficient
sets number the files from one (`xi1.dat`, `xi2.dat`, …), with all spin-up
channels before the spin-down channels.

**Units.** `xi`, `zeta` and the pairing tables are in the energy units of the
calculation, the same as `U` and `T`. `theta` is $\int\Gamma(\omega)\thinspace d\omega$ in the
same units, multiplied by `Gamma`. This is the form in which `nrgchain`,
`mixchain` and `chain_file` provide them. `bandrescale` is not applied to
them again. It must nevertheless be equal to the half-bandwidth used for the
chain, because the solver uses it for the energy scale of the shells.

SPU1 and SPSU2 also accept pairing: use `tri=manual_nambu_new` and add the tables
`scdelta` (on-site) and `sckappa` (between sites). With
`options=COMPLEX`, write a single real value or two columns
for the real and imaginary parts on each line. Onsite energies `zeta`
and the hybridization weight `theta` are real. The value
`tri=manual_nambu` selects an older format of legacy `nrginit` for SPU1, in which
`zetaR` holds the on-site pairing if `rungs=true`.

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

### Fields and gaps in the band

These parameters change the bath. Most of them act only for certain
symmetry types or settings and are **ignored without a message** otherwise.
All except `B` are in units of the half-bandwidth: the energy is the value
multiplied by `bandrescale`.

| Parameter | Effect | Conditions |
| --- | --- | --- |
| `bcsgap` | constant superconducting pairing $\Delta$ on every Wilson site, in all channels | pairing symmetries: `SPSU2`, `SPU1`, their LR variants, `SPZ4`, `NONE`, `P`, `PP` |
| `bcsgap1`, `bcsgap2`, … | the same for each channel; give one for every channel and omit `bcsgap` | the same |
| `globalB` | Zeeman splitting on Wilson site zero: $+$`globalB`$/2$ for spin up and $-$`globalB`$/2$ for spin down; opposite signs in `U1` | `polarized=true` with `QSZ`, `QSZ4` or `U1` |
| `globalh` | the same splitting on all Wilson sites | `polarized=true` with `SPU1`, `SPZ4`, `P`, `PP` or `NONE`; complete chains (`tri=old` or `rkpw`) |
| `bulkh` | shift of the whole band by $+$`bulkh`$/2$ for spin up and $-$`bulkh`$/2$ for spin down, $\lvert\mathtt{bulkh}\rvert<2$ | `band=flat_with_bulk_field` |
| `hardgap`, `boundary` | gap of a tabulated band between $-D\thinspace$`boundary` and $+D\thinspace$`boundary` | `band=asymode`, see [below](#tabulated-hybridization-functions) |
| `gap` | alternating on-site energy $\mp$`gap` along the chain | legacy `nrginit`; `nrginit++` requires zero |
| `[extra] B`, `Bx`, `By`, `Bz` | field on the impurity spin, in the energy units of the calculation | [variants](model-catalogue.md) with a field |

Conflicting or incomplete sets of `bcsgap` parameters are errors, also
together with the pairing tables of `tri=manual_nambu_new`. Without them the pairing is zero.
In a polarized calculation with two channels the gaps in `data` are ordered
gap 1, gap 2, gap 1, gap 2.

### Tridiagonalization

`tri` selects who computes the Wilson chain and when:

| `tri` | Chain |
| --- | --- |
| `old` | The initializer computes the complete chain with the Lanczos method in high precision. |
| `rkpw` | The initializer computes the complete chain with the Rutishauser–Kahan–Pal–Walker (RKPW) method, which is stable in double precision. |
| `cpp` | The initializer writes the coefficients through `Ninit` and the discretized band; `nrg` computes the chain with the method `tridiag_method` (`lanczos` or `rkpw`). |
| `none` | The initializer writes only the seed, using `tridiag_method` through `Ninit`. Supply the chain with [`chain_file`](matrix-wilson-chains.md) or another program. |
| `manual`, `manual_nambu_new` | The chain is [imported](#imported-coefficient-tables). |

For example, this selects RKPW for the seed and for the solver:

```ini
tri=cpp
tridiag_method=rkpw
```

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

For deferred `tri=cpp` reconstruction, `gap` must be
absent or a literal numeric zero. The same rule applies to `globalh` when
`polarized=true` and `symtype` is `SPU1`, `SPZ4`, `P`, `PP`, or `NONE`. Both the
initializer and runtime reject unsupported settings, including when running `nrg` with
a `data` file prepared for other settings. Write zero as a portable literal such as `0`, `-0.0`,
or `0e-20`; Mathematica expressions such as `!1-1` are not evaluated by this
handoff validation. Tiny nonzero values are rejected without first rounding
them to machine zero. For a nonzero all-site correction supported by the
selected initializer, use full reconstruction and regenerate `data`.

In Mathematica `nrginit`, RKPW for superconducting symmetries uses full `tri=rkpw`, `band=flat`,
and `SPSU2`, `SPU1`, `SPU1LR`, `SPZ4`, `P`, `PP`, or `NONE`, with an explicit finite
real constant `bcsgap` (zero allowed), or a complete set of finite real
`bcsgap1`, ..., `bcsgapK` for the K physical channels.
It reconstructs the normal scalar chain and adds the prescribed pairing tables.
Custom pairing hooks and deferred `cpp`/`none`
pairing handoff are unsupported. Matrix/Nambu/rung/`pol2x2` chains remain
unsupported by RKPW. See the [initializer restrictions](nrginit-legacy.md#constant-pairing-in-superconducting-symmetries).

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

### Tabulated hybridization functions

The `dos` file (default `Delta.dat`) holds the energy $\omega$ and the
**hybridization function** $\Gamma(\omega)=\pi\rho(\omega)V(\omega)^2$ of one
channel and spin, both in the energy units of the calculation. It is not the density of states
normalized to one: for a flat band with $D=1$ and $\Gamma=0.1$ the second
column is 0.1. The hopping to the impurity is $V_0=\sqrt{\theta/\pi}$ with
$\theta=\int_{-D}^{D}\Gamma(\omega)\thinspace d\omega$, and `Gamma` in `param` is not used.
In Kondo models only the shape of the function matters: the exchange constants
in `param` refer to the normalized Wilson orbital at site zero.

Both initializers require `discretization=Z`, `adapt=false` and
`polarized=false`. Prepare the tables `FSOL.dat` and `FSOLNEG.dat` of the
representative energies with `adapt P` and `adapt N` and set
`solpath=.` if they are in the calculation directory. For the second and
further channels append the number of the channel to the three
names (`Delta.dat2`, `FSOL.dat2`, `FSOLNEG.dat2`). See the
[example](nrginit-workflow.md#native-initialization) and [`adapt`](tools.md#adapt).

- Between zero and the innermost tabulated energy the function is constant,
  with separate values for positive and negative energies.
- For an ungapped band the coefficient of the representative energy is taken
  as constant beyond the argument `xmax-1` (default `xmax=30`).
- A representative energy of a band that is strongly asymmetric around the
  Fermi level can lie on the other side of zero. It keeps the weight of its
  own interval.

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
[bounded hard-gap workflow](nrginit-legacy.md#bounded-hard-gaps).

The C++ `nrgchain`/`instantiate` pipeline additionally supports analytic
`band=flat` hard-gap stars, also only with `adapt=false`. Generated flat-band
stars reject `adapt=true` even without a gap. For tabulated nonzero gaps,
`adapt` requires its integral method (`--integral` or `f_method=integral`)
on a fixed mesh; ODE and adaptive-mesh paths are rejected. Loading saved stars
instead checks the declared gap band without requiring FSOL tables or using
`adapt`. These tool allowances do not extend the initializer's supported bands.

For `band=dmft` with discretization `Y` or `C`, a logarithmic interval without
weight keeps zero amplitude and its midpoint as the energy.

### Choice of the discretization

Logarithmic discretization of the continuum
conduction band into a semi-infinite tight-binding (Wilson) chain, with
hopping matrix elements decaying geometrically along the chain, is the
foundation of the NRG method (Wilson 1975; Krishna-murthy, Wilkins & Wilson
1980a,b — see [References](parameter-reference.md#references)). `discretization` selects how the
continuous hybridization function is converted into a discrete mesh and then
into Wilson-chain coefficients:

- `Y` — the conventional logarithmic discretization with the twisted meshes of Yoshida, Whitaker & Oliveira
  (1990). It is used with the correction factor $A_\Lambda$.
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

## Advanced Initializer Hooks

These settings control initializer diagnostics and extension points. `nrginit++`
supports `hook_basis` and stops if one of the other hooks is set.

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `disccheck` | presence flag | absent | Legacy `nrginit` only: print checks of the Wilson coefficients when the key is present. |
| `Hcsimpl` | Mathematica file | empty | Legacy `nrginit` loads code while simplifying and checking the conduction Hamiltonian. |
| `hook_basis` | Wolfram Language file | empty | Load code during basis construction. For native direct seeds, see [native basis hooks](native-models.md#native-basis-hooks). |
| `hook_pre_lanczosinit` | Mathematica file | empty | Legacy `nrginit` loads code before Wilson-chain initialization. |
| `hook_post_lanczosinit` | Mathematica file | empty | Legacy `nrginit` loads code after Wilson-chain initialization. |
| `hook_bcs` | Mathematica file | empty | Legacy `nrginit` loads code while applying superconducting coefficient changes. |

Hook files execute in the initializer process and must be treated as trusted
code.

## Initializer Options

`options` is a whitespace-separated list. An option marked with a value is
written as `name=value`, for example `options=COMPLEX Nph=20`.

| Option | Effect | Available in |
| --- | --- | --- |
| `COMPLEX` | complex matrix elements in `data` | both |
| `Nph=N`, `Nph1=N`, `Nph2=N` | cutoff of the occupation of one or two oscillators | both, if the model uses it |
| `Ncut=N` | cutoff of the [Floquet](floquet-nrginit.md) index | both |
| `GENERATE_TEMPLATE` | write a [template](nrginit-workflow.md#reusable-templates) `data.in` for `instantiate` instead of `data` | both |
| `GENERATE_TEMPLATE_ALL` | legacy: also write the operators as templates; native: see the QS model with a localized spin below | both |
| `GENERATE_TEMPLATE_F` | also write the fermion matrices of the last site as templates | `nrginit` |
| `PARAMPRE` | insert the parameter values before the matrix representation is calculated | both; no effect on the result |
| `SCHUR` | accepted for compatibility | `nrginit++` |
| `NOSCHUR` | diagonalize with `Eigensystem` instead of the Schur decomposition. The eigenvectors of degenerate levels may then not be orthogonal | `nrginit` |
| `NOGSSHIFT` | do not subtract the ground-state energy of the seed | `nrginit` |
| `LRTRICK` | two channels: use basis states with definite mirror parity without labelling the sectors by parity; the model must set `lrchain` | `nrginit` |
| `LRSPIN` | construct the states with definite parity after adding the spin kets instead of before | `nrginit` |
| `EPSCLIP` | write numbers below the range of double precision as zero | `nrginit` |
| `CHOP` | write numbers with magnitude below $10^{-12}$ as zero | `nrginit` |
| `WRITE` | write the basis, Hamiltonian and operators to files | `nrginit` |
| `READBASIS`, `READHAM`, `READOPS` | read the basis, Hamiltonian and operators from files | `nrginit` |

`nrginit++` stops if it finds an option from the rows marked `nrginit`.

`READHAM`, `READOPS`, and `READBASIS` reuse files by name without checking
which model or basis produced them. For a changed model or sign convention,
follow the [clean regeneration procedure](nrginit-legacy.md#working-directory-and-results).

Both initializers require exactly one `Ncut=value` token with a non-negative
decimal integer for Floquet models.
The native Floquet `hook_basis` supports basis conversion and zero-cutoff
phonon factors before the final Floquet coordinate.
Other native direct seeds accept `basisSpectatorSpin[j]`,
`basisChargeLadder[cutoff]`, or `basisParityMatch[orbital]` in the hook.
These operations preserve the solver's sector labels. See the
[native basis hooks](native-models.md#native-basis-hooks) for their input and
operator conventions.
Native local phonon models accept `Nph=value` for one occupation cutoff
or `Nph1=value Nph2=value` for two independent cutoffs. The model reads
each value by name with `optionvalue`, such as `optionvalue["Nph1"]`.

A local `model` file can assign an operator expression or string to
`BASISRULE` for direct seed generation. The fermionic projector must
preserve the chosen symmetry. Operators named in `ops` can be defined
in `modeloperators.m` using the native operator declarations or
supported irreducible export tables. See
[models and local operators](native-models.md#models-and-local-operators)
and [native observables](native-observables.md#native-observables).

With an archived real single-channel SPSU2 template, set `band=flat` and `bcsgap` or `bcsgap1` so
`instantiate` resolves the current hybridization and pairing coefficients.
For native templates of a local model, options such as `Nph=value` follow
`GENERATE_TEMPLATE` and are fixed in the bundle. The numerical model
parameters are read when the bundle is instantiated.

With Mathematica, `GENERATE_TEMPLATE` writes `data.in` and the Hamiltonian
recipes referenced by its `DIAG` lines. Add `GENERATE_TEMPLATE_ALL` to
externalize operator matrices and `GENERATE_TEMPLATE_F` to externalize the
irreducible boundary-fermion matrices. `WRITE` adds standalone debugging dumps.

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

## The `[extra]` Block

`[extra]` contains model-specific values. Built-in models and custom `.m`
models can introduce arbitrary keys. The [model catalogue](model-catalogue.md)
lists those of the built-in models. Initializer model code can read entries with `param[name, "extra"]`.
The native initializer also binds numeric entries and adds them to `params`.
The runtime normally preserves these entries as strings. With `floquet=true`,
it requires `Omega` in `[extra]` and an operator named `m`
in generated input (`ops=m`). `Omega` must round to a finite positive C++
`double` and accepts decimal-literal syntax rather than `!expression`. The
complete input contract is described in [Floquet model construction](floquet-nrginit.md).

For reproducibility, document the model name and all `[extra]` keys alongside
published results. Do not assume that an unknown `[extra]` key is validated.
