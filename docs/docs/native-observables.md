# Observables In nrginit++

The operators listed in `ops` are written to `data`. The solver calculates
their expectation values (`custom`) and uses them in the correlators
requested with `specs`, `specd`, `spect` and the related parameters.

<a id="native-qs-observables"></a>

## Native observables

Select observables by name in the whitespace-separated `ops` list.
The same Wolfram Language definitions supply the operators for direct
initialization and template generation.
A name that is not defined for the chosen symmetry and model is an error, with
one exception: the components of a localized spin (`SZ`, `SZ2`, `S1Z`, …) are accepted with a
total-spin symmetry such as QS, but **not written** to `data`. Check that each
name has a column in the file `custom`.
For a name outside the standard list, place a declaration in
`modeloperators.m` in the calculation directory. For example, the
three-channel QSZ regression defines `SZdz` with
`mtSingletOp["SZdz", spinz[d[]]]`. Local definitions can use the native
operator primitives and orbital names. The `mtSingletOp`, `mtDoubletOp`,
and `mtTripletOp` declarations evaluate the operator expression when its
name is requested.
Custom `mtSingletOp` and `mtGlobalOp` declarations in the native initializer
must commute with the generators of each SU(2) factor. A spin projection,
for example, requires a spin-projection symmetry or a triplet declaration
in a spin SU(2) symmetry.

Legacy export lists can place `ireducTable[orbital]` or
`ireducTable[callback]` after a header `{"dname"}` in
`texportable`. A callback takes a creation or annihilation flag and a spin.
In a single-block isospin symmetry, supply an explicit sublattice index
as the second argument of `ireducTable` for a callback. In U1, the
second argument selects `UP` or `DO`. In SU2 and DBLSU2, supply the spin
followed by the sublattice index for a callback. With four fermion blocks, the
second argument is a block index from zero through three.
For a triplet, place `ireducsigmaTable[orbital]` after `{"tname"}`.
It also accepts a list of spherical tensor components in a symmetry
that supports that triplet.

The tables below list all names defined in `nrginit++/models/observables.m`.
$d$, $a$ and $b$ are the first, second and third impurity orbital, and
$f_0$, $f_1$, $f_2$ the orbitals at Wilson site zero of the first, second and
third channel. $n=\sum_\sigma n_\sigma$ is the occupation of an orbital and
$\mathbf S$ its spin. Names that contain an orbital exist only if the model
has that orbital. The column "Symmetries" uses three abbreviations:

- "with $S_z$": QSZ, SPU1, ISOSZ, their LR variants, QSZ4, SPZ4, QSZTZ, U1,
  NONE, P, PP, SU2 and the DBL types,
- "pairing": SPSU2, SPU1, their LR variants, SPZ4, NONE, P and PP,
- "blocks by spin": U1, NONE, P, SU2 and DBLSU2, whose fermion operators are
  stored separately for each spin.

A model that declares `impuritybasis` provides only the names without $d$, $a$
and $b$; requesting one of the others stops with an error message. Define the impurity observables of such a model in
`modeloperators.m`, for example
`mtSingletOp["n1", number[d[1]]]` and `mtDoubletOp["A1", d[1]]`.

### Occupations and charge

These singlets are available in all symmetries unless stated otherwise.

| Name | Operator | Symmetries |
| --- | --- | --- |
| `I` | identity | all |
| `n_d`, `n_a`, `n_b`, `n_f`, `n_f1`, `n_f2` | $n$ of the orbital | all |
| `q_d`, `q_a`, `q_f`, `q_f1`, `q_f2` | $n-1$ | all |
| `n_d^2`, `n_a^2`, `n_f^2`, `n_f1^2`, `n_f2^2` | $n^2$ | all |
| `q_d^2`, `q_a^2`, `q_f^2`, `q_f1^2`, `q_f2^2` | $(n-1)^2$ | all |
| `n_d_ud`, `P2` | $n_{d\uparrow}n_{d\downarrow}$, double occupancy | all |
| `P0` | projector on the empty orbital $d$ | all |
| `P1`, `flm` | projector on the singly occupied orbital $d$ (local moment fraction) | all |
| `Pu`, `Pd` | projectors on $d$ with one spin-up or one spin-down electron | with $S_z$ |
| `n_d_up`, `n_d_u`, `n_d_down`, `n_d_d` | $n_{d\uparrow}$ (two names), $n_{d\downarrow}$ (two names) | with $S_z$ |
| `n_d_up^2`, `n_d_down^2` | their squares | with $S_z$ |
| `ntot`, `ntot^2` | $N_{\rm imp}$, the electrons in all impurity orbitals, and its square | all |
| `ntotUP`, `ntotDO`, `ntotUP^2`, `ntotDO^2` | the same for one spin component | with $S_z$ |
| `n_dn_f`, `n_an_d` | $n_dn_{f0}$, $n_an_d$ | all |
| `q_dq_f`, `q_aq_d` | $(n_d-1)(n_{f0}-1)$, $(n_a-1)(n_d-1)$ | all |
| `q_f*q_f1`, `q_f^2*q_f1^2` | products of $q$ and of $q^2$ at site zero of two channels | all |
| `q_f012` | $n_{f0}+n_{f1}+n_{f2}-3$ | all, three channels |
| `neven` | occupation of the equal-weight combination of all impurity orbitals | all |
| `nodd` | occupation of $(d-a)/\sqrt2$ | all |

### Hopping, spin and pairing

| Name | Operator | Symmetries |
| --- | --- | --- |
| `hop0`, `hop1` | $\sum_\sigma(f^\dagger_{0\sigma}d_\sigma+{\rm h.c.})$ and the same for $f_1$ | all |
| `hop0-n_d` | the product of `hop0` and $n_d$, in this order | all |
| `hop_f_f1` | $\sum_\sigma(f^\dagger_{0\sigma}f_{1\sigma}+{\rm h.c.})$ | all |
| `SdSd`, `SdSf`, `SaSd` | $\mathbf S_d^2$, $\mathbf S_d\cdot\mathbf S_{f0}$, $\mathbf S_a\cdot\mathbf S_d$ | all |
| `s^2` | square of the total spin of the impurity orbitals | all |
| `SZd`, `SZa` | $S_z$ of $d$ and $a$ | with $S_z$ |
| `SZf`, `SZf0` | $S_z$ of $f_0$ (two names) | with $S_z$ |
| `SZ2d`, `SZ2f0` | $S_z^2$ of $d$ and $f_0$ | with $S_z$ |
| `SXd`, `SYd`, `SPd`, `SMd` | $S_x$, $S_y$, $S_+$, $S_-$ of $d$ | singlets: blocks by spin; triplets: QSZ4, SPZ4 (`SPd` and `SMd` also QSZ and SPU1) |
| `Ppar`, `Pperp` | projectors on singly occupied $d$ and $a$ with parallel and antiparallel spins | QSZ, ISOSZ, their LR variants, DBLQSZ, DBLISOSZ |
| `Sz`, `Sxy` | $S^z_dS^z_a$ and $S^x_dS^x_a+S^y_dS^y_a$ | as for `Ppar` |
| `sigma_d`, `sigma_a`, `sigma_f` | spin triplet of the orbital | QS, SPSU2, QSTZ; `sigma_d` also QSLR and SPSU2LR for one central orbital |
| `pair_d`, `pair_a`, `pair_f` | $I_+=c^\dagger_\uparrow c^\dagger_\downarrow$ | pairing |
| `Ix_d`, `Iy_d`, `Iz_d`, `Ix_f`, `Iy_f`, `Iz_f`, `Ix_f1`, `Iy_f1` | $I_x=(I_++I_-)/2$, $I_y=(I_+-I_-)/2i$, $I_z=(n-1)/2$; `Iy_*` need `options=COMPLEX` | pairing |
| `Ix_d^2`, `Iy_d^2`, `Iz_d^2`, `Ix_f^2`, `Iy_f^2`, `Iz_f^2` | their squares | pairing |
| `Ixy_d^2`, `pairing_f` | $I_x^2+I_y^2$ of $d$ and of $f_0$ | pairing |
| `jc2` | Josephson current in units of $e/\hbar$ | `model=ONE`, `variant=SDS` |
| `Himp`, `Hhyb`, `Hpot` | impurity part, hybridization and potential scattering of the Hamiltonian | direct generation |

### Fermion operators

| Name | Operator (creation components) | Symmetries |
| --- | --- | --- |
| `A_d`, `A_a` | $d^\dagger_\sigma$, $a^\dagger_\sigma$ | one fermion block per channel |
| `A_f`, `A_f1`, `A_f2` | $f^\dagger_{0\sigma}$, $f^\dagger_{1\sigma}$, $f^\dagger_{2\sigma}$ | one fermion block per channel |
| `A_f_i1` | the orbital of the first channel at Wilson site one | the same, `Ninit>=1` |
| `A_lr` | $(d^\dagger_\sigma+a^\dagger_\sigma)/\sqrt2$ | LR variants with two impurity orbitals |
| `B_d` | $d^\dagger_\sigma(n_{d\bar\sigma}-1/2)$ | one fermion block per channel |
| `self_d` | the composite operator `selfopd` defined by the model | the same |
| `O_f` | $[\mathbf S\cdot\mathbf s,f_{0\sigma}^\dagger]$ for a localized spin $\mathbf S$ | QSZ, ISOSZ |
| `O_d` | $[\mathbf S\cdot\mathbf S_d,d^\dagger_\sigma]$ for a localized spin and an orbital $d$ | QS |
| `O_fxx` | $[\mathbf S_d\cdot\mathbf s,f_{0\sigma}^\dagger]$ with its isospin partners | ISO, `model=SIAM`, `variant=KONDO` |
| `A_d_u`, `A_d_d`, `A_f_u`, `A_f_d`, `A_f1_u`, `A_f1_d` | one spin component of $d^\dagger$, $f_0^\dagger$, $f_1^\dagger$ | blocks by spin (use them in place of `A_d` and `A_f`); SPU1 has `A_d_u`, `A_d_d`, `A_f_u`, `A_f_d` equal to `A_d` and `A_f` |
| `A_d_0`, `A_d_1`, `A_d_2`, `A_d_3` | $d^\dagger_\downarrow$, $d^\dagger_\uparrow$, $d_\downarrow$, $d_\uparrow$ | NONE, P |
| `sA_d_u`, `sA_d_d`, `sAc_d_u`, `sAc_d_d` | $d_\uparrow$, $d_\downarrow$, $d^\dagger_\uparrow$, $d^\dagger_\downarrow$ stored as singlets | NONE |
| `O_f_u`, `O_f_d` | spin components of `O_f` | SU2 |
| `Ac_d`, `Ac_f`, `Ac_f1` | $(-c_\downarrow,c_\uparrow)$, for anomalous spectra | pairing, one fermion block per channel |
| `AC_d` | $(d_\downarrow,d_\uparrow)$ | SPU1 |
| `U_d`, `CU_d`, `D_d`, `CD_d` | only $d^\dagger_\uparrow$ (two names), only $d^\dagger_\downarrow$ (two names) | SPU1 |
| `AU_d`, `AD_d` | only $d_\uparrow$, only $d_\downarrow$ | SPU1 |
| `nAc_d` | $(n_{d\uparrow}d_\downarrow,\thinspace n_{d\downarrow}d_\uparrow)$ | SPU1 |
| `A_even`, `A_odd` | $(d^\dagger\pm a^\dagger)/\sqrt2$ | SPU1 |
| `self_d_u`, `self_d_d`, `selfc_d`, `self_a`, `self_a_u`, `self_a_d`, `selfc_a` | composite operators `selfopd`, `selfopcd`, `selfopa` and `selfopca` defined by the model | SPU1 |

### Localized spins, oscillators and global operators

| Name | Operator | Symmetries |
| --- | --- | --- |
| `S` | spin triplet of a localized spin | QS, SPSU2, their LR variants, QST |
| `SZ`, `SZ2` | $S_z$, $S_z^2$ of a localized spin | QSZ, SPU1, ISOSZ, their LR variants except SPU1LR, QSZ4, SPZ4, DBL types, SU2, U1, NONE, P, PP |
| `SX2`, `SY2` | $S_x^2$, $S_y^2$ | as for `SZ`. Where $S_z$ is conserved only expectation values are complete |
| `SX`, `SY` | $S_x$, $S_y$ | singlets: DBLSU2, SU2, U1, NONE, P, PP; triplets: QSZ4, SPZ4. They vanish within the $S_z$ blocks of the other types |
| `SP`, `SM` | $S_+$, $S_-$ | QSZ4, SPZ4 |
| `S1X`, `S1Y`, `S1Z`, `S1X2`, `S1Y2`, `S1Z2` | components of the localized spin and their squares | `model=ONEKONDO2CH` |
| `S1Z`, `S1Z2`, `S2Z`, `S2Z2`, `S1S2` | the same for two localized spins, and $\mathbf S_1\cdot\mathbf S_2$ | models with two localized spins |
| `S1X`, `S1P`, `S1M`, `S2X` | transverse components of the two spins | U1 |
| `O_fS1_u`, `O_fS1_d` | spin components of $[\mathbf S_1\cdot\mathbf s,f_{0\sigma}^\dagger]$ | SU2, two localized spins |
| `acr`, `aan` | $b^\dagger$, $b$ of the oscillator | models with one oscillator |
| `nph`, `nph^2` | $b^\dagger b$ and its square | the same |
| `ph0`, …, `ph9` | projectors on the states with zero to nine quanta; zero above the cutoff | the same |
| `displ`, `displ^2` | $x=b^\dagger+b$ and its square | the same |
| `displq`, `displhop0` | $x(n_d-1)$, $x$ times `hop0` | the same |
| `M_d`, `N_d` | $x\thinspace d^\dagger_\sigma$, $x f_{0\sigma}^\dagger$ | the same, one fermion block per channel |
| `SZtot` | total $S_z$ | QSZ, QSZ4, U1, SU2, DBLSU2, DBLISOSZ, DBLQSZ |
| `Qtot`, `Q1`, `Q2` | total charge relative to half filling, electrons in the first and in the second channel | QS, SPU1, SPSU2 |
| `Iztot`, `Ixtot`, `Iptot`, `Imtot` | components of the total isospin; $I_z=Q/2$ | SPU1, SPSU2 |
| `Qtot`, `N1`, `N2`, `N3`, `Qdiff` | sums of $n-1$: total, by channel, and $N_2-N_1$ (`SL` only) | SL, SL3 |
| `orbsigma_F` | total orbital momentum triplet | QST |

For direct seeds, a local model can assign `Himp`, `Hhyb`, and `Hpot` to
specify the exported Hamiltonian parts. The initializer substitutes
`[extra]` parameters into each part. `name := expression` evaluates the
expression each time the model or an observable reads the name.
`ValueQ[symbol]` tests whether a symbol has an immediate or delayed value.
Define the pure function `selfopd` to export the composite doublet
`self_d` from a local model. Its arguments are the creation or
annihilation flag and spin component. `Chop[operator]` removes small real
and imaginary components of approximate coefficients, with a default
tolerance of `1e-10`. For local tensors the cutoff applies after
multiplying the fermion coefficient and local matrix elements.
Local models can form commutators with `komutator[a, b]` and
anticommutators with `antikomutator[a, b]`. In `modeloperators.m`,
`mtDoubletOp[name, orbital, index]` or `mtDoubletOp[name, callback, index]`
accepts an integer sublattice index for the isospin components.
Local models can also use `number[d]` and `number[a]` for total impurity
occupations. For two dots in SPU1, `selfopd`, `selfopcd`, `selfopa`, and
`selfopca` supply the normal and anomalous self-energy doublets.

`A_d` and `A_f` are fermion creation operators for the impurity and
Wilson site zero. In the isospin symmetries these tensors include the
staggered annihilation components. `B_d` is the composite impurity
fermion for the particle-hole-symmetric self-energy. Its creation
component for spin $\sigma$ is $d^\dagger_\sigma(n_{\bar\sigma}-1/2)$.
`O_fxx` is the ISO doublet of commutators of the unit Kondo exchange
with the Wilson site-zero fermion components.
The `sigma_d`, `sigma_a`, and `sigma_f` blocks contain the reduced spin
operators on those orbitals. `pair_d` and `pair_a` create a local pair on
the respective impurity. Models with `a[]` additionally provide
`n_a`, `n_a^2`, and the spin correlation `SaSd` as singlets. The
totals `ntot`, `ntot^2`, and `s^2` include all impurity orbitals.
The interdot charge correlation `q_aq_d` measures $(n_a-1)(n_d-1)$.
`neven` measures the occupation of the normalized, equal-weight combination
of all impurity orbitals. With at least two impurity orbitals, `nodd` measures
the occupation of $(d-a)/\sqrt{2}$.

In a model with one ordinary oscillator, `acr` and `aan` raise and lower
its occupation. The `ph0` through `ph9` projectors use the oscillator cutoff
resolved from the model. Projectors for occupations above that cutoff are
zero. `displq` and `displhop0` multiply $b^\dagger+b$ by the impurity charge
$n_d-1$ and the impurity–site-zero hopping, respectively. `M_d` and `N_d`
dress the impurity and site-zero fermion doublets with the same displacement.

A local QS or ISO2 model can declare a doublet in `modeloperators.m`
using `mtDoubletOp[name, callback, nn]`. The callback receives the
SNEG creation or annihilation flag and the spin component. The
integer `nn` sets the alternating isospin phase in ISO2.

For a two-channel LR calculation, use `A_d` on a central impurity
or `A_lr` for the even combination $(d^\dagger+a^\dagger)/\sqrt{2}$
of two reflected impurity orbitals. In the isospin variants the
annihilation components carry the orbital phases from `nnop`.
Local singlets use the part of the operator within each parity sector.

Models with at least two channels add `A_f1`, `n_f1`, `n_f1^2`, `q_f1`, and
`q_f1^2` for site zero of the second channel. The interchannel
observables are `hop_f_f1`, `q_f*q_f1`, and `q_f^2*q_f1^2`.
Three-channel models add `n_f2`, `n_f2^2`, `q_f2`, and
`q_f2^2` on the third channel, plus `q_f012` for the total occupation
of the three site-zero orbitals minus three. Symmetries with one
fermion block per channel also provide the third-channel doublet
`A_f2`. `n_b` is available on a third impurity orbital.
`A_f_i1` denotes the doublet on site one of channel zero when that
site is retained in the seed.

In QS, SPU1, and SPSU2, `Qtot` sums the charge relative to half filling
over the retained Wilson and impurity orbitals. `Q1` and `Q2` count the
electrons in the retained Wilson sites of channels 0 and 1. With
`substeps=true` only the charge of the active channel changes. If a
custom `mtGlobalOp` defines `Qdiff`, use `Q2 - Q1` in the seed to match
the contributions from subsequent sites.
SPU1 and SPSU2 also expose `Iztot`, `Ixtot`, `Iptot`, and `Imtot`.
`Iztot` equals `Qtot/2`. The transverse components use the alternating
sign from `nnop` on each retained orbital, with the same sign for all
channels at a given Wilson site. Local isospin operators such
as `isospinx[site, nn]` accept the same explicit site index.

For `SL` and `SL3`, `Qtot` sums $n-1$ over the retained Wilson and
impurity orbitals. `N1`, `N2`, and `N3` sum $n-1$ over the retained Wilson
sites of channels 0, 1, and 2, respectively. `Qdiff` uses `N2 - N1`.
The solver adds the contributions of each subsequent Wilson site to
these seed values.

QSZ, SPU1, ISOSZ, their LR variants, U1, NONE, P, PP, QSZ4, SPZ4, SU2, and the DBL types add
`SZd`, `SZ2d`, `SZf0`, `SZ2f0`, and the single-occupancy projectors
`Pu` and `Pd` on their available orbitals. `SZf` is an alias for `SZf0`, the spin projection
at site zero of the first Wilson channel. The spin occupations are `n_d_up` and
`n_d_down`, with aliases `n_d_u` and `n_d_d`. The corresponding squares
are `n_d_up^2` and `n_d_down^2`. For totals over the impurity orbitals,
use `ntotUP`, `ntotDO`, `ntotUP^2`, and `ntotDO^2`.
In QSZ, SPU1, ISOSZ, their LR variants, QSZ4, SPZ4, DBLQSZ, and DBLISOSZ, select spin-up and spin-down
spectra by appending `-u` or `-d` to the operator pair in `specd`.
For U1, NONE, P, SU2, and DBLSU2 use the spin-specific operator names. The
transverse operators `SXd`, `SPd`, and `SMd` use `s` blocks for
U1, NONE, P, SU2, and DBLSU2 and `t` blocks for QSZ4 and SPZ4.
In QSZ and SPU1, `SPd` and `SMd` are separate `t` blocks for raising
and lowering the impurity spin.
`SZtot` starts with the spin projection summed over the retained
Wilson and impurity orbitals. The solver adds each new Wilson site.

## Bare impurity operators

Set `impurity_entanglement=true` in `[param]` and regenerate `data` directly
with `nrginit++`. Use `QS`, `QSZ`, `SPSU2`, or `SPU1` and a single spinful
impurity orbital (e.g. `model=SIAM`) or a single localized spin
(e.g. `model=KONDO` with `[extra] spin=1/2`). The singly occupied orbital
of `model=SIAM` with `variant=KONDO` counts as a spin $1/2$. Additional
local spins, orbitals, oscillators and general basis projections are
unsupported. Use direct generation rather than `GENERATE_TEMPLATE`.

The initializer adds these local operators to the seed:

- **Anderson orbital:** `P0` and `P2`, plus `P1` for `QS` and `SPSU2`
  or `Pu` and `Pd` for `QSZ` and `SPU1`. Both superconducting symmetries
  also use the pair creation operator `pair_d`.
- **Kondo spin:** for `QSZ` and `SPU1`, one projector per spin projection.
  For spin $1/2$ these are `Pu` and `Pd`; otherwise `Pm0`, `Pm1`, … run
  from $m=S$ to $m=-S$. For `QS` and `SPSU2`, spin rotation symmetry fixes
  the reduced density matrix without extra operators.

Only operators explicitly requested in `ops` appear as observables in
`custom`. The solver reuses them for the
[bare impurity entropy](output-formats.md#bare-impurity-entropy).
