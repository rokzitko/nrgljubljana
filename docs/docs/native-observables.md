# Observables In nrginit++

List the operators by name in `ops`, separated by spaces. `nrginit++` writes
them to `data`. The solver calculates the expectation values of the singlets and global
operators (file `custom`, with the columns in alphabetical order, not in that of `ops`)
and uses the operators in the correlators requested with
[`specd`, `specs`, `spect` and the other lists](parameter-reference.md#operators-and-algorithms).

<a id="native-qs-observables"></a>

## Native observables

A name that is not defined for the chosen symmetry type and model stops the program
with `unsupported observable`. There is one exception: `SZ` and `SZ2` of a localized
spin are accepted, but **not written** to `data`, with `QS`, `SPSU2`, their LR
variants, `QST` and `SPU1LR`. With `SPU1LR` this also applies to `S1X`, `S1Z`,
`S1X2`, `S1Y2` and `S1Z2` of `model=ONEKONDO2CH`. Check that each singlet has a column in `custom`.
[Declare](#declaring-operators) an operator that is not in the tables in the file
`modeloperators.m` in the calculation directory, for example
`mtSingletOp["SZdz", spinz[d[]]]`.

The tables below list all names defined in `nrginit++/models/observables.m`.
$d$, $a$ and $b$ are the first, second and third impurity orbital, and
$f_0$, $f_1$, $f_2$ the orbitals at Wilson site zero of the first, second and
third channel. $n=\sum_\sigma n_\sigma$ is the occupation of an orbital and
$\mathbf S$ its spin. Names that contain an orbital exist only if the model
has that orbital. In `QST`, `QSTZ`, `QSZTZ` and `QJ` the names `f` and `f1` denote the
orbitals `f[0]` and `f[1]` with the projections 0 and +1, and there are no names with
`f2`. The column "Symmetries" uses three abbreviations:

- "with $S_z$": QSZ, SPU1, ISOSZ, their LR variants, QSZ4, SPZ4, QSZTZ, U1,
  NONE, P, PP, SU2 and the DBL types,
- "pairing": SPSU2, SPU1, their LR variants, SPZ4, NONE, P and PP,
- "blocks by spin": U1, NONE, P, SU2 and DBLSU2, whose fermion operators are
  stored separately for each spin.

A model that declares `impuritybasis` provides only the names without $d$, $a$
and $b$; requesting one of the others is an error. Define the impurity observables of such a model in
`modeloperators.m`, for example
`mtSingletOp["n1", number[d[1]]]` and `mtDoubletOp["A1", d[1]]`.

### Occupations and charge

> **Isospin symmetries** (`ISO`, `ISO2`, `ISOSZ`, their LR variants, `SU2`, `DBLSU2`, `DBLISOSZ`). Most of the operators in this table are not scalars under isospin rotations, and the initializers refuse them
> with the message `Operator n_d does not conserve the SU(2) quantum numbers`. This concerns `n_*`, `q_*`, `n_*^2`, `P0`, `P2`, `n_d_ud`, `n_d_up`, `n_d_down`, `ntot*`, `n_dn_f`, `n_an_d`, `q_dq_f`, `q_aq_d`,
> `q_f*q_f1`, `neven`, `nodd`, and in the next table `hop0-n_d` and `hop_f_f1`. Available are `I`, `P1`, `flm`, `Pu`, `Pd`, `q_d^2` and the other squares of
> $q$, the spin operators, `hop0`, `hop1`, `Himp` and `Hhyb`.
>
> The isospin symmetry itself determines the others: $\langle n\rangle=1$ for each orbital, $\langle P_0\rangle=\langle P_2\rangle=\langle q_d^2\rangle/2$, $\langle n_d^2\rangle=1+\langle q_d^2\rangle$. For
> $\langle q_dq_f\rangle$ define `mtSingletOp["IdIf", 4/3 isoiso[d[], f[0]]];`. Calculate charge susceptibilities with `QS` or `QSZ`.
>
> In `QST` and `QJ` the same applies to the operators of a single bath orbital (`n_f`, `q_f`, `n_f^2`, `q_f^2`), which are not scalars under orbital rotations. Define the average over the orbitals, e.g.
> `mtSingletOp["n3", (number[f[1]]+number[f[0]]+number[f[-1]])/3];`.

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
| `neven` | occupation of the normalized equal-weight combination of all impurity orbitals | all |
| `nodd` | occupation of $(d-a)/\sqrt2$ | all, at least two impurity orbitals |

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
| `SXd`, `SYd`, `SPd`, `SMd` | $S_x$, $S_y$, $S_+$, $S_-$ of $d$; `SYd` needs `options=COMPLEX` | singlets: blocks by spin; triplets: QSZ4, SPZ4 (`SPd` and `SMd` also QSZ and SPU1) |
| `Ppar`, `Pperp` | projectors on singly occupied $d$ and $a$ with parallel and antiparallel spins | QSZ, ISOSZ, their LR variants, DBLQSZ, DBLISOSZ |
| `Sz`, `Sxy` | $S^z_dS^z_a$ and $S^x_dS^x_a+S^y_dS^y_a$ | as for `Ppar` |
| `sigma_d`, `sigma_a`, `sigma_f` | spin triplet of the orbital (reduced matrix elements) | QS, SPSU2, QSTZ; `sigma_d` also QSLR and SPSU2LR for one central orbital |
| `pair_d`, `pair_a`, `pair_f` | $I_+=c^\dagger_\uparrow c^\dagger_\downarrow$, creates a pair | pairing |
| `Ix_d`, `Iy_d`, `Iz_d`, `Ix_f`, `Iy_f`, `Iz_f`, `Ix_f1`, `Iy_f1` | $I_x=(I_++I_-)/2$, $I_y=(I_+-I_-)/2i$, $I_z=(n-1)/2$; `Iy_*` need `options=COMPLEX` | pairing |
| `Ix_d^2`, `Iy_d^2`, `Iz_d^2`, `Ix_f^2`, `Iy_f^2`, `Iz_f^2` | their squares | pairing |
| `Ixy_d^2`, `pairing_f` | $I_x^2+I_y^2$ of $d$ and of $f_0$ | pairing |
| `jc2` | Josephson current in units of $e/\hbar$ | `model=ONE`, `variant=SDS` |
| `Himp`, `Hhyb`, `Hpot` | the [parts of the Hamiltonian](#impurity-and-hybridization-energy) without and with coupling to the bath, and the potential scattering | direct generation |

### Impurity and hybridization energy

In the built-in models `Himp` is the Hamiltonian of the isolated impurity and `Hhyb` its coupling to the bath, so that $H=H_{\rm band}+H_{\rm imp}+H_{\rm hyb}$:

- For impurity orbitals `Himp` contains the levels, the interactions, the fields, and the hopping between the orbitals. `Hhyb` is the hybridization.
- For localized spins (`KONDO`, `TWOKONDO`, `ONEKONDO2CH`, …) `Himp` contains the Zeeman terms, the anisotropy, and the exchange between the spins. `Hhyb` is the Kondo exchange with $f_0$, including the factor
  $A_\Lambda$ of the [Yoshida correction](initializer-parameters.md#correction-factor-of-the-yoshida-discretization).

In a local model assign the variables `Himp` and `Hhyb`; the values of the `[extra]` parameters are inserted. Without these assignments `nrginit++` uses `Himp = H1` and `Hhyb = Hc`. If other terms stand directly in `H`, `Himp` is then incomplete, or it is the
default term $\delta n_d+U(n_d-1)^2/2$, which the Hamiltonian need not contain. `Hpot` is zero unless it is assigned. `nrginit` [divides $H-H_{\rm band}$ itself](nrginit-differences.md#differences-in-local-model-files).

### Fermion operators

| Name | Operator (creation components) | Symmetries |
| --- | --- | --- |
| `A_d` | $d^\dagger_\sigma$ | one fermion block per channel; LR variants with one impurity orbital |
| `A_a` | $a^\dagger_\sigma$ | one fermion block per channel, except the LR variants |
| `A_f`, `A_f1`, `A_f2` | $f^\dagger_{0\sigma}$, $f^\dagger_{1\sigma}$, $f^\dagger_{2\sigma}$ | as for `A_a` |
| `A_f_i1` | the orbital of the first channel at Wilson site one | as for `A_a`, `Ninit>=1` |
| `A_lr` | $(d^\dagger_\sigma+a^\dagger_\sigma)/\sqrt2$ | LR variants with two impurity orbitals |
| `B_d` | $d^\dagger_\sigma(n_{d\bar\sigma}-1/2)$, for the self-energy at particle-hole symmetry | as for `A_d` |
| `self_d` | the composite operator `selfopd` defined by the model | as for `A_d` |
| `O_f` | $[\mathbf S\cdot\mathbf s,f_{0\sigma}^\dagger]$ for a localized spin $\mathbf S$ | QSZ, ISOSZ |
| `O_d` | $[\mathbf S\cdot\mathbf S_d,d^\dagger_\sigma]$ for a localized spin and an orbital $d$ | QS |
| `O_fxx` | $[\mathbf S_d\cdot\mathbf s,f_{0\sigma}^\dagger]$ (exchange with $J=1$) with its isospin partners | ISO, `model=SIAM`, `variant=KONDO` |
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
| `self_d_u`, `self_d_d`, `selfc_d`, `self_a`, `self_a_u`, `self_a_d`, `selfc_a` | composite operators for the normal (`selfopd`, `selfopa`) and anomalous (`selfopcd`, `selfopca`) self-energy, defined by the model | SPU1 |

- In the isospin types these doublets also have the annihilation components, with the sign $(-1)^n$, where $n$ is the
  value of `nnop` for the orbital.
- `selfopd` is a pure function of the creation or annihilation flag and the spin, like the operator `F_d` [below](#declaring-operators).
- In the types that conserve $S_z$ and have one fermion block per channel, e.g. `QSZ`, `SPU1` and `ISOSZ`, request the spectra of the two spins
  with the [suffixes `-u` and `-d`](parameter-reference.md#operators-and-algorithms), e.g. `specd=A_d-A_d-u A_d-A_d-d`.

### Localized spins, oscillators and global operators

| Name | Operator | Symmetries |
| --- | --- | --- |
| `S` | spin triplet of a localized spin | QS, SPSU2, their LR variants, QST |
| `SZ`, `SZ2` | $S_z$, $S_z^2$ of a localized spin | QSZ, SPU1, ISOSZ, their LR variants except SPU1LR, QSZ4, SPZ4, DBL types, SU2, U1, NONE, P, PP |
| `SX2`, `SY2` | $S_x^2$, $S_y^2$ | as for `SZ`. Where $S_z$ is conserved, only the expectation values are complete, not the correlators |
| `SX`, `SY` | $S_x$, $S_y$; `SY` needs `options=COMPLEX` | singlets: DBLSU2, SU2, U1, NONE, P, PP; triplets: QSZ4, SPZ4. In the other types with `SZ` they are accepted, but all their blocks are zero, and `nrg` [prints a warning](troubleshooting.md#warnings-of-nrg) if a spectrum contains them |
| `SP`, `SM` | $S_+$, $S_-$ | QSZ4, SPZ4 |
| `S1X`, `S1Y`, `S1Z`, `S1X2`, `S1Y2`, `S1Z2` | components of the localized spin and their squares | `model=ONEKONDO2CH`, as for `SZ` |
| `S1Z`, `S1Z2`, `S2Z`, `S2Z2`, `S1S2` | the same for two localized spins, and $\mathbf S_1\cdot\mathbf S_2$ | models with two localized spins |
| `S1X`, `S1P`, `S1M`, `S2X` | transverse components of the two spins | U1 |
| `O_fS1_u`, `O_fS1_d` | spin components of $[\mathbf S_1\cdot\mathbf s,f_{0\sigma}^\dagger]$ | SU2, two localized spins |
| `acr`, `aan` | $b^\dagger$, $b$ of the oscillator | models with one oscillator |
| `nph`, `nph^2` | $b^\dagger b$ and its square | the same |
| `ph0`, …, `ph9` | projectors on the states with zero to nine quanta; zero above the cutoff | the same |
| `displ`, `displ^2` | $x=b^\dagger+b$ and its square | the same |
| `displq`, `displhop0` | $x(n_d-1)$, $x$ times `hop0` | the same |
| `M_d`, `N_d` | $x\thinspace d^\dagger_\sigma$, $x f_{0\sigma}^\dagger$ | the same, one fermion block per channel |
| `SZtot` | total $S_z$, including the localized spins | QSZ, QSZ4, U1, SU2, DBLSU2, DBLISOSZ, DBLQSZ |
| `Qtot`, `Q1`, `Q2` | total charge relative to half filling, number of electrons on the Wilson sites of the first and of the second channel | QS, SPU1, SPSU2 |
| `Iztot`, `Ixtot`, `Iptot`, `Imtot` | components of the total isospin; $I_z=Q/2$. The transverse components of each orbital have the sign $(-1)^n$ with $n$ from `nnop`, the same for all channels at a given Wilson site | SPU1, SPSU2 |
| `Qtot`, `N1`, `N2`, `N3`, `Qdiff` | sums of $n-1$: total, over the Wilson sites of each channel, and $N_2-N_1$ (`SL` only) | SL, SL3 |
| `orbsigma_F` | total orbital momentum triplet | QST |

### Declaring operators

Rules for `modeloperators.m`:

- **Names.** A definition with the name of a built-in operator, e.g. `n_d`, replaces this operator. The program reports it: `The definition of n_d in modeloperators.m replaces the built-in operator n_d.` Two definitions of
  the same name in the file are an error. Only the operators requested in `ops` are evaluated, so errors in the others can remain unnoticed.
- **Parameters.** Those in `[extra]` are symbols here. Write `extraeps`, or replace them with `expr /. params`; otherwise `Unresolved symbol eps` is reported. The variables and functions of the model
  file are available. The operator for the self-energy is, for example, `mtDoubletOp["F_d", komutator[H1 /. params, d[#1,#2]]&];`.
- **Singlets**, also those declared with `mtGlobalOp`, must commute with the generators of each SU(2) symmetry of `symtype`. Otherwise `nrginit++` stops with `Operator X does not conserve the SU(2) quantum numbers`. With spin SU(2) a spin
  projection must therefore be a component of a triplet, or `symtype` a type that conserves only $S_z$.
- **Conserved quantities.** `data` holds only the part of a singlet that conserves the charge, $S_z$ and parity. The expectation value needs no other part. A susceptibility with `specs` or `specchit` lacks
  the contribution of the rest, and `nrginit++` prints `WARNING: Operator X has a part that connects states with different quantum numbers`, or `only connects`, if nothing remains. For example, `spinx[d[]]` in `QSZ` and `bcs[d[]]` in `QS` are zero.
  Use a symmetry type that does not conserve this quantity.
- **Hermiticity** is not checked. `custom` contains the real part of the expectation value.
- **Doublets and triplets** are not checked at all. The function that defines a doublet (the callback in the table below) must transform as a spin 1/2. The projection of $d^\dagger_\sigma$ on an occupied orbital $\bar\sigma$ is
  `(nc[number[d[],1-#2], d[#1,#2]])&`.
- **Small coefficients.** `Chop[operator]` removes real and imaginary parts below `1e-10`, or below the limit given as a second argument. For an operator that contains a localized spin or an oscillator the limit applies to the
  product of the coefficient and the matrix elements.

Components of the declarations:

| Declaration | Argument |
| --- | --- |
| `mtTripletOp[name, orbital]` | The spin of the orbital. |
| `mtTripletOp[name, list]` | The components $m=+1,0,-1$, e.g. `{-spinplus[o]/Sqrt[2], spinz[o], spinminus[o]/Sqrt[2]}`. Signs and factors are not checked. |
| `mtTripletOp[name, operator]` in `QSZ4` and `SPZ4` | One operator that changes $S_z$ by one, e.g. `spinplus[d[]]`. |
| `mtDoubletOp[name, orbital]` or a callback of (`CR` or `AN`, spin) | The creation operators $o^\dagger_\sigma$. In isospin types the annihilation operators give the two additional components, with the phase `nnop` of the orbital. |
| `mtDoubletOp[name, orbital, n]`, `mtDoubletOp[name, callback, n]` | The same with the integer $n$ of the isospin phase $(-1)^n$. A callback requires it in isospin types. |
| `mtDoubletOp[name, list]` | The creation components `{UP, DO}`; four components in isospin types, one in `SL` and `SL3`, six in `QSTZ` and `QSZTZ`. |
| `mtDoubletOp["x_u", d[CR,UP]]` | A single component in `U1`, `NONE` and `P`. |
| `mtDoubletOp["x_u", {d[CR,UP], (-1)^nnop[d[]] d[AN,DO]}]`, `mtDoubletOp["x_d", {d[CR,DO], -(-1)^nnop[d[]] d[AN,UP]}]` | One spin component with its isospin partner in `SU2` and `DBLSU2`. Do not declare an orbital in these types: `mtDoubletOp[name, d[]]` writes **wrong matrix elements**, and `nrginit++` prints a warning with the correct declarations. |

**Normalization of triplets.** The correlator of a triplet is that of one Cartesian component of the spin, e.g. $\chi_{zz}$. With `QS` and the other types with spin SU(2) this holds by symmetry. In the types with $S_z$, e.g. `QSZ`, `SPU1` and `ISOSZ`, the solver adds the
contributions of the three components, and `nrginit++` therefore multiplies each of them by $1/\sqrt3$. The result is the average $(\chi_{xx}+\chi_{yy}+\chi_{zz})/3$, equal to that of the same declaration in `QS` if there is no
magnetic field or anisotropy. If only $n$ of the listed components are nonzero, the factor is $1/\sqrt n$; a single component such as $S_+$ remains unchanged. In a field use `SZd` with `specs` and
[the ladder operators](operator-conventions.md#spin-operators-in-qs-qsz-and-u1) for the longitudinal and the transverse response.

For the orbital types see [`QSTZ` and `QSZTZ`](native-models.md#native-orbital-projection-models) and [`QST` and `QJ`](native-models.md#native-qst-and-qj-baths).

**Tables in files for `nrginit`.** The list `texportable` of an older file can contain a header `{"dname"}` followed by
`ireducTable[o]`, where `o` is an orbital or a callback, or a header `{"tname"}` followed by `ireducsigmaTable[o]`, where
`o` is an orbital or the list of the spherical components of a triplet. `nrginit++` reads both. `ireducTable` requires
further arguments in some symmetry types:

| Symmetry types | Arguments |
| --- | --- |
| isospin types with one fermion block per channel | for a callback, the integer $n$ of the isospin phase: `ireducTable[callback, n]` |
| `U1` | `ireducTable[o, UP]` or `ireducTable[o, DO]` |
| `SU2`, `DBLSU2` | the spin as for `U1`; for a callback also $n$ as the third argument |
| `NONE`, `P` | the index of the fermion block from 0 to 3, in the order of `A_d_0` to `A_d_3` |

### Operator types and symmetry types

An operator defined in `modeloperators.m` must have a type that the solver can transform to the basis of the following
iterations. Another type stops `nrg` in the first iteration with a failed assertion and `Should never be reached.`

| Declaration | Symmetry types |
| --- | --- |
| `mtSingletOp` | all |
| `mtDoubletOp` | all except `PP` |
| `mtTripletOp` | QS, QSZ, QSZ4, SPSU2, SPU1, SPZ4, ISO, ISO2, ISOSZ, all LR variants, QST, QSTZ, QSZTZ |
| `mtOrbTripletOp` | QST |
| quadruplet (`q` block) | QJ |

The symplectic types have [their own tensors](operator-conventions.md#general-symplectic-tensors). In `U1`, `NONE`, `P`, `PP`, `SU2`, `SL`, `SL3` and the DBL types
define the components of the spin as singlets and request them with `specs`. The LR variants
support only doublets and triplets that are even under the exchange of the channels, such as `A_d` for one central
impurity orbital and `A_lr` for two.

### Names of global operators

A global operator (`mtGlobalOp`) is a sum over all sites. The solver adds the contribution of each new site and
recognizes the operator **by its name**. Only the following names can be used. The [table above](#localized-spins-oscillators-and-global-operators) gives
the types with a built-in definition; in the other types, e.g. for `SZtot` in `ISOSZ`, declare the operator in `modeloperators.m`:

| Symmetry types | Names |
| --- | --- |
| QS | `Qtot`, `Q1`, `Q2`, `Qdiff` |
| SPSU2 | `Qtot`, `Q1`, `Q2`, `Qdiff`, `Iztot`, `Ixtot`, `Iptot`, `Imtot` |
| SPU1, SPZ4 | those of SPSU2, and `Q1UP`, `Q1DO`, `Q2UP`, `Q2DO` |
| SPU1LR | `Qtot`, `Iztot`, `Ixtot`, `Iptot`, `Imtot` |
| QSZ, QSZ4 | `SZtot`, `Q1u`, `Q1d` ($n_\sigma-\tfrac12$ summed over the first channel) |
| U1, SU2, DBLSU2 | `SZtot`, `SXtot`; with `options=COMPLEX` also `SYtot` |
| NONE, P, PP | `SZtot`, `SXtot`, `Qtot`, `Iztot`, `Ixtot`, `Iptot`, `Imtot`; with `options=COMPLEX` also `SYtot`, `Iytot` |
| ISOSZ, DBLQSZ, DBLISOSZ | `SZtot` |
| SL | `Qtot`, `Qdiff`, `N1`, `N2`, … |
| SL3 | `Qtot`, `N1`, `N2`, `N3` |

The other symmetry types have no global operators. `nrginit++` does not check the name. An unknown one stops `nrg` in the first iteration, with
`Global operator ... is not supported`, or with `Should never be reached.` in `QSZ`, `SPU1`, `U1`, `NONE`, `P` and `PP`. For operators on the impurity use `mtSingletOp`. For a known name the
solver cannot check that the seed operator has the same definition as the terms it adds: use $n-1$ for `Qtot`, `N1`, `N2` and `N3`, $n$ for `Q1`, `Q2` and
their components in `SPU1`, and `Q2 - Q1` for `Qdiff` (`N2 - N1` in `SL`). With `substeps=true` each step adds the site of a single channel.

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
