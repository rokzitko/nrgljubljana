# Symmetry Framework

A symmetry type defines the quantum numbers of the invariant subspaces, the basis of a new shell, and the
transformation of the operators to it. This page describes the interface to the solver, the coefficients of
the added sites and the conventions common to all types. [Choosing a symmetry type](choosing-symmetry.md)
lists the types by physical problem with their capabilities.

## Solver Interface

Each type is a class derived from `Symmetry<S>` in `c++/symmetry.hpp`. The solver uses these functions:

| Functions | Purpose | Called by |
| --- | --- | --- |
| `load()` | set the quantum numbers `QN` of the states of the added sites and the differences `In` between a new subspace and its ancestors | initialization |
| `new_subspaces()`, `ancestors()`, `Invar_allowed()`, `triangle_inequality()` | subspaces that a state of the previous shell contributes to, ancestors of a new subspace, and their restrictions | `SubspaceStructure` |
| `make_matrix()` | hopping, onsite and pairing terms of the added sites | `hamiltonian(...)` |
| `recalc_irreduc()`, `recalc_doublet()`, `recalc_triplet()`, `recalc_global()`, ... | reduced matrix elements of the operators in the new basis | `c++/oprecalc.hpp` |
| `mult()`, `specdens_factor()`, `dynamicsusceptibility_factor()`, `check_SPIN()` | multiplicity of a subspace, factors and selection of spin in the spectral functions | thermodynamics, density matrices, spectral functions |
| `calculate_TD()` | thermal averages of the conserved quantities for `td` | thermodynamics |

The symplectic types replace `new_subspaces()` and `ancestors()` by `fusion_products()`, because an ancestor
can contribute several copies of the same irrep.

## Selection

`set_symmetry()` in `c++/mk_sym.hpp` constructs the class for the symmetry type and the number of channels in
`data`. It first rejects a number of channels or a `substeps`/`polarized` setting that the type does not
support.

The symmetry types are listed in one registry, `c++/symmetries.def`. Each entry names the implementation
header, the build set, and the properties needed before construction: spin resolution (`isfield()`), `<||f||>`
blocks per channel, spin states per orbital, supported channel counts, complex-only implementations, and
support for `substeps`, `polarized`, and pairing. The symplectic types use one reduced `f g 0` block per group
of equivalent channels in `data` (`g=0` for a single group). The registry generates the factory functions and
`get()` in `mk_sym.hpp`, the table of properties in `symmetry_traits.hpp`, and (in `c++/CMakeLists.txt`) one
source file per type from `c++/sym-instance.cc.in`. `test/unit/mk_sym` checks the registry against the
classes.

To add a symmetry type, write its class in `c++/symmetry/sym-<name>-impl.hpp`, add a line to `symmetries.def`,
and reconfigure. Add it to the cases in `test/c++sym_conventions/` if it supports pairing or spin-polarized
baths.

## Quantum-Number Labels

Each symmetry type labels its invariant subspaces with the quantum numbers declared in `initInvar()`
(`c++/symmetry/sym-<name>-impl.hpp`). The same name has the same meaning and encoding in every type:

| Label | Quantity | Encoding | Types |
| --- | --- | --- | --- |
| `Q` | charge | $N - N_{\text{half filling}}$; for SL see [`<Q>` in `td`](output-formats.md#thermodynamics-td) | QS, QSLR, QSZ, QSZLR, QSZ4, QST, QSTZ, QSZTZ, QJ, U1, SL |
| `Q1`, `Q2`, `Q3` | charge of one channel | as `Q` | DBLQSZ, SL3 |
| `SS` | total spin $S$ | multiplicity $2S+1$ | QS, QSLR, QST, QSTZ, SPSU2, SPSU2LR, ISO, ISO2, ISOLR, ISO2LR, SP2KSU2, SP2KGSU2 |
| `SSZ` | spin projection $S_z$ | $2S_z+1$; for QSZ4 and SPZ4 $(2S_z+1) \bmod 4$ | QSZ, QSZLR, QSZTZ, QSZ4, SPU1, SPU1LR, SPZ4, ISOSZ, ISOSZLR, DBLQSZ, DBLISOSZ, SP2KSZ, SP2KGSZ |
| `a1`, …, `ak` | compact symplectic irrep | nonnegative Dynkin labels of type $C_k$ | SP2KSU2, SP2KSZ, SP2K, SP2KX4, SP2KY4, SP2KZ4 |
| `R4` | total-spin $\pi$ rotation about the selected axis | $2M_\alpha\bmod 4$ | SP2KX4, SP2KY4, SP2KZ4 |
| `a0_1`, `a0_2`, …, `a1_1`, … | product of compact symplectic irreps | Dynkin labels within each group, in `groups` order | SP2KGSU2, SP2KGSZ |
| `II`, `II1`, `II2` | isospin $I$ (`II1`, `II2`: of one channel) | multiplicity $2I+1$ | ISO, ISO2, ISOLR, ISO2LR, ISOSZ, ISOSZLR, SU2; DBLSU2, DBLISOSZ |
| `JJ` | total angular momentum $J$ | multiplicity $2J+1$ | QJ |
| `T` | orbital isospin $T$ | $T$ (not $2T+1$) | QST |
| `TZ` | orbital projection $T_z$ | $T_z$ | QSTZ, QSZTZ |
| `P` | parity (Z<sub>2</sub>): fermion parity (P), left-right mirror parity (LR types) | $\pm 1$ | P, ISOLR, ISO2LR, ISOSZLR, QSLR, QSZLR, SPSU2LR, SPU1LR |
| `Pa`, `Pb` | fermion parity of channel a, b | $\pm 1$ | PP |
| `x` | none (single subspace) | 0 | NONE |

`S()`, `ISO()`, and `SZ()` in `c++/invar.hpp` convert the multiplicity labels to the quantum numbers.

## Coefficient Tables

Each NRG step combines the states of the added Wilson-chain sites (one per channel) with the invariant
subspaces of the previous step. The coefficients that define the new basis, the Hamiltonian blocks, and the
recalculation of the operators depend on the symmetry. They are calculated at run time by three
implementations:

| Symmetry types | Implementation | States of the added sites |
| --- | --- | --- |
| abelian: `NONE`, `P`, `PP`, `U1`, `QSZ`, `SPU1`, `QSZ4`, `SPZ4`, `SL`, `SL3` | `AbelianShell::Shell` in `c++/abelian_shell.hpp` | single Fock states |
| with SU(2) factors or mirror symmetry | `SU2Shell::Shell` in `c++/su2_shell.hpp` | multiplets |
| symplectic: `SP2K` and the types that begin with it | `Symplectic` in `c++/symplectic.cc` | primitive symplectic forms |

`ShellTerms` in `c++/table_terms.hpp` applies the coefficients to the Hamiltonian blocks and selects the
active Wilson-chain channel when using `substeps`. `GlobalTerms` applies the local contribution to global
operators in the recalculation sources under `c++/symmetry/`. The tables in `c++/symmetry/coefnew`, generated
by `nrgcoef.m` in Mathematica, serve as references for the `abelian_shell`, `su2_shell`, and `recalc` tests.

### Abelian Types

Every combination is a single Fock state of the added sites; `SL` and `SL3` are spinless and have only the
spin-up modes. `AbelianShell::Shell` enumerates these states and computes all coefficients as fermion matrix
elements, for any number of channels (`PP`: two). `test/unit/symmetry/abelian_shell.cpp` checks that the
result equals the Mathematica tables, which it reads from
`c++/symmetry/coefnew/{none,p,pp,u1,qsz,spu1,sl,sl3}`, entry by entry. `QSZ4` and `SPZ4` have no Mathematica
tables; they are checked through the [cross-symmetry tests](#conventions-shared-by-all-symmetry-types).

The conventions of the abelian tables are those of `nrgcoef.m`: modes are ordered by
channel with spin up before spin down; a Fock state is the product of the creation
operators of the occupied modes in increasing mode order; and in a combination
`|i, r>` of an added-site state `|i>` with a state `|r>` of the previous sites, the
added-site operators stand to the left. An operator `O` of the previous sites then
has `<i, r|O|j, r'> = delta_ij (-1)^(n_i |O|) <r|O|r'>`, with `n_i` the number of
electrons in `|i>` and `|O|` the fermion parity of `O`.

### Types With SU(2) Factors

The states of the added sites are grouped into multiplets of the SU(2) factors:

| Types | Factors | Multiplets of the added sites |
| --- | --- | --- |
| `QS` | charge, SU(2) spin | definite charge and number of electrons in each channel |
| `SPSU2` | SU(2) spin | as for `QS`, but the charge is not a quantum number of the combinations; the pairing and anomalous-hopping terms couple multiplets of different charge |
| `ISO`, `ISO2` | SU(2) isospin, SU(2) spin | definite parity of the number of electrons in each channel |
| `ISOSZ` | SU(2) isospin, $S_z$ | as for `ISO`; for the U(1) factor $S_z$ the Clebsch–Gordan coefficients reduce to the conservation of $S_z$ |
| `SU2`, `DBLSU2`, `DBLISOSZ` | isospin only; one isospin per channel; the same with $S_z$ | the operator $f$ of each channel is split into isospinors of definite spin component |
| `DBLQSZ` | U(1) factors only | |
| `QSTZ`, `QSZTZ` | orbital projection $T_z$ as an additional U(1) factor; channels with $T_z = +1, 0, -1$ | $f$ of all three channels is one block of <code>&lt;&#124;&#124;f&#124;&#124;&gt;</code>, distinguished by the transfer of $T_z$ |
| `QST` | orbital SU(2) instead of $T_z$; $f^\dagger$ is an orbital triplet | definite total charge only |
| `QJ` | total $J = L + S$, one SU(2) factor | the creation operators form $j = 1/2$ and $j = 3/2$ tensors, stored as two blocks of <code>&lt;&#124;&#124;f&#124;&#124;&gt;</code> |

The three channels of `QSTZ` and `QSZTZ` share the Wilson-chain coefficients of channel 0. The orbital ladder
operator of `QST` is
$T_+ = \sqrt{2}\sum_\sigma (c^\dagger_{+1\sigma} c_{0\sigma} + c^\dagger_{0\sigma} c_{-1\sigma})$.

The isospin of a site of index $n$ is built from the Nambu spinor $(c^\dagger_\uparrow, (-1)^n c_\downarrow)$,
so for `ISO`, `ISO2`, and `ISOSZ` the multiplets and the coefficients are computed for both parities of the
site index; `ISO2` shifts the sites of the second channel by one.

`SU2Shell::Shell` builds the multiplets for any number of channels and computes the coefficients for each
(iso)spin of a new subspace as sums of products of Clebsch–Gordan coefficients, with the operators of the
previous sites in their Wigner–Eckart form; they are cached per (iso)spin (`c++/symmetry/su2-tables.hpp`).

`test/unit/symmetry/su2_shell.cpp` compares the coefficients with the Mathematica tables in
`c++/symmetry/coefnew` (`qs`, `spsu2`, `iso`, `iso2`, `isosz`, `su2`, the DBL and LR types), which it includes
and evaluates. For one and two channels it compares entry by entry, up to the phases of the multiplets,
because the Mathematica basis orders the two electrons of a doubly occupied channel differently. For three and
four channels degenerate multiplets make the basis non-unique; the test compares the combinations, and
`test/unit/recalc` compares the QS triplet coefficients with an independent Clebsch–Gordan sum.

### Mirror Symmetry

The two-channel types `QSLR`, `QSZLR`, `SPSU2LR`, `SPU1LR`, `ISOLR`, `ISO2LR` and `ISOSZLR` add the parity
under the exchange of the channels as a Z<sub>2</sub> factor. The multiplets of the added sites are
eigenstates of the exchange operator, so their numbers of electrons per channel are not definite. The onsite
energies use their expectation values, the two channels being equal. Doublet and triplet operators must have
even parity.

In `ISO2LR` the two channels lie on opposite sublattices, so the exchange operator $X$ anticommutes with the
isospin ladder operators $I_\pm$: within a multiplet the parity alternates as $P(-1)^{I-I_z}$, and the label
$P$ is the parity of the highest weight $I_z = I$ (as in `nrginit`). The parities then compose with a sign: a
state of the new shell built from an ancestor of isospin $I'$ and parity $P'$ and a multiplet of the added
sites of isospin $i$ and parity $p$ has $P = P' p\thinspace(-1)^{I'+i-I}$, and an operator of isospin rank $k$
and parity $P_O$ (that of its component $k_z = k$) has matrix elements
$\langle I_1 P_1\Vert O\Vert I_2 P_2\rangle$ only for $P_1 = P_O P_2 (-1)^{k+I_2-I_1}$. An even doublet
operator thus connects $I_2 = I_1 + 1/2$ with $P_2 = -P_1$ and $I_2 = I_1 - 1/2$ with $P_2 = P_1$.

In `nrginit`, a mirror-even doublet of two impurities on opposite sublattices, such as $(d+a)/\sqrt{2}$, needs
its Nambu component given explicitly (see `test/c++sym_conventions/conv_iso2lr_2ch_ISO2LR/modeloperators.m`);
the built-in `A_even` does not support the isospin types.

Two of the Mathematica tables need a correction before they can be used as a reference: the doublet table of
`ISOLR` lacks the fermionic sign of the added sites, and that of `ISO2LR` labels the ancestors with $P' = Pp$
instead of $P' = Pp(-1)^{I'+i-I}$. The cases `conv_lr_2ch_*` and `conv_iso2lr_2ch_*` check the solver
independently of these tables.

### Symplectic Types

`SP2KSU2` and `SP2KSZ` use primitive symplectic forms for the added site. For rank $k$, the form of degree $a$
has spin $(k-a)/2$ and bath irrep $\omega_a$. The solver enumerates each fusion copy separately, and a row of
the Hamiltonian records its ancestor, local multiplet and copy index. The recoupling coefficients are computed
when they are first needed, from the required weight spaces, and cached. Freudenthal recursion fixes the rank
of each lowering-operator Gram matrix from the exact weight multiplicity.

The chain-end tensor and the isotropic local fermions have the bath fundamental irrep. The staggered Nambu
basis pairs up-electron creation with down-electron annihilation. An even symplectic singlet acts as the
identity on the spectator and fusion copy. A general impurity tensor can mix fusion copies with the same local
multiplet. Operator embeddings are orthogonal and distinct from the multiplicities of impurity levels. For an
[ordered product](sp2k-impurities.md#coupled-observables), `Symplectic::Coefficients::compose` projects the
two successive matrix elements onto a coupled tensor at the highest bra weight. The coupling of the two
operators has its own embedding index. Ordinary impurity fermions carry no spectator string because the
ancestor comes first in Fock order. See the [grading and contraction
conventions](sp2k-impurities.md#boundary-terms) for independent physical and symplectic parities.

The FDM partial trace sums the diagonal product-row blocks separately for each copy, weighted by
the ratio of child to ancestor irrep dimensions. Each unobserved Wilson site contributes $4^k$ physical states
to the FDM environment.

`SP2K` keeps every spin projection of the added site as a separate basis state inside the fused bath irrep.
`SP2KX4`, `SP2KY4` and `SP2KZ4` use the same construction in the chosen spin frame and add the doubled
projections modulo four. In all four cases the multiplicity of a subspace is the dimension of the bath irrep.
The chain end still carries a single symplectic fundamental; its spin Clebsch–Gordan coefficient is evaluated
using the actual local projections before subspaces are merged.

`SP2KGSU2` uses one set of forms per group of channels. It couples the group spins from left to right and then
couples the complete site to the ancestor. The local index distinguishes intermediate spin paths. Independent
fusion copies are numbered with the last group varying fastest. For a chain-end fermion the other groups are
spectators. The fermion string includes the ancestor and the preceding groups of the new site: the sign for a
degree-$a$ form is $(-1)^a$. The states are truncated only after the complete site has been added. `SP2KGSZ`
keeps every spin projection for each local path. The reduced fermion of the site is multiplied by its spin
Clebsch–Gordan coefficient for $q=+1/2$, and the projections of site and ancestor add.

See [Weichselbaum's construction](https://arxiv.org/html/1202.5664v2#A1.SS10.SSS3) and the [X-symbol
contractions](https://arxiv.org/html/1910.13736#S3).

## Z<sub>4</sub> Spin Symmetry: `SPZ4` And `QSZ4`

The rhombic anisotropy $E(S_x^2-S_y^2) = (E/2)(S_+^2+S_-^2)$ breaks the conservation of
$S_z$ but changes $2S_z$ only by $\pm 4$. Terms such as s-wave pairing, $D S_z^2$, a
field $B S_z$, and isotropic or XXZ exchange conserve $2S_z$. In their presence with
$E \neq 0$, $2S_z$ modulo 4 is conserved. For spin-1/2 electrons this is a finer
symmetry than the fermion parity used by `P`:

| Type | Quantum numbers | Use instead of |
| --- | --- | --- |
| `SPZ4` | `SSZ` = $2S_z \bmod 4$ | `P` (superconducting bath with $E \neq 0$) |
| `QSZ4` | `Q` (charge), `SSZ` = $2S_z \bmod 4$ | `U1` (normal bath with $E \neq 0$) |

`f^dag_up` raises the label by 1 and `f^dag_down` by 3 (modulo 4). `nrginit` labels
the states by $2S_z+1$ before taking the modulus, as for `SPU1` and `QSZ`. The
modulo-4 quantum-number type is `mod4` in `c++/invar.hpp`, alongside `additive`,
`multiplicative`, and `mod3`. The C++ classes reuse the `SPU1` and `QSZ`
implementations with the spin label taken modulo 4.

The predefined operators transform as follows. `SZ`, `SX` and similar names without `d` denote the impurity
spin of `model=KONDO` (with `spin` in `[extra]`). See [Magnetic anisotropy](howto-anisotropy.md) for a
complete example.

- Singlets (conserve $2S_z \bmod 4$): `SZd`, `SZ2d`, `SX2d`, `SY2d`, `Pu`, `Pd`, and
  `SZ`, `SZ2`, `SX2`, `SY2` for the impurity spin.
- Doublets: fermion operators such as `A_d`, which change $2S_z$ by $+1$ or $-1$
  (labels $+1$ and $+3$). The spectral functions are spin-resolved, as for `SPU1` and
  `QSZ`: `specd=A_d-A_d-u A_d-A_d-d`.
- Operators of type `t` (change $2S_z$ by $\pm 2$, i.e. by 2 modulo 4): `SXd`, `SYd`,
  `SPd`, `SMd`, and `SX`, `SY`, `SP`, `SM`. Their correlators are computed with
  `spect`, e.g. `spect=SX-SX` (output `spin_*_dens_SX-SX.dat`). With `P` or `U1`, the
  same operators are singlets and use `specs` (output `corr_*`).

The expectation values of `t` operators are zero by symmetry and are not written to
`custom`. `td` has no spin moments for `SPZ4` and `QSZ4`.

`test/c++sym_conventions/conv_aniso_*` compares these types with `P` and `U1` for a spin-1 impurity
exchange-coupled to a superconductor, with axial and rhombic anisotropy.

## Conventions Shared By All Symmetry Types

The same Hamiltonian must give the same results for every symmetry type that can describe it. The initial
sites of the Wilson chain are set up by the initializer (`HBANDonsite` and `HBANDhop` in
`nrginit++/models/prelude.m` and `nrginit/hamiltonian.m`); the terms of the sites added by the C++ iteration
(`make_matrix()`) follow the same conventions. For site $n$ of channel $\alpha$ with spin
$\sigma\in\lbrace\uparrow,\downarrow\rbrace$:

- **Onsite energy.** Without spin polarization the term is $\zeta_{n\alpha}(n_{n\alpha}-1)$; with
  `polarized=true` it is $\sum_\sigma \zeta_{n\alpha\sigma}(n_{n\alpha\sigma}-1/2)$. Both subtract the average
  occupancy, so the two forms coincide for $\zeta_{n\alpha\uparrow}=\zeta_{n\alpha\downarrow}$. For the
  spinless types `SL` and `SL3` the term is $\zeta_{n\alpha}(n_{n\alpha}-1/2)$. Absolute energies (total
  energy, `E_fdm`, `F_fdm` in `tdfdm`, `dumpabs` levels) are therefore the same for all symmetry types and
  with or without `polarized`.
- **Pairing.** The onsite pairing term is
  $\Delta_{n\alpha} f^\dagger_{n\alpha\uparrow} f^\dagger_{n\alpha\downarrow} + \Delta_{n\alpha}^* f_{n\alpha\downarrow} f_{n\alpha\uparrow}$,
  with complex $\Delta_{n\alpha}$ allowed (`bcsgap=!0.1+0.1I`, `options=COMPLEX`). The phase is physical when
  it varies along the chain or between channels, for example in Josephson junctions.
- **Unsupported terms are rejected.** Nonzero pairing (`delta`) coefficients are
  accepted only by `SPSU2`, `SPU1`, `SPU1LR`, `SPZ4`, `SPSU2LR`, `P`,
  `PP`, and `NONE`; nonzero anomalous-hopping (`kappa`) coefficients only by
  `SPSU2`, `SPU1`, `SPU1LR`, `SPZ4`, and `SPSU2LR`. `substeps=true` is accepted
  only by `QS`, `QSZ`, `SPSU2`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `NONE`, and `U1`.

The regression cases in `test/c++sym_conventions/` solve the same problem with several symmetry types and
compare all of them against one shared reference (see `test/c++sym_conventions/README.md`).

## Worked Example: `QSZ`

This section follows one NRG step of `QSZ` (charge and $S_z$ conserved) for one channel, from the quantum numbers to
the recalculation of operators. The code is in `c++/symmetry/sym-QSZ-impl.hpp`, with the shell tables from
`c++/abelian_shell.hpp`.

**Quantum numbers.** A subspace is labeled $I = (Q, \mathrm{SSZ})$ with $Q = N - N_{\text{half filling}}$ and
$\mathrm{SSZ} = 2S_z + 1$ (see [Quantum-number labels](#quantum-number-labels)).

**The added site.** Site $N+1$ has four states. Each changes the quantum numbers by $(\Delta Q, \Delta(2S_z))$:

| State of site $N+1$ | $\Delta Q$ | $\Delta(2S_z)$ |
| --- | --- | --- |
| empty | $-1$ | $0$ |
| $\uparrow$ | $0$ | $+1$ |
| $\downarrow$ | $0$ | $-1$ |
| $\uparrow\downarrow$ | $+1$ | $0$ |

`AbelianShell::Shell` enumerates these Fock states (for $K$ channels, $4^K$ states) and stores the changes as `qn`
and their negatives as `in`, which become `Symmetry::QN` and `Symmetry::In`.

**New subspaces and ancestors.** A subspace $I'$ of the previous step and a site state with changes $\Delta$ give the
subspace $I = I' + \Delta$ (`new_subspaces()`). Conversely, the ancestors of $I$ are $I - \Delta$ for the four site
states (`ancestors()`), for example
$(Q, \mathrm{SSZ}) \leftarrow (Q+1, \mathrm{SSZ}),\ (Q, \mathrm{SSZ}-1),\ (Q, \mathrm{SSZ}+1),\ (Q-1, \mathrm{SSZ})$.
The basis of $I$ is the product of the kept states of each ancestor
with the corresponding site state; `SubspaceDimensions` records the block sizes.

**Hamiltonian.** `hamiltonian()` in `c++/core.hpp` places the (rescaled) eigenvalues of the ancestors on the
diagonal blocks. `make_matrix()` adds the terms of the new site:

- the hopping $\xi_N \sum_\sigma (f^\dagger_{N\sigma} f_{N+1,\sigma} + \mathrm{h.c.})$ couples the blocks of two
  ancestors that differ by one electron. The matrix element is the reduced matrix element $\langle\Vert f^\dagger\Vert\rangle$
  between the ancestors (`opch`), times the matrix element of $f_{N+1,\sigma}$ between the two site states with its
  fermionic sign (`Shell::hop_cr`, applied by `add_hopping`);
- the onsite energy $\zeta_{N+1}(n_{N+1}-1)$ is diagonal (`add_number`).

Each block is diagonalized; the eigenvectors are stored as blocks $U$, one per ancestor.

**Operator recalculation.** For the next step, $\langle\Vert f^\dagger_{N+1,\sigma}\Vert\rangle$ between the new subspaces
is computed from the site matrix elements of $f^\dagger_\sigma$ (`Shell::f_table`) and the eigenvector blocks
(`recalc_f_channel`). An impurity operator, for example the creation operator $d^\dagger_\sigma$ in `A_d`, acts only
on the previous sites: its matrix elements between new subspaces $(Q+1, \mathrm{SSZ} \pm 1)$ and $(Q, \mathrm{SSZ})$
are obtained from the old ones by the products $U^\dagger\thinspace O\thinspace U$ over pairs of ancestors with the same site state,
with the sign $(-1)^{n}$ of the site occupation for a fermionic operator (`recalc_doublet`).

**Spectral functions.** The doublet spectrum of spin up uses the pairs of subspaces whose $2S_z$ differ by $+1$, that
of spin down those differing by $-1$ (`check_SPIN`); they are written as `-u` and `-d` spectra.

The other abelian types use the same Fock-space construction with their own quantum numbers and Hamiltonian
terms. The other types couple the added sites to the previous shell using the Clebsch–Gordan sums or
symplectic fusion and recoupling described under [Coefficient Tables](#coefficient-tables).
