# The data File And Templates

The initializers write the initial Hamiltonian, the operators and the Wilson
chain to `data`. This page describes the layout of that file and of the
templates from which `instantiate` prepares it. Both are generated files for the
solver of the same release. The [output format reference](output-formats.md)
covers the results of the solver.

## `nrginit` Hand-Off Files

### `data`

The [matrix Wilson chain interface](matrix-wilson-chains.md) reads coefficients
from a separate file and uses `data` for the seed and operators.

`data` is whitespace-separated generated input. The current producer writes a
`#!9` marker followed by symmetry, channel, chain, seed-eigenspectrum,
operator, and coefficient blocks. Complex files encode values textually as
`(real,imag)` and identify themselves in the comment header.

The symplectic initializer writes a `# sp_convention` header and one
`f 0 0` block for equivalent channels. For grouped symplectic symmetry it writes the
ordered ranks in `# sp_groups`, one reduced Nambu block `f g 0` per
zero-based group index `g`, and `r` blocks for requested local fermions.
The `z` block contains the identical hopping table and a zero onsite table for each channel.
`SP2KSU2` stores the optional spin tensors in `tS_imp`, `5Q_imp` and `5X_imp`,
the bath tensors in `rChannel_imp` and `rPotential_0`, and the local fermions
in `df0` and `dT_imp`;
`SP2KSZ` stores the longitudinal operators in `sSz_imp` and `sQzz_imp`.
`SP2K` and the three symplectic rotation modes write the requested
symmetry-preserving spin components, `Qzz_imp` and `Rhombic_imp` as `s` blocks.
They have one Nambu chain-end block `f 0 0`, quantized along the working spin axis.
User-defined tensors can use the same tags with their own names. A general
`rNAME` block contains the doubled spin rank or axial component, fermion
parity, the $k$ Dynkin labels and the number of copies, followed by one
ordinary reduced matrix list per copy in increasing order.

The format is coupled to the runtime reader and contains inferred dimensions
and symmetry-specific blocks. Treat it as a same-release hand-off: do not edit
it, parse it as a result format, or assume that generated files are portable
between incompatible releases. Keep the original `param` and regenerate
`data` when generation-locked settings change.

The C++ `instantiate` tool and native workflow API choose each real seed
eigenvector's sign so its first largest-magnitude component is positive; exact
zero components become positive zero. All generated operator blocks and optional
`vec*` artifacts use that basis, in both full and `--diag-seed-only` modes.
Energies, normalization, layouts and physical observables are unchanged. This
convention does not resolve rotations within degenerate subspaces or guarantee
bitwise agreement between numerical backends. It does not change Mathematica's
eigenvectors or the iterative solver's eigenvectors.

The native `nrginit++` workflow writes the version-9 seed
and scalar coefficient blocks. With `impurity_entanglement=true` it adds
the header comment `# impurity_entanglement orbital` or
`# impurity_entanglement spin 2S` (where `2S` is an integer) and encodes
the required local operators as singlet `s` blocks. It uses the same real eigenvector sign
convention as `instantiate`. The unshifted flat band's contribution to
each onsite coefficient is exactly zero. With a bulk field, the spin blocks have equal
hoppings and opposite onsite energies. For each zero-based channel
`ch`, the `f ch 0` block stores the fermion tensor at site
`Ninit`. For `QSTZ` and `QSZTZ`, `f 0 0` combines all three
boundary fermions. The change in `Tz` between sectors selects the
channel, and `f 1 0` and `f 2 0` have zero blocks. When
`data_has_rescaled_energies=true`, seed energies
are divided by `SCALE(Ninit)`. For Floquet seeds, the stored energies
retain their quasi-energy origin and the `e` block is zero.
For static native seeds, explicit scalar Hamiltonian contributions enter
the physical ground-state energy in the `e` block separately from
diagonalization, so uniform energy shifts preserve the excitation energies.
The `z` block stores the `xi` tables for
all coefficient sets followed by the `zeta` tables. The tabulated
`asymode` and Yoshida `dmft` bands use the same layout for their hoppings
and onsite energies.
With `tri=cpp`,
those tables end at index `Ninit`. The `T` block stores the groups `ep`,
`em`, `u0p`, and `u0m` in order. With `polarized=true`, each table
group lists all spin-up channels followed by all spin-down channels.
With `tri=none`, the native initializer writes the energies and operators
of the same seed without the coefficient and star blocks.
In normalized band units the signed star energies are `ep` and `-em`.
For Yoshida DMFT, these are the hybridization-weighted mean shell
energies. The squared amplitudes are the shell weights normalized
by their sum for each coefficient set.
Ungapped `asymode` preserves signed entries within each branch.
With `substeps=true`, the chain length in the header is
the physical last site per channel. The solver expands it into one
iteration per channel and site.
When a model selects single occupancy with `BASISRULE`, the seed
dimensions and operator matrices refer to the retained impurity states.
For example, `projector1[d[]]` gives unit `n_d` and zero `A_d` matrix
elements in the seed.

QST sectors use `{Q, 2*S+1, T}` and the `f 0 0` block holds
the spin-doublet, orbital-triplet boundary tensor. QJ sectors use
`{Q, 2*J+1}`. The `f 0 0` and `f 1 0` blocks hold the reduced
`j=1/2` and `j=3/2` boundary tensors, respectively. A named QST orbital
triplet uses the `o` tag, and a named QJ quadruplet uses the `q` tag.

With spin and orbital impurity kets, QST seed sectors use the
total spin and orbital momentum of the bath and impurity.
The charge still counts bath fermions relative to half filling.
An SPSU2 seed with such kets uses the total spin as its sector label,
with the orbital states contributing to the sector dimensions.
QS has the bath charge and total spin labels. QSLR and SPSU2LR also
carry the bath's mirror parity. `ops=S` writes the reduced impurity spin
matrix elements in a `tS` block.
In spin-projection sectors, `2*Sz+1` includes the impurity contribution.
Bath charge, isospin, and fermion parity keep their usual conventions.
Spin-ket singlets use blocks such as `sSZ` and `sSX2`. The
`ONEKONDO2CH` operator `S1Y` in SU2 uses an `sS1Y` block.
`sHimp`, `sHhyb`, and `sHpot` store the model's impurity, hybridization,
and potential terms in their Hamiltonian units. By default these use
`H1`, `Hc`, and zero, respectively.
In U1 and SU2, the Anderson impurity's spin components use `sSXd`,
`sSYd`, and `sSZd` blocks. In QSZ4 and SPZ4, `SYd` uses a `tSYd`
block for transfers of two units modulo four.
In QSZ4 and SPZ4, `SX`, `SY`, `SP`, and `SM` use `t` blocks for transfers of
two units modulo four. Total spin components declared with `mtGlobalOp`
use the `g` tag, and the Kondo composite fermions `O_f`, `O_f_u`, and
`O_f_d` use the `d` tag.
In QS, SPU1, and SPSU2, `gQtot` stores the total charge relative to half
filling. `gQ1` and `gQ2` store the Wilson channel occupations.
In SPU1 and SPSU2, `gIztot` stores half of `gQtot`. The `gIxtot`,
`gIptot`, and `gImtot` blocks store the staggered transverse isospin.
For two dots in QSZ, `sPpar` and `sPperp` store the two singly occupied
spin projectors, and `sSz` and `sSxy` store the two spin correlations.
`dA_a` stores the reduced fermion operator on the second dot.
`sq_a` and `sq_a^2` store its charge relative to half filling and its square.
`sSZa` stores its longitudinal spin in a spin-projection symmetry.
`sq_aq_d` stores the product of the two impurity charges relative to
one electron per dot.
The `dB_d` block in QS stores the reduced density-dependent impurity
fermion used in the self-energy correlations.
In SPU1, `dAC_d` stores the anomalous impurity doublet with components
$(d_\downarrow, d_\uparrow)$.
`dself_d` stores the reduced composite doublet from `selfopd`.
In SPU1, `dselfc_d`, `dself_a`, and `dselfc_a` store the corresponding
local anomalous and second-dot doublets. `dA_even` and `dA_odd` use the
symmetric and antisymmetric combinations of the two impurity fermions.
`dA_f_i1` stores the reduced fermion operator on Wilson site one
of channel zero.
In ISOSZ, `dO_f` stores the reduced matrix elements for spin and
isospin transfers of a half unit in either direction.
The ISO projected Kondo operator `O_fxx` uses the `dO_fxx` block for
the corresponding reduced matrix elements of the exchange commutator.
For two spin kets, projection labels include both local spins. `S1Z`,
`S1Z2`, `S2Z`, `S2Z2`, and `S1S2` use the `s` tag. The SU2 composite
isospin doublets `O_fS1_u` and `O_fS1_d` use the `d` tag.

With `options=COMPLEX`, `nrginit++` emits the `# COMPLEX` header
and writes operator matrices and pairing coefficients as `(real,imag)`.
It writes real seed energies and real normal Wilson coefficients.
The first largest component of each complex eigenvector fixes its
phase by taking a real nonnegative value.

SPU1 uses the single sector label `2*Sz+1`, and SPSU2 uses `2*S+1`.
For pairing symmetries the `Z` blocks store the pairing tables followed by the
anomalous-hopping tables. The native
constant-pairing path writes `bandrescale * bcsgap` at each applicable
site and zero anomalous hoppings. For `ONE/SDS` the two pairing tables
have opposite signs from site zero through `Nmax`, consistent with the
pairing already included in the seed. The `Z` tables extend through `Nmax` with both
full and deferred normal chains. The current operator `jc2` is stored
in an `sjc2` block.

Native QS and SPSU2 observables use the version-9 `s`, `d`, and `t`
blocks for singlets, spin doublets, and spin triplets. Their `f` and `d` blocks
contain SU(2)-reduced matrix elements. The `t` blocks use spherical
spin components with Clebsch–Gordan factors divided out. In QSZ the
sector labels are `(Q, 2*Sz+1)`. The `f` and `d` blocks contain spin-up
creation matrices for a second-label difference of `+1` from ket to bra
and spin-down creation matrices for a difference of `-1`. Operators
conserving charge and spin projection use `s` blocks.

ISO and ISO2 use sector labels `(2*I+1, 2*S+1)`, and ISOSZ uses
`(2*I+1, 2*Sz+1)`. The `f` and `d` blocks use creation components
when the bra isospin label is one higher than the ket label and
staggered annihilation components when it is one lower.
The Wilson site phase alternates by site, with an additional sign
in the second channel for ISO2. ISO and ISO2 divide out the isospin
and spin Clebsch–Gordan factors. ISOSZ divides out the isospin
factor and uses the spin projection difference to select the component.

U1 uses the charge label `Q` and writes two blocks per Wilson channel.
`f ch 0` stores spin-up creation and `f ch 1` stores spin-down creation.
NONE uses a single sector labelled `0`. P and PP use one and two
parity labels respectively, with `+1` for odd charge relative to half
filling and `-1` for even charge. NONE, P, and PP write four `f`
blocks per channel in order of spin-down creation, spin-up creation,
spin-down annihilation, and spin-up annihilation.

SL seeds label each sector by its total occupation. SL3 seeds
store the three channel occupations in channel order. The `f ch 0`
and `d` blocks contain spin-up creation matrix elements, with the
bra occupation one higher than the ket occupation in one conserved
label. The global charge operators use `g` blocks with the same
sector layout as singlets.

QSZ4 and SPZ4 use `(2*Sz+1) mod 4` for the spin label. QSZ4 also
stores `Q` as its first label. A spin-label difference of `1`
modulo four selects spin-up creation, and a difference of `3` selects
spin-down creation. Transverse spin `t` blocks connect labels that
differ by `2` modulo four.
`gSZtot` stores the seed contribution to total spin projection for
QSZ, QSZ4, and U1 in the same sector layout as a singlet.

LR seeds append the mirror parity `+1` or `-1` to the corresponding
sector labels. Each `f ch 0` block stores the operator for that channel
and includes matrix elements between both equal and opposite parities.
ISO2LR stores the parity of the isospin highest weight. Lowering its
isospin projection by one flips the parity. The `A_lr` doublet has
even parity in its creation component and uses the staggered
annihilation components of the reflected orbitals.

SU2 uses a single isospin label `2*I+1`, and DBLSU2 uses two labels
`(2*I1+1, 2*I2+1)`. In each channel, `f ch 0` stores the spin-up
isospinor and `f ch 1` the spin-down isospinor. Each contains the
creation component and the staggered annihilation component of
the opposite spin. DBLISOSZ appends `2*Sz+1` to the two isospin
labels and uses one `f ch 0` block per channel. The isospin
Clebsch–Gordan factor applies to the isospin label that changes.
DBLQSZ uses `(Q1, Q2, 2*Sz+1)` and one creation block per channel.
Isospin singlet blocks use the legacy highest-weight representative
of each sector. An invariant charge-fluctuation observable such as
`q_d^2` has the same matrix elements across the isospin projections.

The opt-in scalar RKPW backend (`tri=rkpw`, or `tri=cpp` with
`tridiag_method=rkpw`) preserves coefficient-block layouts, indices, and
units. Its reconstructed coefficients have machine precision; printing more
digits does not add accuracy. Exactly exhausted finite support produces a
zero final hopping, not a padded longer chain. Nonrepresentable scaled
coefficients are rejected rather than silently zeroed. The standalone
`nrgchain`/`instantiate` backend selected by `tridiag_method=rkpw` likewise
preserves the headerless `xi`/`zeta` file layout and 16-significant-digit
output. All coefficients in `data` and in the files of `nrgchain` are in the
energy units of the calculation: the program that discretizes the band on
$[-1,1]$ multiplies both arrays by `bandrescale` once, and coefficients
[imported from a table](initializer-parameters.md#imported-coefficient-tables) are
copied unchanged. Standalone `rescalexi` applies
the iteration-dependent scale only to hoppings. `theta` is unchanged.

For a nonzero scalar hard gap, `boundary` is in normalized band units and
`de_pos.dat`/`de_neg.dat` remain positive normalized energy magnitudes. The
physical gap edge is `bandrescale*boundary`. FSOL files still contain `x f(x)`;
bounded hard-gap consumers convert the supplied nodes to
`E(x)=f(x)*Lambda^(2-x)` and interpolate these energies without extrapolation.
The table must cover every requested representative energy. In this mode,
`theta` denotes the weight of the retained finite star, excluding the gap and
the omitted edge tail. It is not rescaled a second time when chain coefficients
are multiplied by `bandrescale`. Positive shell amplitudes can remain
representable when their squared weights do not; the exported total `theta`
must still be a positive finite double. These rules apply to both scalar
backends; see the [hard-gap input contract](nrginit-workflow.md).

For exactly particle/hole-matched input stars, the Mathematica RKPW initializer
preserves zero normal-chain onsite coefficients. It compares exact input-value
representations, not a tolerance; this does not clip small physical asymmetries
or suppress subsequent onsite shifts. The narrow
[constant-pairing path](nrginit-legacy.md#constant-pairing-in-superconducting-symmetries)
with full `tri=rkpw` appends the existing pairing tables without changing their
layout. This is not support for deferred `cpp`/`none` pairing-table handoff.

The initializer options `CHOP` and `EPSCLIP` are incompatible with scalar RKPW
(`tri=rkpw`, or `tri=cpp`/`none` with `tridiag_method=rkpw`) and are rejected
before table assembly or output. Remove these options rather than clipping
validated, representable physical coefficients. The rejection also covers the
seed data, even when no chain block is emitted; exempting only the appended
chain or star tables could leave them inconsistent with the seed. Defaults are
unchanged. For non-RKPW generation, the legacy output-wide clipping remains:
`CHOP` zeros real or complex values with magnitude below `1e-12` and drops
imaginary components below that threshold; `EPSCLIP` zeros real or complex
values with magnitude below `1e-300`. Both thresholds can remove representable
double-precision values, not just numerical underflow.

### `data.in` And Symbolic Artifacts

The `GENERATE_TEMPLATE` option emits `data.in` and the Hamiltonian recipes
referenced by its `DIAG` lines. Run `instantiate` to evaluate the recipes
and external matrix placeholders and write `data`. In Mathematica templates,
the recipes and optional `basis`, `op.*`, and `opf*` files contain unversioned
Mathematica syntax whose ordering and expression form can vary with the
kernel version.

For a real single-channel SPSU2 template with `band=flat`, `instantiate`
resolves `gammaPolCh` from the hybridization parameters and `coefdelta`
from the real `bcsgap` or `bcsgap1` value. The generated `Z` block carries the same
constant pairing on all sites and zero anomalous hopping.

With `options=GENERATE_TEMPLATE`, `nrginit++` writes a version-9 `data.in`
with a leading `# nrginit++ QS SIAM` marker. The `DIAG` lines reference
`ham_Q.SS` recipes for sectors labeled by `(Q, 2S+1)`. The recipes use
`U`, `delta` (or `eps` for `variant=EPS`), and the hybridization amplitude derived from `Gamma`,
`bandrescale`, and the discretization correction. They also use `zeta0`
for the scaled bath onsite energy at site zero when the template has the
`# nrginit++ symbolic bath onsite` marker and a band other than the flat one
(whose onsite energies vanish). Templates of several channels write one `f`
block per channel, use `pairing0ch1`, `pairing0ch2`, ... for the
per-channel gaps (one `pairing0` with mirror symmetry), and `gammaPolch1` to
`gammaPolch3` for the legacy per-channel hybridizations.
A complex template has a `# COMPLEX` header line. Its recipes write complex
numbers as `Complex[re, im]` and split each term with a symbolic coefficient
`f` that can be complex into `Re[f]` and `Im[f]` parts with Hermitian
matrices; its inline operator matrices use `(re,im)` entries, as in `data`.
Native templates can contain an `ENERGY_OFFSET` scalar recipe following
`# SCALE`. It contributes to the physical ground energy in the `e` block
but is evaluated separately from the Hamiltonian matrices, preserving
small excitation energies in the presence of a large uniform shift.
For example, the impurity term $\delta\thinspace n_d+\frac{U}{2}(n_d-1)^2$ contains the constant $U/2$, and
the template has the line `ENERGY_OFFSET 0 + (1) * U * 0.5`. The energies of the empty and of the doubly
occupied level in the matrices are then $0$ and $2\delta$. The templates of `nrginit`
have no such line and contain the constant in the matrices.
Such templates require an `instantiate` version supporting this directive.
With `--seed-vectors`, `seed.vec` then has a `values complex` line and lists
the real and imaginary part of each component. The inline `f`, `s`,
`d`, and `t` blocks use the basis before diagonalization. Each `op.NAME`
companion lists the observable's matrices with the relevant sector labels.
For a doublet or triplet the label is the ordered pair of bra and ket sectors.
`instantiate` uses the current `param` to compute the chain length and
seed energy scale for `data`.

Native single-channel QS templates for a spinful dot and localized spin
use a `# nrginit++ QS local spin model` marker. They use the same sector
and companion layouts. The local couplings are numerical in the recipes.
For an `asymode` chain, `instantiate` evaluates `hybridization`
as $\sqrt{\theta/\pi}$ using the integrated hybridization weight
$\theta$, and reads `zeta0` from the generated Wilson chain.

Native SPSU2 one-mode phonon templates use a `# nrginit++ SPSU2 phonon model`
marker and `ham_SS` recipes. The model's `omega` and `g` values and the
site-zero pairing coefficient `pairing0` remain symbolic until instantiation.

### `mmalog`

`mmalog` records initializer progress, paths, Mathematica messages, generated
expressions, and timings after the log is opened. Early launcher and parser
messages can remain console-only. The content is intended for troubleshooting,
not machine parsing.
