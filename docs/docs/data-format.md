# The data File And Templates

The initializers write the initial Hamiltonian (seed), the operators and the Wilson
chain to `data`, the input file of `nrg`. This page describes the blocks of that file and the
templates from which `instantiate` prepares it. The [output format reference](output-formats.md)
covers the results of the solver.

## The `data` File

`data` is a text file of whitespace-separated numbers. Its blocks have this order:

| Block | Content |
| --- | --- |
| `# ...` | [Header](#header) with the symmetry type |
| `#!9` | Version of the format |
| `channels Nmax subspaces` | Number of channels, last site of the Wilson chain, number of subspaces |
| (no tag) | [Energies](#energies-of-the-seed) of the seed for each subspace |
| `f` | [Operators of the last site](#operators-of-the-last-site-f) of each channel |
| `e` | [Ground-state energy](#ground-state-energy-e) of the seed |
| `s`, `d`, `t`, … | [Operators](#operators) requested with `ops` |
| `z`, `Z`, `X`, `T` | [Coefficients](#coefficients) of the Wilson chain |

The blocks after `f` can have any order. Lines that begin with `#` between the blocks are comments.
A `data` file for the Anderson model in `QS` with `Nmax=5` begins with

```text
# Input file for NRG Ljubljana
# symtype QS
#!9
1 5 6
# SCALE 1.0510537250399226
-2 1
1
0.72690333572491106
-1 2
2
0.19118993078488919 0.83447497276157723
```

and continues with four more subspaces. The first subspace has the charge $Q=-2$ and $2S+1=1$, and contains one state.

The file can be used only with `nrg` of the same release. Keep the original `param` and generate
`data` again when the model, the symmetry type, the operators, the discretization or the chain change. Do not edit the file by hand:
except for the symplectic types, `nrg` does not check the matrix elements.

### Header

`nrg` reads these comment lines:

| Line | Meaning |
| --- | --- |
| `# symtype QS` | Symmetry type. It must agree with `param`. |
| `# COMPLEX` | The file contains complex numbers, written as `(real,imag)`. `nrg` then uses complex arithmetic. |
| `# impurity_entanglement orbital`, `# impurity_entanglement spin 2S` | Written with `impurity_entanglement=true`; `2S` is an integer. The operators for the [impurity entropy](native-observables.md#bare-impurity-operators) are included as `s` blocks. |
| `# sp_convention`, `# sp_groups` | Basis convention of the [symplectic types](#symplectic-types), and the ordered sizes of the channel groups. |

With another number after `#!` than 9, `nrg` stops. `Nmax` is the last site of each channel, also with `substeps=true`; `nrg` then
performs one iteration for each channel and site.

### Energies of the seed

Each subspace has a line with its quantum numbers in the [encoding of the symmetry type](#quantum-numbers-and-f-blocks), the number of states, and the energies in increasing order.
The number of states is that of multiplets, after a projection with `BASISRULE`.

The energies are measured from the ground state of the seed and divided by
the [scale](parameter-reference.md#energy-units) of the seed, `SCALE(Ninit)`, whose value is written for information in the line `# SCALE`. With
`data_has_rescaled_energies=false` they are in the unit of energy. For Floquet calculations the energies are not measured from the ground state, but keep the origin of the quasienergy.

### Operators of the last site: `f`

`f ch i` contains the matrix elements of the fermion operators at site `Ninit` of channel `ch`, which couple the seed to the next site.
Both indices start at zero. The [table below](#quantum-numbers-and-f-blocks) lists the blocks of each symmetry type. The format is common to all operators:

```text
f 0 0
6
2 1 1 2
-0.51298421111373549 -1.3178949879060997
```

After the name follows the number of matrices. Each matrix begins with the quantum numbers of the bra and of the ket subspace, here $(2,1)$ and $(1,2)$. The
rows are the states of the bra and the columns those of the ket, in the order of the energies.
Matrices that are not listed are zero.

The matrix elements are reduced with respect to each SU(2) symmetry. For an operator of spin $k$ (1/2 for fermions, 1 for spin triplets)
between multiplets of spin $S$ and $S'$

$$
\langle S m|T^{(k)}_ {q}|S' m'\rangle=\langle S' m';k q|S m\rangle\thinspace R_{SS'},
$$

and the file contains $R_{SS'}$. Triplets have the spherical components $T_{\pm1}=\mp S_\pm/\sqrt2$, $T_0=S_z$. The isospin and orbital factors are divided out in the same way.

### Ground-state energy: `e`

The energy of the ground state of the seed in the unit of energy, including the constant terms of the Hamiltonian. `nrg` adds it to
the total energy. It is zero for Floquet calculations. `nrginit++` separates the constants before the diagonalization, so a large
constant does not reduce the precision of the excitation energies.

### Operators

The first letter of the block is its type, and the name follows without a space: `sn_d` contains the singlet `n_d` and `dA_d` the doublet `A_d`.

| Tag | Operator | Used by |
| --- | --- | --- |
| `s` | singlet | `custom`, `specs`, `specchit` |
| `p` | singlet with odd parity | `specs` |
| `g` | global operator | `custom`, `specs`, `specchit` |
| `d` | doublet (fermion) | `specd`, `specgt`, `speci1t`, `speci2t` |
| `t` | spin triplet | `spect`, `specchit` |
| `5` | spin quintet in `SP2KSU2` and `SP2KGSU2` | `spect` |
| `o` | orbital triplet in `QST` | `specot` |
| `q` | quadruplet in `QJ` | `specq` |
| `r` | reduced tensor of a symplectic type | `specs`, `spect`, `specd`, `specgt` |

The operators and their names are defined in [Observables in nrginit++](native-observables.md). Their type depends on the symmetry type:

- In `U1`, `NONE`, `P`, `PP`, `SU2` and the DBL types the components of a spin are `s` blocks. In `QSZ4` and `SPZ4` `SX`, `SY`, `SP`, `SM`,
  `SXd`, `SYd`, `SPd` and `SMd` are `t` blocks, which connect subspaces whose spin labels differ by two modulo four. In `QSZ` and `SPU1` `SPd` and `SMd` are `t` blocks.
- A `d` block has the components of the `f` blocks, with one spin component for each name in the types with several blocks per channel.
- In the isospin types, an `s` block contains the matrix elements in the state of highest isospin projection. An operator such as
  `q_d^2` has the same value for all projections.
- `Himp`, `Hhyb` and `Hpot` are in the unit of energy.

With `BASISRULE` the matrices refer to the projected states. For
example, `projector1[d[]]` gives `n_d` equal to one and `A_d` equal to zero.

### Coefficients

Each table begins with its last index, followed by the coefficients from index zero. In the example above, `z` begins with

```text
z
5
0.5049098776218075
0.31801074955794711
```

All coefficients are in the unit of energy: the program that discretizes the band on
$[-1,1]$ multiplies them by `bandrescale` once, and coefficients
[imported from a table](initializer-parameters.md#imported-coefficient-tables) are
copied unchanged.

| Block | Tables in this order | Written for |
| --- | --- | --- |
| `z` | hoppings `xi`, where $\xi_n$ couples the sites $n$ and $n+1$; onsite energies `zeta` | all calculations except `tri=none` |
| `Z` | pairing `delta`; anomalous hoppings `kappa` | symmetry types with pairing |
| `X` | hoppings `xiR` and onsite energies `zetaR` between channels | `rungs=true` |
| `T` | `ep`, `em`, `u0p`, `u0m` of the discretized band | `tri=cpp` |

Each entry stands for one table per channel. With `polarized=true` the tables of all channels for spin up precede
those for spin down; with `pol2x2=true` follow those that mix the spins, up–down and down–up. With a bulk
field the hoppings for the two spins are equal and the onsite energies opposite.

The tables extend to `Nmax`. With `tri=cpp` those of `z` end at `Ninit`, and `nrg` calculates the chain from `T`.
With [`chain_file`](matrix-wilson-chains.md) `nrg` reads the coefficients from that file and
ignores those in `data`. The coefficients in `z` are real, also in complex calculations of `nrginit++`.

- `Z` always extends to `Nmax`. For a constant gap it contains `bandrescale * bcsgap` at each site and zero anomalous
  hoppings. For `model=ONE` with `variant=SDS` the two channels have gaps of opposite sign from site zero.
- `T` is in units of the half-bandwidth. The energies of the star are `ep` and `-em`; `u0p` and `u0m` are the
  amplitudes, whose squares are the weights of the intervals divided by their sum, for each table. `nrgchain` writes the same positive energies to `de_pos.dat` and `de_neg.dat`. For
  `band=dmft` with `discretization=Y` the energies are the mean energies of the intervals weighted with the hybridization function.
  For `band=asymode` without a gap an entry can have the opposite sign.
- With RKPW the coefficients have the precision of a `double`; further digits have no meaning. If the discretized band has only as many levels as the chain has sites, the last hopping is
  zero. A flat band without a field has onsite energies exactly equal to zero.
- Without RKPW, the options `CHOP` and `EPSCLIP` of `nrginit` replace all numbers in the file, also those of the seed, with a magnitude
  below $10^{-12}$ and $10^{-300}$, respectively, by zero. RKPW refuses both options.

## Quantum Numbers And `f` Blocks

`Q` is the charge relative to half filling. The [list of labels](symmetry-framework.md#quantum-number-labels) gives their definitions.
The change of a label is that from ket to bra.

| Symmetry type | Labels of a subspace | `f` blocks of channel `ch` |
| --- | --- | --- |
| `QS` | $Q$, $2S+1$ | `f ch 0`: creation operator |
| `SPSU2` | $2S+1$ | as `QS` |
| `QSZ` | $Q$, $2S_z+1$ | `f ch 0`: creation of spin up if the spin label changes by $+1$, of spin down for $-1$ |
| `SPU1` | $2S_z+1$ | as `QSZ` |
| `QSZ4` | $Q$, $(2S_z+1)\bmod 4$ | as `QSZ`, with changes of $1$ and $3$ modulo four |
| `SPZ4` | $(2S_z+1)\bmod 4$ | as `QSZ4` |
| `U1` | $Q$ | `f ch 0`: creation of spin up, `f ch 1`: of spin down |
| `NONE` | $0$ | `f ch 0` to `f ch 3`: creation of spin down, creation of spin up, annihilation of spin down, annihilation of spin up |
| `P`, `PP` | $+1$ for odd and $-1$ for even charge relative to half filling; for `PP` in each channel | as `NONE` |
| `SL` | number of electrons in the seed | `f ch 0`: creation of the spinless electron |
| `SL3` | number of electrons in each channel | as `SL`; the label of channel `ch` changes by one |
| `QST` | $Q$, $2S+1$, $T$ | `f 0 0`: creation operator of all three channels, a doublet in spin and a triplet in the orbital momentum |
| `QSTZ` | $Q$, $2S+1$, $T_z$ | `f 0 0`: all three channels; the change of $T_z$ selects the channel |
| `QSZTZ` | $Q$, $2S_z+1$, $T_z$ | as `QSTZ`, with the spin from the change of $2S_z+1$ |
| `QJ` | $Q$, $2J+1$ | `f 0 0`: creation operator with $j=1/2$, `f 1 0`: with $j=3/2$ |
| `ISO`, `ISO2` | $2I+1$, $2S+1$ | `f ch 0`: isospin doublet, see below |
| `ISOSZ` | $2I+1$, $2S_z+1$ | as `ISO`, with the spin from the change of $2S_z+1$ |
| `SU2` | $2I+1$ | `f ch 0`: isospin doublet with creation of spin up, `f ch 1`: of spin down |
| `DBLSU2` | $2I_1+1$, $2I_2+1$ | as `SU2`, with the isospin of channel `ch` |
| `DBLISOSZ` | $2I_1+1$, $2I_2+1$, $2S_z+1$ | `f ch 0`: as `ISOSZ`, with the isospin of channel `ch` |
| `DBLQSZ` | $Q_1$, $Q_2$, $2S_z+1$ | `f ch 0`: as `QSZ` |
| LR types | those of the type without LR, and the mirror parity $\pm1$ | those of the type without LR, for each channel |

The blocks `f 1 0` and `f 2 0` of `QST`, `QSTZ` and `QSZTZ`, and `f 2 0` of `QJ`, are present but have no matrices.

**Isospin.** The doublet consists of the creation operator, used if the isospin label of the bra is larger by one, and
the annihilation operator of the opposite spin with a sign that alternates along the chain, used if it is smaller by one. In `ISO2` the second channel has an additional sign.
In `DBLISOSZ` the Clebsch–Gordan factor is that of the isospin that changes.

**Mirror parity.** The `f` blocks of the LR types connect subspaces of equal and of opposite parity. In `ISO2LR` the parity is that of the state with the highest
isospin projection; lowering the projection by one changes it. The creation component of `A_lr` is even.

**Localized spins.** $S$ and $S_z$, and $T$ in `QST`, include the localized spins and orbital momenta, while $Q$, the isospin, the fermion parity and the mirror parity are those of the electrons.
In `SPSU2` an orbital degree of freedom increases the number of states in a subspace.

### Symplectic types

`instantiate` writes these seeds. The channels are equivalent: `f 0 0` is the only `f` block, and `z` contains the same hoppings and zero onsite energies for every channel.
With groups of channels there is one block `f g 0` for each zero-based group `g`.

| Type | Operators |
| --- | --- |
| `SP2KSU2` | spin tensors `tS_imp`, `5Q_imp`, `5X_imp`; bath tensors `rChannel_imp`, `rPotential_0`; fermions `df0`, `dT_imp` |
| `SP2KSZ` | `sSz_imp`, `sQzz_imp` |
| `SP2K`, `SP2KX4`, `SP2KY4`, `SP2KZ4` | the spin components that conserve the symmetry, `Qzz_imp` and `Rhombic_imp`, as `s` blocks. For the last three types the spin axis of `f 0 0` is the rotation axis of the symmetry. |
| `SP2KGSU2`, `SP2KGSZ` | `r` blocks for the fermions of each group |

[Operators defined in the model](sp2k-impurities.md) use the same tags. An `r` block contains twice the spin rank (or twice the component of the spin along the axis), the fermion
parity, the $k$ Dynkin labels and the number of copies, followed by one
list of matrices for each copy.

### Signs of the eigenvectors

`nrginit++` and `instantiate` fix the sign of each eigenvector of the seed so that the first of its largest
components is positive, or real and positive in complex calculations. All operators use these
eigenvectors. Within a degenerate level the eigenvectors remain arbitrary, and two numerical libraries can give different `data` files with the same
physical results. `nrginit` does not fix the signs.

## Templates: `data.in`

With `options=GENERATE_TEMPLATE` the initializers write `data.in` instead of `data`. The
[description of templates](nrginit-workflow.md#reusable-templates) explains their use. `data.in` has the blocks of `data`, but

- the energies of a subspace are replaced by a line `DIAG ham_...` with the name of a file, the recipe, which contains the matrix of the Hamiltonian with symbolic parameters;
- the operators are matrices in the basis before the diagonalization;
- the `e` block contains a placeholder, and the coefficients of the chain are absent.

For example, for the subspace $Q=-1$, $2S+1=2$ of the Anderson model:

```text
-1 2
2
DIAG ham_-1.2
```

with the recipe `{{0, hybridization}, {hybridization, -1 * U * 0.5 + delta}}`. `instantiate` calculates the chain and the scale from the current `param`, evaluates
the recipes, diagonalizes them, transforms the operators and writes `data`.

A template of `nrginit++` contains in addition

- a first line `# nrginit++ ...`, by which `instantiate` recognizes it: `QS SIAM`, `SPSU2 phonon model` for `SPSU2`, and `QS local spin model` for
  localized spins. The text does not name the model or the symmetry type; see `# symtype`. The second line `# nrginit++ symbolic bath onsite` means that
  the recipes can contain `zeta0`;
- `ENERGY_OFFSET` after `# SCALE`: the constant term of the Hamiltonian, which enters only the `e` block. For
  example, $\delta\thinspace n_d+\frac{U}{2}(n_d-1)^2$ contains the constant $U/2$, and
  the line is `ENERGY_OFFSET 0 + (1) * U * 0.5`. The energies of the empty and of the doubly
  occupied level in the matrices are then $0$ and $2\delta$;
- a line `# fixed` with the parameters that must be zero;
- a file `op.NAME` for each operator, with the pairs of quantum numbers (bra and ket, one subspace for a singlet) and the matrices as nested lists.

The recipes contain the model parameters, such as `U`, `delta` (`eps` for `variant=EPS`), `omega` and `g`, and these symbols:

| Symbol | Value |
| --- | --- |
| `hybridization` | hopping to site zero from `Gamma`, `bandrescale` and the correction of the discretization; for `band=asymode` $\sqrt{\theta/\pi}$ with the integrated weight $\theta$ |
| `gammaPolch1` to `gammaPolch3` | the same for each channel, from `Gamma1` to `Gamma3` if these are given with `band=flat` |
| `zeta0` | onsite energy of site zero (zero for a flat band) |
| `pairing0`, or `pairing0ch1`, `pairing0ch2`, … | pairing on site zero, for each channel unless there is mirror symmetry |

In a complex template (`# COMPLEX`) the recipes contain complex numbers as `Complex[re, im]`, and a coefficient
`f` that can be complex appears as `Re[f]` and `Im[f]` with Hermitian
matrices. The operators have entries `(re,im)`, as in `data`. `seed.vec`, written with `instantiate --seed-vectors`, then has a line `values complex` and
the real and imaginary part of each component.

A template of `nrginit` contains the recipes and the optional files `basis`, `op.*`, and `opf*` as
Mathematica expressions, whose form can depend on the version of the kernel. The coupling is `gammaPolCh[1]`, constants of the Hamiltonian remain in the matrices, and for `SPSU2` with one channel and `band=flat`
the pairing is `coefdelta`, calculated from `bcsgap` or `bcsgap1`.

## `mmalog`

`nrginit` writes its progress, paths, Mathematica messages, generated
expressions, and timings to `mmalog`. Messages from the time before the file is opened appear only on
the console.
