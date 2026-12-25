# Choosing A Symmetry Type

The symmetry type, `symtype` in `param`, determines the quantum numbers that label the invariant subspaces. Use the largest symmetry
that the complete Hamiltonian conserves, including the impurity, bath, coupling,
and any field, anisotropy, or pairing term. With a larger symmetry the states are grouped in
larger multiplets, so that the matrices are smaller and the diagonalization is faster.

`nrginit++` stops with `H does not conserve ...` if a matrix element of the
seed Hamiltonian that the symmetry forbids exceeds $10^{-12}$ of the largest one. The message does not name the term;
remove terms one by one to find it. For some built-in models the message names the parameter, e.g. `QS MAGFIELD requires B=0`. The check uses the parameters of this run, so `QS` is accepted for a model with a field only as long as `B=0`. `nrginit++` does not report that the Hamiltonian has a larger symmetry than the selected one.

`nrginit` does not check all terms of a custom model. Verify their symmetry yourself:
matrix elements between different subspaces are omitted without a message.

## By Physical Problem

| Problem | Normal bath | Superconducting bath |
| --- | --- | --- |
| Spin-rotation invariant (no field, no anisotropy) | `QS` | `SPSU2` |
| Magnetic field along $z$, spin-polarized bath, XXZ exchange, axial anisotropy $D S_z^2$ | `QSZ` | `SPU1` |
| Rhombic anisotropy $E(S_x^2-S_y^2)$, with $D$, $B_z$ | `QSZ4` | `SPZ4` |
| Arbitrary spin terms (transverse fields, spin-orbit coupling without $J$ conservation) | `U1` | `P` (or `NONE`) |
| Particle-hole symmetric problems | `ISO`, `ISO2` (with spin SU(2)), `ISOSZ` (with $S_z$), `SU2` (isospin only) | |
| Kondo model with equivalent particle-hole-symmetric channels | `SP2KSU2` (isotropic), `SP2KSZ` (axial) | |
| Same bath, [rhombic anisotropy or transverse field](howto-multichannel.md#rhombic-anisotropy-and-transverse-fields) | `SP2KX4`, `SP2KY4`, `SP2KZ4` (one conserved $\pi$ rotation), `SP2K` (unrestricted spin) | |
| Kondo model with [group-dependent exchange](howto-multichannel.md#groups-of-equivalent-channels) | `SP2KGSU2` (isotropic), `SP2KGSZ` (axial) | |
| Two channels with left-right mirror symmetry | `QSLR`, `QSZLR`, `ISOLR`, `ISO2LR`, `ISOSZLR` | `SPSU2LR`, `SPU1LR` |
| Two channels with separately conserved charges or isospins | `DBLQSZ`, `DBLSU2`, `DBLISOSZ` | `PP` (fermion parity of each channel) |
| Three channels forming an orbital triplet | `QST` (orbital SU(2)), `QSTZ` ($T_z$), `QSZTZ` ($S_z$ and $T_z$) | |
| Three channels with total angular momentum $J$ conserved | `QJ` | |
| Spinless fermions | `SL`, `SL3` | |

For a [spin Kondo impurity with symplectic symmetry](howto-multichannel.md#kondo-model-with-symplectic-symmetry),
generate `data` with `instantiate --sp2k-kondo`. The `SP2K` family requires
particle-hole-symmetric normal baths and does not support pairing.

The superconducting types do not conserve charge; their pairing term is described in
[Superconducting baths](howto-superconducting.md). For anisotropic spins see
[Magnetic anisotropy](howto-anisotropy.md), and for several bath channels [Multi-channel problems](howto-multichannel.md).

## Capabilities

For a spinful Anderson impurity, `Q` is the charge relative to half filling.
`SS` and `II` give the spin and isospin multiplicities $2S+1$ and $2I+1$.
`SSZ` labels the spin projection $S_z$. In `QSZ4` and `SPZ4`, the conserved
spin quantum number is $2S_z\bmod 4$. See [quantum-number labels](symmetry-framework.md#quantum-number-labels)
for the encoding in output files.

The table gives the capabilities of the solver. The bands and values of `Ninit` with which
`nrginit++` can generate a seed for each type are in a
[separate table](initializer-parameters.md#bands-and-symmetries-supported-by-nrginit).

| Type | Quantum numbers | Channels | `substeps` | `polarized` | Pairing | Spin-resolved spectra | Build |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `QS` | `Q`, `SS` | ≥1 | yes |  |  |  | basic |
| `QSZ` | `Q`, `SSZ` | ≥1 | yes | yes |  | yes | basic |
| `ISO` | `II`, `SS` | ≥1 |  |  |  |  | `SYM_MORE` |
| `ISO2` | `II`, `SS` | 1–2 |  |  |  |  | `SYM_MORE` |
| `ISOSZ` | `II`, `SSZ` | ≥1 |  |  |  | yes | `SYM_MORE` |
| `SP2KSU2` | `SS`, `a1`, …, `ak` | 1–6 |  |  |  |  | `SYM_MORE` |
| `SP2KGSU2` | `SS`, Dynkin labels by group | 1–6 |  |  |  |  | `SYM_MORE` |
| `SP2KGSZ` | `SSZ`, Dynkin labels by group | 1–6 |  |  |  | spin-up component | `SYM_MORE` |
| `SP2KSZ` | `SSZ`, `a1`, …, `ak` | 1–6 |  |  |  | component given by the operator | `SYM_MORE` |
| `SP2K` | `a1`, …, `ak` | 1–6 |  |  |  |  | `SYM_MORE` |
| `SP2KX4`, `SP2KY4`, `SP2KZ4` | `R4`, `a1`, …, `ak` | 1–6 |  |  |  |  | `SYM_MORE` |
| `SPSU2` | `SS` | ≥1 | yes |  | yes |  | `SYM_MORE` |
| `SPU1` | `SSZ` | ≥1 | yes | yes | yes | yes | `SYM_MORE` |
| `DBLQSZ` | `Q1`, `Q2`, `SSZ` | 2 |  |  |  | yes | `SYM_ALL` |
| `DBLSU2` | `II1`, `II2` | 2 |  |  |  |  | `SYM_ALL` |
| `DBLISOSZ` | `II1`, `II2`, `SSZ` | 2 |  |  |  | yes | `SYM_ALL` |
| `ISOLR` | `II`, `SS`, `P` | 2 |  |  |  |  | `SYM_ALL` |
| `ISO2LR` | `II`, `SS`, `P` | 2 |  |  |  |  | `SYM_ALL` |
| `ISOSZLR` | `II`, `SSZ`, `P` | 2 |  |  |  | yes | `SYM_ALL` |
| `NONE` | `x` | ≥1 | yes | yes | yes |  | `SYM_ALL` |
| `P` | `P` | ≥1 | yes | yes | yes |  | `SYM_ALL` |
| `PP` | `Pa`, `Pb` | 2 |  | yes | yes |  | `SYM_ALL` |
| `SL` | `Q` | ≥1 |  |  |  |  | `SYM_ALL` |
| `SL3` | `Q1`, `Q2`, `Q3` | 3 |  |  |  |  | `SYM_ALL` |
| `SPSU2LR` | `SS`, `P` | 2 |  |  | yes |  | `SYM_ALL` |
| `SPU1LR` | `SSZ`, `P` | 1–2 |  |  | yes | yes | `SYM_ALL` |
| `SU2` | `II` | ≥1 |  |  |  |  | `SYM_ALL` |
| `QSLR` | `Q`, `SS`, `P` | 2 |  |  |  |  | `SYM_ALL` |
| `QST` | `Q`, `SS`, `T` | 3 |  |  |  |  | `SYM_ALL` |
| `QSTZ` | `Q`, `SS`, `TZ` | 3 |  |  |  |  | `SYM_ALL` |
| `QSZTZ` | `Q`, `SSZ`, `TZ` | 3 |  |  |  | yes | `SYM_ALL` |
| `QSZLR` | `Q`, `SSZ`, `P` | 2 |  |  |  | yes | `SYM_ALL` |
| `QJ` | `Q`, `JJ` | 3 |  |  |  |  | `SYM_ALL` |
| `U1` | `Q` | ≥1 | yes | yes |  |  | `SYM_ALL` |
| `QSZ4` | `Q`, `SSZ` (mod4) | ≥1 | yes | yes |  | yes | `SYM_ALL` |
| `SPZ4` | `SSZ` (mod4) | ≥1 | yes | yes | yes | yes | `SYM_ALL` |

- **Channels** are counted with `substeps=false`. For $K$ channels the added
  sites have $4^K$ states with spin and $2^K$ in the spinless case.
- **`substeps`:** interleaved diagonalization, one channel per step.
- **`polarized`:** spin-dependent Wilson chains (separate coefficients for spin up and down).
- **Pairing:** onsite pairing in the bath (`bcsgap`); anomalous hopping (`kappa`) is supported by `SPSU2`, `SPU1`,
  `SPU1LR`, `SPZ4`, and `SPSU2LR`.
- **Spin-resolved spectra:** doublet spectra are computed per spin and requested as `specd=A-A-u A-A-d`.
- **Charge observables:** with an isospin symmetry `n_d`, `P0`, `P2` and other built-in charge operators are
  [not available](native-observables.md#occupations-and-charge).
- **Operators:** not every type supports [every kind of operator](native-observables.md#operator-types-and-symmetry-types). `PP` has no
  fermion spectra.
- **Build:** the [configure option](getting-started.md#configure-options) that includes the type. Both are `ON` by default; the types without
  an entry are always compiled.
- **Mixing options** require `substeps=false`. Use `rungs=true` for channel
  mixing with two-channel `QS` or `QSZ`, or `pol2x2=true` for spin mixing
  with `U1`. See the [order of the mixing tables](initializer-parameters.md#imported-coefficient-tables).

`nrg` checks the number of channels and the chain options before the calculation starts. `QST`, `QSTZ`, `QSZTZ`, and
`QJ` require [equal normalized bath chains](initializer-parameters.md#number-of-channels) for all three orbitals.
The build sets and the capabilities are defined in `c++/symmetries.def`.
