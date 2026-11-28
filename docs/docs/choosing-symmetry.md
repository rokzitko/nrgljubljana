# Choosing A Symmetry Type

The symmetry type (`symtype`) decides which quantum numbers label the invariant subspaces. Use the largest symmetry
that the complete Hamiltonian conserves: impurity, bath, coupling, and every field, anisotropy, or pairing term. A
larger symmetry gives more and smaller blocks, which makes diagonalization faster and the kept multiplets larger
for the same number of states. A term that breaks the chosen symmetry is not detected: the initializer builds and
diagonalizes the Hamiltonian separately in each invariant subspace, so the matrix elements of such a term between
different subspaces are silently lost.

## By Physical Problem

| Problem | Normal bath | Superconducting bath |
| --- | --- | --- |
| Spin-rotation invariant (no field, no anisotropy) | `QS` | `SPSU2` |
| Magnetic field along $z$, spin-polarized bath, XXZ exchange, axial anisotropy $D S_z^2$ | `QSZ` | `SPU1` |
| Rhombic anisotropy $E(S_x^2-S_y^2)$, with $D$, $B_z$ | `QSZ4` | `SPZ4` |
| Arbitrary spin terms (transverse fields, spin-orbit coupling without $J$ conservation) | `U1` | `P` (or `NONE`) |
| Particle-hole symmetric problems | `ISO`, `ISO2` (with spin SU(2)), `ISOSZ` (with $S_z$), `SU2` (isospin only) | |
| Two channels with left-right mirror symmetry | `QSLR`, `QSZLR`, `ISOLR`, `ISO2LR`, `ISOSZLR` | `SPSU2LR`, `SPU1LR` |
| Two channels with separately conserved charges or isospins | `DBLQSZ`, `DBLSU2`, `DBLISOSZ` | `PP` (fermion parity of each channel) |
| Three channels forming an orbital triplet | `QST` (orbital SU(2)), `QSTZ` ($T_z$), `QSZTZ` ($S_z$ and $T_z$) | `SPSU2T` |
| Three channels with total angular momentum $J$ conserved | `QJ` | |
| Three channels with $C_3$ rotation symmetry (complex data) | `QSC3` | `SPSU2C3` |
| Spinless fermions | `SL`, `SL3` | |

The superconducting types do not conserve charge; their pairing term is described in
[Superconducting baths](howto-superconducting.md). For anisotropic spins see
[Magnetic anisotropy](howto-anisotropy.md), and for several bath channels [Multi-channel problems](howto-multichannel.md).

## Capabilities

| Type | Quantum numbers | Channels | `substeps` | `polarized` | Pairing | Spin-resolved spectra | Data | Build |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `QS` | `Q`, `SS` | 1–4 | yes |  |  |  |  | basic |
| `QSZ` | `Q`, `SSZ` | ≥1 | yes | yes |  | yes |  | basic |
| `ISO` | `II`, `SS` | 1–3 |  |  |  |  |  | `SYM_MORE` |
| `ISO2` | `II`, `SS` | 1–2 |  |  |  |  |  | `SYM_MORE` |
| `ISOSZ` | `II`, `SSZ` | 1–2 |  |  |  | yes |  | `SYM_MORE` |
| `SPSU2` | `SS` | 1–3 | yes |  | yes |  |  | `SYM_MORE` |
| `SPU1` | `SSZ` | ≥1 | yes | yes | yes | yes |  | `SYM_MORE` |
| `DBLQSZ` | `Q1`, `Q2`, `SSZ` | 2 |  |  |  | yes |  | `SYM_ALL` |
| `DBLSU2` | `II1`, `II2` | 2 |  |  |  |  |  | `SYM_ALL` |
| `DBLISOSZ` | `II1`, `II2`, `SSZ` | 2 |  |  |  | yes |  | `SYM_ALL` |
| `ISOLR` | `II`, `SS`, `P` | 2 |  |  |  |  |  | `SYM_ALL` |
| `ISO2LR` | `II`, `SS`, `P` | 2 |  |  |  |  |  | `SYM_ALL` |
| `ISOSZLR` | `II`, `SSZ`, `P` | 2 |  |  |  | yes |  | `SYM_ALL` |
| `NONE` | `x` | ≥1 | yes | yes | yes |  |  | `SYM_ALL` |
| `P` | `P` | ≥1 | yes | yes | yes |  |  | `SYM_ALL` |
| `PP` | `Pa`, `Pb` | 2 |  | yes | yes |  |  | `SYM_ALL` |
| `SL` | `Q` | 1–3 |  |  |  |  |  | `SYM_ALL` |
| `SL3` | `Q1`, `Q2`, `Q3` | 3 |  |  |  |  |  | `SYM_ALL` |
| `SPSU2LR` | `SS`, `P` | 2 |  |  | yes |  |  | `SYM_ALL` |
| `SPSU2T` | `SS`, `T` | 3 |  |  | yes |  |  | `SYM_ALL` |
| `SPU1LR` | `SSZ`, `P` | 1–2 |  |  | yes | yes |  | `SYM_ALL` |
| `SU2` | `II` | 1–2 |  |  |  |  |  | `SYM_ALL` |
| `QSLR` | `Q`, `SS`, `P` | 2 |  |  |  |  |  | `SYM_ALL` |
| `QST` | `Q`, `SS`, `T` | 3 |  |  |  |  |  | `SYM_ALL` |
| `QSTZ` | `Q`, `SS`, `TZ` | 3 |  |  |  |  |  | `SYM_ALL` |
| `QSZTZ` | `Q`, `SSZ`, `TZ` | 3 |  |  |  | yes |  | `SYM_ALL` |
| `QSZLR` | `Q`, `SSZ`, `P` | 2 |  |  |  | yes |  | `SYM_ALL` |
| `QJ` | `Q`, `JJ` | 3 |  |  |  |  |  | `SYM_ALL` |
| `U1` | `Q` | ≥1 | yes | yes |  |  |  | `SYM_ALL` |
| `SPSU2C3` | `SS`, `C3` (mod3) | 3 |  |  | yes |  | complex only | `SYM_ALL` |
| `QSC3` | `Q`, `SS`, `C3` (mod3) | 3 |  |  |  |  | complex only | `SYM_ALL` |
| `QSZ4` | `Q`, `SSZ` (mod4) | ≥1 | yes | yes |  | yes |  | `SYM_ALL` |
| `SPZ4` | `SSZ` (mod4) | ≥1 | yes | yes | yes | yes |  | `SYM_ALL` |

- **Quantum numbers:** see [Quantum-number labels](symmetry-framework.md#quantum-number-labels) for their meaning
  and encoding.
- **Channels:** without `substeps`. "≥1" means any number: these types generate their coefficient tables at run
  time; the cost grows as $4^K$ states per step for $K$ channels.
- **`substeps`:** interleaved diagonalization, one channel per step.
- **`polarized`:** spin-dependent Wilson chains (separate coefficients for spin up and down).
- **Pairing:** on-site pairing in the bath (`bcsgap`); anomalous hopping (`kappa`) is supported by `SPSU2`, `SPU1`,
  `SPU1LR`, `SPZ4`, `SPSU2LR`, and `SPSU2T`.
- **Spin-resolved spectra:** doublet spectra are computed per spin and requested as `specd=A-A-u A-A-d`.
- **Data:** all other types work with real and with complex (`options=COMPLEX`) data.
- **Build:** types outside the basic set require `-DSYM_MORE=ON` or `-DSYM_ALL=ON`.
- **Channel mixing:** `rungs=true` is supported by `QS` and `QSZ` (two channels); the full $2\times 2$ spin structure
  of the chain (`pol2x2=true`) only by `U1`.

The table is generated from the registry `c++/symmetries.def`; `set_symmetry()` rejects unsupported combinations of
channels, `substeps`, and `polarized` before the calculation starts.
