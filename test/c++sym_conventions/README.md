# Cross-symmetry convention tests

Each group of cases solves one physical problem with several symmetry types. All cases of a group share the same
references for the symmetry-independent outputs (`custom`, `customfdm`, `tdfdm`); `td` contains symmetry-specific
columns and has a per-case reference. The groups fix the conventions described in
`docs/docs/symmetry-framework.md` ("Conventions Shared By All Symmetry Types").

| Group | Symmetry types | Problem | Reference values from |
| --- | --- | --- | --- |
| `conv_pairing_1ch_*` | SPSU2, SPU1, SPZ4, P, NONE | Clean SC chain, `bcsgap=0.1+0.1i` | SPSU2 |
| `conv_pairing_2ch_*` | SPSU2, SPU1, SPZ4, P, NONE, PP | Two clean SC chains, `bcsgap1=0.1+0.1i`, `bcsgap2=0.2-0.05i` | SPSU2 |
| `conv_pairing_2ch_equal_*` | SPSU2, SPSU2LR, SPU1LR | Two clean SC chains, `bcsgap=0.1+0.1i` | SPSU2 |
| `conv_pairing_kappa_*` | SPSU2, SPU1 | Complex hopping, complex pairing and anomalous hopping (hand-edited tables in `coefficients`) | `../c++sym_spsu2/spsu2_kappa+eps+t-complex1` |
| `conv_polarized_1ch_*` | QSZ, U1, SPU1, QSZ4, SPZ4, P, NONE | SIAM, `polarized=true`, spin-dependent particle-hole asymmetric bath | QSZ |
| `conv_polarized_2ch_*` | QSZ, U1, QSZ4, P, NONE, PP | Two clean chains, `polarized=true`, spin-dependent particle-hole asymmetric bath | QSZ |
| `conv_unpolarized_1ch_*`, `conv_polarized_symmetric_1ch_*` | QS, P (unpolarized); QSZ, P, NONE (`polarized=true`) | SIAM, spin-independent particle-hole asymmetric bath | QS |
| `conv_3ch_*` | QS, QSZ, U1, SPU1, QSZ4, SPZ4, P | Three clean chains, particle-hole asymmetric bath | QS |
| `conv_pairing_3ch_*` | SPSU2, SPU1, SPZ4 | Three clean SC chains, `bcsgap=0.1+0.1i` | SPSU2 |
| `conv_doublet_1ch_*` | NONE, P | SIAM, spectral function of the doublet operator `A_d_1` | NONE |
| `conv_substeps_2ch_*` | QS, QSZ, U1, SPSU2, SPU1, QSZ4, SPZ4, P, NONE | Two-channel SIAM, interleaved diagonalization (`substeps=true`), particle-hole asymmetric bath | QS |
| `conv_iso_2ch_*` | QS, ISO | Particle-hole symmetric Anderson impurity coupled to two channels with different hybridizations (`model.m`); `A_d` spectral function | QS |
| `conv_iso2_2ch_*` | QS, ISO2 | Two particle-hole symmetric Anderson impurities in series between two channels (`model.m`, the impurities on opposite sublattices); `A_d` spectral function | QS |
| `conv_isosz_2ch_*`, `conv_isosz_3ch_*` | QSZ, ISOSZ | Particle-hole symmetric Anderson impurity in a field `B`, coupled to two (three) channels (`model.m`); spin-resolved `A_d` spectral functions | QSZ |
| `conv_iso2lr_2ch_*` | QS, ISO2, ISO2LR | As `conv_iso2_2ch_*` with equal hybridizations (mirror symmetric, `lrchain`); spectral function of the mirror-even doublet `A_lr` = $(d+a)/\sqrt{2}$ (`modeloperators.m`) | QS |
| `conv_lr_2ch_*` | QS, ISO, ISOLR, QSLR | Particle-hole symmetric Anderson impurity between two equal channels (`model.m`, `lrchain`); `A_d` spectral function | QS |
| `conv_lr_field_2ch_*` | QSZ, ISOSZ, ISOSZLR, QSZLR | As `conv_lr_2ch_*` in a field `B`; spin-resolved `A_d` spectral functions | QSZ |
| `conv_orbital_3ch_*` | QSTZ, QST, QJ | Three equal clean channels with orbital charges $+1, 0, -1$ (`model.m`; QST: `QSTbasis.m`, `one_site_basis.dat`), two steps without truncation (QS gives the same results, but takes about ten minutes) | QSTZ |
| `conv_spinless_3ch_*` | SL, SL3 | Three clean channels of spinless fermions; global operators `Qtot`, `N1`, `N2`, `N3` (`modeloperators.m`) | SL |
| `conv_substeps_sc_2ch_*` | SPSU2, SPU1 | As `conv_substeps_2ch_*` with SC baths, `bcsgap=0.1`; agrees with ordinary NRG (`substeps=false`), since nothing is truncated | SPSU2 |
| `conv_polarized_substeps_2ch_*` | QSZ (`QSZref`: without substeps); QSZ, U1, SPU1, QSZ4, SPZ4, P, NONE (with substeps) | Two-channel SIAM with a different hybridization for each channel and spin, `polarized=true`, impurity field | QSZ without substeps |
| `conv_globalop_1ch_*` | QSZ, U1, QSZ4 | SIAM with a local field (`siamB.m`), global operator `SZtot` (`modeloperators.m`) | QSZ |
| `conv_aniso_sc_1ch_*` | P, SPZ4 | Spin-1 Kondo impurity (`variant=ANISONEW`) with $D$, $E$, and $B$ in a SC bath; correlator of $S_x$ | P |
| `conv_aniso_1ch_*` | U1, QSZ4 | As `conv_aniso_sc_1ch_*`, normal bath | U1 |
| `conv_spinresolved_sc_1ch_*` | SPU1, SPZ4 | SIAM in a SC bath with an impurity field (`variant=MAGFIELD`); spin-resolved `A_d` spectral functions | SPU1 |
| `conv_spinresolved_1ch_*` | QSZ, QSZ4 | As `conv_spinresolved_sc_1ch_*`, normal bath | QSZ |
| `conv_spinresolved_3ch_*` | QSZ, QSZTZ (impurity charge $T_z=0$), QSZTZ1 ($T_z=+1$) | Three-channel SIAM in a field, impurity coupled to one channel; spin-resolved `A_d` spectral functions | QSZ |
| `conv_doublet_3ch_*` | QS, QSTZ1 ($T_z=+1$) | As `conv_spinresolved_3ch_*` without the field; `A_d` spectral function | QS |
| `conv_rungs_2ch_*` | QS, QSZ, QSZpol (`polarized=true`, equal tables for both spins) | Two-channel SIAM with channel-mixing (`rungs=true`) terms, impurity coupled to channel 0, `B=0`; chain from files (`tri=manual`), truncation by `keepenergy` | QSZ |
| `conv_rungs_spinflip_2ch_*` | QSZ, `polarized=true` | As `conv_rungs_2ch_*` with a field `B` and spin-dependent rung coefficients; `Bflip` has `-B` and the rung tables of the two spins exchanged, so its spin-up and spin-down spectra are those of `B` exchanged | `B` |
| `conv_rungs_u0_2ch_*` | QSZ (`aa`, `bb`), QSZ `polarized=true` (`ab`) | `U=0`, no truncation: the two spins decouple, so the spin-up spectrum of `ab` (rung coefficients `a` for spin up, `b` for spin down) equals that of `aa`, and its spin-down spectrum that of `bb` | `aa`, `bb` |

What the groups check:

- **Channel number.** The coefficient tables of NONE, P, U1, QSZ, SPU1, QSZ4, and SPZ4 (`c++/abelian_shell.hpp`) and
  of QS and SPSU2 (`c++/su2_shell.hpp`) are generated at run time for any number of channels; the three-channel
  groups compare the abelian and the SU(2) constructions. The NONE cases with three channels are omitted for their
  run time.
- **Interleaved diagonalization.** With `substeps=true` one channel is added per step; the coefficient tables are
  those of a one-channel shell, applied to the active channel. Without truncation, the last step of interleaved and
  ordinary NRG diagonalizes the same Hamiltonian, so the FDM results agree exactly; `conv_polarized_substeps_2ch_*`
  uses this to check spin-polarized chains with substeps against ordinary NRG. Only `customfdm` and `tdfdm` are
  shared in this group, since `custom` and `td` have one row per (sub)step.
- **Z<sub>4</sub> spin label.** `SPZ4` and `QSZ4` conserve $2S_z$ only modulo 4 (see
  `docs/docs/symmetry-framework.md`). Without rhombic anisotropy they are compared with `SPU1` and `QSZ`, with it
  (`conv_aniso_*`) with `P` and `U1`. There the operator $S_x$, which changes $2S_z$ by $\pm 2$, is of type `t`
  (`spect`, output `spin_FDM_dens_SX-SX.dat`) instead of a singlet (`specs`, output `corr_FDM_dens_SX-SX.dat`); the
  two files share the reference data. `custom` and `customfdm` contain $\langle S_x\rangle$ only for `P` and `U1`
  and therefore have per-case references in these groups.
- **Global operators of spinless fermions.** The Mathematica tables of SL (three channels) contained `N1`, `N2`, `N3`
  three times and those of SL3 gave `Qtot` as $N - 9$ instead of $N - 3$; `conv_spinless_3ch_*` checks the runtime
  operators, which satisfy `Qtot` = `N1` + `N2` + `N3`.
- **Fermion sign in operator recalculation.** A fermionic operator of the previous sites acquires the sign
  (-1)^n of the occupation n of the added site. The P and ISOLR doublet tables generated with Mathematica lacked
  this sign; for ISOLR this made the `A_d` spectral function wrong (`conv_lr_2ch_*`).
- **Mirror parity in ISO2LR.** With the two channels on opposite sublattices, the mirror operator anticommutes with
  the isospin ladder operators, and the parity of a multiplet (that of its highest weight) composes as
  $P = P' p\thinspace(-1)^{I'+i-I}$. The Mathematica ISO2LR tables used $P = P' p$; their coefficients are correct, but the
  Hamiltonian coupled the wrong ancestor subspaces, so the energies and all results were wrong (`conv_iso2lr_2ch_*`;
  the references of `test/c++sym_all/legacy_iso2lr` were regenerated). An even doublet operator connects
  $I_2 = I_1 + 1/2$ with the opposite parity.
- **Spin labels of the U1 hopping.** U1 stores f^dag_up in block 0 and f^dag_down in block 1 of `<||f||>`. Without
  spin polarization the previous code paired these blocks with the opposite spin of the added site, which is a
  spin relabeling of the bath sites: impurity quantities were unaffected, but the bath part of global operators such
  as `SZtot` was wrong.

- **Pairing phase.** The pairing term of the sites added in the C++ iteration must have the same phase convention as
  the pairing term of the initial sites set up by `nrginit`. With a uniform complex gap, the expectation values of the
  isospin components of the first chain site obey
  $\langle I_y\rangle/\langle I_x\rangle = -\mathrm{Im}\thinspace\Delta / \mathrm{Re}\thinspace\Delta$
  in each channel. The SPSU2 phase convention is validated by exact diagonalization in
  `../c++sym_spsu2/*/ref.nb`. An opposite convention for the added sites changes the relative phase of neighbouring
  pairing terms and hence all observables, including the energies in `tdfdm`.
- **On-site energy.** The polarized on-site term $\sum_\sigma \zeta_\sigma (n_\sigma - 1/2)$ must agree with the
  unpolarized $\zeta (n - 1)$. A different average-occupancy subtraction shifts all energies of a shell by a constant:
  expectation values, `C_fdm`, and `S_fdm` are unchanged, but `E_fdm` and `F_fdm` (absolute energies) are not. The
  particle-hole asymmetric bath (`band=dmft` with an energy-dependent `gamma`) makes $\zeta_n \neq 0$, so the offset
  is visible; for a particle-hole symmetric bath, or with `globalh` alone, $\zeta_{n\uparrow}+\zeta_{n\downarrow}=0$
  and the test would not discriminate.

The cases need `SYM_ALL`. Run them with

```sh
ctest --test-dir build -L '^conventions$' --output-on-failure --no-tests=error
```

## Regenerating the input data

The `data` files were generated with `nrginit` from each case's `param` and Mathematica files (`customoperators.m` for
the two-channel pairing cases, which defines the isospin operators `Ix_f1`, `Iy_f1` of the second channel; the model
`siamB.m` and `modeloperators.m` for the global-operator cases and `conv_spinless_3ch_*`; `model.m` and the chain tables
`xi*.dat`, `zeta*.dat`, `xiR*.dat`, `zetaR*.dat` (`tri=manual`) for `conv_rungs_*`; `model.m` for `conv_iso_2ch_*`,
`conv_iso2_2ch_*`, `conv_iso2lr_2ch_*` (with `modeloperators.m`, which defines `A_lr`), `conv_isosz_*`, `conv_lr_2ch_*`, and `conv_lr_field_2ch_*` (which set the sublattice `nnop` of the
impurities explicitly: `def2ch` places `d[]` on the sublattice of the first chain sites), for `conv_orbital_3ch_*` (with
the QST basis files `QSTbasis.m` and `one_site_basis.dat`), and for the three-channel doublet cases, with
`modeloperators.m` (impurity spin `SZdz`) for `conv_spinresolved_3ch_*`). For the `conv_pairing_kappa_*` cases, the
Wilson-chain blocks are then replaced by `coefficients`. To regenerate (requires Mathematica):

```sh
test/c++sym_conventions/generate            # all cases
test/c++sym_conventions/generate CASE...    # selected cases
```

The script uses the repository initializer. Set `NRG_MATH_KERNEL` to select a
Wolfram kernel. The references are not regenerated by this script.

## Adding a symmetry type

To check a new symmetry type against an existing group, add a case directory with the group's `param` (changing only
`symtype`, and adding `bcsgap=0` where `nrginit` requires a pairing definition), list it in `simple_tests`, run
`generate CASE`, copy the shared references of the group, and add the `td` reference from the new run.
