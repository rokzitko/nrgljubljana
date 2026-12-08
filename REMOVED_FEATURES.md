# Removed Features

This document records removals of deprecated or obsolete features, newest first.
Dates use `YYYY-MM-DD` and identify when the feature was removed.

## 2026-12-08: ONE/SDSCORRECT Model Variant

- The Mathematica initializer now rejects `model=ONE` with `variant=SDSCORRECT`. Its `-H0` reversed the onsite energy and pairing at Wilson site zero but not on subsequent sites.
- Use `ONE/SDS` for the same real hopping terms with the correct bath sign, or `ONE/COMPLEXSDS` for complex hopping with independent channel couplings. Regenerate affected seeds and rerun calculations.

## 2026-12-03 Initializer Settings

- Removed `shift0`. Set the site-zero onsite energy in a manual `zeta` table or include the term in a local model. Regenerate the seed when changing this energy.
- Removed `nrxi`. Set the chain length with `Nmax` or `Tmin` and use `mMAX` to control the number of star shells.
- Removed initializer `band=adapt`. Use `band=asymode` with fixed-mesh `FSOL` tables, or run the standalone `adapt` and `nrgchain` tools to generate an adaptive chain and import it with `band=manual` and `tri=manual`.
- Removed `options=TEMPLATE`. Generate symbolic bundles with `options=GENERATE_TEMPLATE` and evaluate them with `instantiate`. The reader also opens archived bundles.
- Removed `options=MPVCSLOW`. Omit the token to use the standard matrix construction.

## 2026-11-29: SPSU2T, QSC3, And SPSU2C3 Symmetry Types

- Removed the symmetry types `SPSU2T` (spin SU(2) x orbital SO(3), three channels, superconducting), `QSC3` (charge, spin SU(2), and C<sub>3</sub> rotations of three channels), and `SPSU2C3` (spin SU(2) and C<sub>3</sub> rotations, superconducting) from the solver and from `nrginit`, together with their Mathematica coefficient tables. `symtype=SPSU2T`, `QSC3`, or `SPSU2C3` is rejected as an unknown symmetry type by both.
- Use `SPSU2` or `SPU1` (superconducting baths) and `QS` (charge-conserving problems) with three channels instead; these types generate their coefficient tables at run time for any number of channels. For an orbital triplet without pairing, `QST`, `QSTZ`, and `QSZTZ` remain available.

## 2026-11-28: Unitary v2 And Density v3 Checkpoints

- Checkpoint archives store matrices as contiguous blocks (unitary format v3, density format v4). Archives written by earlier versions (unitary v2, density v3) are rejected as unsupported.
- There is no migration: start a resumable calculation with a fresh checkpoint directory.

## 2026-11-28: Partial-Diagonalization Restarts

- Removed the parameters `restart` and `restartfactor`. A step with partial diagonalization (`dsyevr` or `zheevr` with `diagratio<1`) no longer restarts with a larger `diagratio` when too few states were computed. It first computes all eigenvalues, determines the truncation, and then computes in each subspace the fraction `diagratio` of the eigenpairs or the number of states the truncation retains, whichever is larger.
- Remove `restart` and `restartfactor` from parameter files; they are now reported as unused settings. Results from the retained states are unchanged. `td` is now computed from all eigenvalues of each step and equals the result of a full diagonalization. `annotated.dat`, which lists the computed states, can differ from runs that restarted, since a restart used the larger `diagratio` in every subspace.

## 2026-11-28: Spin-Summed QSZTZ Doublet Spectra

- `QSZTZ` doublet spectra (`specd`, `specgt`, `speci1t`, `speci2t`) are computed per spin, as for `QSZ`. A spectrum name without the `-u` or `-d` suffix, such as `specd=A-A`, is rejected with an error for `QSZTZ` and for all other symmetry types with spin-resolved spectra (previously such a name produced no output for these types).
- Request `specd=A-A-u A-A-d` instead; the output files are `spec_<algorithm>_dens_A-A-u.*` and `spec_<algorithm>_dens_A-A-d.*`. Their sum is the spin-summed spectral function.

## 2026-11-28: Doublet Transfer-Mask Environment Variables

- Removed the solver environment variables `NRG_QSTZ_TRANSFER_MASK` and `NRG_QSZTZ_TRANSFER_MASK`. The solver no longer reads them.
- Set `doublet_transfer_mask=true` in the `[param]` block instead. It selects the same restriction for `QSTZ` and `QSZTZ` and is ignored by other symmetry types.

## 2026-11-26: Obsolete Numerical Helpers And Floquet Diagnostic Field

- Removed the old trapezoidal integration headers for `adapt` and `nrgchain`. Both tools use `TabulatedDensity` for integration.
- Removed unused eigenvalue, coefficient, occupation-factor, Matsubara, and quadrature helpers.
- Removed the always-NaN `c_shift` field from the verbose Floquet report. Use the `Clw` line in the console output to read the shift applied to the ranking criterion.

## 2026-11-25: Older Restart Checkpoint Formats

Restart requires unitary v2 and density v3 headers. There is no migration:
use a fresh checkpoint directory if a unitary archive has an unsupported
format. With a compatible unitary chain, `nrg` rebuilds incompatible density
files as needed.

## 2026-10-09: Obsolete Mathematica Chain Backends

- Removed the `tri=orth`, `tri=nambu`, `tri=sc`, and `tri=sc2` selectors and their implementations from the Mathematica initializer. These selectors now produce an unknown-backend error.
- Removed the dependent energy-dependent DMFT pairing interface (`dmftscdelta`, `dg`, and `dgminus`).
- For scalar chain reconstruction, use `tri=old` or `tri=rkpw`. Energy-dependent pairing requires an external chain generator and manual coefficient input; scalar reconstruction is not an equivalent replacement.
- Constant `bcsgap` pairing, `manual_nambu`, `manual_nambu_new`, superconducting symmetries, and the separate `band=nambu` and `chain_gauge=nambu` settings are unaffected. C++ runtime behavior and data formats are unchanged.
