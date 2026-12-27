# Removed Features

This document records removals of deprecated or obsolete features, newest first.
Dates use `YYYY-MM-DD` and identify when the feature was removed.
[`paramupdate`](tools/paramupdate/README.md) adapts old `param` files and reports removed settings.

## 2026-12-26: Default Model

- Removed the default `model=SIAM` of `nrginit++` and `nrginit`. Add `model=SIAM` to a `param` that relied on it. `instantiate` needs no `model`.

## 2026-12-26: Default Band Of `nrgchain`

- Removed the default `band=adapt` of `nrgchain` and, for templates of `nrginit`, of `instantiate`. Set `band=asymode` for a tabulated hybridization function or `band=flat`. A saved star (`nrgchain l`) needs no `band`.

## 2026-12-26: Default Temperature

- Removed the default value `T=0.001` of `nrg`. The solver stops if `finite`, `dmnrg`, `cfs`, `fdm`, one of their variants, `fdmexpv`, `tdnrg=initial` or `tdnrg_state=thermal` is set without `T`. Set `T=0.001` to reproduce a calculation that relied on the default.

## 2026-12-26: Model Parameters In `[param]` And Their Default Values

- `U`, `Gamma`, `delta` and `t` are read only from `[extra]`. `nrginit`, `nrginit++` and `instantiate` stop if one of them is in `[param]`. Move them to `[extra]`; if the file has none, add this section before `[param]`.
- Removed the default values `U=0.1`, `Gamma=0.1`, `delta=0` and `t=0`. The programs stop if the model contains a parameter that is not set. Set these values to reproduce a calculation that relied on them.
- The solver does not read these parameters. Existing `data` remain valid, and `nrg` accepts an old `param`.

## 2026-12-08: SDS Junction Gap Convention and ONE/SDSCORRECT

- `ONE/SDS` no longer reproduces the archived convention of equal gaps at site zero and opposite gaps only on later sites. Both initializers require opposite real gaps for the superconducting junction in the even/odd basis. Replace nonzero `bcsgap` with, for example, `bcsgap1=0.05` and `bcsgap2=-0.05`. Do not flip any entries in the generated `data` file.
- The Mathematica initializer rejects `ONE/SDSCORRECT`. Its `-H0` reversed the bath Hamiltonian of the **entire initial cluster** (site zero by default, including internal bath hoppings for `Ninit>0`), but not the sites subsequently added by the solver. Use `ONE/SDS` for symmetric leads with real hopping, or Mathematica's `ONE/COMPLEXSDS` for the physical-lead model with independent couplings and complex hopping. The latter uses `Gamma1`, `Gamma2`, and `phi` in `[extra]` and does not require opposite gaps.
- Regenerate affected seeds and rerun the solver. Do not reuse a Hamiltonian or operator cache from the old convention: omit `READHAM` and `READOPS`, and regenerate any template and its companion files together. See [clean regeneration](docs/docs/nrginit-legacy.md#working-directory-and-results).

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

Archives older than unitary v2 and density v3 were rejected from this date.
The formats required now are unitary v3 and density v4, see the entry of
2026-11-28. There is no migration: use a fresh checkpoint directory if a
unitary archive has an unsupported format. With a compatible unitary chain,
`nrg` rebuilds incompatible density files as needed.

## 2026-10-09: Obsolete Mathematica Chain Backends

- Removed the `tri=orth`, `tri=nambu`, `tri=sc`, and `tri=sc2` selectors and their implementations from the Mathematica initializer. These selectors now produce an unknown-backend error.
- Removed the dependent energy-dependent DMFT pairing interface (`dmftscdelta`, `dg`, and `dgminus`).
- For scalar chain reconstruction, use `tri=old` or `tri=rkpw`. Energy-dependent pairing requires an external chain generator and manual coefficient input; scalar reconstruction is not an equivalent replacement.
- Constant `bcsgap` pairing, `manual_nambu`, `manual_nambu_new`, superconducting symmetries, and the separate `band=nambu` and `chain_gauge=nambu` settings are unaffected. C++ runtime behavior and data formats are unchanged.
