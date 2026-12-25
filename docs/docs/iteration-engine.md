# Iteration Engine

This page breaks down the main forward iteration in terms of the actual coordination functions in `c++/core.hpp`.

## The Main Loop

The outer loop is `nrg_loop(...)` in `c++/core.hpp`.

At a high level it does:

```text
for each Step:
  iterate(...)
```

`Step` packages the current iteration index, energy scale, runtime mode, and convenience helpers used throughout the loop.

## One Iteration: `iterate(...)`

`iterate(...)` is the main coordinator for a single NRG step.

Its structure is:

1. construct `SubspaceStructure` from the previous `DiagInfo`
2. build a `TaskList` of nonempty sectors ordered by descending dimension and sector label
3. optionally persist structure information to HDF5
4. run diagonalization via `do_diag(...)`
5. with `adaptive_broadening=true`, propagate the $z$ derivatives of the Hamiltonian to the new shell
6. run post-diagonalization processing via `after_diag(...)`
7. trim operator matrices and drop dense eigenvectors no longer needed
8. print timing/memory summary

## Diagonalization: `do_diag(...)`

`do_diag(...)` diagonalizes the Hamiltonians of the step and prepares the truncation.

The flow is:

1. print iteration information through `step.infostring()`
2. report Wilson-chain coefficients via `Sym.show_coefficients(...)`
3. for partial diagonalization (`dsyevr` or `zheevr` with `diagratio<1`), compute all eigenvalues without
   eigenvectors and determine the truncation from them (`required_states_for_truncation(...)`)
4. obtain the eigenspectra with `load_or_compute_diag(...)`
5. initialize the energy reference with `initialize_diag_energy_reference(...)`
6. resolve small eigenvalue splittings with `fix_diag_splittings(...)`
7. optionally prepare the [Floquet criterion](floquet-truncation.md) with
   `prepare_floquet_for_truncation(...)`
8. prepare retained-state counts with `truncate_prepare(...)`

A shell loaded from a checkpoint already contains the results of steps 5–8, which are then skipped.

With partial diagonalization, step 3 determines the minimum number of eigenvectors in each subspace.
This covers the retained states and, on shells that start a discarded-weight or entanglement-flow
trace, the entire ground space within `grouptol`. Step 4 computes at least this many eigenpairs and
at least the fraction `diagratio`. Step 8 still applies the physical truncation cutoff.
All thermodynamic traces in `td` use the shifted eigenvalues from step 3 before `fixeps` clustering.
The eigenvalue pass costs one more reduction of each Hamiltonian to tridiagonal form. Resuming
also runs this pass to reproduce `td` and rejects a checkpoint with too few eigenvectors.

## Hamiltonian Construction

`SubspaceStructure` builds the layout for each sector before diagonalization.
`hamiltonian(...)` uses that sector's `SubspaceDimensions` for the ancestor labels and
matrix offsets. It fills the diagonal with the rescaled, corrected eigenvalues from
the previous shell and calls `Sym.make_matrix(...)` for the symmetry-specific terms.
Both diagonalization passes reuse the same layout.

## Post-Diagonalization: `after_diag(...)`

`after_diag(...)` is the second half of an iteration. It is where the freshly computed eigenspectra are turned into data products and next-step state.

The main branches are:

1. if this is an NRG step:
   - split eigenvectors into ancestor blocks and release the dense representation
   - finalize metadata such as scale and total-energy shifts
   - call the hook `spectrum_ready`
   - persist outputs for the current iteration
2. optionally recalculate operators and measure before truncation
3. perform actual truncation with `diag.truncate_perform()`
4. archive iteration state into `ThermoStore` and `BackiterStore`
5. if not at the last step, recalculate irreducible operators for the next step
6. optionally recalculate operators and measure after truncation
7. optionally check operator sum rules and write operator HDF5 output

## Measurement And Recalculation Boundary

`recalculate_and_measure(...)` in `core.hpp` calls
`Oprecalc::recalculate_operators(...)`, then `calculate_spectral_and_expv(...)`.
With `nrg --hook FILE`, `operators_recalculated` runs between those calls and
receives the matching all-computed or kept-state basis. The other shell hook,
`spectrum_ready`, runs in the forward sweep after energy metadata and kept
counts are available and before truncation reduces the transformation blocks.
The hook `finish` runs once at the end of the calculation, before `DONE` is written.
See the [C++ hook manual](https://github.com/rokzitko/nrgljubljana/blob/master/hooks/README.md)
or the installed `share/ljubljana/hooks/README.md` for the callback contracts.

## `docalc0(...)`

Before the first real NRG step, `run_phase(...)` may call `docalc0(...)` if `P.calc0` is enabled.

This phase performs measurements using the seed data from `data` without advancing the iteration loop. It is effectively a pre-iteration measurement stage.

## Function Map

The most useful function-level reading order in `core.hpp` is:

1. `nrg_loop(...)`
2. `iterate(...)`
3. `do_diag(...)`
4. `hamiltonian(...)`
5. `after_diag(...)`
6. `recalculate_and_measure(...)`
7. `archive_iteration_state(...)`

## Related Pages

- [Runtime flow](runtime-flow.md)
- [Data structures](data-structures.md)
- [State and persistence](state-and-persistence.md)
- [Symmetry framework](symmetry-framework.md)
- [Floquet truncation](floquet-truncation.md)
