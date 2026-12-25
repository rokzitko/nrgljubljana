# Iteration Engine

This page describes the functions in `c++/core.hpp` that perform one iteration, in the order in which they are
called. [Runtime flow](runtime-flow.md) describes the sweeps that consist of these iterations.

## The Main Loop

`nrg_loop(...)` calls `iterate(...)` for each shell from the first to `Nmax-1`, both in the forward sweep and
in the second (DM-NRG) sweep. The object `Step` holds the index of the iteration, the energy scale of the
shell and the kind of sweep. The index `step.ndx()` counts from zero: iteration `n` adds site `n+1` to the
chain, or one channel of a site with `substeps=true`. See [Shell indices](hdf5-output.md#shell-indices) for
the numbers in the output.

## One Iteration: `iterate(...)`

1. construct `SubspaceStructure` from the `DiagInfo` of the previous shell: the new subspaces and their
   ancestors
2. build a `TaskList` of nonempty subspaces ordered by descending dimension and quantum numbers. With MPI the
   largest blocks are sent to the other processes first, and the master diagonalizes the small ones.
3. with `h5struct=true`, write the structure to HDF5
4. diagonalize with `do_diag(...)`
5. with `adaptive_broadening=true`, propagate the $z$ derivatives of the Hamiltonian to the new shell (forward
   sweep only)
6. truncate, recalculate operators and measure with `after_diag(...)`
7. trim the operator matrices to the kept states and free the eigenvectors
8. print timing and memory use

## Diagonalization: `do_diag(...)`

1. print the number and the scale of the iteration (`step.infostring()`)
2. print the coefficients of a scalar Wilson chain (`Sym.show_coefficients(...)`)
3. for partial diagonalization (`dsyevr` or `zheevr` with `diagratio<1`) in the forward sweep, compute all
   eigenvalues without eigenvectors and determine the truncation from them
   (`required_states_for_truncation(...)`)
4. obtain the eigenspectra with `load_or_compute_diag(...)`: diagonalize the blocks with the selected
   `DiagEngine`, or read them from the workdir in the second sweep and for a stored shell of a resumed run
5. initialize the energy reference with `initialize_diag_energy_reference(...)`: the lowest eigenvalue, or
   zero for Floquet calculations
6. replace the energies of levels that differ by less than `fixeps` by the lowest of them, with
   `fix_diag_splittings(...)`
7. with `floquet=true`, calculate the [Floquet criterion](floquet-truncation.md) with
   `prepare_floquet_for_truncation(...)`
8. determine the number of kept states in each subspace with `truncate_prepare(...)`

A shell read from a file already contains the results of steps 5–8, which are then skipped.

With partial diagonalization, step 3 determines the minimum number of eigenvectors in each subspace. This
covers the kept states and, on shells that start a discarded-weight or entanglement-flow trace, the entire
ground space within `grouptol`. Step 4 computes at least this many eigenpairs and at least the fraction
`diagratio`. The truncation of step 8 is the same as for full diagonalization. All thermodynamic traces in
`td` use the shifted eigenvalues from step 3 before `fixeps` clustering. The eigenvalue pass costs one more
reduction of each Hamiltonian to tridiagonal form. Resuming also runs this pass to reproduce `td` and rejects
a checkpoint with too few eigenvectors.

## Hamiltonian Construction

`hamiltonian(...)` builds the block of one subspace. The `SubspaceDimensions` of the subspace give its
ancestors and their offsets in the matrix. The diagonal contains the eigenvalues of the previous shell,
corrected by `fixeps` and multiplied by $\sqrt\Lambda$ (by $\Lambda^{1/2k}$ for $k$ channels with
`substeps=true`, by 1 with `absolute=true`). `Sym.make_matrix(...)` adds the hopping, onsite and pairing terms
of the new site; a [worked example](symmetry-framework.md#worked-example-qsz) follows this step for `QSZ`.
Both passes of a partial diagonalization use the same `SubspaceStructure`.

## Post-Diagonalization: `after_diag(...)`

1. in the forward sweep:
   - split the eigenvectors into one block per ancestor and free the full matrix
   - update the total energy and set the scale and the energy shift of the eigenvalues
   - call the hook `spectrum_ready`
   - `persist_nrg_iteration_outputs(...)`: store the eigenvectors in the workdir if a later step needs them,
     calculate `td`, write the energies and HDF5 data of the shell
2. if all computed states are used, recalculate the operators and measure
3. truncate with `diag.truncate_perform()`
4. store the energies and dimensions of the shell in `ThermoStore` and `BackiterStore`
   (`archive_iteration_state(...)`)
5. in the forward sweep, except at the last shell, recalculate the matrix elements of the chain-end operators
   $f^\dagger$ for the next Hamiltonian (`recalc_irreducible(...)`)
6. if only the kept states are used, recalculate the operators and measure
7. with `checksumrules=true`, print the operator sum rules; with `h5ops=true`, write the operators to HDF5

Step 2 is performed for `strategy=all`, and step 6 for `strategy=kept` (default). The second sweep with a CFS
or FDM algorithm or with TDNRG always uses all states, because these methods need the matrix elements with
discarded states.

## Measurement And Recalculation Boundary

`recalculate_and_measure(...)` calls `Oprecalc::recalculate_operators(...)`, then
`calculate_spectral_and_expv(...)`. With `nrg --hook FILE`, `operators_recalculated` runs between those calls
and receives the basis used, i.e. all computed or only the kept states. The other shell hook,
`spectrum_ready`, runs in the forward sweep after energy metadata and kept counts are available and before
truncation reduces the transformation blocks. See the [C++ hook
manual](https://github.com/rokzitko/nrgljubljana/blob/master/hooks/README.md) or the installed
`share/ljubljana/hooks/README.md` for the data available in the callbacks.

## `docalc0(...)`

With `calc0=true` (default), `run_phase(...)` calls `docalc0(...)` before the forward sweep. It measures with
the seed eigenvalues and operators from `data`, which gives the first row of `td` and `custom`.
