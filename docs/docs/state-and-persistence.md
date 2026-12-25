# State and Persistence

This page describes which results of an iteration are kept in memory, which are written to the workdir, and
which of them the second sweep and a resumed run use. The file formats are in [Output
formats](output-formats.md#workdir-files), the instructions for a restart in [Checkpoints and
restart](parameter-reference.md#checkpoints-and-restart).

## Workdir-Owned State

`Workdir` in `c++/workdir.hpp` normally creates a unique temporary directory and removes it at the end.
`nrg --checkpoint-dir DIR` instead creates or reopens exactly `DIR`, requires `resume=true`, locks the
directory against use by another process, and does not remove it.

| Files | Written by | Used by |
| --- | --- | --- |
| `unitaryN` (`unitaryfn(...)`): eigenvalues, eigenvector blocks, ground-state shift of the shell | forward sweep | density matrices, second sweep, resumed run |
| `rhoN` (`rhofn(...)`) | `calc_densitymatrix(...)` | DM-NRG and CFS algorithms |
| `rhofdmN` | `calc_fulldensitymatrix(...)` | FDM algorithms, TDNRG |
| `rhogsN`: projector on the ground states | `calc_densitymatrix(...)` | `tdnrg=local` with `tdnrg_state=ground` |
| `rhoddN`: weights of the discarded states | `tdnrg=initial` | later `tdnrg=final` run |
| `seed.vec`, `tdnrg_scales` | `tdnrg=initial` | later `tdnrg=final` run |

`unitaryN` is written only if a density-matrix calculation, `discarded_weight` or `entanglement_flow` needs
it, or with `resume=true`. In a temporary workdir, the second sweep deletes the files of each shell after
reading them, unless `removefiles=false`. Each file is written under a temporary name and renamed when it is
complete.

With `resume=false` (the default) the files are only passed from one sweep to the next. When a file is read,
its header must agree with the calculation; the identifiers described below are not used.

With `resume=true`, `nrg` searches for `unitaryN` files after `data` has been read, because `data` determines
`Nmax`. It accepts only a contiguous sequence that starts at `Ninit`. Each file contains a random identifier
(UUID) and that of the preceding shell, which is nil at `Ninit`. Before opening result files,
`preflight_resume_checkpoints()` reads all files found and checks this chain. It therefore rejects a mixture
of files from two calculations, even if their `param` and `data` are identical. Later reads check the
identifiers again. A change of the numbers inside a file that leaves the identifiers intact is not detected.

The stored shells are processed like new ones, but without diagonalization, to rebuild statistics, stores,
operators, and result files. If all shells were stored, each requested kind of density matrix (`rho`, `rhofdm`
or `rhogs`) is reused if all its files are compatible and contain the identifier of the last `unitaryN`;
otherwise this kind is calculated again. A fixed-parity calculation always recalculates its density matrices.
If some shells are missing, they are calculated with new identifiers, and all requested density matrices are
recalculated.

## In-Memory Current-Step State

The eigenspectrum `DiagInfo<S>` and the operators `Operators<S>` exist only for the current shell:
`iterate(...)` and `after_diag(...)` replace them in each step. `Stats<S>` collects the numbers of all shells.
`Output<S>` and `Oprecalc<S>`, which accumulates the spectral functions, exist during one sweep. See [Data
structures](data-structures.md) for the contents.

## Cross-Iteration Stores

`archive_iteration_state(...)` stores each shell after the truncation in two objects of `c++/store.hpp`.

### `ThermoStore<S>`

contains the eigenvalues of all states without eigenvectors. It supplies the energies of the discarded states
for the FDM weights, the FDM thermodynamics and the full density matrix, and the output in
`absolute_energies.dat` and `subspaces.dat`. For fixed total parity, discarded states of both parities
contribute, because their combination with a nonempty environment can have the selected parity.

### `BackiterStore`

contains the ancestors and dimensions of the subspaces and the numbers of kept states. The recursion for the
density matrices needs them to find the block of an ancestor in the eigenvectors of shell $N$.

## Serialization Points

- `DiagInfo<S>::save/load(...)` in `c++/eigen.hpp`: `unitaryN`
- `DensMatElements<S>::save/load(...)` in `c++/operators.hpp`: density matrices
- `h5save(...)` of `Values`, `DiagInfo`, `Operators`, `Stats`, and the stores: HDF5 output

## Output Front-End: `Output<S>`

`Output<S>` in `c++/output.hpp` opens and closes these files of a sweep, if they are requested:

- `annotated.dat`
- `flow.json` and `flow.jsonl`
- `td_truncation.dat`
- the `tdnrg_*` files
- `energies.nrg`
- `states.nrg`
- `report.nrg`
- `custom`
- `customfdm`
- `customfloquet`
- `raw.h5` or `raw-dm.h5`

`Stats<S>` writes `td` and `tdfdm`, and the algorithm objects in `Oprecalc<S>` write the spectral functions at
the end of the sweep. These files are written directly under their final names, so they can remain incomplete
after an interrupted run.

## Density-Matrix Persistence

The functions in `c++/dmnrg.hpp` calculate the density matrices between the two sweeps:

1. initialize the density matrix of the last shell and save it
2. for each shell $N$ from the last to the second, load `unitaryN`, calculate the density matrix of shell
   $N-1$ from that of shell $N$ with the subspaces in `BackiterStore`, and save it. For the full density
   matrix, add the weights of the states discarded at shell $N$ from `ThermoStore`.

The second sweep then loads `unitaryN` and the density matrices of each shell.

## Persistence Boundaries In The Main Loop

In `c++/core.hpp`, `persist_nrg_iteration_outputs(...)` writes the `unitaryN` file and the energies before the
truncation, and `archive_iteration_state(...)` fills the stores after it. With `h5raw=true`, the structure,
Hamiltonians, eigenspectra and operators are written to HDF5 if the corresponding [parameters](hdf5-output.md)
are set.
