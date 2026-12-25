# Data Structures

This page describes the main C++ types of the solver, the data they contain and who owns them. The functions
that use them are in [Iteration engine](iteration-engine.md). The template parameter `S` is `double` or
`std::complex<double>`.

## `Params`

Defined in `c++/params.hpp`. `Params` contains

- the parameters from the `[param]` block, one `param<T>` object with name, description and default for each
- values derived from `data`: `channels`, `Nmax`, `Nlen`, `combs`, `perchannel` and `coeffactor`; see [Input
  and configuration](input-and-configuration.md#implementation-in-the-solver)
- the `[extra]` block in `extra_params`, with the parameters of the model
- the `Workdir` and the identifiers of the checkpoints

`NRG_calculation` owns the object, and the other parts of the solver use references to it. The parameters
change only during the initialization, because some values are known only after `data` has been read.

## `Invar` And `Twoinvar`

Defined in `c++/invar.hpp`. `Invar` is the list of the quantum numbers of an invariant subspace, e.g.
$(Q,2S+1)$ for `QS`. `Twoinvar` is a pair of them and labels a block of an operator matrix between the bra and
the ket subspace. Eigenspectra are maps with the key `Invar`, and operators are maps with the key `Twoinvar`.

`Invar` stores up to `Invar::MAX_INVDIM` (7) quantum numbers inline, so copies do not allocate memory.
The six-channel symplectic types use one spin label and six Dynkin labels.
Ordering is lexicographic, and the serialized form (checkpoints, MPI messages) is that of a
`std::vector<int>`. The names and combination rules of the quantum numbers are static metadata set by `initInvar()`
when the symmetry object is constructed.

## `Symmetry<S>`

Defined in `c++/symmetry.hpp`. The derived class of each symmetry type supplies the allowed subspaces, the
coupling rules, the Hamiltonian blocks, the recalculation of the operators and the multiplicities; see
[Symmetry framework](symmetry-framework.md#solver-interface). `InputData` constructs one object with
`set_symmetry(...)` (`c++/mk_sym.hpp`) and holds it in a `std::shared_ptr`. Functions that only use it take
`const Symmetry<S> &`.

## `DiagInfo<S>` And `Eigen<S>`

Defined in `c++/eigen.hpp`. `DiagInfo<S>` maps each `Invar` to an `Eigen<S>`, the result of the
diagonalization in one subspace:

| Member | Content |
| --- | --- |
| `values` (`Values<S>`) | eigenvalues |
| `vectors` (`Vectors<S>`) | eigenvectors, one per row, until they are split into blocks |
| `U` (`Blocks<S>`) | eigenvectors split into one block per ancestor subspace, used for the recalculation of operators |
| `getnrkept()`, `getdim()` | number of kept states, dimension of the subspace |

`Values<S>` stores the computed eigenvalues in units of the scale of the shell, the values corrected by
`fixeps`, and the truncation criterion, which differs from the energy only for Floquet calculations. Access
functions give the energies with different origins and units:

| Function | Energy |
| --- | --- |
| `rel` | as computed, in units of the shell scale |
| `rel_zero`, `corr` | relative to the ground state of the shell, without and with the `fixeps` correction |
| `abs_zero` | `rel_zero` in absolute units |
| `abs_T` | total energy, in absolute units |
| `abs_G` | relative to the ground state of the last shell, in absolute units; available after the forward sweep |

`RawEigen<S>` contains the output of the LAPACK routine before it is moved to an `Eigen<S>`. `StoredEigen<S>`
has the eigenvalues and dimensions without the eigenvectors, for the stores described below.

## `Operators<S>` And `MatrixElements<S>`

Defined in `c++/operators.hpp`. `MatrixElements<S>` maps `Twoinvar` to a matrix block. `DensMatElements<S>`
maps `Invar` to a block of a density matrix, which is diagonal in the quantum numbers. `Operators<S>`
contains, for each name of an operator, its `MatrixElements<S>`:

| Member | Operators |
| --- | --- |
| `opch` (`Opch<S>`) | chain-end operators $f^\dagger$, for each channel; for the symplectic symmetry types, for each symplectic group |
| `ops`, `opsp`, `opsg` | singlets of even parity, of odd parity, and global singlets |
| `opd`, `opt`, `opquint`, `opq`, `opot` | doublets, triplets, quintuplets, quadruplets, orbital triplets |
| `tensors` | general tensor operators of the symplectic symmetry types |
| `impurity` | additional singlets for the impurity entanglement entropy |

`InputData` reads the seed operators from `data`. `Oprecalc<S>` determines which operators are transformed to
the basis of the next shell. After each iteration the matrices are trimmed to the kept states.

## `SubspaceDimensions`, `SubspaceStructure`, And `TaskList`

Defined in `c++/subspaces.hpp`.

- `SubspaceDimensions` describes one new subspace: its ancestors, the number of kept states that each
  contributes, and their offsets in the Hamiltonian matrix. The symplectic types also store the multiplet of
  the added site and the fusion copy.
- `SubspaceStructure` maps every new `Invar` to its `SubspaceDimensions`.
- `TaskList` is the list of the nonempty subspaces ordered by decreasing dimension, in which they are
  diagonalized.

The construction of the Hamiltonian, the splitting of the eigenvectors into blocks and the recalculation of
the operators use the same structure.

## `Coef<S>`

Defined in `c++/coef.hpp`. `Coef<S>` contains the coefficients of the Wilson chain from the `data` file or
from `chain_file`.

Each kind of coefficient (`xi`, `zeta`, `delta`, `kappa`, ...) is a `set_of_coef_tables<S>` with one table per channel.
For spin-polarized bands (`polarized=true`) there is one block of tables per spin, and for the full 2x2 spin
structure (`pol2x2=true`) further blocks for the spin-mixing terms; `coef.xi(N, ch)` is then the spin-up value, and
`coef.xi(N, ch, SpinBlock::down)` (or `updown`, `downup`) selects another block.

## `Stats<S>`

Defined in `c++/stats.hpp`. `Stats<S>` contains the numbers calculated for each shell and for the whole
calculation:

- ground-state energy of each shell (`Egs`, `rel_Egs`, `abs_Egs`), their sum `total_energy`, and the energies
  of the shells relative to the last one (`shell_offsets`)
- partition functions of the current shell and expectation values (`expv`, `fdmexpv`, `floquetexpv`)
- FDM weights of the shells `wn` and the FDM thermodynamic quantities (`Z_fdm`, `F_fdm`, `E_fdm`, `C_fdm`,
  `S_fdm`)

It also writes the files `td` and `tdfdm`.

## `ThermoStore<S>` And `BackiterStore`

Defined in `c++/store.hpp`. Both contain, for each shell, a map from `Invar` to the data of the subspace, and
remain in memory until the end of the calculation.

- `ThermoStore<S>` (`store`) contains a `StoredEigen<S>`: all eigenvalues, the number of kept states and the
  dimension. The FDM weights and thermodynamics are calculated from it. The iteration over its states runs
  over the discarded states, and over all states at the last shell.
- `BackiterStore` (`store_all`) contains the `SubspaceDimensions`, the number of kept states and the
  dimension. The backward recursion for the density matrices uses it.

## Phase-Local Coordination Objects

`run_phase(...)` creates these objects for each sweep:

- `Oprecalc<S>` in `c++/oprecalc.hpp`: sets of the operators to recalculate, and the list `sl` of spectral
  functions with their algorithms
- `Output<S>` in `c++/output.hpp`: [output files](state-and-persistence.md#output-front-end-outputs) of the
  sweep
- `Step` in `c++/step.hpp`: index of the iteration, energy scale, effective temperature, and kind of sweep
- `DiagInfo<S>` and `Operators<S>` of the current shell, initially copies of the seed

## Ownership Sketch

`NRG_calculation` owns `Params`, `InputData<S>`, `Stats<S>` and both stores for the whole calculation, see
[Ownership after initialization](input-and-configuration.md#ownership-after-initialization). The objects of
the previous section exist during one sweep.
