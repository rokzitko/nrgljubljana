# Runtime Flow

This page follows a run of `nrg` from `main()` to the file `DONE`. The steps of a single iteration are in
[Iteration engine](iteration-engine.md).

## Inputs

`nrg` reads two files in the current directory: `param` with the parameters, and `data` with the eigenvalues
and operators of the initial cluster and the coefficients of the Wilson chain. With `chain_file` set, the
coefficients come from that file. See [Input and
configuration](input-and-configuration.md#implementation-in-the-solver) for the parsing.

`data` is written by

- `nrginit++` (C++) or `nrginit` (Mathematica), from a model; see [Model initialization](nrginit-workflow.md)
- `instantiate`, from a template or, for the symplectic symmetry types, directly from the parameters of a
  [Kondo model](howto-multichannel.md#kondo-model-with-symplectic-symmetry) (`--sp2k-kondo`) or a [reduced
  impurity model](sp2k-impurities.md) (`--sp2k-impurity FILE`)

## Entry Point

`main()` in `c++/nrg.cc`

1. initializes MPI and checks the OpenMP and BLAS libraries (`prepare_parallel_runtime`, see
   [Parallelism](parallelism.md#startup-diagnostics))
2. on the master process, parses the command line, creates the
   [workdir](state-and-persistence.md#workdir-owned-state), removes an old `DONE`, and checks that `data` and
   `param` exist
3. broadcasts the result, so that all processes stop after an error
4. calls `run_nrg_master(...)` on the master and `run_nrg_slave(...)` on the other processes, both in
   `c++/nrg-lib.cc`

`run_nrg_master(...)` chooses the arithmetic: complex if the header of `data` contains `COMPLEX` or the header
of `chain_file` has `complex=1`, real otherwise. It loads the compiled hook given with `--hook FILE` and
constructs `NRG_calculation<S>` with `S` equal to `double` or `std::complex<double>`. The whole calculation
runs in this constructor.

The other processes do not read or write files of the calculation. They receive Hamiltonian blocks from the
master, diagonalize them and send back the eigenpairs, until the master tells them to stop.

A C++ program starts a calculation with `NRG::run_nrg(...)`, see [Calculations from C++
programs](solver-workflow.md).

## Initialization In `NRG_calculation`

The constructor of `NRG_calculation` in `c++/nrg-general.hpp`

1. constructs `Params` from `param`
2. constructs `InputData<S>` from `data`, with the symmetry object, the seed and the coefficients of the chain
3. constructs `Stats<S>`, `ThermoStore<S>` and `BackiterStore` for the results of the shells
4. with `adaptive_broadening=true`, reads `dhdz.in`
5. with `resume=true`, searches for stored shells and reads all of them. This step needs the number of
   iterations, which is known only after `data` has been read. It precedes the opening of any result file, so
   that an incompatible checkpoint does not destroy the old results.
6. for `tdnrg=initial` and `tdnrg=final`, checks that `seed.vec` belongs to `data`
7. checks the diagonalization routine and chooses how the blocks are distributed (`select_diag_engine()`, see
   the table)
8. runs the sweeps described below

The seed operators, eigenvalues and coefficients are kept, because both sweeps start from them.

| `diag_mode` | Class |
| --- | --- |
| `default` | `DiagMPI` if `nrg` runs with more than one process, otherwise `DiagSerial` |
| `MPI` | `DiagMPI` |
| `OpenMP` | `DiagOpenMP`; `DiagSerial` in a build without application OpenMP |
| `serial` | `DiagSerial` |

## Main NRG Phase

`run_phase(RUNTYPE::NRG, ...)` performs the forward sweep. It

1. copies the seed operators and eigenvalues
2. constructs `Oprecalc<S>`, which determines the operators and spectral functions to calculate, and adds the
   operators requested by the hook
3. constructs `Output<S>`, which opens the output files of the sweep
4. with `calc0=true`, measures in the seed (`docalc0(...)`)
5. calls `nrg_loop(...)` in `c++/core.hpp`
6. calculates the ground-state energy of each shell relative to that of the last one, and writes
   `absolute_energies.dat`, `subspaces.dat`, the impurity entanglement entropy and HDF5 statistics, if
   requested
7. broadens and writes the spectral functions, and closes the files

## Optional DM-NRG And FDM Phases

After the forward sweep, `NRG_calculation` performs these steps, each only if the parameters require it:

1. `calc_discarded_weight(...)`, for `discarded_weight` and `entanglement_flow`
2. `prepare_rho(...)`, for the DM-NRG and CFS algorithms: thermal density matrix of the last shell, traced
   back to all earlier shells
3. `prepare_ground_state(...)`, for `tdnrg=local` with `tdnrg_state=ground`: the same for the projector on the
   ground states
4. `prepare_rhoFDM()`, for the FDM algorithms, `tdnrg=initial` and thermal `tdnrg=local`: weights of the
   shells, thermodynamics in `tdfdm`, and the full density matrix. For `tdnrg=initial` it also calls
   `export_tdnrg_initial_state()`, which stores what a later `tdnrg=final` run needs.
5. `run_dm_phase(...)`, i.e. `run_phase(RUNTYPE::DMNRG, ...)`, a second sweep from the first shell to the
   last. It starts from the seed operators, reads the eigenvectors of each shell from the workdir instead of
   diagonalizing, and calculates the spectral functions with the density matrices and the [time-dependent
   quantities](tdnrg.md)

Steps 2–5 need `dm=true`, which any DM-NRG, CFS, FDM or `tdnrg` setting turns on. Finally, the function
`finish` of the hook is called and, with `done=true`, the file `DONE` is written.

## Outputs

Results are written in the calculation directory, see the [output format reference](output-formats.md).
Eigenvectors and density matrices are in the workdir, see [State and persistence](state-and-persistence.md).
