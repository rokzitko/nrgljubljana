# NRG Ljubljana 2026.09

These notes describe the changes since version `2024.12`.

## CUDA And Numerical Performance

- Builds with NVIDIA CUDA can select `diag=cuda` to use cuSOLVER diagonalization routines (real and complex).
- Selected operator-recalculation matrix products can be offloaded with `mult=cuda`.
- Eigenvector blocks and intermediate accumulators remain cached on the GPU during recalculation.
- BLAS/LAPACK libraries with 64-bit integers (ILP64) are supported.
- The solver reports oversubscription by threaded BLAS and MPI processes.
- CPU diagonalization now defaults to the divide-and-conquer LAPACK routines `dsyevd` and `zheevd`.

## Performance And Memory

- Copies of matrices, eigenspaces, and density matrices have been eliminated.
- The tools `kk`, `hilb` and `broaden` use several threads.
- Seed operators, diagonalization data, and obsolete eigenvector representations are released from memory earlier.
- FDM and DM-NRG spectral kernels now reuse weights, contractions, and existing operator-block information.
- FDM back-iteration exploits the diagonal structure of discarded-state density matrices.
- The memory needed for diagonalization workspaces is reported.
- Completed Wilson shells no longer keep the full eigenvector and operator matrices.
- Thermodynamic histories and density-matrix back-iteration data now use separate, compact storage.

## New Physics Capabilities

- Multiple local phonon modes are supported, including independent bosonic cutoffs.
- Phonon bases are tensor products of the modes, with operators for each mode.
- Superconducting Wilson chains can be instantiated using Nambu onsite and hopping coefficients.
- Symmetry triangle inequalities are enforced before constructing reduced operator matrix elements.
- Floquet-NRG support introduces Floquet bases
  and quasienergy-aware truncation.
- The low-energy Hamiltonian and the recalculation of operators in three-channel `QST` calculations were corrected.
- The generation of orbital-triplet operators and several symbolic operations of SNEG were corrected.

## Spectra And Observables

- `report.nrg` can list low-lying states together with diagonal observables, to identify fixed points and subgap states.
- `broaden` accepts arbitrary user-provided output-frequency meshes.
- `adapt --flat Gamma` directly supports constant hybridization functions.
- `hilb`, `kk`, `integ`, and `resample` can select GSL's monotonicity-preserving Steffen interpolation.
- Thermal Fermi and Bose kernels are stable at extreme energies and near the Bose pole.
- FDM partition functions are accumulated in high precision.
- Level-flow energies can be reported in user-selected or physical energy units.
- Errors in the raw HDF5 output and in the sum-rule checks of the broadening were corrected.

## Input And Packages

- Invalid parameter files and spectral meshes, and incomplete input files are refused.
- `instantiate` and `nrgspawn` run prepared model templates without Mathematica for every parameter point.
- Basis, Hamiltonian, and operator blocks can be saved and reused in parameter sweeps.
- The Conda packages cover Linux and macOS on x86-64 and ARM.

## Installation

NRG Ljubljana is available from conda-forge:

    conda install -c conda-forge nrgljubljana

Packages are available for Linux x86-64, Linux aarch64, macOS x86-64,
and macOS arm64. For CUDA or other numerical libraries, build from source.

## Requirements And Compatibility

- The C++ runtime requires a C++20 compiler.
- The new default routines for CPU diagonalization give the same results within roundoff.
- If you combine MPI with threaded numerical libraries, check the numbers of processes and threads to avoid oversubscription.
- CUDA must be enabled when building from source. The conda-forge packages do not include it.
