# NRG Ljubljana 2026.09: Major New Release

This release summarizes changes since the `2024.12` release, with major improvements in GPU accelerator support, performance, memory efficiency, physical capabilities, and workflows.

## CUDA And Numerical Performance

- NVIDIA CUDA support has been added for numerical linear algebra operations.
- CUDA-enabled builds can select `diag=cuda` to use cuSOLVER diagonalisation routines (real and complex).
- Selected operator-recalculation matrix products can be offloaded with `mult=cuda`.
- Eigenvector blocks and intermediate accumulators remain cached on the GPU during recalculation.
- BLAS/LAPACK integration has been improved, including support for ILP64 numerical libraries for really large problems.
- Threaded BLAS, MPI scheduling, and oversubscription diagnostics are handled more consistently.
- CPU diagonalization now defaults to the divide-and-conquer LAPACK routines `dsyevd` and `zheevd`.

## Performance And Memory

- All unnecessary matrix, eigenspace, and density-matrix copies have been eliminated.
- Multithreading in tools (kk, hilb, broaden).
- Seed operators, diagonalization data, and obsolete eigenvector representations are released from memory earlier.
- FDM and DMNRG spectral kernels now reuse weights, contractions, and existing operator-block information.
- FDM back-iteration exploits the diagonal structure of discarded-state density matrices.
- Memory requirements for diagonalization workspaces are now reported more clearly.
- Completed Wilson shells no longer redundantly retain full eigenvector and operator-block matrices.
- Thermodynamic histories and density-matrix back-iteration data now use separate, compact storage.

## New Physics Capabilities

- Multiple local phonon modes are supported, including independent bosonic cutoffs.
- Tensor-product construction of phonon bases and mode-resolved operators has been generalized.
- Superconducting Wilson chains can be instantiated using Nambu onsite and hopping coefficients.
- Symmetry triangle inequalities are enforced before constructing reduced operator matrix elements.
- Floquet-NRG support introduces Floquet bases
  and quasienergy-aware truncation.
- Three-channel `QST` calculations received important low-energy Hamiltonian and recalculation fixes.
- Orbital-triplet operator generation and several SNEG symbolic-algebra operations were corrected.

## Spectra And Observables

- `report.nrg` can list low-lying states together with diagonal observables, aiding fixed-point and sub-gap-state identification.
- `broaden` accepts arbitrary user-provided output-frequency meshes.
- `adapt --flat Gamma` directly supports constant hybridization functions.
- `hilb`, `kk`, `integ`, and `resample` can select GSL's monotonicity-preserving Steffen interpolation.
- `integ` is now a unified integrator.
- Thermal Fermi and Bose kernels are stable at extreme energies and near the Bose pole.
- FDM partition-function accumulators consistently retain high numerical precision.
- Level-flow energies can be reported in user-selected or physical energy units.
- Raw HDF5 output and broadening sum-rule diagnostics received correctness fixes.

## Workflows And Reliability

- Parameter files, spectral meshes, and truncated inputs now receive substantially stricter validation.
- The new `instantiate`/`nrgspawn` workflow can run prepared model templates without invoking Mathematica for every parameter point.
- Basis, Hamiltonian, and operator blocks can be saved and reused in parameter sweeps.
- `matrix` reads every coefficient file that is present, instead of selecting a fixed set with the `-s` switch, and reports a missing table only where an expression uses it. A template that reads `V{i}{j}{ch}` but has no pairing terms therefore no longer needs empty `scdelta`/`sckappa` files. `-s` is still accepted and now does nothing.
- Conda packaging and build coverage now include broader Linux, macOS, ARM, BLAS, and compiler configurations.

## Library Workflow (API Level 3)

- `discretize_hybridization` builds the Wilson chains of a matrix hybridization function held in memory, for several twists at once, with the `mixchain` method. No files are read or written.
- `diagonal_coefficients` gives the coefficients of a chain whose channels do not couple, and `nrgchain_coefficients` those `nrgchain` computes from the `FSOL` files; a new `instantiate` overload takes the coefficients of either.
- `validate_preparation_parameters(section, ChainSource)` checks a parameter section for either route before any computation.
- `read_parameter_sections` reads parameter-file text strictly, accepting only what `nrg` and the tools read the same way.
- `<nrgljubljana/solver_output.hpp>` reads `td`, `custom`, `tdfdm`, `customfdm` and `annotated.dat`, and names spectrum files as the solver does.
- `solve` is now tested from an MPI host running independent calculations on different ranks, and for forward-only runs.
- `workflow_api_version` is 3. Existing calls are unchanged; consumers that check for exactly 2 need `>= 2`.

## Library Workflow (API Level 5)

- `generate_seed` runs `nrginit++` in a calculation directory from a host program, under the same guard as `instantiate`; the files are those of the executable.
- `write_chain_file` writes a chain from `discretize_hybridization` as `chain_file`, the file `mixchain` writes: version 1 in the polar gauge, version 2 in spin modes in the nambu gauge. With `generate_seed` and `solve` it runs a calculation from Gamma in memory with no template. Its absolute energies (total energy, `E_fdm`, `F_fdm`) exceed those of the coefficient route by the sum of the on-site energies of the sites n > 0, since `chain_file` adds them as `E_n n_n` and the coefficient route as `zeta_n (n_n - 1)`; `td`, expectation values and spectra are the same.

## Library Workflow (API Level 6)

- `describe_model` returns the conduction channels and the impurity orbitals (`d[]`, `a[]`, `d[1]`, in the order of the seed) of the model in a calculation directory. It evaluates the model as `generate_seed` does, up to the layout of the seed, with the model's parameters unbound and no `H` required, and writes nothing, so a host learns the structure of a model before it has the values of its parameters.

## Seeds From a Matrix Chain

- With `tri=none` and `chain_file` in `param`, `nrginit++` takes the seed's hybridization from `V 0`, the site-zero energy from `E 0` and, for symmetry types with pairing, the site-zero gap from `D 0` of the chain, so `nrginit++` and `nrg` read the same file. The blocks are taken as matrices (`hybV`, `E0`, `D0`), so spin and channel mixing at site zero reach the seed; `V 0` is checked against the symmetry type with the solver's projector.
- `impuritybasis` in a `nrginit++` model can list several indexed impurity orbitals, `{d[1], d[2]}`, which take the places of `d[]` and `a[]` in its order, for every symmetry type.
- With `chain_file`, `impuritybasis` may list more orbitals than channels: entry k couples to channel k, the entries past the number of channels are side-coupled and enter only through the model's Hamiltonian.
- Version 2 of `chain_file` has no `gauge` field (`version=2`; `gauge` in version 2 is refused). `mixchain` writes a superconducting chain in this form with `chain_gauge=nambu` and `chain_version=2`: each Nambu block becomes a spinful channel with `E`, `T`, `D`, `A` and `V`.
- A Nambu chain in spin modes (`chain_version=2`, and `discretize_hybridization` in the nambu gauge) takes any bath of pairs, channels 2k-1 and 2k as particle and hole: a normal bath, a spin-polarized one and several channels mixed by the bath, which the SPSU2 structure of the nambu gauge refused. A block of the chain holds whole pairs, the blocks of the star that share one joined; only an anomalous hybridization of Gamma is refused; a particle-hole part of `V` left by the discretization is dropped, its size in `WilsonChain::anomalous_coupling`. The symmetry of `symtype` is checked as `nrg` reads the chain.

## Installation

NRG Ljubljana is available from conda-forge:

    conda install -c conda-forge nrgljubljana

Packages are available for Linux x86-64, Linux aarch64, macOS x86-64,
and macOS arm64. Source builds remain appropriate when CUDA support or
nonstandard numerical-library configurations are required.

## Requirements And Compatibility

- The C++ runtime requires a C++20 compiler.
- CPU diagonalization now defaults to the divide-and-conquer LAPACK routines `dsyevd` and `zheevd`. Numerical results should remain equivalent within floating-point tolerances.
- BLAS/LAPACK and OpenMP runtime selection is handled more explicitly. Users combining MPI with threaded numerical libraries should review their rank and thread settings to avoid oversubscription.
- CUDA support is optional and must be enabled explicitly in source builds. It is not currently included in the standard conda-forge packages.
