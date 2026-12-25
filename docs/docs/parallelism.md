# Parallelism

`nrg` spends most of its time in dense matrix diagonalizations and products. By
default they run in parallel only through a threaded BLAS/LAPACK library, such as MKL, OpenBLAS or Apple
Accelerate. [MPI](#mpi) can in addition distribute the diagonalizations over several processes.
OpenMP loops in the solver itself are [disabled by default](#application-openmp).

## Choosing Threads And Processes

Set the number of threads with the environment variable of the library:

| Library | Variable |
| --- | --- |
| MKL | `MKL_NUM_THREADS` |
| OpenBLAS | `OPENBLAS_NUM_THREADS` |
| Apple Accelerate | `VECLIB_MAXIMUM_THREADS` |
| Libraries based on OpenMP | `OMP_NUM_THREADS` |

Numerical libraries usually take all processor cores by default. `nrg` warns about too many threads only for its own MPI ranks, not for other programs on
the same computer.

- **Averages over `z`, scans of parameters:** these are independent calculations. Run several of them at the same time, each in its own directory and with few BLAS threads, so that
  the total number of threads does not exceed the number of cores.
- **One large calculation:** use all cores for BLAS/LAPACK. This is efficient if the largest sectors have a dimension of about a thousand or more.
- **Many sectors of similar size:** [MPI](#mpi) can be faster. Keep the product of the numbers of ranks and of BLAS threads at or below the number of allocated cores.

`broaden`, `kk` and `hilb` take their number of threads from `OMP_NUM_THREADS`, so a value set for the solver applies to them too.

Different BLAS libraries and numbers of threads change the energies at the level of rounding. In a test (`SIAM`, `keep=200`, 40 shells) all digits of `td`, `tdfdm` and the spectrum
agreed between one and four threads and between two eigensolvers. Signs of eigenvectors and rotations within degenerate levels do change, and with them the matrix
elements in HDF5 files and hooks. Compare only quantities that do not depend on them.

## MPI

Start `nrg` with several ranks, for example

```sh
OMP_NUM_THREADS=4 mpirun -n 4 nrg
```

Use the launcher of the MPI library with which `nrg` was built, with the Conda package that of the same environment. The log must contain `MPI job running on 4 processors.` With the
launcher of another library the start fails, or each process runs as an independent calculation in the same directory. The program needs the MPI
library also when it is started without the launcher. `nrginit++` and the tools do not use MPI.

With `diag_mode=default` the diagonalizations of the symmetry sectors are then distributed over the ranks: each rank receives the Hamiltonian
matrix of a sector from rank 0 and returns its eigenpairs, in messages of at most 1 GiB. Everything else, i.e. the
construction of the Hamiltonian, the recalculation of the operators, the density matrices and the spectra, is
calculated by rank 0, which also holds all data in memory. Therefore

- the time of an iteration is at least that of its largest sector (`max=` in the line `Stats:`), and there are never more busy ranks than sectors (`nr=`);
- MPI helps for many sectors of similar size, e.g. in `QSZ` or `U1` with several channels. For a few large sectors use a threaded LAPACK and one
  rank. In a small calculation (`QS`, one channel, `keep=2000`) two ranks gave no gain;
- several twists `z` are best run as independent calculations in separate directories;
- `diag_mode=OpenMP` or `serial` with several ranks leaves all but rank 0 idle, without a warning;
- only rank 0 needs access to the input files and to the workdir.

`log=M` prints the distribution of the sectors. The results do not depend on the number of ranks, except for rounding.

## Memory And Disk Space

The eigenvectors of all sectors of an iteration are in memory at the same time. For $n_I$ states in sector $I$ **before** truncation
they need $8\sum_I n_I^2$ bytes, for complex data $16\sum_I n_I^2$. The diagonalization of the largest sector additionally needs a copy of
the matrix (with `diag_fallback=true`) and a workspace of about $2n_I^2$ numbers. The operators contribute $8\sum n_In_{I'}$ bytes each for the
kept states.

`dmnrg`, `cfs`, `fdm`, `tdnrg`, `discarded_weight`, `entanglement_flow` and `resume=true` store the eigenvectors of every iteration in the workdir (`unitaryN`),
$8\sum_I n_I^2$ bytes per file. All files are present at the end of the first sweep. The density matrices are
smaller, except for the last shell. Calculations of `td` and `custom` alone write no such files.

Example: Anderson model, `QS`, $\Lambda=3$, `keep=2000`, largest sector 849:

| | Real | Complex |
| --- | --- | --- |
| Disk space per iteration | 28 MB | 56 MB |
| Peak memory | 208 MB | 424 MB |
| Time (12 iterations with FDM) | 2.4 s | 14 s |

`subspaces.dat`, written with `dumpsubspaces=true`, lists the dimensions $n_I$ for an extrapolation from a short run.
The memory and the disk space grow as the square of `keep` and the time as its third power.

The workdir is created in the current directory. Put it on a fast local disk with `nrg -w DIR` or `NRG_WORKDIR=DIR`; `DIR` must exist. A
run that was killed [leaves its workdir behind](output-formats.md#locations-and-lifecycle).

The whole calculation uses complex arithmetic if `data` was generated with `options=COMPLEX`, or if the `chain_file` contains `complex=1`. Use it only if the
Hamiltonian or an operator has complex matrix elements.

## CUDA

`diag=cuda` (or `cuda_dsyevd`, `cuda_zheevd`) diagonalizes on the GPU, with one cuSOLVER handle per thread. Blocks of
dimension below `cuda_min_dim` (default 512) are diagonalized on the CPU, because the transfer and launch latency of the
GPU solver would dominate.

With `mult=cuda` and `substeps=false`, the matrices of the Wilson-chain operators are recalculated on the GPU: each output block is
accumulated there and copied back once. The cache of
input blocks uses at most 4 GiB or half the available device memory, whichever
is smaller. Blocks that do not fit are uploaded when they are needed. If the allocation of device
memory fails, the solver repeats the calculation without the cache and then, if necessary, with
separate transfers for each matrix product, and prints a line `CUDA recalc_f: ...; retrying ...`.

## MKL and OpenMP Libraries

Do not load two OpenMP runtime libraries (GNU `libgomp`, Intel `libiomp5`, LLVM `libomp`) into the same process. The program can then crash
as soon as threaded numerical routines are used.

MKL can be linked through the dispatcher library `mkl_rt`, which selects the threading library at run time. For such builds the configure option
`NRGLJUBLJANA_MKL_THREADING_LAYER` selects the library:

- `GNU`, `INTEL` or `LLVM`: this OpenMP library, which must be that of the compiler
- `COMPILER`: the OpenMP library of the compiler
- `AUTO` (default): the choice is left to MKL and the environment

If the environment variable `MKL_THREADING_LAYER` is `GNU`, `INTEL` or `LLVM` and differs from the value of the build, `nrg` stops with an error; in an `AUTO` build
it stops for all three values. Unset the variable, which some Python environments define. `nrg` also stops if the
functions of the selected OpenMP library are not available in the process.

CMake checks the libraries that it links and stops if it finds more than one OpenMP runtime family, or if the sequential MKL is selected. It cannot see the library that
`mkl_rt` loads later; check it in the [startup diagnostics](#startup-diagnostics).

The width of the integers in BLAS calls is a separate choice, see [BLAS/LAPACK integer ABI](getting-started.md#blaslapack-integer-abi).

## Application OpenMP

`NRGLJUBLJANA_ENABLE_APP_OPENMP=ON` enables OpenMP regions in NRG Ljubljana itself: simultaneous diagonalizations with `diag_mode=OpenMP` and `diagth`, the loops below, and a few other loops.

If `diagth>1` and BLAS/LAPACK also uses more than one thread, each of the simultaneous diagonalizations starts its own BLAS/LAPACK threads. Choose the numbers so that their product does not exceed the number of cores. BLAS/LAPACK must
use the same OpenMP library as the compiler, or none.

### Task-Parallel Loops

With application OpenMP, `taskth>1` runs three loops of independent tasks on `taskth` threads:

- recalculation of the operators (one task per operator)
- the backward construction of the DM-NRG and FDM density matrices (one task per subspace)
- the spectral functions (one task per requested spectrum and algorithm)

During these loops BLAS/LAPACK is set to one thread (MKL and OpenBLAS) and restored afterwards. Each task is computed
by one thread, so results do not depend on `taskth`. This helps most when there are many small blocks, as for
high-symmetry types such as `QS` or `SPSU2`; for few large blocks, threaded BLAS is usually as fast. `mult=cuda`
uses one thread.

## Startup Diagnostics

At startup `nrg` prints on rank 0:

- the BLAS/LAPACK vendor of the build, the number of online CPUs and the environment variables for the numbers of threads
- whether application OpenMP and CUDA are included in the build
- on Linux, the loaded OpenMP runtime libraries (from `/proc/self/maps`). On other systems the line `No OpenMP runtime library currently mapped` always appears
- for MKL: version, threading layer, maximum numbers of threads in total and in BLAS, and whether MKL adjusts them dynamically
- for OpenBLAS: configuration, core, number of threads, and threading model
- with several MPI ranks, the product of the numbers of ranks and BLAS/LAPACK threads, and a warning if it exceeds the number of online CPUs

The number of threads is known only for OpenBLAS and MKL, and for `mkl_rt` only if the build or `MKL_THREADING_LAYER` selects a threading layer.
Otherwise, e.g. with Accelerate, there is no warning about too many threads.

If the output contains `WARNING: multiple OpenMP runtime families are loaded`, rebuild or select another BLAS/LAPACK before using threaded runs.
