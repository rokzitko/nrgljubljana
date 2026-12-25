# Parallelism

NRG Ljubljana's default parallelism philosophy is simple: BLAS/LAPACK owns numerical threading.

The expensive dense diagonalisation kernels should run inside a threaded BLAS/LAPACK implementation such as MKL or OpenBLAS. Application-level OpenMP regions are disabled by default so the executable does not accidentally link a second OpenMP runtime into the same process. Mixing runtimes such as GNU `libgomp`, Intel `libiomp5`, and LLVM `libomp` is unsafe and can crash as soon as threaded numerical kernels are used.

## Default Model

- Build with `NRGLJUBLJANA_ENABLE_APP_OPENMP=OFF`, which is the default.
- Use threaded MKL or threaded OpenBLAS for BLAS/LAPACK.
- Control numerical threads with the environment variable of the library: `MKL_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, on macOS with Accelerate `VECLIB_MAXIMUM_THREADS`, and `OMP_NUM_THREADS` for libraries based on OpenMP.
- For MKL `mkl_rt` builds, `NRGLJUBLJANA_MKL_THREADING_LAYER` selects the threading backend: `GNU`, `INTEL` or `LLVM`; `COMPILER` takes the OpenMP library of the compiler; `AUTO` (default) leaves the choice to MKL and the environment.
- Use MPI for parallelising independent diagonalisation work across ranks when desired.
- Size MPI jobs as `mpi_ranks * blas_threads <= allocated_cpus` unless oversubscription is intentional and controlled by the scheduler.

In this mode the code has serial application-level scheduling, while each LAPACK call may use many threads internally.

OpenMP-based MKL threading-layer choices link CMake's documented `OpenMP::OpenMP_CXX` target so MKL can resolve the corresponding runtime symbols even though NRG Ljubljana's own OpenMP regions remain disabled.

With `mult=cuda` and `substeps=false`, Wilson-chain operator recalculation
accumulates each output block on the GPU and copies it back once. The input
block cache uses at most 4 GiB or half the available device memory, whichever
is smaller. Blocks that do not fit are uploaded as needed. If device
allocation fails, the solver retries without caching and then, if necessary,
with the original per-product CUDA path. This does not change `mult=blas`.

With `mult=blas`, the rows of a recalculation table that share the ket block
are summed before the final product, so each output block needs one product
per distinct ket block rather than one per table row.

## BLAS/LAPACK ABI

Threading and integer width are separate choices. The default
`NRGLJUBLJANA_BLAS_ILP64=OFF` build uses the 32-bit-integer LP64 interface;
`ON` requires a matching 64-bit-integer ILP64 BLAS and LAPACK. Do not combine
libraries from different integer interfaces. For supported vendor selections,
dispatcher constraints, and examples, see
[BLAS/LAPACK integer ABI](getting-started.md#blaslapack-integer-abi).

## Expert Application OpenMP

`NRGLJUBLJANA_ENABLE_APP_OPENMP=ON` enables OpenMP regions in NRG Ljubljana itself. This affects simultaneous diagonalisation scheduling through `diag_mode=OpenMP` and `diagth`, plus a few non-BLAS loops.

Use this only intentionally. If `diagth>1` and BLAS/LAPACK also uses more than one thread, the program is nested-parallel: several diagonalisation tasks can run at once, and each task can also create BLAS/LAPACK worker threads. This can oversubscribe CPUs and can expose incompatible OpenMP runtimes.

The CMake configuration checks the visible BLAS/LAPACK and application OpenMP link line and fails if more than one OpenMP runtime family is detected. It also rejects explicitly sequential MKL selections. Opaque dispatcher libraries such as `mkl_rt` may not reveal the final runtime at configure time, so the executable prints runtime diagnostics at startup.

### Task-Parallel Loops

With application OpenMP, `taskth>1` runs three loops of independent tasks on `taskth` threads:

- recalculation of the operators (one task per operator)
- the backward construction of the DMNRG and FDM density matrices (one task per subspace)
- the spectral functions (one task per requested spectrum and algorithm)

During these loops BLAS/LAPACK is set to one thread (MKL and OpenBLAS) and restored afterwards. Each task is computed
by one thread, so results do not depend on `taskth`. This helps most when there are many small blocks, as for
high-symmetry types such as `QS` or `SPSU2`; for few large blocks, threaded BLAS is usually as fast. `mult=cuda`
uses one thread.

## MPI

Each rank receives the Hamiltonian of a subspace from rank 0 and returns its eigenpairs. Matrices are sent as their
contiguous storage in messages of at most 1 GiB. The ranks do not read `param` or `data`; rank 0 builds all
Hamiltonians.

## CUDA Diagonalization

`diag=cuda` (or `cuda_dsyevd`, `cuda_zheevd`) uses one cuSOLVER handle per thread for all diagonalizations. Blocks of
dimension below `cuda_min_dim` (default 512) are diagonalized on the CPU, where the transfer and launch latency of the
GPU solver would dominate.

## Startup Diagnostics

The `nrg` executable reports parallel configuration at startup on rank 0, including:

- selected BLAS/LAPACK vendor from the build
- relevant thread-control environment variables
- application OpenMP build status
- loaded OpenMP runtime libraries from `/proc/self/maps` when available
- MKL version, threading layer, max threads, BLAS-domain max threads, and dynamic mode when MKL service symbols are visible
- clear errors when `MKL_THREADING_LAYER` requests an OpenMP backend whose runtime symbols are not visible
- OpenBLAS config, core, thread count, and threading model when OpenBLAS reporting symbols are visible
- MPI rank count times BLAS/LAPACK thread count, with an oversubscription warning when this exceeds online CPUs. The thread count is known only for MKL and OpenBLAS; with other libraries, e.g. Accelerate, there is no warning

If startup reports multiple OpenMP runtime families, rebuild or adjust the BLAS/LAPACK selection before trusting threaded runs.
