# Log And Error Messages

This page explains the output of `nrg` and lists the causes of common errors. The messages of other programs are described for
[`nrginit++`](native-models.md#error-messages-of-nrginit),
[`nrginit`](nrginit-legacy.md#working-directory-and-results) and the [configuration with CMake](getting-started.md#if-the-configuration-fails). `nrg` does not create a log file;
redirect the output with `nrg > log 2>&1`.

## Reading the log of `nrg`

The output begins with the compilation date, the compiler and the platform, the [configuration of the numerical libraries](parallelism.md#startup-diagnostics), the list of
unused settings and the list of all parameters. A `*` marks the parameters set in `param`. `Timestamp` belongs to the source code, not to the run. The log does not contain the
[version](getting-started.md#several-installations). Then follows a block for each iteration:

```text
Stats: nr=15 min=1 max=20

 ***** [NRG] Iteration 2/8 (scale 0.3503512416799742) *****
[1] xi(1)=0.31801074955794711 xi_scaled(1)=0.90769123018673847 zeta(2)=0
Cmax=5.0281467154416992 nrkept=71 nrkeptmult=149 nrall=126 nrallmult=256
Kept: 71 out of 126, ratio=0.563
Total energy=-1.2616174451040834  Egs=-0.8164610258060232
<n_d>=    0.9408548671
<Qtot>=  -0.05952744936
Memory used: 18 MB Time elapsed: 0.001 s
```

| Line | Meaning |
| --- | --- |
| `Stats:` | Number of symmetry sectors and the smallest and largest dimension of their matrices, for the iteration that **follows**. The largest matrix determines most of the time. |
| `[NRG] Iteration N/Nmax (scale ...)` | Iteration $N$ with the shell scale $\omega_N$ in the [unit of energy](parameter-reference.md#energy-units). DM-NRG, CFS, FDM and TDNRG add a second sweep, marked `[DM]`. With `substeps=true` each channel is an iteration. |
| `[i] xi(n)= xi_scaled(n)= zeta(n+1)=` | Coefficient set `i`: the hopping between the sites $n$ and $n+1$ and the energy of site $n+1$, in the unit of energy. `xi_scaled` is the hopping divided by $\omega_N$ and tends to 1. |
| `Cmax=`, `Kept:`, `Safeguard:` | Truncation, see [how the number of states is determined](parameter-reference.md#how-the-number-of-states-is-determined). |
| `Total energy=` | Ground-state energy of the chain up to this iteration, in the unit of energy. |
| `Egs=` | Lowest eigenvalue of this iteration in units of $\omega_N$. `Total energy` increases by `Egs` times $\omega_N$. |
| `<n_d>=` | Expectation values, as in the row of `custom`. |
| `Memory used`, `Time elapsed` | For MPI rank 0, since the start of the program. |

After the iterations the output contains the total energy, [sums and moments of the spectra](output-formats.md#standard-output-standard-error-and-log), the peak memory
and a table of times. In this table `diag` includes the construction of the Hamiltonian matrices, and `recalc` is the recalculation of the operators.

Messages about files and density matrices use the zero-based index $N-1$: `Loading checkpoint for iteration 11`, `[FDM] 11` and the
file `unitary11` belong to `Iteration 12/12`. See [shell indices](hdf5-output.md#shell-indices).

**Total energy.** This is the ground-state energy of the finite chain with the impurity, relative to the Fermi level. It includes the
energy of the bath. For the impurity contribution subtract the total energy of a run without the impurity (`model=CLEAN`) with the same discretization and chain
length. For further processing read `E0` from [`flow.jsonl`](output-formats.md#flowjson-and-flowjsonl) or `total_energy` from
[`raw.h5`](hdf5-output.md); `td` and `custom` do not contain it.

**Memory.** On Linux `Memory used` is the largest **virtual** size of the process up to this point. With threaded MKL
or MPI it can be much larger than the memory in use. On macOS it is the resident memory at this moment. To set the memory limit of a batch job, use the
maximum resident size reported by the batch system or by `/usr/bin/time -v`. See also [memory and disk space](parallelism.md#memory-and-disk-space).

## Warnings of `nrg`

A warning does not change the exit status; the run ends with status 0.

| Message | Meaning |
| --- | --- |
| `WARNING: specd: no operators in data match ...` | No file is written for this pair. The operator is not in `ops`, the name is misspelled, or the operator has [another type](parameter-reference.md#operators-and-algorithms). |
| `WARNING: all matrix elements of the operator ... in data are zero` | The spectra and susceptibilities of this operator are zero. This is correct if the operator vanishes for these parameters, e.g. `self_d` for $U=0$. Otherwise it changes the conserved quantum numbers, e.g. `SX` in `QSZ`: use `SZ`, or [a symmetry type in which the operator is allowed](native-observables.md#localized-spins-oscillators-and-global-operators), or it acts on states that the seed does not contain. |
| `WARNING: Values are not in ascending order. Bug in LAPACK dsyev* routines.` | Eigenvalues are in the wrong order by more than the rounding error. The LAPACK library is faulty. Use another routine, e.g. `diag=dsyev`, or another library. |
| `WARNING: we are probably discarding too much weight!` | The [trimming of the bins](parameter-reference.md#spectral-binning-patching-and-formatting) removed a weight above $10^{-8}$. Reduce `discard_trim`. |
| `WARNING: keep=... limited the number of states at N=...` | The listed shells were truncated below the energy `keepenergy`. Increase `keep`; see [how the number of states is determined](parameter-reference.md#how-the-number-of-states-is-determined). |
| `WARNING: the chain is too short for T=...`, `... too long for the algorithms finite, dmnrg and cfs ...` | The energy scale of the last shell is far from `T`, and the spectra and `customfdm` are wrong. Generate `data` with the [length that corresponds to `T`](parameter-reference.md#temperature-and-chain-length). |
| `WARNING: fdmexpvn=... is outside the calculated shells` | `customfdm` contains only the header. Omit `fdmexpvn`, or set it to `Ninit` or larger. |
| `Warning: the states with the lowest quasienergies were discarded` | See [averages in Floquet calculations](floquet-formalism.md#what-can-be-used). |
| `dsyevd failed to converge ... Retrying with dsyev` | The block is diagonalized again with another routine. The result is correct. |

## Error messages of `nrg`

Errors are written to standard error, except the messages about missing files `data` and `param`, which go to standard output. The exit status is 1. With an MPI
launcher it is the status that the launcher returns, also nonzero.

### Values in `param`

| Message | Cause | What to do |
| --- | --- | --- |
| `Invalid parameter keep: Lexical cast [1e3] failed.` | The value in the brackets is not a valid number for this parameter: an exponent or decimal point in an integer, an expression, an empty value, or a comment after a number. | Correct the value in `param`. |
| `Invalid parameter fdm: Invalid boolean value [ja]; expected yes/no, true/false, or 1/0.` | As above, for a boolean parameter. The tools write `hardgap: Invalid boolean value [ja]`. | As above. |
| `Unknown strategy=...`, `Invalid keepall=...` | The value is misspelled, quoted or followed by a comment. | Correct the value. |
| `diag=... is not available for real matrix elements` or `... for complex matrix elements` | `diag` is misspelled, or a routine for real matrices is used with complex data or vice versa. | Remove `diag`, see [eigensolvers](parameter-reference.md#eigensolvers-and-backends). |
| `Duplicate keyword: keep` | The parameter occurs twice in one block. | Remove one of the lines. |
| `Block param not found in input file param.` | The line `[param]` is missing, or the file begins with a byte-order mark. | Save the file as UTF-8 without BOM. |
| `... requires the temperature: set T in the [param] section` | The method named in the message calculates quantities at the temperature `T`, which has no default value. | Set `T`, and check that the [chain length](parameter-reference.md#temperature-and-chain-length) corresponds to it. |
| `accumulation=... requires linstep>0` | Without linear bins below `accumulation` the weight of bound states would be assigned to wrong energies. | Set `linstep` to the [required resolution](parameter-reference.md#accumulation-and-linear-mesh). |
| `floquet=true does not support fdm, ...` | The full density matrix has [no meaning in a Floquet calculation](floquet-formalism.md#spectral-algorithms-in-floquet-mode). | Use `cfs` or `dmnrg`, and `customfloquet` for averages. |
| `The calculation has ... iterations, the maximum is 999.` | The chain is too long. With `substeps=true` the number of iterations is `Nmax` times the number of channels. | Shorten the chain. |

### `data` does not agree with `param`

| Message | Cause | What to do |
| --- | --- | --- |
| `Input file 'data' does not exist. Terminating.` | The initialization was not run, or it failed. | See the output of the initializer. |
| `param has symtype=..., but data was generated for symtype=...` | `symtype` is missing in `param`, differs from that in `data`, or is followed by a comment. | Correct `symtype`, or generate `data` again. |
| `data has format version ..., expected ...` | `data` was written by another release. | Generate `data` with the same release as `nrg`. |
| `The last index in the tables of Wilson-chain coefficients is 0, expected ...` | `data` was generated with `tri=cpp`, but `param` contains another value. | Use the same `tri`, or generate `data` again. |
| `tri=cpp requires the tables of the discretized band` | `param` contains `tri=cpp`, but `data` was generated without it. | As above. |
| `Unknown block 2 in data file.` or `read_one() error. Input is corrupted.` | The coefficient tables in `data` do not correspond to `param`. Usually `polarized`, `pol2x2` or `rungs` was changed after `data` was generated. | Generate `data` again. |
| `Failed reading quantum numbers.` | `data` is incomplete. | Generate `data` again; check the disk space. |
| `substeps=true with several channels requires Ninit=0` | The seed contains sites that would be added again. | Generate `data` with `Ninit=0`. |
| `Should never be reached.` or `Global operator ... is not supported for symmetry ...` | An operator in `data` has a type or name that this symmetry type does not support. | See [operator types](native-observables.md#operator-types-and-symmetry-types) and [global operators](native-observables.md#names-of-global-operators). |

`Should never be reached.` is a failed assertion. Its output contains a `Backtrace:` and the text `#### EXITING DUE TO FAILED ASSERTION.`, followed by the source file and the condition that is not satisfied. Other failed assertions are errors in the program: please
[report them](https://github.com/rokzitko/nrgljubljana/issues) with `param` and `data`.

### Files and checkpoints

| Message | Cause | What to do |
| --- | --- | --- |
| `Failed to create temporary workdir in DIR` | The directory given with `-w` or `NRG_WORKDIR` does not exist or is not writable. | Create it. |
| `Can't open td for writing`, `Error writing td` | The directory is write-protected or the disk is full. The results are incomplete, and `DONE` is not created. | Free the disk space and repeat the run. |
| `Checkpoint ... is incompatible with the current calculation` | `param` or `data` was changed after the checkpoint was written. Comments and output options count as changes. | Restore the original file, or use a new directory. |
| `resume=true requires an exact persistent workdir` | The option `--checkpoint-dir DIR` is missing. | Add it, or remove `resume=true`. |
| `An exact persistent workdir requires resume=true` | `--checkpoint-dir` is given, but `param` does not contain `resume=true`. | Add `resume=true`. |
