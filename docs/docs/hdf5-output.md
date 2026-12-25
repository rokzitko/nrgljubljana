# HDF5 Output And Shell Indices

The HDF5 files `raw.h5` and `raw-dm.h5` contain the eigenvalues, eigenvectors and operator matrices of the shells
in double precision. The numbering of the shells [below](#shell-indices) applies to all output files. The text files are described in
[Output formats](output-formats.md).

## HDF5 Output

With `h5raw=true`, `nrg` writes `raw.h5` in the forward sweep and, if an algorithm needs density matrices,
`raw-dm.h5` in the backward sweep. Existing files are overwritten. `h5all=true` selects all iterations and `h5last=true` (the default) the last one.
The parameters `h5ham`, `h5ops`, `h5vectors`, `h5U`, and `h5struct`
[add further data](parameter-reference.md#logging-diagnostics-hdf5-and-compatibility) for the selected iterations.

In the following table `<N>` is the iteration number printed in the log,
`Iteration N/Nmax`, and `<I>` the quantum numbers of a sector joined by underscores, e.g. `-1_2` in `QS` for $Q=-1$,
$2S+1=2$. The seed is stored in the group `<Ninit>`, with `h5all=true` only. With `absolute=true` the unit $\omega_N$ in the table is replaced by
the unit of energy. With `diagratio<1`, `eigen` contains only the calculated eigenpairs.

| Dataset | Content | Unit | Written with |
| --- | --- | --- | --- |
| `params/<name>` | Value of each solver parameter | | always |
| `<N>/eigen/<I>/value_orig` | Eigenvalues of the rescaled Hamiltonian as computed | $\omega_N$ | `h5all`, `h5last` |
| `<N>/eigen/<I>/value_zero` | As above, relative to the ground state of the shell | $\omega_N$ | " |
| `<N>/eigen/<I>/value_corr` | As above, after `fixeps` | $\omega_N$ | " |
| `<N>/eigen/<I>/crit` | Truncation criterion | $\omega_N$ | " |
| `<N>/eigen/<I>/nrkept` | Number of kept multiplets | | " |
| `<N>/eigen/<I>/absenergy_zero` | `value_zero` times $\omega_N$ | energy | " |
| `<N>/eigen/<I>/absenergy` | Total energy, including the ground-state energies of all shells up to `<N>`; not for the seed | energy | " |
| `<N>/eigen/<I>/matrix` | Eigenvectors, one per **row** | | `h5vectors`; seed always |
| <code>&lt;N&gt;/U/&lt;I&gt;/&lt;I'&gt;&#124;nr=&lt;k&gt;</code> | Blocks of the eigenvectors that belong to the sector `<I'>` of the preceding shell and the state `k` of the added site | | `h5U` |
| `<N>/structure/<I>/ancestors` | Sectors of the preceding shell that contribute to `<I>` | | `h5struct` |
| `<N>/hamiltonian/<I>/matrix` | Hamiltonian before diagonalization | $\omega_N$ | `h5ham` |
| `<N>/<type>/<name>/<I1>/<I2>/matrix` | Reduced matrix elements of an operator | that of the operator | `h5ops`; seed always |
| `stats/<N>/scale`, `stats/<N>/energyscale` | Unit of the stored eigenvalues, and $\omega_N$. They differ only for `absolute=true`, where `scale` is 1. | energy | always |
| `stats/<N>/Teff` | $T_N=\omega_N/\mathtt{betabar}$ | energy | " |
| `stats/<N>/rel_Egs`, `stats/<N>/abs_Egs` | Lowest eigenvalue of the shell | $\omega_N$, energy | " |
| `stats/<N>/energy_offset` | Sum of `abs_Egs` through `<N>` and the ground-state energy of the seed | energy | " |
| `stats/GS_energy`, `total_energy` | Ground-state energy after the last iteration | energy | " |
| `expv/<name>` | Expectation values of the last shell | | " |
| `store/<N>/data/<I>/{min,max,kept,total}` | Range of the discarded states, and the numbers of kept and of all multiplets | | `h5all` |
| `fdm/{E,F,S,C,Z}` | [FDM thermodynamics](output-formats.md#fdm-tables), in `raw-dm.h5` | `E`, `F`: energy; `S`, `C`: $k_B$; `Z`: none | `fdm=true` |
| `fdm/expv/<name>` | FDM expectation values, in `raw-dm.h5` | that of the operator | `fdm=true` and `fdmexpv=true` |

`raw-dm.h5` contains `params`, `fdm`, the seed, `structure` and the operator matrices, but no eigenvalues and eigenvectors of the
iterations, `U`, `hamiltonian`, `stats` or `store`. The matrices of operators that `nrg` calculates only in the backward sweep, e.g. those of a doublet for
`fdm` spectra, are stored only there.

The operator types in `<type>` are

| Group | Operators |
| --- | --- |
| `s`, `sp`, `sg` | Singlets: ordinary, odd under parity, global |
| `d`, `t`, `quint`, `q`, `ot` | Doublets, triplets, quintuplets, quadruplets, orbital triplets |
| `tensor` | General symplectic tensors: `tensor/<name>/<copy>/<I1>/<I2>/matrix`, and `tensor/<name>/labels` with the spin, the parity and the symplectic weight |

A reduced matrix element uses the [operator conventions](operator-conventions.md) of the symmetry type.
Row and column indices count the states of the bra sector `<I1>` and of the ket sector `<I2>` in the order of `eigen`.

Example in Python, for the lowest levels of iteration 4 in a `QS` calculation with `h5all=true`:

```python
import h5py, numpy as np

with h5py.File("raw.h5") as f:
    scale = f["stats/4/scale"][0]
    levels = [(e, name) for name, g in f["4/eigen"].items() for e in g["value_zero"][()]]
    for e, name in sorted(levels)[:5]:
        print(f"{name:>6}  {e:.6f} omega_N = {e * scale:.6f}")
    print("ground-state energy", f["total_energy"][0])
```

Parameters and other single values are arrays with one element. For a complex matrix the
path in the table contains the real part, and the path with the suffix `-imag` the imaginary part.

For `tri=cpp` with Lanczos, `params/preccpp` records the effective precision
in bits. With automatic precision, the startup parameter list shows the
4096-bit minimum. The tridiagonalization log reports the chosen precision
after reading the chain length from `data`.

`h5U=true` stores only the blocks of preceding sectors with at least one kept state. The numbers `k` in `|nr=<k>` can therefore have gaps.
With the symplectic symmetry types, the group `structure/<I>` also contains the arrays `local_multiplets`
and `fusion_copies`, with zero-based numbers for each element of `ancestors`.

## Shell Indices

The iterations are numbered in two ways: with the number $N$ of the log
(`Iteration N/Nmax`), which runs from `Ninit+1` to `Nmax`, or with the zero-based index
$N-1$ of the added Wilson site. The scale $\omega_N$ in the
[definition of the shell scale](parameter-reference.md#energy-units) uses the zero-based index.

| File or parameter | Label of iteration $N$ | Label of the seed |
| --- | --- | --- |
| Log, `flow.jsonl` (`N`), `td_truncation.dat` (`N`), `discarded_weight.dat` (`N`), `dhdz-states.dat`, `impurity_entanglement.dat`, HDF5 groups | $N$ | `Ninit` |
| `absolute_energies.dat` | $N$ | absent |
| `energies.nrg`, `states.nrg`, `report.nrg` | $N-1$ | `Ninit-1`, but `0` for `Ninit=0` |
| `subspaces.dat`, `tdnrg_shells.dat`, `ndx` in all files, `unitaryN`, `rhoN`, `rhofdmN` | $N-1$ | absent |
| Parameters `fdmexpvn`, `keepall` | $N-1$ | |
| `td`, `custom`, `annotated.dat` | none; one row or block for each iteration | first row or block, with `calc0=true` |

With interleaved channels (`substeps=true`) each substep counts as an iteration.
Some messages in the log also use the label $N-1$: `Loading checkpoint for iteration ...`, `Resuming through iteration ...`, `[FDM] ...`, `[DM] ...`,
the shell weights `w[...]`, `Skipping custom at N=...` and the Floquet warning `... were discarded at N=...`.

Example for `Ninit=0`, `Nmax=4`, `Lambda=2`, `discretization=Z`, `bandrescale=2`:

| Log | $\omega$ | `flow.jsonl` `N`, `ndx` | `energies.nrg` | `absolute_energies.dat` | HDF5 |
| --- | --- | --- | --- | --- | --- |
| Before NRG iteration | 2.0403 | 0, 0 | 0 | | `0` |
| 1/4 | 1.4427 | 1, 0 | 0 | 1 | `1` |
| 2/4 | 1.0201 | 2, 1 | 1 | 2 | `2` |
| 3/4 | 0.7213 | 3, 2 | 2 | 3 | `3` |
| 4/4 | 0.5101 | 4, 3 | 3 | 4 | `4` |

Match the shells of different files by $\omega$ or $T$, which most files contain.
