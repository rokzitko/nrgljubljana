# HDF5 Output And Shell Indices

This page describes the contents of `raw.h5` and `raw-dm.h5`, and the numbering
of the shells in all output files. The text files are described in
[Output formats](output-formats.md).

## HDF5 Output

`h5raw=true` opens `raw.h5` for the main phase and `raw-dm.h5` for a requested
second phase in overwrite mode. The files have no root schema-version marker.
Their hierarchy depends on `h5all`, `h5last`, `h5ham`, `h5ops`, `h5vectors`,
`h5U`, and `h5struct`.

For each iteration selected by `h5all` or `h5last`, `h5ham=true` writes the Hamiltonian
once during the eigenpair pass or the reconstruction of a checkpointed iteration.
The eigenvalues-only pass in partial diagonalization supplies thermodynamics and the truncation cutoff.

In the following table `<N>` is the iteration number printed in the log,
`Iteration N/Nmax`, and `<I>` the quantum numbers of a sector joined by underscores, e.g. `-1_2` in `QS` for $Q=-1$,
$2S+1=2$. The seed is stored in the group `<Ninit>`, with `h5all=true` only.

| Dataset | Content | Unit | Written with |
| --- | --- | --- | --- |
| `params/<name>` | Value of each solver parameter | | always |
| `<N>/eigen/<I>/value_orig` | Eigenvalues of the rescaled Hamiltonian as computed | $\omega_N$ | `h5all`, `h5last` |
| `<N>/eigen/<I>/value_zero` | As above, relative to the ground state of the shell | $\omega_N$ | " |
| `<N>/eigen/<I>/value_corr` | As above, after `fixeps` | $\omega_N$ | " |
| `<N>/eigen/<I>/crit` | Truncation criterion | $\omega_N$ | " |
| `<N>/eigen/<I>/nrkept` | Number of retained multiplets | | " |
| `<N>/eigen/<I>/absenergy_zero` | `value_zero` times $\omega_N$ | energy | " |
| `<N>/eigen/<I>/absenergy` | Total energy, including the ground-state energies of all shells up to `<N>`; not for the seed | energy | " |
| `<N>/eigen/<I>/matrix` | Eigenvectors, one per **row** | | `h5vectors`; seed always |
| <code>&lt;N&gt;/U/&lt;I&gt;/&lt;I'&gt;&#124;nr=&lt;k&gt;</code> | Blocks of the eigenvectors that belong to the sector `<I'>` of the preceding shell and the state `k` of the added site | | `h5U` |
| `<N>/structure/<I>/ancestors` | Sectors of the preceding shell that contribute to `<I>` | | `h5struct` |
| `<N>/hamiltonian/<I>/matrix` | Hamiltonian before diagonalization | $\omega_N$ | `h5ham` |
| `<N>/<type>/<name>/<I1>/<I2>/matrix` | Reduced matrix elements of an operator | that of the operator | `h5ops`; seed always |
| `stats/<N>/scale`, `stats/<N>/energyscale` | Unit of the stored eigenvalues, and $\omega_N$. They differ only for `absolute=true`, where `scale` is 1. | energy | always |
| `stats/<N>/Teff` | $T_N=\omega_N/\bar\beta$ | energy | " |
| `stats/<N>/rel_Egs`, `stats/<N>/abs_Egs` | Lowest eigenvalue of the shell | $\omega_N$, energy | " |
| `stats/<N>/energy_offset` | Sum of `abs_Egs` through `<N>` and the ground-state energy of the seed | energy | " |
| `stats/GS_energy`, `total_energy` | Ground-state energy after the last iteration | energy | " |
| `expv/<name>` | Expectation values of the last shell | | " |
| `store/<N>/data/<I>/{min,max,kept,total}` | Range of the discarded states, and the numbers of retained and of all states | | `h5all` |
| `fdm/{E,F,S,C,Z}`, `fdm/expv/<name>` | [FDM results](output-formats.md#fdm-tables), in `raw-dm.h5` | energy, $k_B$ | `fdm=true` |

The operator types are

| Group | Operators |
| --- | --- |
| `s`, `sp`, `sg` | Singlets: ordinary, odd under parity, global |
| `d`, `t`, `quint`, `q`, `ot` | Doublets, triplets, quintuplets, quadruplets, orbital triplets |
| `tensor` | General symplectic tensors, with a number for each copy |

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

Parameter and scalar values are commonly stored as one-element datasets rather
than HDF5 scalar datasets. A complex matrix is split into a real dataset at the
base path and an imaginary dataset with the suffix `-imag`. With `h5all=true`, seed
operators and eigenspectrum vectors are stored independently of `h5ops` and
`h5vectors`; those parameters control later iteration saves. Consumers must
inspect the actual file produced by their release and parameter set.

For `tri=cpp` with Lanczos, `params/preccpp` records the effective precision
in bits. With automatic precision, the startup parameter list shows the
4096-bit minimum. The tridiagonalization log reports the chosen precision
after reading the chain length from `data`.

`h5U=true` stores only ancestor blocks with positive width. Internal
zero-width combination slots are retained for recalculation indexing but are
not exposed as HDF5 datasets; `|nr=` keeps the original combination index.
Symplectic `structure/<invariant>` groups include zero-based `local_multiplets`
and `fusion_copies` arrays aligned with `ancestors`.

## Shell Indices

The iterations are numbered in two ways: with the number $N$ of the log
(`Iteration N/Nmax`), which runs from `Ninit+1` to `Nmax`, or with the zero-based index
$N-1$ of the added Wilson site. The scale $\omega_N$ in the
[definition of the shell scale](parameter-reference.md#energy-units) uses the zero-based index.

| File or parameter | Label of iteration $N$ | Label of the seed |
| --- | --- | --- |
| Log, `flow.jsonl` (`N`), `td_truncation.dat` (`N`), `discarded_weight.dat` (`N`), `dhdz-states.dat`, HDF5 groups | $N$ | `Ninit` |
| `absolute_energies.dat` | $N$ | absent |
| `energies.nrg`, `states.nrg`, `report.nrg` | $N-1$ | `Ninit-1`, but `0` for `Ninit=0` |
| `subspaces.dat`, `tdnrg_shells.dat`, `ndx` in all files, `unitaryN`, `rhoN`, `rhofdmN` | $N-1$ | absent |
| Parameters `fdmexpvn`, `keepall` | $N-1$ | |
| `td`, `custom`, `annotated.dat` | none; one row or block for each iteration | first row or block, with `calc0=true` |

With interleaved channels (`substeps=true`) each substep counts as an iteration.

Example for `Ninit=0`, `Nmax=4`, `Lambda=2`, `discretization=Z`, `bandrescale=2`:

| Log | $\omega$ | `flow.jsonl` `N`, `ndx` | `energies.nrg` | `absolute_energies.dat` | HDF5 |
| --- | --- | --- | --- | --- | --- |
| Before NRG iteration | 2.0403 | 0, 0 | 0 | | `0` |
| 1/4 | 1.4427 | 1, 0 | 0 | 1 | `1` |
| 2/4 | 1.0201 | 2, 1 | 1 | 2 | `2` |
| 3/4 | 0.7213 | 3, 2 | 2 | 3 | `3` |
| 4/4 | 0.5101 | 4, 3 | 3 | 4 | `4` |

Shells can be matched reliably with $\omega$ or $T$, which most files contain.
