# Output Format Reference

This page describes the files written by the initializers and by
`nrg`: when each file is written, its columns, units and normalization. The
[`data` file](data-format.md) and the [HDF5 files](hdf5-output.md) have separate pages.

Binary files, HDF5 files, [diagnostic files](#diagnostic-text-files),
Mathematica expressions, the text on the console and the files in the temporary workdir
can change between releases.

## List Of Files

| File | Written when | Content |
| --- | --- | --- |
| `data` | `nrginit++`, `nrginit` or `instantiate` | Input for `nrg` of the same release. |
| `mmalog` | `nrginit` | Log of the Mathematica initializer. |
| `data.in` | The initializer generates a template | Input for `instantiate`, not for `nrg`. |
| `dhdz.in` | Adaptive inputs are generated | Derivatives of the seed and the Wilson chain with respect to $z$, matched to `data` and the chain parameters. See [derivative input records](nrginit-workflow.md#prepare-adaptive-spectra). |
| `seed.vec` | Initializer, for `tdnrg` calculations | Eigenvectors of the seed; must belong to the same `data`. |
| `td` | Always | [Thermodynamic functions](#thermodynamics-td) at the temperatures of the shells. |
| `custom` | Always | [Expectation values](#expectation-values-custom) at the temperatures of the shells. |
| `customfloquet` | `floquet=true` | [Expectation values averaged over one period](#customfloquet) of the drive. |
| `impurity_entanglement.dat` | `impurity_entanglement=true` | [Bare impurity entropy](#bare-impurity-entropy), degeneracy of the ground state and spectrum of the impurity density matrix. |
| `tdfdm` | Any FDM algorithm | [FDM thermodynamics](#tdfdm) at the temperature `T`. |
| `customfdm` | `fdmexpv=true` | [FDM expectation values](#customfdm) at the temperature `T`. |
| `*_dens_*.dat` | A spectrum or response is requested | [Text table](#spectral-and-response-files) on real or Matsubara frequencies, or as a function of temperature. |
| `*_dens_*.bin` | `savebins=true` for a real-frequency spectrum without z sensitivities | [Unbroadened weights](#unbroadened-bin), binary. |
| `*_dens_*.h5` | `savebins=true` for a real-frequency spectrum with z sensitivities | [Unbroadened weights and z sensitivities](#unbroadened-hdf5-spectra). |
| `tdnrg_<op>.dat`, `tdnrg_<op>.bin`, `tdnrg_shells.dat` | `tdnrg=final` or `tdnrg=local` | [Time evolution of singlet operators](#tdnrg_opdat) after a quench. |
| `tdnrg_work.bin`, `tdnrg_echo.dat` | `tdnrg=final` and `tdnrg_work=true` | [Work probabilities, Loschmidt amplitude and echo](#tdnrg_workbin-and-tdnrg_echodat). |
| `tdnrg_spec_<name>.bin` | `tdnrg_spec` | [Weights of the spectral function after a quench](#tdnrg_spec_namebin). |
| `annotated.dat` | `dumpannotated>0` | [Lowest levels of each shell](#annotateddat) with quantum numbers (RG flow). |
| `flow.json`, `flow.jsonl` | `dumpflow>0` | [RG flow](#flowjson-and-flowjsonl) for the flow viewer, with shell scales and parameters. |
| `discarded_weight.dat` | `discarded_weight=true` | [Truncation error per shell](#discarded_weightdat) from reduced density matrices. |
| `entanglement/flow.json`, `entanglement/flow.jsonl` | `entanglement_flow>0` | [Entanglement spectra](#entanglementflowjson-and-entanglementflowjsonl) of the reduced density matrices, in the flow format. |
| `td_truncation.dat` | `td_truncation=true` | [Estimate of the truncation error](#td_truncationdat) of `td`. |
| `dhdz-states.dat` | `adaptive_broadening=true` | [Energy slopes](#dhdz-statesdat) $\partial E/\partial z$ for the seed and each iteration. |
| `energies.nrg` | `dumpenergies=true` | [Eigenvalues](#energiesnrg-and-statesnrg) of all subspaces. |
| `states.nrg` | `dumpstates=true` | [Eigenvalues and eigenvectors](#energiesnrg-and-statesnrg). |
| `report.nrg` | `reportdiagonal>0` | [Diagonal matrix elements](#reportnrg) of the lowest states of each subspace. |
| `absolute_energies.dat` | `dumpabsenergies=true` | [Energies relative to the ground state of the last shell](#absolute_energiesdat). |
| `subspaces.dat` | `dumpsubspaces=true` | [Dimensions of the subspaces](#subspacesdat). |
| `raw.h5` | `h5raw=true` | [HDF5 data](hdf5-output.md) of the NRG sweep. |
| `raw-dm.h5` | `h5raw=true` and a second sweep | HDF5 data of the DM-NRG and FDM sweep. |
| `DONE` | `done=true` and successful completion | Empty file that marks success. |
| `unitaryN`, `rhoN`, `rhofdmN`, `rhogsN`, `rhoddN` | Needed by a second sweep or by `resume=true` | [Boost archives](#workdir-files) in the temporary workdir or the checkpoint directory. |
| `tdnrg_scales`, a copy of `seed.vec` | `tdnrg=initial` | Energy scales and seed of the initial Hamiltonian, in the checkpoint directory. |
| `.nrg.lock` | `--checkpoint-dir` | Lock that prevents simultaneous use of the directory. |

Extension modules in C++ or Mathematica can write further files.
With `nrg --hook FILE` the hook chooses its own output files and must finish
successfully before `DONE` is written. The installed examples and their table formats are
described in `share/ljubljana/hooks/README.md`; their run scripts
use a fresh directory to keep results from different hooks separate.

## Common Conventions

All energies, frequencies and temperatures are in the [unit of energy](parameter-reference.md#energy-units)
of the calculation unless stated otherwise. With `bandrescale=1` this
is the half-bandwidth.

- $\omega_N$ is the scale of the shell to which a row belongs, printed in the log as `scale`. The formula for it is in
  [Energy units](parameter-reference.md#energy-units). The files do not use the same number for the same shell; see
  [shell indices](hdf5-output.md#shell-indices).
- $T_N=\omega_N/\bar\beta$ is the temperature of the shell, with $\bar\beta$ = `betabar`.
- A level of a subspace is a multiplet. Its multiplicity is the number of physical states. All thermal averages
  contain the multiplicity.
- With `absolute=true` the energies of a shell are calculated in the unit of energy. Files that give eigenvalues in units of $\omega_N$
  by default then contain them in the unit of energy, except `flow.jsonl` and `discarded_weight.dat`.
- Text tables are separated by whitespace, and lines with `#` name the columns. The parameters `width_td` and `width_custom` give the
  smallest width of a column, `prec_td`, `prec_custom` and `prec_xy` the number of significant digits. Longer values exceed the width.
- Text tables contain only the real part of a complex value unless a column for the imaginary part is listed.

## Locations And Lifecycle

The initializers and `nrg` read their input from the current directory and write the results there.
Two options move the intermediate files, but not the results:

- `nrg -w DIR` or `NRG_WORKDIR=DIR` selects the directory in which `nrg` creates its
  temporary workdir.
- `nrg --checkpoint-dir DIR` creates or reopens exactly `DIR` for the
  files of `resume=true`, which it requires, and locks it against use by another process.

**Success.** `nrg` returns 0 after success and 1 after an error.
It removes `DONE` at startup and, with `done=true`, creates an empty `DONE` only
after all requested calculations. Do not use results in a directory without `DONE`, unless `done=false`.

**Files of an earlier run** remain if they are not written again, e.g. spectra that are no longer requested.
If `nrg` stops because of an error in `param` or `data`, the old
`td`, `custom` and other results are unchanged, but `DONE` has been removed. If it stops later, they have been overwritten.
The results are written directly to the final files, so an interrupted run leaves incomplete files.

**A run that is killed** (time limit of a batch system, Ctrl-C) leaves its temporary workdir behind, a directory with a random name of
six characters such as `JUyMWg` in the current directory, or in the one given with `-w`. The output contains its name
as `workdir=./JUyMWg`. It can contain many gigabytes and has to be removed by hand.

**Do not start two runs in the same directory**: they overwrite each other's files. Only a checkpoint directory is locked.

**Full or write-protected disk.** If a result file cannot be opened or written completely, `nrg` stops with status 1 and a message such as `Can't open td for writing` or `Error writing td`, and does not
create `DONE`.

## Thermodynamics: `td`

`td` contains the thermodynamic functions of each shell at its temperature $T_N$. It is always written. One line names the
columns, and each following line belongs to one shell:

```text
#               T           <Sz^2>              <Q>            <Q^2>              <E>            <E^2>                C                F                S
       1.020139447     0.2751638928   -0.03678911966     0.8696561051     0.4349139256     0.3007523743     0.1116022517     -2.278648456      2.713562382
```

With `calc0=true` (the default) the first line belongs to the seed, and `td` has $\mathtt{Nmax}-\mathtt{Ninit}+1$ lines
of data, where `Nmax` is the last site of the chain, or $K(\mathtt{Nmax}-\mathtt{Ninit})+1$ with `substeps=true` and $K$ channels. With `calc0=false`
the line of the seed is absent.

| Field | Meaning |
| --- | --- |
| `T` | Temperature of the shell, $T_N=\omega_N/\bar\beta$, in the unit of energy. |
| symmetry fields | Thermal moments of the conserved quantum numbers, see below. |
| `<E>` | $\beta\langle H\rangle$, dimensionless. |
| `<E^2>` | $\beta^2\langle H^2\rangle$, dimensionless. |
| `C` | Heat capacity in units of $k_B$. |
| `F` | $F/(k_BT)=-\ln Z$. |
| `S` | Entropy in units of $k_B$. |

The averages are over all computed states of the shell, before truncation, with Boltzmann weights from the
eigenvalues before the `fixeps` correction. The energy zero for
`<E>`, `<E^2>`, and `F` is the unrestricted ground
state of that shell, including when `project` selects a higher sector.
To recover the mean excitation energy in the unit of energy, multiply
`<E>` by the temperature in the same line. Multiply `<E^2>` by its square to recover
the second moment. Add the ground-state energy to compare
absolute energies. `C` and `S` do not depend on the choice of the energy zero.

The symmetry fields stand between `T` and `<E>` in this order:

| Symmetry | Fields |
| --- | --- |
| `NONE`, `P`, `PP` | none |
| `U1` | `<Q>`, `<Q^2>` |
| `SU2` | `<Q^2>` |
| `SL` | `<Q>`, `<Q^2>`, `<sQ^2>` |
| `SL3` | `<Q1>`, `<Q1^2>`, `<sQ1^2>`, `<Q2>`, `<Q2^2>`, `<sQ2^2>`, `<Q3>`, `<Q3^2>`, `<sQ3^2>` |
| `QS`, `QSLR` | `<Sz^2>`, `<Q>`, `<Q^2>` |
| `QSZ`, `QSZLR` | `<Sz^2>`, `<Sz>`, `<Q>`, `<Q^2>` |
| `QSZ4` | `<Q>`, `<Q^2>` |
| `QST`, `QSTZ` | `<Sz^2>`, `<Tz^2>`, `<Q>`, `<Q^2>` |
| `QSZTZ` | `<Sz>`, `<Sz^2>`, `<Tz>`, `<Tz^2>`, `<Q>`, `<Q^2>` |
| `QJ` | `<Jz^2>`, `<Q>`, `<Q^2>` |
| `SPSU2`, `SPSU2LR` | `<Sz^2>` |
| `SPU1`, `SPU1LR` | `<Sz^2>`, `<Sz>` |
| `SPZ4` | none |
| `ISO`, `ISO2`, `ISOLR`, `ISO2LR` | `<Sz^2>`, `<Q^2>` |
| `ISOSZ`, `ISOSZLR` | `<Sz^2>`, `<Sz>`, `<Q^2>` |
| `SP2KSU2`, `SP2KGSU2` | `<Sz^2>`, `Tchi_z` |
| `SP2KSZ`, `SP2KGSZ` | `<Sz>`, `<Sz^2>`, `Tchi_z` |
| `SP2K`, `SP2KX4`, `SP2KY4`, `SP2KZ4` | none |
| `DBLSU2` | `<Q1^2>`, `<Q2^2>` |
| `DBLISOSZ` | `<Sz^2>`, `<Sz>`, `<Q1^2>`, `<Q2^2>` |
| `DBLQSZ` | `<Sz^2>`, `<Sz>`, `<Q1>`, `<Q1^2>`, `<Q2>`, `<Q2^2>` |

**Spin.** The fields are moments of the bare operators, with $\hbar=1$ and without the $g$ factor and the Bohr magneton.
A multiplet of total spin $S$ contributes $S(S+1)/3$ to `<Sz^2>`. For conserved total $S_z$ the susceptibility is
$T\chi_{zz}=\langle S_z^2\rangle-\langle S_z\rangle^2$ with $k_B=1$: subtract the square of `<Sz>` in a field.
`Tchi_z` of the symplectic types is this difference
for the combined bath and impurity, with $k_B=g\mu_B=1$. For the
impurity contribution subtract the value of the bath alone at the same temperature.
For a measurable susceptibility, e.g. in emu/mol or SI units, supply $g$ and $\mu_B$. The method is that of
Krishna-murthy, Wilkins and Wilson (1980), see the [references](parameter-reference.md#references).

**Charge.** `Q` is the charge relative to half filling, and `<sQ^2>` is the variance
$\langle Q^2\rangle-\langle Q\rangle^2$. The isospin types give `<Q^2>` as $4\langle I_z^2\rangle$. In `SL` and `SL3` the
seed is labeled by the number of electrons, and each added site contributes the charge $n-K$ for $K$ channels in `SL` and $n-1$ for each channel in `SL3`,
where $n$ is the number of spinless electrons. `<Q>` therefore depends on the length of the chain, e.g. $1$, $0.5$, $0$, $-0.5$, … at half
filling for one channel and one impurity orbital. Use only the variance `<sQ^2>`.

### Averaged Thermodynamics: `td-avg.dat` And `td-avg.json`

`tdavg -c -j` writes the $z$-averaged table `td-avg.dat`, with the reference
subtracted if one is given (see [`tdavg`](tools.md#tdavg)). It has the
header and the columns of `td`, with one line per temperature of the
merged mesh. `td-avg.json` records how the table was made:

```json
{
  "format": "nrgljubljana-tdavg",
  "format_version": 1,
  "program": "tdavg",
  "version": "2026.12",
  "output": {"file": "td-avg.dat", "sha256": "…", "rows": 124, "header": true},
  "input": {"file": "td.dat", "sha256": "…", "size": 39518, "columns": ["T", "<Sz^2>", "…"],
            "blocks": [{"rows": 61, "Tmin": 9.5e-10, "Tmax": 1.02}, "…"]},
  "reference": {"file": "td-ref.dat", "…": "as input"},
  "method": {"average": "arithmetic mean over the input blocks", "reference_mode": "subtract block by block",
             "mesh": "union of the block temperatures", "mesh_relative_merge_tolerance": 1e-06,
             "interpolation": "linear in T", "extrapolation": "constant-endpoint"}
}
```

`reference` is `null` without a reference, and `columns` is `null` when the
input has no header matching its column count. `sha256` is the SHA-256 hash of
the file named in `file`. A modified `td-avg.dat` no longer matches
`output.sha256`.

With `tdavg -e`, `td-avg-std.dat` and `td-avg-split.dat` have the layout of
`td-avg.dat` and hold the standard deviation over the blocks and half the
difference between the averages over the odd and the even blocks. `td-avg.json` then has an additional key:

```json
  "errors": {"std": {"file": "td-avg-std.dat", "definition": "standard deviation over the blocks (Nz-1 normalization)"},
             "split": {"file": "td-avg-split.dat", "definition": "|mean over blocks 1,3,5,... - mean over blocks 2,4,6,...|/2"}}
```

## Expectation Values: `custom`

`custom` contains the expectation values of the singlet and global operators in `data` for each shell. It is always written; without such operators it
has only the temperature column. One line numbers the columns and one names them:

```text
#               1                2
#               T              n_d
       1.020139447     0.9630254109
```

The singlet operators stand in alphabetical order, followed by the
global operators in alphabetical order. This need not be the order in `ops`.

**The first column is not the parameter `T`** but the temperature $T_N$ of the shell, as in `td`. For an average at
the temperature `T` use `fdmexpv=true`, which writes [`customfdm`](#customfdm).

With the default `strategy=kept` the averages are sums over the **kept** states of the shell, while `td` uses
all computed states. The two tables therefore have different truncation errors. For the Anderson model with $U=1$, $\Gamma=0.1$,
$\Lambda=3$ and `keep=60` the occupation at $T=0.35$ is 0.9451 with `strategy=kept` and 0.9433 with `strategy=all`, which agrees
with the converged value. The difference vanishes as `keep` increases. `strategy=all` requires larger operator matrices and more time.

If truncation leaves no stored states of the parity selected with `project`, `nrg` prints a warning
and omits the row in `custom`, while `td` still has it. Increase `keep` or use `strategy=all`.

### `customfloquet`

`customfloquet` is written with `floquet=true` in the NRG sweep. It has the format, the operators and
the temperatures of `custom`, and the averages are also over the kept states. Each Floquet state contributes once,
with the Boltzmann weight of its [period-averaged energy](floquet-formalism.md#averages-over-one-period), and the
expectation values are averages over one period of the drive.

The column `m` is a check: it is zero if truncation has kept both replicas with
$|\langle\hat M\rangle|<1$ of the populated states. Shells without such replicas are omitted, and `nrg`
prints `Skipping customfloquet at N=...`. The file can therefore have fewer rows than `custom`; match the
rows by `T`. There is no FDM version and no copy in `raw.h5`.

## Bare impurity entropy

With `impurity_entanglement=true`, `nrg` writes `impurity_entanglement.dat`
once at the end of the NRG sweep. Regenerate `data` with
[`nrginit++`](native-observables.md#bare-impurity-operators) when enabling it. For example, a spin-$1/2$ impurity in a unique singlet gives:

```text
# Impurity entanglement entropy (nats); spin 1; grouptol=0
# N g mixed trace S_vN lambda_0 lambda_1
4 1 0 1 0.69314718055994529 0.5 0.5
```

The first comment identifies the subsystem (`orbital` or `spin` followed
by $2S$) and the tolerance. The second names the columns of the single
row of data. Values have up to 17 significant digits.

| Column | Meaning |
| --- | --- |
| `N` | Final iteration number as printed in the log, counting each substep if enabled. |
| `g` | Number of physical ground states, including symmetry multiplicities. |
| `mixed` | `0` for a pure global state; `1` for an equal mixture of `g` states. |
| `trace` | Trace of the impurity density matrix before roundoff correction. |
| `S_vN` | Von Neumann entropy $-\sum_i \lambda_i \ln \lambda_i$ in nats, with zero terms omitted. |
| `lambda_0`, … | All normalized eigenvalues in descending order, including zeros: four for an orbital or $2S+1$ for a spin. |

The subsystem is the impurity alone. All bath sites, including sites zero
through `Ninit` in the seed, are traced out. The global state is the equal mixture of all final states within `grouptol`
of the lowest corrected energy, including all spin multiplet partners.
The last step keeps this full group even if it exceeds `keep`.
The tolerance is in units of $\omega_N$, or in the unit of energy
with `absolute=true`. The result does not depend on `T`, and no density-matrix sweep is needed.

For `g=1`, `S_vN` measures impurity–bath entanglement. For `g>1`, it is
the entropy of the **reduced mixture**, which can also reflect classical
uncertainty. A free spin doublet and the screened singlet above both give
$\ln 2$, but the doublet has `g=2` and `mixed=1`.

For an Anderson orbital, the singly occupied weights are equal in spin
SU(2) and measured separately with axial spin symmetry. The empty and
doubly occupied states form a two-dimensional block. In `SPSU2` and `SPU1`
the solver diagonalizes this block using the full complex expectation value
of `pair_d`, including the imaginary part absent from `custom`. For a
single Kondo spin, spin SU(2) gives $2S+1$ equal eigenvalues; axial symmetry
allows different probabilities for each spin projection.

`entanglement_flow` calculates [another quantity](#entanglementflowjson-and-entanglementflowjsonl): the entanglement across a cut between Wilson shells.

## FDM Tables

One FDM run gives one temperature, the parameter `T`: the [density matrix](parameter-reference.md#operators-and-algorithms) contains the
discarded states of the whole chain. `td` and `custom` have a row for each shell and cover many decades of temperature.
For a curve $C(T)$ or $S(T)$ from FDM, repeat the run for each `T`. `tdavg` can [average `tdfdm` and `customfdm` over $z$](tools.md#tdavg).

### `tdfdm`

`tdfdm` is written if the FDM density matrix is calculated: with `fdm`, `fdmgt`, `fdmls`, `fdmmats` or `fdmexpv`, with
`tdnrg=initial`, and with `tdnrg=local` for `tdnrg_state=thermal`. It has one row:

```text
#               T            E_fdm            C_fdm            F_fdm            S_fdm
              0.1     -2.041644463      1.843302768     -2.316274192       2.74629729
```

`T`, `E_fdm`, and `F_fdm` are in the unit of energy. `C_fdm` and `S_fdm` are in
units of $k_B$.

Let $E_0$ be the lowest energy in the selected complete basis,
$x=(E-E_0)/T$ and $Z_0$ the sum of
$\exp(-x)$ over the discarded states, including multiplet and
environment degeneracies. Then $E_{\rm fdm}=E_0+T\langle x\rangle$,
$F_{\rm fdm}=E_0-T\ln Z_0$, $S_{\rm fdm}=\ln Z_0+\langle x\rangle$ and
$C_{\rm fdm}=\langle(x-\langle x\rangle)^2\rangle$, with the averages normalized by $Z_0$. A ground multiplet
of degeneracy $g$ thus gives $S_{\rm fdm}\to\ln g$ even when `E_fdm` and
`F_fdm` agree to machine precision.

All states of the last shell count as discarded. Shells with a weight of at most `fdm_cutoff` are omitted from this trace.
With `project`, a state discarded before the last shell has half the
unrestricted environment multiplicity, and on the final shell states outside
the selected parity have zero population.

With `fdm=true` and `h5raw=true`, `raw-dm.h5` stores these quantities
under `fdm/E`, `fdm/F`, `fdm/S` and `fdm/C`. The partition function
`fdm/Z` uses the same shells and the absolute energy origin:
$Z_{\rm fdm}=Z_0\exp(-E_0/T)$. It can overflow at low temperature even
when the thermodynamic functions are finite.

With `log=w`, `w[N]` in the output is the normalized probability of shell $N$ before
`fdm_cutoff`. `wfactor[N]` is the probability of one lowest-energy
discarded state in that shell, summed over its compatible environment
configurations but excluding the multiplet degeneracy. Both are zero
for an empty shell. The diagnostic sums `ZG[N]` and `ZN[N]` omit the
environment and use the unrestricted final and shell ground energies,
respectively. They can underflow or overflow without affecting `w[N]`.

### `customfdm`

`customfdm` is written with `fdmexpv=true`. It has the format and the operators of `custom` and one row, at the
temperature `T`. The row is written at the shell
`fdmexpvn`. This requires $\mathtt{Ninit}\le\mathtt{fdmexpvn}<\mathtt{Nmax}$; otherwise the file
contains only the header lines and `nrg` prints a warning. The default is the first shell, `Ninit`
(for matrix chains with `substeps=true`, `Ninit` times the number of channels).

For a local observable every choice of `fdmexpvn` in this range
gives the same thermal trace up to roundoff. In particular, $\langle I\rangle=1$
even if truncation starts on the first shell. At shell $n$ the solver weights
the diagonal matrix elements of states discarded through $n$ by their FDM
probabilities and adds the trace with the reduced density matrix from later
shells. All states of the final shell count as discarded. `fdm_cutoff` does not affect `customfdm`.

A global operator is summed over the sites through the shell `fdmexpvn`, so its value depends on `fdmexpvn`. For states discarded
earlier, each subsequent site through `fdmexpvn` contributes its average
over all local states. For example, each such site adds one electron to
`Q1` in `QS` and zero to the charge relative to half filling, `Qtot`.
With `fdm=true` and `h5raw=true`,
`raw-dm.h5` stores the values, including the imaginary parts, under `fdm/expv/<name>`.

## Spectral And Response Files

### File Names Of Spectra

```text
<prefix>_<algorithm>_dens_<operator1>-<operator2>[-u|-d].<suffix>
```

The prefix follows from the parameter that requests the pair:

| Parameter | Prefix | Quantity |
| --- | --- | --- |
| `specd` | `spec` | Spectral function of doublet (fermion) operators |
| `specs` | `corr` | Correlator of singlet and global operators |
| `spect` | `spin` | Response of spin-triplet operators, spin-quintet operators and symplectic tensors |
| `specot` | `orbspin` | Response of orbital-triplet operators |
| `specq` | `specq` | Spectral function of quadruplet operators |
| `specgt` | `gt` | Zeroth transport moment $L_0(T)$, for the conductance |
| `speci1t` | `i1t` | First transport moment $L_1(T)$ |
| `speci2t` | `i2t` | Second transport moment $L_2(T)$ |
| `specchit` | `chit` | $k_BT\chi(T)$ |

The [algorithm](parameter-reference.md#operators-and-algorithms) follows from the switch:

| Switch | Algorithm in the name |
| --- | --- |
| `finite`, `finitemats` | `FT`, `FTmats` |
| `dmnrg`, `dmnrgmats` | `DMNRG`, `DMNRGmats` |
| `cfs`, `cfsgt`, `cfsls` | `CFS`, `CFSgt`, `CFSls` |
| `fdm`, `fdmgt`, `fdmls`, `fdmmats` | `FDM`, `FDMgt`, `FDMls`, `FDMmats` |
| none; the prefixes `gt`, `i1t`, `i2t`, `chit` | `GT`, `I1T`, `I2T`, `CHIT` |

The suffixes `-u` and `-d` select a spin component. Symmetry types that
conserve $S_z$ but not total spin (`QSZ`, `QSZLR`, `QSZTZ`, `QSZ4`, `SPU1`,
`SPU1LR`, `SPZ4`, `ISOSZ`, `ISOSZLR`, `DBLQSZ`, `DBLISOSZ`) compute doublet
spectra (`spec`, `gt`, `i1t`, `i2t`) only per spin; `nrg` stops if the suffix is missing.
Operator names are copied to the file name without changes, so avoid characters such as `/` in them.

### Operator Order And Spectral Sign

For a request `A-B`, the first operator is conjugated. With the retarded
Fourier convention $e^{+i\omega t}$, the bracket is
$A^\dagger(t)B(0)-sB(0)A^\dagger(t)$. If $B$ acts on the ket $i$ to reach state $j$,
the transition frequency is $\Delta_{ji}=E_j-E_i$ and the matrix-element
product is $W_{ij}=\langle j|A|i\rangle^*\langle j|B|i\rangle$. For an
equilibrium Lehmann sum the weight at $\Delta_{ji}$ is
$(p_i-s p_j)W_{ij}$, where $p_i$ is the Boltzmann probability of state $i$ and
$s=+1$ for the bosonic commutator or $s=-1$ for the fermionic anticommutator.
In reduced bases the solver supplies the symmetry factors that implement this
trace. The spectral algorithms approximate the trace differently.

The type of the operators selects the bracket: the commutator for singlets, spin triplets, spin quintets, and
orbital triplets, the anticommutator for doublets and quadruplets. For example, `sA_d_u` and `sA_d_d`
are annihilation operators stored as singlets, and their correlators contain the commutator. Use the doublets
for the usual fermionic impurity Green function.

The retarded Green function uses $-i\theta(t)$ times the expectation value
of the bracket. Its spectral representation is

$$
G_{AB}(z)=\int \frac{\rho_{AB}(\epsilon)}{z-\epsilon}\thinspace d\epsilon.
$$

For real $\rho_{AB}$ this gives
$\rho_{AB}(\omega)=-\operatorname{Im}G^R_{AB}(\omega)/\pi$.
A mixed pair can have complex $\rho_{AB}$; both parts then
enter $G^R_{AB}$ through the transform, see
[the postprocessing tools](tools.md#spectral-conventions).

**Check which operator acts on the ket.** A single level with energy
$\epsilon$ has a peak at $+\epsilon$ for a creation-operator autocorrelator.
An annihilation-operator autocorrelator gives the peak at $-\epsilon$.

**Greater and lesser parts.** The `CFSls` and `FDMls` files already include the factor $-s$. The total spectrum is the
sum of the greater and lesser weights of the same method. Trimming of the two files can change the sum.
In CFS a nonfinal transition from a kept state to a discarded state
contributes to `CFSgt`. The reverse contributes to `CFSls` with factor
$-s$. At the final shell both parts use the thermal trace.

**Warning:** `lastalloverride=true` permits truncation of the final shell
when `lastall=false`. CFS then omits transitions involving the excluded
states. Even if the kept states carry almost all the thermal probability,
the integrated spectrum can lose substantial weight before any trimming or
broadening. Keep the default `lastalloverride=false` for CFS sum rules.

**Global operators in FDM.** FDM spectra of additive global operators extend through the full chain,
independently of `fdmexpvn`. For a state discarded at shell $m$, write
$A=A_m\otimes 1+1\otimes a$ and similarly for $B$. In FDM the
environment is degenerate and maximally mixed. Its extra equal-time weight,
averaged over the discarded states at $m$, is

$$
\langle A_m^\dagger\rangle_m\thinspace\overline b
+\overline a^{*}\langle B_m\rangle_m+\overline{a^\dagger b}.
$$

Bars denote normalized environment traces; a local operator has zero
environment part. With `project`, the trace is over the environment
parity compatible with the discarded state. A single remaining spinful
orbital has mean occupation one in either sector, but its charge variance
is one for even occupation and zero for odd occupation.
Summing with shell probabilities gives an elastic weight
added to `FDMgt` and subtracted from `FDMls`. It cancels in the commutator.
The ordinary logarithmic grid places it in the lowest positive bin;
adaptive data also record it in `/sensitivity/elastic`.

### Broadened Real-Frequency `.dat`

Written with `broaden=true` (the default) for `FT`, `DMNRG`, `CFS`, `FDM` and their greater and lesser parts. The file has no header and two columns, or three with `reim=true`:

```text
omega real_density [imag_density]
```

The frequency is in the unit of energy and the density $\rho_{AB}(\omega)$ in its inverse, times the unit of the operators.
Integrate the density over frequency to obtain its weight.

Negative frequencies come first in increasing order, followed by the positive ones in increasing
order. The mesh points are $\pm\omega_{\max}r^{-k}$, where $\omega_{\max}$ is `broaden_max` and $r$ is `broaden_ratio`, down to `broaden_min`. There is no row at zero frequency, and
spectral weight at $\lvert\omega\rvert$ above `broaden_max` is not contained in the file.

With `reim=false` the imaginary part of a complex $\rho_{AB}$ is omitted without a warning. In that case the sums `pos=`, `neg=` and
`sum=` in the output are complex numbers.

The [broadening kernel](parameter-reference.md#broadening-and-execution-control) and the finite mesh can change the
area of the broadened curve. For a sum rule use the signed weights in the `.bin` file or
[`sum` in the output](#standard-output-standard-error-and-log).

### Matsubara `.dat`

Written by `finitemats`, `dmnrgmats` and `fdmmats`. The file has no header and always three columns, also with `reim=false`:

```text
omega_n real imag
```

The last two columns are $\operatorname{Re}G(i\omega_n)$ and
$\operatorname{Im}G(i\omega_n)$. The index runs from
`0` through `mats-1`. Fermionic frequencies are $(2n+1)\pi T$ and bosonic
frequencies are $2n\pi T$, with the parameter `T`. Only the bosonic
sequence starts at zero.

Transitions between degenerate states can contribute
to the bosonic row at zero frequency even when their commutator spectral weight vanishes. In the same
equilibrium trace $G(i\omega_0)=-\chi_{\mathrm{unconnected}}$, with this
Green function convention. Match the temperature and ensemble before
comparing with CHIT.

`FTmats` and `DMNRGmats` use [shell windows](parameter-reference.md#spectral-binning-patching-and-formatting)
on the original transitions, or just the final Lehmann sum on an untruncated
chain. `FDMmats` sums over the complete basis. For a thermal bosonic
pair the static term is $-W_{ij}(p_i-p_j)/\Delta_{ji}$, evaluated using
`expm1` for small $|\Delta_{ji}|/T$. Its limit is $-W_{ij}p_i/T$.
Mixed kept–discarded FDM pairs and nonfinal DM-NRG pairs have independent
density-matrix weights. They use the actual quotient at every nonzero
splitting and the imaginary-time integral of the greater weight at exact
degeneracy. The elastic environment weight of a global FDM correlator
contributes only to the zero-frequency row, multiplied by $-1/T$.

### Temperature-Dependent `.dat`

`gt`, `i1t`, `i2t`, and `chit` files contain a function of temperature from the kept states of each shell, also when an FDM calculation is
requested. They have no header and are sorted by increasing temperature. With `reim=true` an imaginary column is added:

```text
T value [imag_value]
```

The temperature is $\mathtt{gtp}\thinspace\omega_N$ for the three transport moments and
$\mathtt{chitp}\thinspace\omega_N$ for `chit`; `chitp_ratio=1` gives the temperatures of `td`.
**With `absolute=true`, all shells use the same temperature
for these curves**, `gtp` or `chitp`, while `td` still contains a range of temperatures.
Use rescaled energies for response curves.

**Susceptibility `chit`.** The reported value is $k_BT\chi(T)$. With $\beta=1/(k_B T)$, each transition
contributes $W_{ij}(p_i-p_j)/(\beta\Delta_{ji})$, and
$W_{ij}p_i$ in the degenerate limit. To obtain the connected response, subtract
$\langle A^\dagger\rangle\langle B\rangle$ using
means evaluated in the same ensemble and at the same temperature.

`specchit` accepts pairs of singlet or global operators and pairs of spin triplets. The autocorrelator of a triplet
is that of [one Cartesian component](operator-conventions.md#multiplicity-factors-of-the-responses), e.g. $T\chi_{zz}$.
A free spin gives $T\chi=S(S+1)/3$ without magnetic-moment
prefactors. For a conserved component of the total spin the value is $\langle S_z^2\rangle$, as in `td` if the temperatures agree; `td` also includes the
states above the truncation threshold. For a local spin the value includes off-diagonal transitions and is in general
not the equal-time moment $\langle S_{\rm local}^2\rangle/3$.

**Transport moments.** The three files contain $L_n$ for $n=0,1,2$, with $Z=\sum_i e^{-\beta E_i}$:

$$
L_n(T)=\sum_{ij} W_{ij}
\frac{\beta\thinspace(E_j-E_i)^n}{Z\thinspace[e^{\beta E_i}+e^{\beta E_j}]}.
$$

The energies are in the unit of energy, so an isolated line below
zero contributes a negative first moment for positive $W_{ij}$. The solver
uses the operator normalization from `data`, with the appropriate symmetry
factor. **To convert `gt` to conductance, supply the physical prefactor for
your model and spin normalization.** For the flat-band, symmetric single-level
case with a per-spin density, Eq. (8) of [Yoshida, Seridonio & Oliveira](https://arxiv.org/pdf/0906.4289) uses $(2e^2/h)\thinspace\pi\Gamma_w\thinspace L_0$
with the hybridization width $\Gamma_w$ in that equation.

In every text format with an imaginary column, `clip_tol_imag` replaces the
imaginary value with zero if `|imag| <= |real| * clip_tol_imag`. A
nonzero imaginary value is thus not clipped if the real part is zero. The internal values and the unbroadened
weights do not change.

### Unbroadened `.bin`

Written with `savebins=true` for real-frequency spectra without z sensitivities. The file has no header.
Each record contains two `double` values in the byte order of the computer, `omega, real_weight`. With `reim=true`, every record also contains
`imag_weight`, also in real calculations.

> **Warning.** The file does not record whether it has two or three numbers per record. Use the value of `reim` of the run that wrote it.

Positive bins are written
first from low to high frequency, followed by negative bins from near zero
toward more-negative frequencies. The numbers are the signed weights of delta peaks, not a density. Sum them
directly to obtain the total integrated weight. Bins with a weight below
`discard_trim` times the distance to the next bin are not written, except the outermost bin of each sign. The last
record can therefore have zero weight.

### Unbroadened HDF5 spectra

Written with `savebins=true` for real-frequency spectra with z sensitivities. The name is that of the `.bin` file with the extension
`.h5`. Each file contains these datasets:

| Dataset | Layout |
| --- | --- |
| `/spectrum_version` | One integer, 1. |
| `/spectrum` | The name of the file without the extension. |
| `/adaptive` | One integer, 1 when adaptive data is present and 0 otherwise. |
| `/imaginary` | One integer, 1 when `reim=true` and 0 otherwise. |
| `/averaged_runs` | One integer, 1 for an individual solver run. |
| `/run` | `[z, Lambda, T, bandrescale]` for individual solver runs. |
| `/bins` | Rows of `omega, real_weight`, with an additional `imag_weight` column when `/imaginary=1`. |
| `/sensitivity/bins` | Adaptive rows of `omega, sensitivity, real_weight` with the same optional imaginary component. |
| `/sensitivity/elastic` | Adaptive weight at exactly zero frequency, with real and optional imaginary components. |

The weights in `/bins` and in `/sensitivity/bins` are signed weights of delta peaks, as in the `.bin` file. `/bins` has the order of
the `.bin` file, and `discard_trim` applies to it. The rows of `/sensitivity/bins` are
sorted by frequency and then by sensitivity; each has its own kernel width.
The weight at exactly zero frequency is in
the lowest positive bin of `/bins` and separately in `/sensitivity/elastic`.
The tool `broaden` writes this elastic weight to
`spec.elastic.dat` in log-only mode. For binned spectra see [the weight at zero frequency](tools.md#broaden).

Use `h5dump -d /bins <spectrum>.h5` to inspect the ordinary bins.

### Self-energy tables

[`nrg-selfenergy`](solver-workflow.md#self-energy-extraction) reads
`customfdm` and the four ordered FDM doublet blocks in the directory of each twist $z$. Supply one unaveraged run per directory.
The input can be `.bin` files with real weights (`reim=false`) or real `.h5` files. All weights
are integrated residues. The row-major augmented matrix has blocks
$G,F^R,F^L,I$ in that order.

The tool does not compare the parameters of the directories. Keep `param` with each set of bins: the tool checks `reim` in it. Without `param` it
cannot verify the binary layout. It rejects
`averaged_runs` above one, conflicting `/run` metadata within a twist,
and competing `.bin` and `.h5` files for the same correlator.

Text input consists of whitespace-separated finite numbers and `#` comments.
Output has 17 significant digits. Frequencies, temperature and self-energy
are in the unit of energy. Use a separate working directory for each
analysis; the tool replaces its requested output files.

| Input or flag | Format |
| --- | --- |
| `--mesh FILE` | First column is frequency. `sigma.dat` has frequency followed by real/imaginary pairs for the retarded self-energy in row-major orbital order, including the static term. |
| `--samples FILE` | Scalar, ten columns: frequency, real static term (constant), then real/imaginary pairs for $G,F^L,F^R,I$ in that order. Supply physical retarded correlators. Skips bin loading and broadening. Output as for `--mesh`. |
| `--probes FILE` | Two columns: real and imaginary parts of complex frequency. The output repeats both before the self-energy pairs. The order selects averaging before or after direct evaluation. Avoid input poles and singular $G$. |
| `--save-poles` | Write `poles.dat` for a discrete order, with or without a mesh. Rows: twist, kind, energy, row-major real/imaginary pairs. Kind 0 is the constant (energy field 0); kind 1 is a residue, including at a physical zero-energy pole. |
| `--diagnostics` | Standard error, per twist: maximum entry of the Hermiticity defect, minimum eigenvalue bounded above by zero, summed magnitude of negative eigenvalues of the Hermitian parts, and the augmented zeroth moment in row-major pairs. |

`--out FILE` selects the name of the sampled output. The imaginary part is signed:
for a scalar the self-energy spectral density is $-\mathrm{Im}\thinspace\Sigma/\pi$.
Pole records have no factor of $\pi$. Their twist index is 0 for a pooled expansion
or 1 through `Nz` in directory order for individual expansions. Each expansion
has its own full weight. Apply $1/N_z$ when averaging individual expansions.
File names and layouts are identical
for conventional and [square-root FDM](parameter-reference.md#square-root-fdm).
Even a [spurious pole](fdm-sqrt.md#a-spurious-pole-in-the-self-energy)
can have a positive residue in `poles.dat`.

## Time Evolution After A Quench

The files of [TDNRG](tdnrg.md) are text tables with `#` headers, also those with the extension `.bin`, which `broaden` and `binavg` cannot read.
Use [`tdnrgavg.py`](tdnrg.md#averaging-over-z-smoothing-and-the-long-time-limit). Time is in units of $\hbar$ divided by the unit of energy.

### `tdnrg_<op>.dat`

With `tdnrg=final` or `tdnrg=local`, `nrg` evaluates, for each singlet operator in `ops` (not for global operators such as `Qtot`),

$$O(t)=\sum_m\sum_{(r,s)\notin KK} \mathrm{Re}\left[w_{rs}(m)\thinspace e^{i[E_r(m)-E_s(m)]t}\right]$$

after a [Hamiltonian quench](tdnrg.md) or a
[local operator quench](tdnrg.md#local-operator-quenches).

```text
# TDNRG O(t) after the quench, docs/docs/tdnrg.md. Static part 7.6177957452228e-01, damping alpha 0, trace of rho 9.999999999999990e-01
# t O(t) O_KD(t) O_DD(t)
0.0000000000e+00 8.9383997227714822e-01 3.1052409622339406e-01 5.8331587605375416e-01
1.0000000000e-01 8.9330141006329034e-01 3.0995873219071862e-01 5.8334267787257172e-01
```

The header gives the static
part, the $t\to\infty$ average, and the trace of the projected initial
density matrix, which must be 1. The third and fourth columns split $O(t)$
into the terms with one kept and one discarded state ($KD$ and $DK$) and the
terms with two discarded states ($DD$), as in Nghiem and Costi, PRB 89,
075118 (2014), Fig. 2. Without a quench $O_{KD}=0$. The $DD$ terms give the
whole static part in the absence of degeneracies between kept and discarded
states.

The first row is $t=0$. It equals the expectation value in the prepared
state for any truncation. For `tdnrg=local` this is
$\langle A^\dagger O A\rangle/p_A$; the header includes
`p_A=` followed by the preparation weight $\langle A^\dagger A\rangle$
before `, trace of rho`, and a second comment line records
`tdnrg_state`, `tdnrg_apply` and `p_A` even if no singlet was requested.

**`tdnrg_<op>.bin`** contains the terms of the sum in logarithmic frequency bins (`tdnrg_bins` per
decade), separately for each shell $m$. The four columns are the
mean $|\omega|$, the cosine weight, the energy scale $\omega_m$ of
the shell, and the sine weight. A pair with
$\omega=E_r-E_s$ contributes $\mathrm{Re}\thinspace w$ to the cosine weight and
$-\mathrm{sign}(\omega)\thinspace\mathrm{Im}\thinspace w$ to the sine weight, which is
therefore zero in real calculations; the mean $|\omega|$ is weighted by the
moduli of both. The first row, $\omega=0$, is the
static part of all shells (with $\omega_m=0$). $O(t)$ at other times is
$\sum[\text{weight}\cos(\omega t)+\text{sine weight}\sin(\omega t)]\thinspace e^{-\alpha\omega_m t}$, where
$\alpha$ is `tdnrg_alpha` or the argument of `tdnrgavg.py --alpha`.

**`tdnrg_shells.dat`** contains the number of the shell, its physical scale $\omega_m$ and its
contribution to the normalized trace. The same scale enters the
weights and the damping, also with `absolute=true`.

### `tdnrg_work.bin` and `tdnrg_echo.dat`

Written with `tdnrg=final` and `tdnrg_work=true`, with 17 significant digits. They do not depend on `savebins`,
`broaden` and `tdnrg_alpha`. The singlet names `work` and `echo` are reserved
when this option is enabled. The conventions and the commands `tdnrgavg.py --work` and `--echo` are described in
[work distribution and Loschmidt echo](tdnrg.md#work-distribution-and-loschmidt-echo).

- `tdnrg_work.bin`: signed work $W=E_f-E_i$ in the unit of energy and
  probability **mass** $p$, sorted by $W$. The distribution is
  $P(W)=\sum_j p_j\delta(W-W_j)$. The header gives the ground-state
  energy difference $\Delta E_0=E_0^f-E_0^i$, total probability and mean work.
  The solver bins each line logarithmically in its distance from the nearer
  of $0$ and $\Delta E_0$, separately on either side (`tdnrg_bins` per
  decade). Lines exactly at either reference have separate bins. The bin
  position is the probability-weighted mean work. Near the edge, a comment
  `# W_parts hi lo x` immediately before a row gives $\Delta E_0$ as the
  sum of `hi` and its rounding residual `lo`, and the signed distance
  $x=W-\Delta E_0$. Distinct bins can have identical rounded `W` columns.
  Keep the comments for long-time echoes. `tdnrgavg.py --work` preserves
  them for each twist; `--echo` evaluates the ground-state phase separately
  from the phase of the splitting.
  Rows without this comment use `W` directly.
- `tdnrg_echo.dat`: $t,\mathrm{Re}\thinspace G(t),\mathrm{Im}\thinspace G(t),L(t)$, with
  $G(t)=\sum_j p_j e^{-iW_jt}$ and $L(t)=|G(t)|^2$. The first row is
  $t=0$, followed by the same logarithmic times as for singlets. Increase `tdnrg_bins` to check convergence
  at long times: the phase error of a line displaced by $\delta W$ is
  $t\thinspace\delta W$. The same estimate applies to numerical errors in
  the shell energies. Increasing the bin count cannot correct these errors.

### `tdnrg_spec_<name>.bin`

Written with `tdnrg_spec` in `tdnrg=final` or `tdnrg=local`: the weights of the [spectral function after
the quench](tdnrg.md#spectral-function-after-the-quench), one
cell per row:

```text
# x Omega ac as bs bc
```

A term $W e^{-i\Omega t}/(\omega-x+i\eta)$ of $G(\omega,t)$ adds
$\mathrm{Re}\thinspace W$ to `ac`, $\sigma\thinspace\mathrm{Im}\thinspace W$ to `as`,
$\sigma\thinspace\mathrm{Re}\thinspace W$ to `bs` and $-\mathrm{Im}\thinspace W$ to `bc`, with
$\sigma=\mathrm{sign}\thinspace\Omega$, in the cell of $x$ (both signs) and
$|\Omega|$, logarithmic with `tdnrg_spec_bins` per decade. `x` and `Omega`
are the means over the cell weighted by $|W|$. A row with `x` or `Omega`
equal to 0 collects the energies below $10^{-10}\omega_m$. The spectral
function is

$$A(\omega,t)=\sum_{\rm cells}\left[a(t)\thinspace\delta(\omega-x)+b(t)\thinspace\frac{\mathcal{P}}{\pi(\omega-x)}\right],$$

with $a(t)=\texttt{ac}\cos\Omega t+\texttt{as}\sin\Omega t$ and
$b(t)=\texttt{bs}\sin\Omega t+\texttt{bc}\cos\Omega t$. The header
gives $\int A(\omega,0)\thinspace d\omega$, which is the expectation value of the anticommutator: 1 for a normalized fermion pair such as `A_d-A_d`.
`tdnrg/tdnrgavg.py --spec` evaluates broadened spectra from these files.

## Diagnostic Text Files

### `annotated.dat`

Written with `dumpannotated>0`. Each iteration is a block terminated by a blank line. There is no header or
explicit iteration number. With the default `dumpgroups=true` a row is

```text
energy (quantum numbers) [total multiplicity]
```

With `dumpgroups=false` it is

```text
energy quantum-number-1 quantum-number-2 ...
```

Energies are measured from the ground state of the shell, by default in units of
$\omega_N$, and sorted. `dumpscaled`,
`dumpabs`, `dumpEscale` and `dumpprecision` select the [units and the precision](parameter-reference.md#spectral-binning-patching-and-formatting).
In a group, the numbers in parentheses list the subspaces; levels of different
subspaces with energies equal within the relative tolerance `grouptol` share a row, and the multiplicity is that of the
whole row. In the symplectic types the spin label precedes the $k$ bath Dynkin labels.

The file contains at least `dumpannotated` levels per iteration, more if this completes
a group. All computed levels are candidates, also those discarded afterwards.

`dumpabs=true` with `dumpscaled=false` adds the ground-state energy of the chain. With the default `dumpprecision=8` the levels of
late shells then look equal, because $\omega_N$ becomes smaller than the last printed digit. Use `dumpprecision=16`, or `flow.jsonl`, which
contains the ground-state energy and the energies relative to it separately.

### `flow.json` And `flow.jsonl`

With `dumpflow>0` the NRG sweep writes two files for the RG flow viewer
(`tools/flowviewer`, command `nrgflow`). Unlike `annotated.dat` they contain
the iteration number, the energy scale, and the names of the quantum numbers.

`flow.json` is written once, at the start. It is a JSON
object with these keys:

| Key | Meaning |
| --- | --- |
| `format`, `format_version` | `"nrgljubljana-flow"`, `1` |
| `program`, `version` | Name and version of the solver. |
| `N_convention`, `energy_unit` | Text that states the numbering of `N` and the unit of the level energies. |
| `records` | Name of the record file, `"flow.jsonl"`. |
| `symtype`, `channels`, `coeffactor`, `substeps`, `Ninit`, `Nmax` | As in the solver parameters. |
| `Lambda`, `z`, `discretization`, `bandrescale`, `betabar` | Discretization and temperature parameters. |
| `quantum_numbers` | Stored quantum numbers in order, `[{"name": "Q", "type": "additive"}, ...]`; `type` is `additive`, `multiplicative`, or `modN`. |
| `invar_singlet`, `invar_f` | Stored quantum numbers of a singlet operator and of the conduction-band operator $f$. |
| `chain` | Wilson-chain coefficient tables `xi`, `zeta` (and `xiR`, `zetaR`, `delta`, `kappa` when present), in the unit of energy; they contain the factor `bandrescale`. Each is a list of tables (channels, then spin blocks) indexed by the site $n$. Complex coefficients are written as `[re, im]`. |
| `matrix_chain` | `true` for a matrix Wilson chain (`chain_file`); the scalar tables are then absent. |
| `params` | Every solver parameter, `{"value": "...", "supplied": true/false}`. |
| `param_file` | Verbatim copy of `param`, including the model parameters read by the initializer. |

`flow.jsonl` has one JSON object per line and per iteration. A line is written as soon as the iteration is finished:

```text
{"N": 2, "ndx": 1, "last": false, "omega": 0.51007, "T": 0.51007, "E0": -1.4579, "nlevels": 126,
 "nkept": 100, "nkept_states": 208, "Ecut": 4.7407, "Edisc": 5.1130,
 "levels": [[0, [0,1], 1, 1], [0.18993, [-1,2], 2, 1], ...]}
```

| Key | Meaning |
| --- | --- |
| `N`, `ndx` | Iteration number printed in the log, `Iteration N/Nmax`, and `N-1`. With `calc0=true` the first record, `N=Ninit`, is the initial Hamiltonian. |
| `omega`, `T` | $\omega_N$ and $T_N=\omega_N/\bar\beta$ in the unit of energy. |
| `E0` | Accumulated ground-state energy of the shell in the unit of energy. |
| `nlevels`, `nkept` | Number of all and of kept multiplets of the shell. |
| `nkept_states` | Number of kept states, i.e. with the multiplicities. |
| `Ecut`, `Edisc` | Highest kept and lowest discarded energy in units of $\omega_N$, `null` if absent. |
| `levels` | `[E/omega_N, stored quantum numbers, multiplicity, kept]` for each multiplet. $E$ is measured from the ground state of the shell; `kept` is 1 for kept multiplets. |

The lowest `dumpflow` levels are written, and more if this completes a
degenerate group within `grouptol`. The records correspond one to one to the blocks of `annotated.dat`. Energies have 12 significant digits. They do
not depend on `dumpscaled`, `dumpabs`, `dumpEscale`, or `dumpprecision`.

### `discarded_weight.dat`

With `discarded_weight=true`, `nrg` estimates the truncation error after the NRG
sweep, following A. Weichselbaum, Phys. Rev. B **84**, 125130 (2011). For every
shell $n$ it traces the fully mixed ground-state space of shell $n+n_0$ back
over the $n_0$ later shells ($n_0$ = `discarded_weight_n0`). The resulting
reduced density matrix $\hat\rho^{[n;n_0]}$ is defined in the kept space of
shell $n$. Its eigenvalues $\rho_r$ are the weights of the kept states for the
low-energy physics of the later shells. The weight carried by the highest kept
states estimates the weight lost to truncation. Worked convergence examples are
in [`diagnostics/discarded_weight`](https://github.com/rokzitko/nrgljubljana/tree/master/diagnostics/discarded_weight).

```text
# Discarded weight, A. Weichselbaum, Phys. Rev. B 84, 125130 (2011)
# n0=6 chi=0.05 grouptol=1e-06
# eps_D(chi)=1.7949867098e-12 at N=21
# eps_D(min)=3.6617564570e-13 at N=25
# N ndx omega_N truncated kept total trace Emax window eps_chi eps_min rank_bound
3 2 3.6067376022e-01 1 602 1024 1.000000000000000 5.9470934129e+00 30 3.2544892338e-13 3.9043649261e-16 4096
```

There is one row per shell, `ndx` = `Ninit` ... `Nmax-1-n0`.

| Column | Meaning |
| --- | --- |
| `N`, `ndx` | Iteration number of the log and of `flow.jsonl`, and `N-1`. |
| `omega_N` | Scale of the shell in the unit of energy. |
| `truncated` | 1 if truncation discarded states at this shell. |
| `kept`, `total` | Kept and all states of the shell, multiplicity included. |
| `trace` | $\operatorname{Tr}\hat\rho^{[n;n_0]}$, 1 up to roundoff. |
| `Emax` | Largest $E_r = \langle r\vert H_n\vert r\rangle$ of the eigenvectors of $\hat\rho^{[n;n_0]}$, in units of $\omega_N$ above the shell ground state, also with `absolute=true`. |
| `window` | Number of states with $E_r \ge (1-\chi) E_\mathrm{max}$, $\chi$ = `discarded_weight_chi`. |
| `eps_chi` | Average $\rho_r$ over the window, $\varepsilon^{K}_{\chi}$ (Eq. 19a). |
| `eps_min` | Smallest $\rho_r$, $\varepsilon^{K}$ (Eq. 19b). |
| `rank_bound` | $g d^{n_0}$, an upper bound on the rank of $\hat\rho^{[n;n_0]}$ ($g$ ground states of shell $n+n_0$, $d$ states per site). |

The header gives the discarded weight of the run,
$\varepsilon_D = \max_n \varepsilon_n$ (Eq. 21), over the shells with
truncation, and the iteration where the maximum occurs. Shells without
truncation have $\varepsilon_n = 0$ (Eq. 20).
Each eigenvalue of a symmetry block stands for all states of the multiplet, so
the averages and counts include the multiplicity, and the values do not depend
on the symmetry type. The initial projector includes all states within `grouptol` of the ground
state at shell $n+n_0$, including discarded states. The tolerance is in
units of $\omega_N$, or in the unit of energy with `absolute=true`.

If a truncated shell keeps more
states than `rank_bound`, $\hat\rho^{[n;n_0]}$ has exact zero eigenvalues and
`eps_chi` can be arbitrarily small. A `# WARNING` header line and a warning on
standard output then ask for a larger `discarded_weight_n0`. Eigenvalues are
clipped at zero, and values below about $10^{-16}$ are roundoff.

### `entanglement/flow.json` And `entanglement/flow.jsonl`

With `entanglement_flow>0`, the same sweep writes the entanglement spectra of
$\hat\rho^{[n;n_0]}$ (Weichselbaum 2011, Sec. III) in the format of
`flow.json`/`flow.jsonl`, so that the RG flow viewer shows them as a run
`…/entanglement`. `flow.json` has the additional keys `"quantity": "entanglement"` and `"n0"`, an
empty `chain`, and no `params`.

A record for shell
`ndx` lists the lowest
`entanglement_flow` levels, with complete degenerate groups, as
`[xi_r - xi0, I, mult, 1]`. Here $\xi_r=-\ln\rho_r$ for the eigenvalue
$\rho_r$ of the block `I` (one value per multiplet), and
$\xi_0=-\ln\max_r\rho_r$ is given as `xi0`. `E0`, `Ecut`, and `Edisc` are
`null`. Eigenvalues below $10^{-15}\max_r\rho_r$, at the roundoff level of
the eigensolver, are omitted; `nlevels` counts the remaining multiplets and
`nkept_states` their states.

### `td_truncation.dat`

With `td_truncation=true`, `nrg` estimates the truncation error of the shell
thermodynamics in `td`. The spectrum of $H_N$ is built from the states kept at
shell $N-1$. The states built from the discarded ones are missing from
$Z_N$. Each discarded multiplet of shell $N-1$ (energy $E$ in units of
$\omega_{N-1}$, multiplicity $m$) is restored as $d\thinspace m$ states at
$E\thinspace\omega_{N-1}/\omega_N$, with $d$ the dimension of the added site. The
coupling to the new site, which shifts and splits these states, is neglected.
The partition function, entropy, and heat capacity at $T_N$ are then evaluated
with and without these states, using the Boltzmann factors of `td`.

```text
# Truncation-error estimate for td: missing states of shell N rebuilt from the multiplets discarded at shell N-1
# d=4 betabar=1
# N ndx T truncated w dS dC
4 3 2.5503486165e-01 1 2.415153e-03 1.999819e-02 1.223982e-01
```

There is one row per row of `td`, at the same temperature `T`.

| Column | Meaning |
| --- | --- |
| `N`, `ndx` | Iteration number of the log, and `N-1`. |
| `truncated` | 1 if shell $N-1$ was truncated. The estimates are zero otherwise. |
| `w` | Boltzmann weight of the restored states in the completed partition function, $Z_{\rm miss}/(Z+Z_{\rm miss})$. |
| `dS` | $(S_{\rm completed}-S_{\rm computed})/k_B$. |
| `dC` | $(C_{\rm completed}-C_{\rm computed})/k_B$. |

A summary line on standard output gives the largest values and their
temperatures. In the tested SIAM runs, `dS` and `dC` exceed the actual
single-shell errors by a factor of 1.3 to 2. The estimate does not cover the
symmetry-specific columns of `td` (susceptibilities, charge fluctuations).
For a fixed parity, the estimate counts discarded multiplets of both
parities at shell $N-1$. Each contributes $d\thinspace m/2$ states with the
requested parity at shell $N$. Examples are in
[`diagnostics/td_truncation`](https://github.com/rokzitko/nrgljubljana/tree/master/diagnostics/td_truncation).

### `dhdz-states.dat`

With `adaptive_broadening=true`, the file has one row per computed state with columns `shell`,
`sector`, `state`, and `dE_dz`. The seed has the index `Ninit` (`Ninit*channels`
for a matrix chain with one channel per step), and each following
iteration the number printed in the log. The sector label is quoted and its
quantum numbers are joined with underscores. The state index starts at zero
within each sector. The last column is $\langle\text{state}\vert dH/dz\vert\text{state}\rangle$ in the unit of energy, in
the ground-state energy convention of the unshifted Hamiltonian.

### `energies.nrg` And `states.nrg`

Written with `dumpenergies=true` and `dumpstates=true`, respectively. Each iteration begins with

```text
===== Iteration number: N
```

followed by a `Subspace:` section with the eigenvalues for each subspace. They are the eigenvalues of the
rescaled Hamiltonian as computed, in units of $\omega_N$ and without subtraction of the ground-state
energy; with `floquet=true` they are relative to the lowest quasienergy of the shell. With `absolute=true` or `dumpenergiesunscaled=true` they are in the unit of energy. The numbers have six significant digits.
`dumpcorr` adds `corr=` (after `fixeps`, relative to the ground state of the shell) and `dumpcrit` adds `crit=` (truncation criterion).
For Floquet calculations `crit=` contains the shifted ranking criterion
of [Floquet truncation](floquet-truncation.md), and in the seed block the criterion from `data`.
`states.nrg` contains in addition every computed eigenvector. These files are not
sufficient to restart a calculation.

Iteration $N$ of the log has the label $N-1$. The seed
has the label `Ninit-1`, or `0` for `Ninit=0`. In that case the seed block
and the first iterative block both carry the label `0`.

### `report.nrg`

With `reportdiagonal>0`, the file lists the diagonal matrix elements of the singlet and global operators for the lowest `reportdiagonal` kept states of
each subspace. By default it contains only the last
iteration; set `reportdiagonallast=false` for all:

```text
=== Report N=3
Sector I=0 1
I=0 1 n=0 E=0 <n_d>=0.946016949
```

The label `N` is zero-based, the last iteration is `Nmax-1`, and the state index `n` is zero-based. `E` is the energy relative to the
ground state of the shell in units of $\omega_N$; `dumpscaled`, `dumpabs` and `dumpEscale` change its unit as in `annotated.dat`.
The operators have the order of `custom`, and the numbers `prec_custom` significant digits. If an operator has no matrix in a subspace,
its field is missing, so rows can have different numbers of fields.

### `absolute_energies.dat`

With `dumpabsenergies=true`, the file contains all eigenvalues relative to the ground state of the last shell,
in the unit of energy, with six significant digits. The blocks of the iterations are separated by blank lines and have `Subspace:`
sections. The iteration label is the number printed in the log, one larger than the label
of the same shell in `energies.nrg`. The seed is not included.

`absolute_energies.dat`, `subspaces.dat` and the HDF5 `store` group describe
all computed eigenvalues, including both parities in runs with `project`.

### `subspaces.dat`

With `dumpsubspaces=true`, the file contains for each iteration

```text
Iteration N
len_dm=<count>
I=<quantum numbers> kept=<count> total=<Hamiltonian dimension>
```

`N` is zero-based and `len_dm` is the number of subspaces. `total` is the full dimension of the subspace and can exceed the
number of eigenvalues computed by a partial eigensolver.

## Reading The Text Outputs

`<nrgljubljana/solver_output.hpp>` of the workflow library reads these files in C++
from their text: `read_step_table` reads `td`, `custom`, `tdfdm` and
`customfdm` (the column names of the last header line and one row per line),
`read_final_values` the single row of `tdfdm` and `customfdm`, and
`read_energy_flow` an `annotated.dat` written with the default `dumpgroups=true`.
`spectrum_file_name(list, correlator, algorithm, spin)` gives the
[name of a spectrum](#file-names-of-spectra) without the extension `.dat`, `.bin`, or `.h5`.
The test `solver_workflow_output` reads every stored
output of the regression tests with them.

## Workdir Files

Calculations with a second sweep store `unitaryN`, `rhoN`, `rhofdmN` and `rhogsN` in the
workdir. `rhogsN` contains the unperturbed ground-state
density matrix for `tdnrg=local` with `tdnrg_state=ground`. These Boost archives cannot be exchanged between Boost versions, architectures,
scalar types, or releases of NRG Ljubljana.
Matrices are stored as their dimensions followed by the row-major elements in
one contiguous block.

With `resume=true`, each archive has a
header with its version, the shell, the configuration and separate 64-bit
hashes of `param` and `data`:

- `unitaryN` (v3): its own random identifier (UUID) and that of the preceding shell.
  Only the first one, at `Ninit`, has a nil predecessor.
- `rhoN`, `rhofdmN` and `rhogsN` (v4): the identifier of the last unitary in the
  complete chain, not that of shell `N`.

For `tri=cpp` with automatic Lanczos precision, the `param` hash includes the selected bit count. The checks at a
restart are described in [State and persistence](state-and-persistence.md#workdir-owned-state) and in the
[parameter reference](parameter-reference.md#spectral-binning-patching-and-formatting).

A temporary workdir is removed at the end of the run. A directory selected with `--checkpoint-dir` is never removed,
and with `resume=true` its files remain after a
failed or successful run regardless of `removefiles`. Remove the
directory when it is no longer needed.

## Standard Output, Standard Error, And `log`

`nrg` writes build information, parameters, unused settings,
the progress of the iterations, sums and moments of the spectra, total energy, timings,
and memory use to standard output. The lines and the common warnings and errors are explained in
[Log and error messages](troubleshooting.md). Warnings and errors
can appear on standard output or on standard error. Colors are
used only if the output is a terminal. The text can change between releases; do not read results such as
`Total energy:` from it in a program.

`nrg` does not create a file named `log`. To write both streams to one, run

```sh
nrg 2>&1 | tee log
```

The exit status is then that of `tee`. Set `pipefail` in the shell, or check for `DONE`, to detect
a failure of `nrg`.

**Sum-rule checks.** For each saved real-frequency spectrum, `nrg` prints the
**signed sums on the positive and negative frequency sides** (`pos=` and
`neg=`), their total `sum=pos+neg`, and the first four moments
(`mu1`–`mu4`) of the unbroadened bins after trimming. The exact sum is the expectation value of the commutator or anticommutator, 1 for a normalized
single-fermion autocorrelator. Compare it with
`sum` before interpreting a broadened curve. With `checksumrules=true`, `nrg`
additionally prints `norm[name]=...` for doublet and quadruplet operators and
`norm[f,channel,index]=...` for Wilson-chain operators during the NRG
sweep. This is the trace of $\lbrace A,A^\dagger\rbrace$ over the shell: for a normalized fermion operator it equals the number of states
as long as none have been discarded. For symmetries that resolve spin in a field, it refers to the spin-up component.

**Occupation from the spectrum.** After the moments, each real-frequency spectrum
$A(\omega)$ has a line `f=... b=...` with

$$
f=\int\frac{A(\omega)\thinspace d\omega}{1+e^{-\omega/T}},\qquad
b=\int\frac{A(\omega)\thinspace d\omega}{1-e^{-\omega/T}} .
$$

For fermionic operators use `f`. For the pair `A_d-A_d` it is $\langle d_\sigma d_\sigma^\dagger\rangle=1-\langle n_\sigma\rangle$,
the weight of the holes. Example: `f=0.52573` with
`n_d=0.948546` in `customfdm`, and $1-0.948546/2=0.52573$. For bosonic operators use
`b`, which gives the equal-time average. The other number of the line has no meaning.

**Floquet calculations** print the shift of the ranking criterion as `Clw`. With `log=4`,
they also print the first state's raw energy, corrected energy, and shifted
ranking criterion in each subspace, followed by `scale`, `shift`, and `T_shift`.
