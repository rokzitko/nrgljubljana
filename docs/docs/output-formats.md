# Output Format Reference

This page describes files emitted by the native and legacy initializers and
`nrg`. It is a description of current behavior, not a promise that every layout
will remain byte-for-byte compatible across releases. In particular, native
binary files, HDF5 trees, diagnostic dumps, Mathematica expressions, console
text, and temporary workdir archives are implementation-dependent.

For text tables, treat whitespace as the delimiter and header labels as
authoritative. Column padding, trailing spaces, and the textual representation
of floating-point values are not field boundaries.

## Locations And Lifecycle

The initializers and solver use the process current directory for inputs and persistent
results:

- `nrginit++` reads `param` and writes `data` or a `data.in` bundle.
- Legacy `nrginit` also writes the Mathematica transcript `mmalog`.
- `nrg` reads `param` and `data` and writes result files beside them.
- `nrg -w DIR` and `NRG_WORKDIR=DIR` select only the parent of a uniquely named
  temporary workdir. They do not relocate persistent results.
- `nrg --checkpoint-dir DIR` creates or reopens exactly `DIR` for resumable
  iteration state. It requires `resume=true`, holds an exclusive process lock,
  and does not relocate persistent results.

Most result streams truncate a file when that output is opened. Files from
features that are no longer requested are not removed, so a reused calculation
directory can contain stale spectra, diagnostics, or HDF5 files. Final result
files are generally written in place rather than through
an atomic temporary-file rename; an interrupted run can leave partial output.

Use the program's exit status as the primary success signal. With `done=true`,
`nrg` removes a previous `DONE` marker at startup and creates an empty one only
after the requested phases return.

With `nrg --hook FILE`, the probe chooses its own output files and must finish
successfully before `DONE` is written. The installed examples and their table
formats are documented in `share/ljubljana/hooks/README.md`; their run scripts
use a fresh directory to keep results from different probes separate.

## Artifact Summary

| Artifact | Created when | Current role |
| --- | --- | --- |
| `data` | Normal `nrginit` or `nrginit++` run, or template instantiation | Generated, same-release input for `nrg`. |
| `mmalog` | `nrginit` loads the initializer | Volatile Mathematica diagnostic log. |
| `data.in` | Template generation is selected | Input to the `instantiate` tool, not directly to `nrg`. |
| `dhdz.in` | Adaptive inputs are generated | Seed and Wilson chain derivative input matched to `data` and the chain parameters. See [derivative input records](nrginit-workflow.md#prepare-adaptive-spectra). |
| `td` | Normal NRG measurements produce rows | Shell thermodynamics text table. |
| `custom` | Main NRG phase starts | Shell expectation-value text table. |
| `impurity_entanglement.dat` | `impurity_entanglement=true` | [Final bare impurity entropy](#bare-impurity-entropy), physical ground-state degeneracy and density-matrix spectrum. |
| `tdfdm` | An FDM workflow computes `rhoFDM` | Fixed-temperature FDM thermodynamics. |
| `customfdm` | `fdmexpv=true` | FDM expectation values. |
| `*_dens_*.dat` | A requested spectrum or response is saved | Real-frequency, Matsubara, or temperature-dependent text table. |
| `*_dens_*.bin` | `savebins=true` for a real-frequency spectrum without z sensitivities | Native binary spectral weights. |
| `*_dens_*.h5` | `savebins=true` for a real-frequency spectrum with z sensitivities | Versioned HDF5 spectral weights and z sensitivities. |
| `dhdz-states.dat` | `adaptive_broadening=true` | Physical energy slopes for the seed and each iteration. Columns are iteration index, quoted sector, zero-based state index, and slope. The seed index is `Ninit` for full shells or `Ninit*channels` for matrix interleaving. |
| `annotated.dat` | `dumpannotated>0` | RG-flow diagnostic. |
| `flow.json`, `flow.jsonl` | `dumpflow>0` | Machine-readable RG flow for the flow viewer. |
| `discarded_weight.dat` | `discarded_weight=true` | Truncation-error estimate per shell (discarded weight). |
| `entanglement/flow.json`, `entanglement/flow.jsonl` | `entanglement_flow>0` | Entanglement spectra of the reduced density matrices of the discarded-weight sweep, in the flow format. |
| `td_truncation.dat` | `td_truncation=true` | Truncation-error estimate for the shell thermodynamics `td`. |
| `tdnrg_<op>.dat`, `tdnrg_<op>.bin`, `tdnrg_shells.dat` | `tdnrg=final` or `tdnrg=local` | Time evolution of singlet operators after a quench. |
| `tdnrg_work.bin`, `tdnrg_echo.dat` | `tdnrg=final` and `tdnrg_work=true` | Work probabilities, complex Loschmidt amplitude and echo. |
| `energies.nrg` | `dumpenergies=true` | Eigenspectrum diagnostic. |
| `states.nrg` | `dumpstates=true` | Energy/vector diagnostic. |
| `report.nrg` | `reportdiagonal>0` | Per-sector diagonal-observable report. |
| `absolute_energies.dat` | `dumpabsenergies=true` | Absolute-energy diagnostic. |
| `subspaces.dat` | `dumpsubspaces=true` | Per-subspace dimension diagnostic. |
| `raw.h5` | `h5raw=true` during the NRG phase | Implementation-dependent HDF5 state. |
| `raw-dm.h5` | `h5raw=true` during a second phase | Implementation-dependent HDF5 DM/FDM state. |
| `DONE` | `done=true` and requested phases return | Empty completion marker for the latest successful invocation. |
| `unitaryN`, `rhoN`, `rhofdmN`, `rhogsN` | Required by selected multiphase or resumable workflows | Native Boost archives inside the temporary or exact checkpoint workdir. |

C++ and Mathematica extension modules can create additional model-specific
files that are outside this inventory.

## Thermodynamics: `td`

`td` is a whitespace-separated text table. It has one `#` header row followed
by one row per reported shell:

```text
#               T           <Sz^2>              <Q>            <Q^2>              <E>            <E^2>                C                F                S
       1.020139447     0.2751638928   -0.03678911966     0.8696561051     0.4349139256     0.3007523743     0.1116022517     -2.278648456      2.713562382
```

The base column order is:

```text
T, symmetry-specific fields, <E>, <E^2>, C, F, S
```

The fields have these conventions:

| Field | Meaning |
| --- | --- |
| `T` | Effective shell temperature `energyscale/betabar`, in bandwidth units. |
| symmetry fields | Thermal moments of the conserved quantum numbers, named by the header. |
| `<E>` | Dimensionless `beta * <H>`. |
| `<E^2>` | Dimensionless `beta^2 * <H^2>`. |
| `C` | Heat capacity in units of `k_B`. |
| `F` | `F/(k_B*T)`, equal to `-ln(Z)`. |
| `S` | Entropy in units of `k_B`. |

All `td` fields use the same Boltzmann weights, calculated from the
shell eigenvalues before the `fixeps` correction. The energy zero for
`<E>`, `<E^2>`, and `F` is the unrestricted ground
state of that shell, including when `project` selects a higher sector.
To recover the mean excitation energy in bandwidth units, multiply
`<E>` by the row's temperature. Multiply `<E^2>` by its square to recover
the second moment. Use the ground-state offset as well when comparing
absolute energies. `C` and `S` are invariant to the choice of energy zero.

Symmetry fields are inserted immediately after `T` in this order:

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
| `SP2K`, `SP2KX4`, `SP2KY4`, `SP2KZ4` | No additional spin columns. `R4`, when present in a sector label, is $2M_\alpha\bmod 4$. |
| `DBLSU2` | `<Q1^2>`, `<Q2^2>` |
| `DBLISOSZ` | `<Sz^2>`, `<Sz>`, `<Q1^2>`, `<Q2^2>` |
| `DBLQSZ` | `<Sz^2>`, `<Sz>`, `<Q1>`, `<Q1^2>`, `<Q2>`, `<Q2^2>` |

For symplectic types, `Tchi_z` is $\langle S_z^2\rangle-\langle S_z\rangle^2$
for the combined bath and impurity, with $k_B=g\mu_B=1$. Compute the
impurity contribution by subtracting the bath-only value at the same temperature.
The spin label in `annotated.dat` precedes the $k$ bath Dynkin labels.

**Convention.** Thermal moments of conserved quantum numbers (`<Sz>`,
`<Sz^2>`, `<Q>`, `<Q^2>`, ...) are raw moments of the bare quantum-number
operators, in units where `hbar=1` and with no g-factor or Bohr-magneton
factor applied — for a spin multiplet of total spin `S`, `<Sz^2>` averages to
`S(S+1)/3`. Converting to a measurable susceptibility (e.g. in emu/mol or SI
units) requires supplying `g` and `mu_B` externally; see Krishna-murthy,
Wilkins & Wilson (1980), the paper that introduced the shell-averaged
susceptibility calculation these moments implement (full citation under
[References](parameter-reference.md#references) in the parameter reference).
For conserved total $S_z$, the connected susceptibility obeys
$T\chi_{zz}=\langle S_z^2\rangle-\langle S_z\rangle^2$ with $k_B=1$.
Subtract the squared mean from `<Sz^2>` in a field. Raw CHIT for the same
conserved total-spin component gives $\langle S_z^2\rangle$ when both traces
use the same temperature and states. With rescaled energies,
`chitp_ratio=1` aligns the temperature with `td`; CHIT uses the kept states,
whereas `td` can include states above the truncation threshold.
[Temperature-dependent output](#temperature-dependent-dat)

With the default `calc0=true`, the first row describes the seed problem and is
followed by the iterative-shell rows. Do not infer a shell index from the line
number alone.

`width_td` is a minimum display width and `prec_td` is the number of
general-format significant digits. Values can exceed the requested width.

### Averaged Thermodynamics: `td-avg.dat` And `td-avg.json`

`tdavg -c -j` writes the $z$-averaged table `td-avg.dat`, with the reference
subtracted if one is given (see [`tdavg`](tools.md#tdavg)). It has the
columns of `td`, under the copied header, with one row per temperature of the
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
difference between the averages over the odd and the even blocks. The
provenance record then has an additional key:

```json
  "errors": {"std": {"file": "td-avg-std.dat", "definition": "standard deviation over the blocks (Nz-1 normalization)"},
             "split": {"file": "td-avg-split.dat", "definition": "|mean over blocks 1,3,5,... - mean over blocks 2,4,6,...|/2"}}
```

## Expectation Values: `custom`

`custom` has two `#` header rows. The first numbers the columns; the second
names them:

```text
#               1                2
#               T              n_d
       1.020139447     0.9630254109
```

The first column is the same shell temperature convention as `td`. Remaining
columns are expectation values for local and global singlet operators encoded
in `data`. Local operators are ordered lexically by name, followed by global
operators in lexical order; this need not match the order written in `ops`.

For complex calculations, the file stores only the real component of each
expectation value. `width_custom` and `prec_custom` control minimum width and
significant digits.

`custom` is opened for the main phase even when no scalar operators are
available. In that case it contains the header and temperature column only.
If truncation leaves no stored states of the selected parity, the solver
warns and omits that row of `custom`. Increase `keep` or use `strategy=all`
to include the sector. `td` uses the spectrum before truncation.

## Bare impurity entropy

With `impurity_entanglement=true`, `nrg` writes `impurity_entanglement.dat`
once at the end of the forward sweep. Regenerate `data` with
[`nrginit++`](nrginit-workflow.md#bare-impurity-operators) when enabling it.
The subsystem is the impurity alone. All bath sites, including sites zero
through `Ninit` in the seed, are traced out. `entanglement_flow` uses a
different cut between Wilson shells.

The solver takes the equal mixture of all final states within `grouptol`
of the lowest corrected energy, including all spin multiplet partners.
It retains this full group at the last step even if it exceeds `keep`.
The tolerance uses shell-rescaled energies by default and physical energies
with `absolute=true`. The measurement uses neither thermal weights at `T`
nor a separate density-matrix sweep.

For example, a spin-$1/2$ impurity in a unique singlet gives:

```text
# Impurity entanglement entropy (nats); spin 1; grouptol=0
# N g mixed trace S_vN lambda_0 lambda_1
4 1 0 1 0.69314718055994529 0.5 0.5
```

The first comment identifies the subsystem (`orbital` or `spin` followed
by $2S$) and the tolerance. The second names the columns of the single
data row. Floating-point values use up to 17 significant digits.

| Column | Meaning |
| --- | --- |
| `N` | Final iteration number as printed in the log, counting each substep if enabled. |
| `g` | Number of physical ground states, including symmetry multiplicities. |
| `mixed` | `0` for a pure global state; `1` for an equal mixture of `g` states. |
| `trace` | Trace of the impurity density matrix before roundoff correction. |
| `S_vN` | Von Neumann entropy $-\sum_i \lambda_i \ln \lambda_i$ in nats, with zero terms omitted. |
| `lambda_0`, … | All normalized eigenvalues in descending order, including zeros: four for an orbital or $2S+1$ for a spin. |

For `g=1`, `S_vN` measures impurity–bath entanglement. For `g>1`, it is
the entropy of the **reduced mixture**, which can also reflect classical
uncertainty. A free spin doublet and the screened singlet above both give
$\ln 2$, but the doublet has `g=2` and `mixed=1`.

For an Anderson orbital, the singly occupied weights are equal in spin
SU(2) and measured separately with axial spin symmetry. The empty and
doubly occupied states form a two-dimensional block. In `SPSU2` and `SPU1`
the solver diagonalizes this block using the full complex expectation
of `pair_d`, including the imaginary part absent from `custom`. For a
single Kondo spin, spin SU(2) gives $2S+1$ equal eigenvalues; axial symmetry
allows different probabilities for each spin projection.

## FDM Tables

**Why FDM gives one temperature, not a curve.** `td` is filled in
incrementally: each shell contributes one row evaluated at that shell's own
effective temperature `Teff(N) = energyscale(N)/betabar`, which is how a
single NRG run produces a full curve spanning many decades of `T`. Full
density-matrix NRG (`fdm=true`; Weichselbaum & von Delft 2007; Costi & Zlatic
2010; Zhang, Xie & Sun 2010 — full citations in the
[parameter reference](parameter-reference.md#references)) instead builds one
density matrix, from the complete basis of discarded states over the whole
chain (the complete-Fock-space construction of `cfs`; Anders & Schiller 2005,
2006; Peters, Pruschke & Anders 2006), for one chosen *physical* temperature
`T`. This is what makes `fdm`/`fdmexpv` results (`tdfdm`, `customfdm`)
rigorously sum-rule-conserving and free of the single-shell approximation
that `finite` (Costi, Hewson & Zlatic 1994) and plain `dmnrg`
(Hofstetter 2000) make — but it also means a single FDM run only ever
produces a value at that one `T`, set by the runtime `T` parameter.
To get an FDM-quality thermodynamic *curve*, rerun at each temperature of
interest, or use `finite`/`dmnrg`/`td` where a single-run curve is sufficient.

### `tdfdm`

`tdfdm` has one header and normally one fixed-temperature row:

```text
#               T            E_fdm            C_fdm            F_fdm            S_fdm
              0.1     -2.041644463      1.843302768     -2.316274192       2.74629729
```

`T`, `E_fdm`, and `F_fdm` are in bandwidth units. `C_fdm` and `S_fdm` are in
units of `k_B`. Formatting uses `width_td` and `prec_td`.

Let $E_0$ be the lowest energy in the selected complete basis,
$x=(E-E_0)/T$ and $Z_0$ the sum of
$\exp(-x)$ over the retained discarded states, including multiplet and
environment degeneracies. `fdm_cutoff` selects entire shells for this
thermodynamic trace. The solver uses the normalized probabilities in that
trace to report $E_{\rm fdm}=E_0+T\langle x\rangle$,
$F_{\rm fdm}=E_0-T\ln Z_0$, $S_{\rm fdm}=\ln Z_0+\langle x\rangle$ and
$C_{\rm fdm}=\langle(x-\langle x\rangle)^2\rangle$. Shell offsets relative
to the unrestricted ground state are accumulated backwards from the last
shell. Each shell sum is shifted to its lowest populated energy. The solver
combines these sums and environment multiplicities logarithmically.
With `project`, a state discarded before the last shell has half the
unrestricted environment multiplicity. On the final shell, states outside
the selected parity have zero population. A ground multiplet
of degeneracy $g$ thus gives $S_{\rm fdm}\to\ln g$ even when `E_fdm` and
`F_fdm` agree to machine precision.

With `fdm=true` and `h5raw=true`, `raw-dm.h5` stores these quantities
under `fdm/E`, `fdm/F`, `fdm/S` and `fdm/C`. The partition function
`fdm/Z` uses the same retained shells and the absolute energy origin:
$Z_{\rm fdm}=Z_0\exp(-E_0/T)$. It can overflow at low temperature even
when the thermodynamic functions are finite.

With `log=w`, `w[N]` is the normalized probability of shell $N$ before
`fdm_cutoff`. `wfactor[N]` is the probability of one lowest-energy
discarded state in that shell, summed over its compatible environment
configurations but excluding the multiplet degeneracy. Both are zero
for an empty shell. The diagnostic sums `ZG[N]` and `ZN[N]` omit the
environment and use the unrestricted final and shell ground energies,
respectively. They can underflow or overflow without affecting `w[N]`.

### `customfdm`

`customfdm` uses the same two-header grammar and operator ordering as `custom`.
It is created by `fdmexpv=true` and receives a row when the run reaches
`fdmexpvn`. If that iteration is outside the executed range, the file can
contain headers only.

For a local observable, every choice of `fdmexpvn` in the executed range
gives the same thermal trace up to roundoff. In particular, $\langle I\rangle=1$
even if truncation starts on the first shell. At shell $n$ the solver weights
the diagonal matrix elements of states discarded through $n$ by their FDM
probabilities and adds the trace with the reduced density matrix from later
shells. All states of the final shell count as discarded. The thermodynamic
cutoff `fdm_cutoff` does not affect `customfdm`.

In `customfdm`, global operators extend through the selected shell. For states discarded
earlier, each subsequent site through `fdmexpvn` contributes its average
over all local states. For example, each such site adds one electron to
`Q1` in `QS` and zero to the charge relative to half filling, `Qtot`.
The text table gives real parts. With `fdm=true` and `h5raw=true`,
`raw-dm.h5` stores the full values under `fdm/expv/<name>`.

## Spectral And Response Files

### Filename Grammar

The current basename grammar is:

```text
<prefix>_<algorithm>_dens_<operator1>-<operator2>[-u|-d].<suffix>
```

The optional `-u` and `-d` select polarized components. Symmetry types that
conserve $S_z$ but not total spin (`QSZ`, `QSZLR`, `QSZTZ`, `QSZ4`, `SPU1`,
`SPU1LR`, `SPZ4`, `ISOSZ`, `ISOSZLR`, `DBLQSZ`, `DBLISOSZ`) compute doublet
spectra (`spec`, `gt`, `i1t`, `i2t`) only per spin; an unsuffixed name of a
pair of doublet operators is rejected there. Operator names are
inserted without filename escaping, so use filesystem-safe operator names in
automation.

| Prefix | Quantity selected by the parameter file |
| --- | --- |
| `spec` | Doublet spectral function. |
| `corr` | Singlet correlator. |
| `spin` | Triplet response. |
| `orbspin` | Orbital-triplet response. |
| `specq` | Quadruplet spectral function. |
| `gt` | Zeroth temperature-dependent transport moment used for conductance. |
| `i1t` | First temperature-dependent transport moment. |
| `i2t` | Second temperature-dependent transport moment. |
| `chit` | Temperature-weighted susceptibility `k_B*T*chi(T)`. |

Current algorithm identifiers include `FT`, `FTmats`, `DMNRG`, `DMNRGmats`,
`CFS`, `CFSgt`, `CFSls`, `FDM`, `FDMgt`, `FDMls`, `FDMmats`, `GT`, `I1T`,
`I2T`, and `CHIT`.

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

**Check which operator acts on the ket.** A single level with energy
$\epsilon$ has a peak at $+\epsilon$ for a creation-operator autocorrelator.
An annihilation-operator autocorrelator gives the peak at $-\epsilon$.
The `CFSls` and `FDMls` files already include the factor $-s$. Use the sum of
the same-method greater and signed lesser weights to combine the two parts.
Separate trimming of the outputs can affect the sum.

In CFS a nonfinal transition from a kept state to a discarded state
contributes to `CFSgt`. The reverse contributes to `CFSls` with factor
$-s$. At the final shell both parts use the thermal trace.

**Warning:** `lastalloverride=true` permits truncation of the final shell
when `lastall=false`. CFS then omits transitions involving the excluded
states. Even if the retained states carry almost all the thermal probability,
the integrated spectrum can lose substantial weight before any trimming or
broadening. Keep the default `lastalloverride=false` for CFS sum rules.

FDM spectra of additive global operators extend through the full chain,
independently of `fdmexpvn`. For a state discarded at shell $m$, write
$A=A_m\otimes 1+1\otimes a$ and similarly for $B$. The conventional FDM
environment is degenerate and maximally mixed. Its extra equal-time weight,
averaged over the discarded states at $m$, is

$$
\langle A_m^\dagger\rangle_m\thinspace\overline b
+\overline a^{*}\langle B_m\rangle_m+\overline{a^\dagger b}.
$$

Bars denote normalized environment traces; a local operator has zero
environment part. With `project`, take each trace over the environment
parity compatible with the discarded state. A single remaining spinful
orbital has mean occupation one in either sector, but its charge variance
is one for even occupation and zero for odd occupation.
Summing with shell probabilities gives an elastic weight
added to `FDMgt` and subtracted from `FDMls`. It cancels in the commutator.
The ordinary logarithmic grid places it in the lowest positive bin;
adaptive data also record it in `/sensitivity/elastic`.

The operator family selects the bracket. Singlet, spin-triplet, spin-quintet, and
orbital-triplet requests use the commutator. Doublet and quadruplet requests
use the anticommutator. For example, the legacy `sA_d_u` and `sA_d_d` entries
are annihilation operators registered as singlets. Use the doublet family
for the usual fermionic impurity Green function.

The retarded Green function uses $-i\theta(t)$ times the expectation value
of that bracket. Its spectral representation is

$$
G_{AB}(z)=\int \frac{\rho_{AB}(\epsilon)}{z-\epsilon}\thinspace d\epsilon.
$$

For real $\rho_{AB}$ this gives
$\rho_{AB}(\omega)=-\operatorname{Im}G^R_{AB}(\omega)/\pi$.
A mixed pair can have complex $\rho_{AB}$. The third real-frequency column
then gives $\operatorname{Im}\rho_{AB}$, and both parts of $\rho_{AB}$
enter $G^R_{AB}$ through the transform. [Spectral postprocessing tools](tools.md#spectral-conventions)

### SP2KSZ longitudinal response

`corr_FT_dens_Sz_imp-Sz_imp.bin` and `corr_FT_dens_Qzz_imp-Qzz_imp.bin` contain
the unbroadened, shell-patched **commutator** weights for the impurity spin and
quadrupole $Q_{zz}=S_z^2-S(S+1)/3$. An equal-energy transition carries zero commutator weight. To
check an equal-time sum rule on a complete shell, use its operator matrices:
sum $p_i|\langle j|O|i\rangle|^2$ over **all** $i,j$, including equal-energy
pairs, multiplying each reduced block by its bath irrep dimension. Here $p_i$
is the probability per physical state. At spin isotropy and zero field, write
$c=S(S+1)$. The sums are $c/3$ for $S_z$ and $c(4c-3)/45$ for $Q_{zz}$,
even for a decoupled spin whose dissipative response vanishes. For $S=1$
these weights are $2/3$ and $2/9$.

`fdm=true` writes `corr_FDM_dens_<pair>.bin` with the same commutator sign.
With `fdmgt=true`, the bin sum of `corr_FDMgt_dens_<pair>.bin` includes
elastic weight (zero frequency enters the lowest bin on the default log
mesh). For either autocorrelator it gives the full equal-time weight when
all states are retained and no bins are discarded. `fdmmats=true` writes
`corr_FDMmats_dens_<pair>.dat`; the zero-frequency value includes the
equal-energy term.

### SP2KSU2 spin tensors

`spin_FT_dens_S_imp-S_imp.bin` and `spin_FT_dens_Q_imp-Q_imp.bin` have the
normalization of **one** spin component, $S_z$ and $Q_{zz}$, respectively.
For $S=1/2$ the quadrupole spectrum is zero and there are no `Q_imp` matrix blocks.
The exchange anisotropy `X_imp` uses the same rank-2 convention as `Q_imp`.
For a tensor of rank $k$, the matrices $R_{JK}$ under `t/S_imp`,
`quint/Q_imp` or `quint/X_imp` in each shell of `raw.h5` use

$$
\langle J M|T_q^{(k)}|K M'\rangle
=\langle K M'; k q|J M\rangle R_{JK}.
$$

The bath irrep is unchanged. For fixed $q$, summing the squared physical
matrix elements over both spin projections gives
$(2J+1)|R_{JK}|^2/(2k+1)$ per bath partner. Multiply by the bath irrep
dimension for a physical transition strength, and sum over all states in
each degenerate energy level when comparing different symmetry bases.

### SP2KSU2 fermions

`f0` creates an electron at site zero. `T_imp` is the [exchange
vertex](howto-multichannel.md#single-particle-scattering) including $J/2$.
For each operator pair, `spec_FT_dens_<pair>.bin` holds binned weights per
spin and channel; `spec_FTmats_dens_<pair>.dat` holds the corresponding
fermionic Matsubara Green function. The first operator is adjointed.
For `T_imp-T_imp` the density is $A_F=-\operatorname{Im}\mathcal T^R/\pi$,
in energy units. The `f0-f0` density has units of inverse energy.
`gt_GT_dens_<pair>.dat` gives the corresponding kept-state integral against
the negative derivative of the Fermi function at each transport temperature.

The reduced matrices under `d/f0` and `d/T_imp` in `raw.h5` multiply the
spin-doublet and bath-fundamental Clebsch–Gordan coefficients. The trace
factor for one component is the full bra multiplet dimension divided by
$4k$, the product of the spin and Nambu tensor dimensions.

### SP2KGSU2 group-resolved operators

`params/sp_groups` in `raw.h5` stores the ordered group sizes. After the
spin multiplicity, split the sector labels into Dynkin tuples of these
lengths. The physical degeneracy is $d=(2J+1)\prod_g\dim R_g$.
`E_A`, `E_B`, … are dimensionless exchange derivatives and `Channel_imp`
is the [normalized channel imbalance](howto-multichannel.md#groups-of-equivalent-channels).
They use `custom`, `s` and the `corr` spectral prefix. `S_imp` and `Q_imp`
use the spin conventions above.

The fermions `f0_A`, `T_imp_A`, … use `tensor/<name>/0/<bra>/<ket>/matrix`.
Their `labels` contain `1 -1`, then the fundamental weight in the active
group and zeros elsewhere, padded to six coordinates. The trace factor
is $d_{\rm bra}/(4k_g)$ for a group of $k_g$ channels. The vertex includes
$J_g/2$. For example, `gt_GT_dens_T_imp_B-T_imp_B.dat` gives the thermal
integral for one spin and one channel of group B. `specd` uses the
same filenames and units as for `SP2KSU2`, with the group suffix on
each operator. `dump_f=true` prints one chain end per group in input
order (`i=0`, `i=1`, …, `j=0`).

`SP2KGSZ` uses the same group order. Its first sector label is $2S_z+1$
and its multiplicity is $\prod_g\dim R_g$. `Sz_imp` and `Qzz_imp` are
scalars under the axial symmetry (`s`, `corr`). Each group fermion and
chain end has $2\Delta S_z=+1$; `specd` and `specgt` give the spin-up
electron or vertex per channel, with the same filenames as above.
The component trace factor is $d_{\rm bra}/(2k_g)$. With $B=0$ the two spin
responses agree by spin reversal.

### General symplectic tensors

For [reduced impurity models](sp2k-impurities.md), `ops` selects named
tensors. Hermitian scalars use `s` and contribute to `custom`. Hermitian
spin vectors and quadrupoles with trivial symplectic irrep use `t` and
`quint` in `SP2KSU2`; odd spin doublets in the fundamental use `d`.
For `SP2KSZ` the spin label is the chosen component, so an even Hermitian
longitudinal tensor with trivial symplectic irrep uses `s`.

Other operators use `tensor/<name>` in each shell of `raw.h5` with
`h5raw=true`, `h5all=true`, `h5ops=true`. `labels` stores $2L$ (or $2q$
for `SP2KSZ`), parity and the six orthogonal highest-weight coordinates
with trailing zeros. The matrices at `<copy>/<bra>/<ket>/matrix` use
zero-based outer copies. For one physical component, multiply each
reduced product $A_\rho^* B_\rho$ by
$d_{\rm bra}/[(2L+1)\dim R_\mu]$ and sum over $\rho$.
Here $d_{\rm bra}$ includes both spin and symplectic degeneracy. For
`SP2KSZ` omit the factor $2L+1$. The prefixes for `specs`, `spect` and
`specd` are `corr`, `spin` and `spec`, respectively. The `spin` prefix
also covers purely symplectic responses.

For the [fundamental Kondo moment](sp2k-impurities.md#fundamental-symplectic-kondo-impurity),
`spin_FTmats_dens_G_imp-G_imp.dat` and `spin_FTmats_dens_C_imp-C_imp.dat`
give the generator and complementary responses per component, normalized
to $\operatorname{tr}(O^\dagger O)=1/2$ on the $2k$ impurity states.
The first sector label `SS` means $2I+1$ for charge isospin here;
`<Sz^2>` and `Tchi_z` in `td` correspond to $\langle I_z^2\rangle$.
`spec_FTmats_dens_T_imp-T_imp.dat` includes the square of the exchange `jsp`.

For the [Anderson–Hund impurity](sp2k-impurities.md#multiorbital-andersonhund-impurity),
`S2_imp` is the dimensionless mean of the squared total impurity spin in
`custom`. `spec_FTmats_dens_d-d.dat` is per spin and orbital;
`spin_FTmats_dens_Orb_imp-Orb_imp.dat` uses $(n_{d1}-n_{d2})/2$
without summing over orbital generators.

For the [isotropic Kondo probes](howto-multichannel.md#boundary-perturbations-at-isotropy),
`tensor/Channel_imp` and `tensor/Potential_0` have spin rank zero and bath
dimensions $(k-1)(2k+1)$ and $k(2k+1)$, respectively. Their `spect`
responses are per component, including the neutral channel difference
or equivalently one normalized charged pair for `Channel_imp`.

The [boundary analysis](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/sp2k_boundary.py)
reads shells 1 through `Nmax` after the seed. It divides `absenergy_zero`
by `stats/<N>/energyscale` and groups adjacent levels within $10^{-9}$
in shell units inside each invariant. The selected energy window must
lie within the retained subspace. Complex blocks include `matrix-imag`.
The script writes four tab-separated files to `--out`:

- `transitions.tsv`: shell, operator, bra and ket projectors, their
  excitation energies in shell units and the summed squared matrix
  element per component, including the trace factor above. A projector
  `invariant:i-j` spans zero-based rows $i$ through $j-1$.
- `flow.tsv`: physical shell scale, number of physical states selected,
  rms matrix element and local exponent from the preceding same-parity
  shell. The squared rms is the sum of all transition weights divided by
  the state count. An undefined slope is `nan`.
- `mixing.tsv`: for each pair with matching labels and parity, the real
  and imaginary parts of the projected trace $G_{AB}$ per state,
  $G_{AB}/\sqrt{G_{AA}G_{BB}}$ and $G_{AB}/G_{AA}$. The first operator
  is adjointed. Ratios with vanishing denominator are `nan`.
- `fits.tsv`: separate even and odd log-log fits to the rms and to the
  square roots of individual weights contributing over 1% of the total
  on every fitted shell. Columns include the exponent, amplitude at unit
  energy, maximum absolute log residual and maximum level drift relative
  to the last shell of that parity.

The projected trace includes elastic matrix elements. For a scalar with
an identity contribution the rms can therefore approach a constant. Use
inelastic transitions to study the fluctuating part in that case.

### QSZTZ transverse spin

The version-9 seed stores a `t` block for each requested physical ladder.
Within each block, bra and ket have equal `Q` and `Tz`. Their `2*Sz`
difference is `+2` for the raising operator and `-2` for the lowering operator.

For the [physical spin ladders](nrginit-workflow.md#transverse-spin-operators),
`spin_FDM_dens_SpLoc-SpLoc.bin` uses the matrix elements of `S+` acting on
the ket. This is the `S-,S+` commutator spectrum: summing its **signed bin
weights** gives `-2<SzLoc>` in the complete-basis limit. `SmLoc-SmLoc`
gives `+2<SzLoc>`. In a spin-rotation-invariant ensemble each transverse
spectrum is twice the one-component longitudinal spectrum, not equal to it.

### QST Orbital Triplets

The `orbspin` response is a single Cartesian orbital component when the
operator is defined with the usual spherical components of a vector in
`mtOrbTripletOp`. The trace includes the spectator spin multiplicity
$2S+1$. [Generating orbital-triplet operators](nrginit-workflow.md#qst-orbital-triplet-operators)

### Broadened Real-Frequency `.dat`

When `broaden=true`, real-frequency spectra are headerless text:

```text
omega real_density
```

With `reim=true`, a third column is appended:

```text
omega real_density imag_density
```

Frequencies are in bandwidth units. Negative mesh points are written first in
increasing numerical order, followed by positive mesh points in increasing
order. The logarithmic mesh has no zero-frequency row. `prec_xy` controls
significant digits. Integrate the density over frequency to obtain its
weight. For a sum-rule check use the signed bin weights or `sum` in
standard output. The built-in crossover and finite text mesh can change the
area of the broadened curve. [Broadening kernel](parameter-reference.md#broadening-and-execution-control)

### Matsubara `.dat`

Matsubara files are headerless and always contain three columns:

```text
omega_n real imag
```

The last two columns are $\operatorname{Re}G(i\omega_n)$ and
$\operatorname{Im}G(i\omega_n)$, independently of `reim`. The index runs from
`0` through `mats-1`. Fermionic frequencies are `(2*n+1)*pi*T` and bosonic
frequencies are `2*n*pi*T`, using the physical input `T`. Only the bosonic
sequence starts at zero. The degenerate bosonic transitions can contribute
to that row even when their commutator spectral weight vanishes. In the same
equilibrium trace $G(i\omega_0)=-\chi_{\mathrm{unconnected}}$, with this
Green function convention. Match the temperature and ensemble before
comparing with CHIT.

`FTmats` and `DMNRGmats` use [shell windows](parameter-reference.md#spectral-binning-patching-and-formatting)
on the original transitions, or just the final Lehmann sum on an untruncated
chain. `FDMmats` sums the complete-basis sectors. For a thermal bosonic
pair the static term is $-W_{ij}(p_i-p_j)/\Delta_{ji}$, evaluated using
`expm1` for small $|\Delta_{ji}|/T$. Its limit is $-W_{ij}p_i/T$.
Mixed kept–discarded FDM pairs and nonfinal DM-NRG pairs have independent
density-matrix weights. They use the actual quotient at every nonzero
splitting and the imaginary-time integral of the greater weight at exact
degeneracy. The elastic environment weight of a global FDM correlator
contributes only to the zero-frequency row, multiplied by $-1/T$.

### Temperature-Dependent `.dat`

`gt`, `i1t`, `i2t`, and `chit` outputs are headerless curves sorted by
increasing temperature:

```text
T value
```

With `reim=true`, an imaginary-value column is appended.

The temperature is `gtp * Step::scale()` for the three transport moments and
`chitp * Step::scale()` for CHIT, with the effective value of `chitp` after any
ratio override. **With `absolute=true`, each shell uses the same temperature
for these curves** because `Step::scale()` is 1. Multiple rows can therefore
have identical temperatures, while `td` still reports a temperature sweep.
Use rescaled energies for shell-temperature response curves.

For the `chit` prefix, divide the reported `k_B*T*chi(T)` by `k_B*T` to
recover the static susceptibility. With $\beta=1/(k_B T)$, each transition
contributes $W_{ij}(p_i-p_j)/(\beta\Delta_{ji})$ to the reported value. The
degenerate limit is $W_{ij}p_i$. To obtain the connected response, subtract
$\langle A^\dagger\rangle\langle B\rangle$ from the reported value using
means evaluated in the same ensemble and at the same temperature.

`specchit` accepts scalar/global-scalar pairs and spin-triplet pairs. With the
usual `mtTripletOp` normalization under spin SU(2), a triplet autocorrelator
reports one Cartesian component, for example `T*chi_zz`, not the sum over
three spin directions. A free spin gives `T*chi=S*(S+1)/3` (no magnetic-moment
prefactors). Local-spin CHIT includes off-diagonal transitions, so it is not
generally the equal-time moment `<S_local^2>/3`. These are shell-temperature
curves even when an FDM calculation is also requested.

For `QST`, the spin-response trace includes the spectator orbital
multiplicity `2*T_orb+1`, matching the partition function. This applies to
both triplet CHIT and dynamical spin spectra; no extra orbital factor should
be applied in postprocessing.

For an isospin-singlet spin operator, both triplet `specchit` and `spect`
include all $2I+1$ isospin projections. In `ISO` and `ISO2` the trace
factor for one Cartesian component is $(2I+1)(2S_{\rm bra}+1)/3$.
In `ISOSZ` the spin projections are explicit, so the factor is $2I+1$.
The same factors apply in `ISOLR`, `ISO2LR` and `ISOSZLR`, respectively;
mirror parity carries no multiplicity.

The three transport files report $L_n$ for $n=0,1,2$, respectively. Their
kept-state sum, with $Z=\sum_i e^{-\beta E_i}$, is

$$
L_n(T)=\sum_{ij} W_{ij}
\frac{\beta\thinspace(E_j-E_i)^n}{Z\thinspace[e^{\beta E_i}+e^{\beta E_j}]}.
$$

The energies in the moment are in bandwidth units, so an isolated line below
zero contributes a negative first moment for positive $W_{ij}$. The solver
uses the operator normalization from `data`, with the appropriate symmetry
factor. **To convert `gt` to conductance, supply the physical prefactor for
your model and spin normalization.** For the flat-band, symmetric single-level
case with a per-spin density, Eq. (8) uses $(2e^2/h)\thinspace\pi\Gamma_w\thinspace L_0$
with the hybridization width $\Gamma_w$ in that equation.
[Yoshida, Seridonio & Oliveira, Eq. (8)](https://arxiv.org/pdf/0906.4289)

In every text format with an imaginary column, `clip_tol_imag` replaces the
imaginary value with zero when `|imag| <= |real| * clip_tol_imag`. Consequently,
a nonzero imaginary value is not clipped when the real part is zero. This is an
output-only operation; it does not alter internal values or unbroadened
weights.

### Unbroadened `.bin`

With `savebins=true`, `nrg` saves real-frequency spectra without z sensitivities
as native `.bin` files. Each record contains two native `double` values,
`omega, real_weight`. With `reim=true`, every record also contains
`imag_weight`, including for real-scalar runs. Positive bins are written
first from low to high frequency, followed by negative bins from near zero
toward more-negative frequencies. Use the producing run's `reim` setting and
native byte order when reading the headerless file. Sum the signed weights
directly to obtain the total integrated weight.

### Unbroadened HDF5 spectra

Real-frequency spectra with z sensitivities use the same stem and an `.h5`
extension. Each file contains the datasets below.

| Dataset | Layout |
| --- | --- |
| `/spectrum_version` | One integer, currently 1. |
| `/spectrum` | The spectrum basename without the extension. |
| `/adaptive` | One integer, 1 when adaptive data is present and 0 otherwise. |
| `/imaginary` | One integer, 1 when `reim=true` and 0 otherwise. |
| `/averaged_runs` | One integer, 1 for an individual solver run. |
| `/run` | `[z, Lambda, T, bandrescale]` for individual solver runs. |
| `/bins` | Rows of `omega, real_weight`, with an additional `imag_weight` column when `/imaginary=1`. |
| `/sensitivity/bins` | Adaptive rows of `omega, sensitivity, real_weight` with the same optional imaginary component. |
| `/sensitivity/elastic` | Adaptive weight at exactly zero frequency, with real and optional imaginary components. |

The weights are signed, integrated delta weights in both views. Sum them
directly, with no frequency-spacing factor. The ordinary view stores positive
bins from low to high frequency, then negative bins from near zero toward
more-negative frequencies. With adaptive data, nonzero-frequency rows are
sorted by frequency and then sensitivity. `discard_trim` applies to the
ordinary bins. The sensitivity rows each retain their own kernel width.
Exact-zero weight is included in
the ordinary lowest positive bin and kept separately in the adaptive view.
The standalone `broaden` tool writes this elastic weight to
`spec.elastic.dat` in log-only mode.

Use `h5dump -d /bins <spectrum>.h5` to inspect the ordinary bins.

### Self-energy tables

[`nrg-selfenergy`](solver-workflow.md#self-energy-extraction) reads
`customfdm` and the four ordered FDM doublet blocks in each twist
directory. Supply one unaveraged run per directory. Ordinary `.bin` files
must contain real pairs (`reim=false`); the reader checks `param` when
present. Without it the binary layout is the caller's responsibility.
The reader accepts ordinary weights from real `.h5` files. It rejects
`averaged_runs` above one, conflicting `/run` metadata within a twist,
and competing `.bin` and `.h5` files for the same correlator. All weights
are integrated residues. The row-major augmented matrix has blocks
$G,F^R,F^L,I$ in that order.

Text input accepts whitespace-separated finite numbers and `#` comments.
Output uses 17 significant digits. Frequencies, temperature and self-energy
use the solver's energy units. Use a separate working directory for each
analysis; the tool replaces its requested output files.

| Input or flag | Format |
| --- | --- |
| `--mesh FILE` | First column is frequency. `sigma.dat` has frequency followed by real/imaginary pairs for the retarded self-energy in row-major orbital order, including the static term. |
| `--samples FILE` | Scalar, ten columns: frequency, real static term (constant), then real/imaginary pairs for $G,F^L,F^R,I$ in that order. Supply physical retarded correlators. Skips bin loading and broadening. Output as for `--mesh`. |
| `--probes FILE` | Two columns: real and imaginary parts of complex frequency. The output repeats both before the self-energy pairs. The order selects averaging before or after direct evaluation. Avoid input poles and singular $G$. |
| `--save-poles` | Write `poles.dat` for a discrete order, with or without a mesh. Rows: twist, kind, energy, row-major real/imaginary pairs. Kind 0 is the constant (energy field 0); kind 1 is a residue, including at a physical zero-energy pole. |
| `--diagnostics` | Standard error, per twist: maximum entry of the Hermiticity defect, minimum eigenvalue bounded above by zero, summed magnitude of negative eigenvalues of the Hermitian parts, and the augmented zeroth moment in row-major pairs. |

`--out FILE` selects the sampled output name. The imaginary part is signed:
for a scalar the self-energy spectral density is $-\mathrm{Im}\thinspace\Sigma/\pi$.
Pole records have no factor of $\pi$. The index is 0 for a pooled expansion
or 1 through `Nz` in directory order for individual expansions. Each expansion
has its own full weight. Apply $1/N_z$ when averaging individual expansions.
Retain `param` with each set of bins. File names and layouts are identical
for conventional and [square-root FDM](parameter-reference.md#square-root-fdm).
Even a [spurious pole](fdm-sqrt.md#a-spurious-pole-in-the-self-energy)
can have a positive residue in `poles.dat`.

## Diagnostic Text Files

Diagnostic layouts are useful for inspection but are not stable interchange
formats.

### `dhdz-states.dat`

Adaptive runs write one row per computed state with columns `shell`,
`sector`, `state`, and `dE_dz`. Shell 0 is the seed. Later shells are numbered
by the index of the added Wilson site. The sector label is quoted and its
quantum numbers are joined with underscores. The state index starts at zero
within each sector. The last column is the physical `<state|dH/dz|state>` in
the ground-state energy convention of the unshifted Hamiltonian.

### `annotated.dat`

Each iteration is a block terminated by a blank line. There is no header or
explicit iteration number. With the default `dumpgroups=true`, a row has this
shape:

```text
energy (quantum numbers) [total multiplicity]
```

With `dumpgroups=false`, it is:

```text
energy quantum-number-1 quantum-number-2 ...
```

Entries are sorted by energy. At least `dumpannotated` entries are retained,
and a degeneracy group crossing the cutoff is completed. `dumpscaled`,
`dumpabs`, `dumpEscale`, `dumpprecision`, and `grouptol` control energy units
and presentation.

### `flow.json` And `flow.jsonl`

With `dumpflow>0` the NRG phase writes two files for the RG flow viewer
(`tools/flowviewer`, command `nrgflow`). They contain the information that
`annotated.dat` leaves implicit: the iteration number, the energy scale, the
quantum-number structure, and the multiplicities.

`flow.json` is written once, at the start of the NRG phase. It is a JSON
object with these keys:

| Key | Meaning |
| --- | --- |
| `format`, `format_version` | `"nrgljubljana-flow"`, `1` |
| `version` | Solver version. |
| `records` | Name of the record file, `"flow.jsonl"`. |
| `symtype`, `channels`, `coeffactor`, `substeps`, `Ninit`, `Nmax` | As in the solver parameters. |
| `Lambda`, `z`, `discretization`, `bandrescale`, `betabar` | Discretization and temperature parameters. |
| `quantum_numbers` | Stored quantum numbers in order, `[{"name": "Q", "type": "additive"}, ...]`; `type` is `additive`, `multiplicative`, or `modN`. |
| `invar_singlet`, `invar_f` | Stored quantum numbers of a singlet operator and of the conduction-band operator $f$. |
| `chain` | Wilson-chain coefficient tables `xi`, `zeta` (and `xiR`, `zetaR`, `delta`, `kappa` when present), in units of `bandrescale`. Each is a list of tables (channels, then spin blocks) indexed by the site $n$. Complex coefficients are written as `[re, im]`. |
| `matrix_chain` | `true` for a matrix Wilson chain (`chain_file`); the scalar tables are then absent. |
| `params` | Every solver parameter, `{"value": "...", "supplied": true/false}`. |
| `param_file` | Verbatim copy of `param`, including the model parameters read by the initializer. |

`flow.jsonl` has one JSON object per line and per iteration, appended and
flushed as the calculation proceeds:

```text
{"N": 2, "ndx": 1, "last": false, "omega": 0.51007, "T": 0.51007, "E0": -1.4579, "nlevels": 126,
 "nkept": 100, "nkept_states": 208, "Ecut": 4.7407, "Edisc": 5.1130,
 "levels": [[0, [0,1], 1, 1], [0.18993, [-1,2], 2, 1], ...]}
```

`N` is the iteration number printed in the log, `Iteration N/Nmax`. With
`calc0=true` the first record, `N=Ninit`, is the initial Hamiltonian
("Before NRG iteration"). The blocks of `annotated.dat` correspond one to one
to these records. `omega` is the energy scale $\omega_N$ = `SCALE(N)` and
`T` = $\omega_N/\bar\beta$. `E0` is the accumulated ground-state energy of
the shell in absolute units. Each level is
`[E/omega_N, stored quantum numbers, multiplicity, kept]`, where $E$ is
measured from the ground state of the shell and `kept` is 1 for retained
multiplets. The lowest `dumpflow` levels are written, extended to complete a
degeneracy group within `grouptol`. Levels are multiplets: a sector of
multiplicity $d$ contributes one entry per eigenvalue, counted $d$ times in
`nkept_states`. `nlevels` and `nkept` count all multiplets of the shell. `Ecut`
is the highest kept and `Edisc` the lowest discarded energy, in units of
$\omega_N$ (`null` if absent). Energies have 12 significant digits. They do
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

There is one row per shell, `ndx` = `Ninit` ... `Nmax-1-n0`. `N` = `ndx+1` is
the iteration number of the log and of `flow.jsonl`, and `omega_N` =
`SCALE(N)`.

| Column | Meaning |
| --- | --- |
| `truncated` | 1 if truncation discarded states at this shell. |
| `kept`, `total` | Kept and all states of the shell, multiplicity included. |
| `trace` | $\operatorname{Tr}\hat\rho^{[n;n_0]}$, 1 up to round-off. |
| `Emax` | Largest $E_r = \langle r\vert H_n\vert r\rangle$ of the eigenvectors of $\hat\rho^{[n;n_0]}$, in units of $\omega_N$ above the shell ground state, also with `absolute=true`. |
| `window` | Number of states with $E_r \ge (1-\chi) E_\mathrm{max}$, $\chi$ = `discarded_weight_chi`. |
| `eps_chi` | Average $\rho_r$ over the window, $\varepsilon^{K}_{\chi}$ (Eq. 19a). |
| `eps_min` | Smallest $\rho_r$, $\varepsilon^{K}$ (Eq. 19b). |
| `rank_bound` | $g d^{n_0}$, an upper bound on the rank of $\hat\rho^{[n;n_0]}$ ($g$ ground states of shell $n+n_0$, $d$ states per site). |

The initial projector includes all states within `grouptol` of the ground
state at shell $n+n_0$, including discarded states. The tolerance is in
shell units by default and in physical energy units with `absolute=true`.
Each eigenvalue of a symmetry block stands for all states of the multiplet, so
the averages and counts include the multiplicity, and the values do not depend
on the symmetry type. The header gives the discarded weight of the run,
$\varepsilon_D = \max_n \varepsilon_n$ (Eq. 21), over the shells with
truncation, and the iteration where the maximum occurs. Shells without
truncation have $\varepsilon_n = 0$ (Eq. 20). When a truncated shell keeps more
states than `rank_bound`, $\hat\rho^{[n;n_0]}$ has exact zero eigenvalues and
`eps_chi` can be arbitrarily small. A `# WARNING` header line and a warning on
standard output then ask for a larger `discarded_weight_n0`. Eigenvalues are
clipped at zero, and values below about $10^{-16}$ are round-off.

### `entanglement/flow.json` And `entanglement/flow.jsonl`

With `entanglement_flow>0`, the same sweep writes the entanglement spectra of
$\hat\rho^{[n;n_0]}$ (Weichselbaum 2011, Sec. III) in the format of
`flow.json`/`flow.jsonl`, so that the RG flow viewer shows them as a run
`…/entanglement`. The header has `"quantity": "entanglement"`, `"n0"`, an
empty `chain`, and the run metadata of `flow.json`. A record per evaluated shell
`ndx` (`N` = `ndx+1`, `omega` = `SCALE(N)`) lists the lowest
`entanglement_flow` levels (complete degeneracy groups) as
`[xi_r - xi0, I, mult, 1]`. Here $\xi_r=-\ln\rho_r$ for the eigenvalue
$\rho_r$ of the block `I` (one value per multiplet), and
$\xi_0=-\ln\max_r\rho_r$ is given as `xi0`. `E0`, `Ecut`, and `Edisc` are
`null`. Eigenvalues below $10^{-15}\max_r\rho_r$, at the round-off level of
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
with and without these states, using the Boltzmann factors of `td`
($\bar\beta$ = `betabar`).

```text
# Truncation-error estimate for td: missing states of shell N rebuilt from the multiplets discarded at shell N-1
# d=4 betabar=1
# N ndx T truncated w dS dC
4 3 2.5503486165e-01 1 2.415153e-03 1.999819e-02 1.223982e-01
```

There is one row per row of `td`, at the same temperature `T`. `truncated` is 1
if shell $N-1$ was truncated, and the estimates are zero otherwise.

| Column | Meaning |
| --- | --- |
| `w` | Boltzmann weight of the restored states in the completed partition function, $Z_{\rm miss}/(Z+Z_{\rm miss})$. |
| `dS` | $(S_{\rm completed}-S_{\rm computed})/k_B$. |
| `dC` | $(C_{\rm completed}-C_{\rm computed})/k_B$. |

A summary line on standard output gives the largest values and their
temperatures. In the tested SIAM runs, `dS` and `dC` exceed the actual
single-shell errors by a factor of 1.5 to 2. The estimate does not cover the
symmetry-specific columns of `td` (susceptibilities, charge fluctuations).
For a fixed parity, the estimate counts discarded multiplets of both
parities at shell $N-1$. Each contributes $d\thinspace m/2$ states with the
requested parity at shell $N$. Examples are in
[`diagnostics/td_truncation`](https://github.com/rokzitko/nrgljubljana/tree/master/diagnostics/td_truncation).

### `tdnrg_<op>.dat`

With `tdnrg=final` or `tdnrg=local`, `nrg` evaluates, for each singlet operator in `ops`,

$$O(t)=\sum_m\sum_{(r,s)\notin KK} \mathrm{Re}\left[w_{rs}(m)\thinspace e^{i[E_r(m)-E_s(m)]t}\right]$$

after a [Hamiltonian quench](tdnrg.md) or a
[local operator quench](tdnrg.md#local-operator-quenches).

```text
# TDNRG O(t) after the quench, docs/docs/tdnrg.md. Static part 7.6177957452228e-01, damping alpha 0, trace of rho 9.999999999999990e-01
# t O(t) O_KD(t) O_DD(t)
0.0000000000e+00 8.9383997227714822e-01 3.1052409622339406e-01 5.8331587605375416e-01
1.0000000000e-01 8.9330141006329034e-01 3.0995873219071862e-01 5.8334267787257172e-01
```

The first row is $t=0$. It equals the expectation value in the prepared
state for any truncation. For `tdnrg=local` this is
$\langle A^\dagger O A\rangle/p_A$; the header includes
`p_A=` followed by the preparation weight $\langle A^\dagger A\rangle$
before `, trace of rho`. The header gives the static
part, the $t\to\infty$ average, and the trace of the projected initial
density matrix, which must be 1. The third and fourth columns split $O(t)$
into the terms with one kept and one discarded state ($KD$ and $DK$) and the
terms with two discarded states ($DD$), as in Nghiem and Costi, PRB 89,
075118 (2014), Fig. 2. Without a quench $O_{KD}=0$. The $DD$ terms give the
whole static part in the absence of degeneracies between kept and discarded
states. `tdnrg_<op>.bin` lists, per logarithmic frequency bin (`tdnrg_bins` per
decade), the mean $|\omega|$, the cosine weight, the energy scale $\omega_m$ of
the shell, and the sine weight, in four columns. A pair with
$\omega=E_r-E_s$ contributes $\mathrm{Re}\thinspace w$ to the cosine weight and
$-\mathrm{sign}(\omega)\thinspace\mathrm{Im}\thinspace w$ to the sine weight, which is
therefore zero in real calculations; the mean $|\omega|$ is weighted by the
moduli of both. The bins are kept
separately for each shell, so that `tdnrg_alpha` or `tdnrgavg.py --alpha` can
apply the damping $e^{-\alpha\omega_m t}$. The first row, $\omega=0$, is the
static part of all shells (with $\omega_m=0$). $O(t)$ at other times is
$\sum[\text{weight}\cos(\omega t)+\text{sine weight}\sin(\omega t)]\thinspace e^{-\alpha\omega_m t}$.
`tdnrg_shells.dat` lists, per shell, the physical Wilson scale and the
contribution to the normalized trace. The same scale enters the binary
weights and damping, including with `absolute=true`.
For `tdnrg=local` a second comment line records
`tdnrg_state`, `tdnrg_apply` and `p_A` even if no singlet was requested.

### `tdnrg_work.bin` and `tdnrg_echo.dat`

With `tdnrg=final` and `tdnrg_work=true` both files are **text** tables with
`#` headers and 17 significant digits. They are independent of `savebins`,
`broaden` and `tdnrg_alpha`. The singlet names `work` and `echo` are reserved
when this option is enabled.

- `tdnrg_work.bin`: signed work $W=E_f-E_i$ in physical energy units and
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
  $t=0$, followed by the same logarithmic times as for singlets, in
  $\hbar/\text{energy unit}$. Increase `tdnrg_bins` to check convergence
  at long times: the phase error of a line displaced by $\delta W$ is
  $t\thinspace\delta W$. The same estimate applies to numerical errors in
  the shell energies. Increasing the bin count cannot correct these errors.

See [work distribution and Loschmidt echo](tdnrg.md#work-distribution-and-loschmidt-echo)
for the conventions and the `tdnrgavg.py --work` and `--echo` commands.

### `tdnrg_spec_<name>.bin`

With `tdnrg_spec` in `tdnrg=final` or `tdnrg=local`, the weights of the spectral function after
the quench ([formalism](tdnrg.md#spectral-function-after-the-quench)), one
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
gives $\int A(\omega,0)\thinspace d\omega$, which is 1. `tdnrg/tdnrgavg.py --spec`
evaluates broadened spectra from these files.

### `energies.nrg` And `states.nrg`

Both use blocks beginning with:

```text
===== Iteration number: N
```

`energies.nrg` then contains `Subspace:` sections and raw eigenvalues. Optional
`corr=` and `crit=` records are enabled by `dumpcorr` and `dumpcrit` when
`dumpenergies=true`. `states.nrg` adds every computed eigenvector, reconstructing
the dense rows from ancestor blocks if the original dense matrix has already
been released. These files use diagnostic formatting and should not be treated
as complete restart data.

For iterative Floquet blocks, `crit=` contains the shifted ranking criterion
defined in [Floquet truncation](floquet-truncation.md). The seed block retains
the criterion supplied by generated input.

Iteration labels are zero-based. With `calc0=true` and `Ninit=0`, a seed block
and the first iterative block can both carry label `0`.

### `report.nrg`

The report is organized by iteration and invariant sector:

```text
=== Report N=3
Sector I=0 1
I=0 1 n=0 E=0 <n_d>=0.946016949
```

State index `n` is zero-based. Local operators are emitted first in lexical
order, followed by global operators in lexical order. A missing operator block
can make rows differ in field count. Complex diagonal values are represented by
their real component.

### `absolute_energies.dat`

This blank-line-separated diagnostic contains iteration and `Subspace:`
headers followed by energies relative to the final absolute ground state in
bandwidth units. Its displayed iteration label is one-based, unlike the labels
in `energies.nrg`.

`absolute_energies.dat`, `subspaces.dat` and the HDF5 `store` group describe
the full eigenspectra, including both parities in projected runs.

### `subspaces.dat`

The current block grammar is:

```text
Iteration N
len_dm=<count>
I=<quantum numbers> kept=<count> total=<Hamiltonian dimension>
```

`N` is zero-based. `total` is the full subspace dimension and can exceed the
number of eigenpairs computed by a partial eigensolver.

## Reading The Text Outputs

`<nrgljubljana/solver_output.hpp>` of the workflow library reads these files
from their text, without I/O: `read_step_table` for `td`, `custom`, `tdfdm` and
`customfdm` (the column names of the last header line and one row per line),
`read_final_values` for the single row of `tdfdm` and `customfdm`, and
`read_energy_flow` for `annotated.dat` written with `dumpgroups=true` (the
default). `spectrum_file_name(list, correlator, algorithm, spin)` gives the
file of a spectrum as the solver names it (see the filename grammar above),
without the `.dat`, `.bin`, or `.h5` extension. The test `solver_workflow_output` reads every stored
output of the regression tests with them.

## HDF5 Output

`h5raw=true` opens `raw.h5` for the main phase and `raw-dm.h5` for a requested
second phase in overwrite mode. The files have no root schema-version marker.
Their hierarchy depends on `h5all`, `h5last`, `h5ham`, `h5ops`, `h5vectors`,
`h5U`, and `h5struct`.

For each iteration selected by `h5all` or `h5last`, `h5ham=true` writes the Hamiltonian
once during the eigenpair pass or the reconstruction of a checkpointed iteration.
The eigenvalues-only pass in partial diagonalization supplies thermodynamics and the truncation cutoff.

Current content can include:

```text
params/<keyword>
<iteration>/eigen/<invariant>/...
<iteration>/hamiltonian/<invariant>/matrix
<iteration>/structure/<invariant>/ancestors
<iteration>/U/<invariant>/...
<iteration>/<operator-type>/<name>/<I1>/<I2>/matrix
stats/...
expv/<name>
store/...
fdm/...
```

Parameter and scalar values are commonly stored as one-element datasets rather
than HDF5 scalar datasets. A complex matrix is split into a real dataset at the
base path and an imaginary dataset with the suffix `-imag`. Iteration indexing
is not uniform for every seed and runtime group. With `h5all=true`, seed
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

## `nrginit` Hand-Off Files

### `data`

The [matrix Wilson chain interface](matrix-wilson-chains.md) reads coefficients
from a separate file and uses `data` for the seed and operators.

`data` is whitespace-separated generated input. The current producer writes a
`#!9` marker followed by symmetry, channel, chain, seed-eigenspectrum,
operator, and coefficient blocks. Complex files encode values textually as
`(real,imag)` and identify themselves in the comment header.

The symplectic initializer writes a `# sp_convention` header and one
`f 0 0` block for equivalent channels. For grouped symplectic symmetry it writes the
ordered ranks in `# sp_groups`, one reduced Nambu block `f g 0` per
zero-based group index `g`, and `r` blocks for requested local fermions.
The `z` block contains the identical hopping table and a zero onsite table for each channel.
`SP2KSU2` stores the optional spin tensors in `tS_imp`, `5Q_imp` and `5X_imp`,
the bath tensors in `rChannel_imp` and `rPotential_0`, and the local fermions
in `df0` and `dT_imp`;
`SP2KSZ` stores the longitudinal operators in `sSz_imp` and `sQzz_imp`.
`SP2K` and the three symplectic rotation modes write the requested
symmetry-preserving spin components, `Qzz_imp` and `Rhombic_imp` as `s` blocks.
They have one Nambu chain-end block `f 0 0`, quantized along the working spin axis.
User-defined tensors can use the same tags with their own names. A general
`rNAME` block contains the doubled spin rank or axial component, fermion
parity, the $k$ Dynkin labels and the number of copies, followed by one
ordinary reduced matrix list per copy in increasing order.

The format is coupled to the runtime reader and contains inferred dimensions
and symmetry-specific blocks. Treat it as a same-release hand-off: do not edit
it, parse it as a result format, or assume that generated files are portable
between incompatible releases. Keep the original `param` and regenerate
`data` when generation-locked settings change.

The C++ `instantiate` tool and native workflow API choose each real seed
eigenvector's sign so its first largest-magnitude component is positive; exact
zero components become positive zero. All generated operator blocks and optional
`vec*` artifacts use that basis, in both full and `--diag-seed-only` modes.
Energies, normalization, layouts and physical observables are unchanged. This
convention does not resolve rotations within degenerate subspaces or guarantee
bitwise agreement between numerical backends. It does not change Mathematica's
eigenvectors or the iterative solver's eigenvectors.

The native `nrginit++` workflow writes the version-9 seed
and scalar coefficient blocks. With `impurity_entanglement=true` it adds
the header comment `# impurity_entanglement orbital` or
`# impurity_entanglement spin 2S` (where `2S` is an integer) and encodes
the required local operators as singlet `s` blocks. It uses the same real eigenvector sign
convention as `instantiate`. The unshifted flat band's contribution to
each onsite coefficient is exactly zero. With a bulk field, the spin blocks have equal
hoppings and opposite onsite energies. For each zero-based channel
`ch`, the `f ch 0` block stores the fermion tensor at site
`Ninit`. For `QSTZ` and `QSZTZ`, `f 0 0` combines all three
boundary fermions. The change in `Tz` between sectors selects the
channel, and `f 1 0` and `f 2 0` have zero blocks. When
`data_has_rescaled_energies=true`, seed energies
are divided by `SCALE(Ninit)`. For Floquet seeds, the stored energies
retain their quasi-energy origin and the `e` block is zero.
For static native seeds, explicit scalar Hamiltonian contributions enter
the physical ground-state energy in the `e` block separately from
diagonalization, so uniform energy shifts preserve the excitation energies.
The `z` block stores the `xi` tables for
all coefficient sets followed by the `zeta` tables. The tabulated
`asymode` and Yoshida `dmft` bands use the same layout for their hoppings
and onsite energies.
With `tri=cpp`,
those tables end at index `Ninit`. The `T` block stores the groups `ep`,
`em`, `u0p`, and `u0m` in order. With `polarized=true`, each table
group lists all spin-up channels followed by all spin-down channels.
With `tri=none`, the native initializer writes the energies and operators
of the same seed without the coefficient and star blocks.
In normalized band units the signed star energies are `ep` and `-em`.
For Yoshida DMFT, these are the hybridization-weighted mean shell
energies. The squared amplitudes are the shell weights normalized
by their sum for each coefficient set.
Ungapped `asymode` preserves signed entries within each branch.
With `substeps=true`, the chain length in the header is
the physical last site per channel. The solver expands it into one
iteration per channel and site.
When a model selects single occupancy with `BASISRULE`, the seed
dimensions and operator matrices refer to the retained impurity states.
For example, `projector1[d[]]` gives unit `n_d` and zero `A_d` matrix
elements in the seed.

QST sectors use `{Q, 2*S+1, T}` and the `f 0 0` block holds
the spin-doublet, orbital-triplet boundary tensor. QJ sectors use
`{Q, 2*J+1}`. The `f 0 0` and `f 1 0` blocks hold the reduced
`j=1/2` and `j=3/2` boundary tensors, respectively. A named QST orbital
triplet uses the `o` tag, and a named QJ quadruplet uses the `q` tag.

With spin and orbital impurity kets, QST seed sectors use the
total spin and orbital momentum of the bath and impurity.
The charge still counts bath fermions relative to half filling.
An SPSU2 seed with such kets uses the total spin as its sector label,
with the orbital states contributing to the sector dimensions.
QS has the bath charge and total spin labels. QSLR and SPSU2LR also
carry the bath's mirror parity. `ops=S` writes the reduced impurity spin
matrix elements in a `tS` block.
In spin-projection sectors, `2*Sz+1` includes the impurity contribution.
Bath charge, isospin, and fermion parity keep their usual conventions.
Spin-ket singlets use blocks such as `sSZ` and `sSX2`. The
`ONEKONDO2CH` operator `S1Y` in SU2 uses an `sS1Y` block.
`sHimp`, `sHhyb`, and `sHpot` store the model's impurity, hybridization,
and potential terms in their Hamiltonian units. By default these use
`H1`, `Hc`, and zero, respectively.
In U1 and SU2, the Anderson impurity's spin components use `sSXd`,
`sSYd`, and `sSZd` blocks. In QSZ4 and SPZ4, `SYd` uses a `tSYd`
block for transfers of two units modulo four.
In QSZ4 and SPZ4, `SX`, `SY`, `SP`, and `SM` use `t` blocks for transfers of
two units modulo four. Total spin components declared with `mtGlobalOp`
use the `g` tag, and the Kondo composite fermions `O_f`, `O_f_u`, and
`O_f_d` use the `d` tag.
In QS, SPU1, and SPSU2, `gQtot` stores the total charge relative to half
filling. `gQ1` and `gQ2` store the Wilson channel occupations.
In SPU1 and SPSU2, `gIztot` stores half of `gQtot`. The `gIxtot`,
`gIptot`, and `gImtot` blocks store the staggered transverse isospin.
For two dots in QSZ, `sPpar` and `sPperp` store the two singly occupied
spin projectors, and `sSz` and `sSxy` store the two spin correlations.
`dA_a` stores the reduced fermion operator on the second dot.
`sq_a` and `sq_a^2` store its charge relative to half filling and its square.
`sSZa` stores its longitudinal spin in a spin-projection symmetry.
`sq_aq_d` stores the product of the two impurity charges relative to
one electron per dot.
The `dB_d` block in QS stores the reduced density-dependent impurity
fermion used in the self-energy correlations.
In SPU1, `dAC_d` stores the anomalous impurity doublet with components
$(d_\downarrow, d_\uparrow)$.
`dself_d` stores the reduced composite doublet from `selfopd`.
In SPU1, `dselfc_d`, `dself_a`, and `dselfc_a` store the corresponding
local anomalous and second-dot doublets. `dA_even` and `dA_odd` use the
symmetric and antisymmetric combinations of the two impurity fermions.
`dA_f_i1` stores the reduced fermion operator on Wilson site one
of channel zero.
In ISOSZ, `dO_f` stores the reduced matrix elements for spin and
isospin transfers of a half unit in either direction.
The ISO projected Kondo operator `O_fxx` uses the `dO_fxx` block for
the corresponding reduced matrix elements of the exchange commutator.
For two spin kets, projection labels include both local spins. `S1Z`,
`S1Z2`, `S2Z`, `S2Z2`, and `S1S2` use the `s` tag. The SU2 composite
isospin doublets `O_fS1_u` and `O_fS1_d` use the `d` tag.

With `options=COMPLEX`, `nrginit++` emits the `# COMPLEX` header
and writes operator matrices and pairing coefficients as `(real,imag)`.
It writes real seed energies and real normal Wilson coefficients.
The first largest component of each complex eigenvector fixes its
phase by taking a real nonnegative value.

SPU1 uses the single sector label `2*Sz+1`, and SPSU2 uses `2*S+1`.
For pairing symmetries the `Z` blocks store the pairing tables followed by the
anomalous-hopping tables. The native
constant-pairing path writes `bandrescale * bcsgap` at each applicable
site and zero anomalous hoppings. For `ONE/SDS` the two pairing tables
have opposite signs from site zero through `Nmax`, consistent with the
pairing already included in the seed. The `Z` tables extend through `Nmax` with both
full and deferred normal chains. The current operator `jc2` is stored
in an `sjc2` block.

Native QS and SPSU2 observables use the version-9 `s`, `d`, and `t`
blocks for singlets, spin doublets, and spin triplets. Their `f` and `d` blocks
contain SU(2)-reduced matrix elements. The `t` blocks use spherical
spin components with Clebsch–Gordan factors divided out. In QSZ the
sector labels are `(Q, 2*Sz+1)`. The `f` and `d` blocks contain spin-up
creation matrices for a second-label difference of `+1` from ket to bra
and spin-down creation matrices for a difference of `-1`. Operators
conserving charge and spin projection use `s` blocks.

ISO and ISO2 use sector labels `(2*I+1, 2*S+1)`, and ISOSZ uses
`(2*I+1, 2*Sz+1)`. The `f` and `d` blocks use creation components
when the bra isospin label is one higher than the ket label and
staggered annihilation components when it is one lower.
The Wilson site phase alternates by site, with an additional sign
in the second channel for ISO2. ISO and ISO2 divide out the isospin
and spin Clebsch–Gordan factors. ISOSZ divides out the isospin
factor and uses the spin projection difference to select the component.

U1 uses the charge label `Q` and writes two blocks per Wilson channel.
`f ch 0` stores spin-up creation and `f ch 1` stores spin-down creation.
NONE uses a single sector labelled `0`. P and PP use one and two
parity labels respectively, with `+1` for odd charge relative to half
filling and `-1` for even charge. NONE, P, and PP write four `f`
blocks per channel in order of spin-down creation, spin-up creation,
spin-down annihilation, and spin-up annihilation.

SL seeds label each sector by its total occupation. SL3 seeds
store the three channel occupations in channel order. The `f ch 0`
and `d` blocks contain spin-up creation matrix elements, with the
bra occupation one higher than the ket occupation in one conserved
label. The global charge operators use `g` blocks with the same
sector layout as singlets.

QSZ4 and SPZ4 use `(2*Sz+1) mod 4` for the spin label. QSZ4 also
stores `Q` as its first label. A spin-label difference of `1`
modulo four selects spin-up creation, and a difference of `3` selects
spin-down creation. Transverse spin `t` blocks connect labels that
differ by `2` modulo four.
`gSZtot` stores the seed contribution to total spin projection for
QSZ, QSZ4, and U1 in the same sector layout as a singlet.

LR seeds append the mirror parity `+1` or `-1` to the corresponding
sector labels. Each `f ch 0` block stores the operator for that channel
and includes matrix elements between both equal and opposite parities.
ISO2LR stores the parity of the isospin highest weight. Lowering its
isospin projection by one flips the parity. The `A_lr` doublet has
even parity in its creation component and uses the staggered
annihilation components of the reflected orbitals.

SU2 uses a single isospin label `2*I+1`, and DBLSU2 uses two labels
`(2*I1+1, 2*I2+1)`. In each channel, `f ch 0` stores the spin-up
isospinor and `f ch 1` the spin-down isospinor. Each contains the
creation component and the staggered annihilation component of
the opposite spin. DBLISOSZ appends `2*Sz+1` to the two isospin
labels and uses one `f ch 0` block per channel. The isospin
Clebsch–Gordan factor applies to the isospin label that changes.
DBLQSZ uses `(Q1, Q2, 2*Sz+1)` and one creation block per channel.
Isospin singlet blocks use the legacy highest-weight representative
of each sector. An invariant charge-fluctuation observable such as
`q_d^2` has the same matrix elements across the isospin projections.

The opt-in scalar RKPW backend (`tri=rkpw`, or `tri=cpp` with
`tridiag_method=rkpw`) preserves coefficient-block layouts, indices, and
units. Its reconstructed coefficients have machine precision; printing more
digits does not add accuracy. Exactly exhausted finite support produces a
zero final hopping, not a padded longer chain. Nonrepresentable scaled
coefficients are rejected rather than silently zeroed. The standalone
`nrgchain`/`instantiate` backend selected by `tridiag_method=rkpw` likewise
preserves the headerless `xi`/`zeta` file layout and 16-significant-digit
output. `bandrescale` multiplies both arrays; standalone `rescalexi` applies
the iteration-dependent scale only to hoppings. `theta` is unchanged.

For a nonzero scalar hard gap, `boundary` is in normalized band units and
`de_pos.dat`/`de_neg.dat` remain positive normalized energy magnitudes. The
physical gap edge is `bandrescale*boundary`. FSOL files still contain `x f(x)`;
bounded hard-gap consumers convert the supplied nodes to
`E(x)=f(x)*Lambda^(2-x)` and interpolate these energies without extrapolation.
The table must cover every requested representative energy. In this mode,
`theta` denotes the weight of the retained finite star, excluding the gap and
the omitted edge tail. It is not rescaled a second time when chain coefficients
are multiplied by `bandrescale`. Positive shell amplitudes can remain
representable when their squared weights do not; the exported total `theta`
must still be a positive finite double. These rules apply to both scalar
backends; see the [hard-gap input contract](nrginit-workflow.md).

For exactly particle/hole-matched input stars, the Mathematica RKPW initializer
preserves zero normal-chain onsite coefficients. It compares exact input-value
representations, not a tolerance; this does not clip small physical asymmetries
or suppress subsequent onsite shifts. The narrow
[constant-pairing path](nrginit-workflow.md#constant-pairing-in-superconducting-symmetries)
with full `tri=rkpw` appends the existing pairing tables without changing their
layout. This is not support for deferred `cpp`/`none` pairing-table handoff.

The initializer options `CHOP` and `EPSCLIP` are incompatible with scalar RKPW
(`tri=rkpw`, or `tri=cpp`/`none` with `tridiag_method=rkpw`) and are rejected
before table assembly or output. Remove these options rather than clipping
validated, representable physical coefficients. The rejection also covers the
seed data, even when no chain block is emitted; exempting only the appended
chain or star tables could leave them inconsistent with the seed. Defaults are
unchanged. For non-RKPW generation, the legacy output-wide clipping remains:
`CHOP` zeros real or complex values with magnitude below `1e-12` and drops
imaginary components below that threshold; `EPSCLIP` zeros real or complex
values with magnitude below `1e-300`. Both thresholds can remove representable
double-precision values, not just numerical underflow.

### `data.in` And Symbolic Artifacts

The `GENERATE_TEMPLATE` option emits `data.in` and the Hamiltonian recipes
referenced by its `DIAG` lines. Run `instantiate` to evaluate the recipes
and external matrix placeholders and write `data`. In Mathematica templates,
the recipes and optional `basis`, `op.*`, and `opf*` files contain unversioned
Mathematica syntax whose ordering and expression form can vary with the
kernel version.

For a real single-channel SPSU2 template with `band=flat`, `instantiate`
resolves `gammaPolCh` from the hybridization parameters and `coefdelta`
from the real `bcsgap` or `bcsgap1` value. The generated `Z` block carries the same
constant pairing on all sites and zero anomalous hopping.

With `options=GENERATE_TEMPLATE`, `nrginit++` writes a version-9 `data.in`
with a leading `# nrginit++ QS SIAM` marker. The `DIAG` lines reference
`ham_Q.SS` recipes for sectors labeled by `(Q, 2S+1)`. The recipes use
`U`, `delta` (or `eps` for `variant=EPS`), and the hybridization amplitude derived from `Gamma`,
`bandrescale`, and the discretization correction. They also use `zeta0`
for the scaled bath onsite energy at site zero when the template has the
`# nrginit++ symbolic bath onsite` marker and a band other than the flat one
(whose onsite energies vanish). Templates of several channels write one `f`
block per channel, use `pairing0ch1`, `pairing0ch2`, ... for the
per-channel gaps (one `pairing0` with mirror symmetry), and `gammaPolch1` to
`gammaPolch3` for the legacy per-channel hybridizations.
A complex template has a `# COMPLEX` header line. Its recipes write complex
numbers as `Complex[re, im]` and split each term with a symbolic coefficient
`f` that can be complex into `Re[f]` and `Im[f]` parts with Hermitian
matrices; its inline operator matrices use `(re,im)` entries, as in `data`.
Native templates can contain an `ENERGY_OFFSET` scalar recipe following
`# SCALE`. It contributes to the physical ground energy in the `e` block
but is evaluated separately from the Hamiltonian matrices, preserving
small excitation energies in the presence of a large uniform shift.
Such templates require an `instantiate` version supporting this directive.
With `--seed-vectors`, `seed.vec` then has a `values complex` line and lists
the real and imaginary part of each component. The inline `f`, `s`,
`d`, and `t` blocks use the basis before diagonalization. Each `op.NAME`
companion lists the observable's matrices with the relevant sector labels.
For a doublet or triplet the label is the ordered pair of bra and ket sectors.
`instantiate` uses the current `param` to compute the chain length and
seed energy scale for `data`.

Native single-channel QS templates for a spinful dot and localized spin
use a `# nrginit++ QS local spin model` marker. They use the same sector
and companion layouts. The local couplings are numerical in the recipes.
For an `asymode` chain, `instantiate` evaluates `hybridization`
as $\sqrt{\theta/\pi}$ using the integrated hybridization weight
$\theta$, and reads `zeta0` from the generated Wilson chain.

Native SPSU2 one-mode phonon templates use a `# nrginit++ SPSU2 phonon model`
marker and `ham_SS` recipes. The model's `omega` and `g` values and the
site-zero pairing coefficient `pairing0` remain symbolic until instantiation.

### `mmalog`

`mmalog` records initializer progress, paths, Mathematica messages, generated
expressions, and timings after the log is opened. Early launcher and parser
messages can remain console-only. The content is intended for troubleshooting,
not machine parsing.

## Workdir Files

Multiphase calculations can store `unitaryN`, `rhoN`, `rhofdmN` and `rhogsN` in the
workdir for use between sweeps. `rhogsN` holds the unperturbed ground-state
density matrix for `tdnrg=local` with `tdnrg_state=ground`.
For `resume=true`, each archive requires a
versioned header with shell and configuration metadata and separate 64-bit
hashes of `param` and `data`:

- `unitaryN` (v3): a non-nil generation UUID and the preceding shell's UUID.
  Only the root at `Ninit` has a nil predecessor.
- `rhoN`, `rhofdmN` and `rhogsN` (v4): the generation UUID of the final unitary in the
  complete chain, not the UUID of shell `N`.

For `tri=cpp` with automatic Lanczos precision, the `param` hash includes
the selected bit count. Runs with fixed parity recompute the density matrices
on restart. Matrices are stored as their dimensions followed by the row-major elements in
one contiguous block.

The UUIDs identify checkpoint generations, not hashes of archive contents.
These native archives are not portable across Boost versions, architectures,
scalar types, or releases.

Individual archives are written through temporary files and renamed after
serialization. A unique temporary workdir is removed recursively during normal
shutdown. An exact directory selected with `--checkpoint-dir` is never removed
recursively. When `resume=true`, intermediate files are retained after a
failed or successful run regardless of `removefiles`. Remove the exact
checkpoint directory explicitly when it is no longer needed.

## Standard Output, Standard Error, And `log`

`nrg` writes build information, effective parameters, unused settings,
iteration progress, diagnostics, spectral summaries, total energy, timings,
and memory information primarily to standard output. Warnings and fatal
preambles are not consistently separated onto standard error. ANSI styling is
used when output is a terminal and disabled when output is redirected.

Console text is diagnostic and can change. Even familiar lines such as `Total
energy:` should not be treated as a general structured-output interface.

Floquet calculations print the ranking criterion shift as `Clw`. With `log=4`,
they also report the first state's raw energy, corrected energy, and shifted
ranking criterion in each subspace, followed by `scale`, `shift`, and `T_shift`.

**Sum-rule self-checks.** Each saved real-frequency spectrum prints the
**signed sums on the positive and negative frequency sides** (`pos=` and
`neg=`), their total `sum=pos+neg`, and the first four moments
(`mu1`–`mu4`) of the unbroadened bins after trimming. For a normalized
single-fermion autocorrelator the full anticommutator sum rule is 1.
For other pairs, use the corresponding commutator or anticommutator
expectation value and the operator normalization. Check that value against
`sum` before interpreting a broadened curve. With `checksumrules=true`, `nrg`
additionally prints `norm[name]=...` for doublet and quadruplet operators and
`norm[f,channel,index]=...` for Wilson-chain operators during the forward NRG
sweep. For symmetries that resolve spin in a field, the doublet and Wilson-chain
norms use the spin-up component by convention.

`nrg` does not create a file named `log`. Repository test wrappers do so by
combining standard output and standard error through `tee`. Users who want the
same behavior can run:

```sh
nrg 2>&1 | tee log
```

With a pipeline, enable shell `pipefail` or inspect the `nrg` status explicitly
so that a successful `tee` process does not hide solver failure.

See the [parameter reference](parameter-reference.md) for every switch that
enables or formats these artifacts.
