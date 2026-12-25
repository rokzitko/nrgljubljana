# Parameter Reference

Save `param` in the calculation directory and run both stages there:

1. `nrginit++` reads the model, discretization and operator settings and writes
   the initial Hamiltonian, operators and Wilson chain to `data`. For models
   requiring Mathematica, use `nrginit` for this step.
2. `nrg` reads `data` and the solver and output settings in `param`.

Defaults in the tables apply when a key is absent. See
[what to rerun after an edit](input-and-configuration.md#what-to-rerun-after-an-edit)
when reusing a calculation.

## Portable File Syntax

`[param]` holds the initialization and solver settings. `[extra]` supplies
model-specific values. For example, a local field term $+B S_z$ on an
Anderson impurity breaks spin rotation symmetry but preserves total spin
projection and charge (`QSZ`). Save this as `param` and run `nrginit++`
followed by `nrg`:

```ini
[param]
model=SIAM
variant=MAGFIELD
symtype=QSZ
band=flat
U=0.5
delta=0
Gamma=0.1
Lambda=2.0
Nmax=4
keep=100
ops=n_d SZd

[extra]
B=0.03
```

Check `custom` for the occupation `n_d` and spin projection `SZd`. Positive
`B` favors negative `SZd`. For `U`, `Gamma` and `delta`, a value in `[extra]`
takes precedence over one in `[param]`. Specify each value in just one place.

- Put one `key=value` assignment on each line.
- Block names and keys are case-sensitive.
- Leading and trailing ASCII spaces around a key or value are ignored. Do not
  use tabs: the `nrginit` parser does not strip them.
- Blank lines and lines whose first character after stripping ASCII spaces is
  `#` are ignored. Tab-indented comments are not portable.
- Inline comments are not supported. For example, `T=0.1 # kelvin` is not a
  valid numeric assignment.
- Do not quote strings. Quotes become part of the value.
- Do not repeat a key. The C++ parser rejects duplicates, while the Mathematica
  parser can overwrite them.
- Write a block header as exactly `[name]`, with nothing else on the line. `nrg`
  also finds an indented header or one followed by spaces or a CR (Windows line
  ending), but the preparation tools do not and keep their defaults. The
  workflow's `read_parameter_sections` checks all of the above.
- Boolean values are case-insensitive and accept `yes`, `true`, or `1` and
  `no`, `false`, or `0`.
- List-valued parameters such as `ops` and `specd` use whitespace-separated
  tokens unless their entry below states otherwise.

Use literal values for solver settings. The `nrginit` launcher evaluates
initializer values beginning with `!` as Mathematica expressions.
`nrginit++` accepts `!` expressions for documented
fields such as `U`, `Gamma`, `delta`, `bcsgap`, and numeric `[extra]`
bindings, using its [supported Wolfram subset](native-models.md#models-and-local-operators).
The legacy `perturb` expression and initializer hook files are code inputs.

## Parameters To Set First

These settings define an Anderson impurity calculation with spectral functions.
Set them explicitly and keep the defaults of the others until there is a reason
to change them.

| Quantity | Parameters | Starting point |
| --- | --- | --- |
| Impurity | `model`, `U`, `delta` ($\epsilon_d+U/2$), and model-specific keys in `[extra]` | See the [model catalogue](model-catalogue.md). |
| Coupling to the bath | `Gamma`, `band` | $\Gamma=\pi\rho\lvert V\rvert^2$ for `band=flat`. For other bands see [the meaning of `Gamma`](initializer-parameters.md#meaning-of-gamma-for-each-band). |
| Conserved quantities | `symtype` | The largest symmetry of the Hamiltonian, see [Choosing a symmetry type](choosing-symmetry.md). |
| Discretization | `Lambda`, `z` | `Lambda=2` to `3` for spectra, with an average over several values of `z` in $(0,1]$. |
| Temperature and chain length | `T`, `Tmin_ratio` or `Nmax` | `Tmin_ratio=0.1` for spectra at temperature `T`: the chain extends to an energy scale of about $T/10$. |
| Truncation | `keep`, `keepenergy` | `keepenergy=10` with `keep` large enough that the energy cutoff, not `keep`, decides. The algorithms `finite` and `dmnrg` need [at least](#spectral-binning-patching-and-formatting) $2\Lambda^2$. |
| Observables | `ops` | Operators for expectation values and correlators, see [native observables](native-observables.md). |
| Spectral functions | `specd`, `specs` or `spect`, **and** an algorithm, e.g. `fdm=true` | `specd=A_d-A_d` with `ops=A_d`. |
| Broadening | `alpha`, or `savebins=true` and the tool [`broaden`](tools.md#broaden) | `alpha` between 0.2 and 0.6, see [the broadening kernel](#broadening-and-execution-control). |

Repeat the calculation with a larger `keepenergy` and `keep`, and with a
smaller `Lambda`, before using the results. The change shows the size of the
truncation and discretization errors.

## Ownership And Diagnostics

The preparation tools' shared parameter-block reader distinguishes a missing
`[param]` block (which retains tool defaults) from seek/read failures (which
throw). `adapt`, including native workflow discretization, requires a regular
parameter file; directories and other nonregular inputs are rejected. Symlinks
to regular files remain supported.

The initializers read settings such as `model`, `band`, `U`, and `Gamma`.
The solver lists unused `[param]` keys under `Unused settings`
and lists `[extra]` keys under `Extra params`. With `chain_file` set, the
solver also reads `Nmax`, `Tmin`, and `Tmin_ratio` to select the run length.

Several settings are read by both stages. Regenerate `data` after changing any
of these generation-locked values:

`symtype`, `Lambda`, `z`, `discretization`, `bandrescale`, `polarized`,
`pol2x2`, `rungs`, `tri`, `Ninit`, `floquet`, `ops`, `impurity_entanglement`, and
`data_has_rescaled_energies`.

For scalar chain input, the initializer stores the resulting chain length in
`data`, and `nrg` obtains it from that file. When `Tmin_ratio` is used, `T`
and `Tmin_ratio` also determine that generated chain length.

`tridiag_method` selects the C++ scalar backend and the initializer's seed
backend for `tri=cpp`/`none`. Regenerate `data` after changing it so the seed
and chain use the same method. With `tri=cpp`, the runtime reads the saved
star and applies `tridiag_method` and (for Lanczos only) `preccpp`; changing
only `preccpp` does not require regenerating that star. When `nrgchain` or
`instantiate` generates coefficient files or `data`, changing
`tridiag_method` requires regenerating those outputs. It does not require
regenerating `adapt` tables.

### Inconsistent Settings That Run Without An Error

`nrg` compares some of the shared settings with `data`: it stops if `symtype`
or the use of `tri=cpp` differs, or if `data` lacks what
`impurity_entanglement=true` needs, and it checks `z`, `Lambda` and
`bandrescale` against the header of a `chain_file`. It also stops if

- a spectrum is requested with `specd`, `specs`, `spect`, `specq` or `specot` but no algorithm is
  enabled (`finite`, `dmnrg`, `cfs`, `fdm`, or one of their variants; `fdmexpv` calculates only expectation
  values), or
- `absolute=true` is set with `data_has_rescaled_energies=true`, the default. Set
  `data_has_rescaled_energies=false` and generate `data` again. The symplectic seeds of
  `instantiate` contain energies in physical units and are exempt.

The run ends normally in the following cases:

| Case | What happens | What to do |
| --- | --- | --- |
| `Lambda`, `z`, `discretization`, `bandrescale` or `Ninit` changed in `param` without a new `data` | The solver iterates the old chain with a wrong energy scale. Energies, temperatures and spectra are wrong. | Run the initializer again after every change of a generation-locked setting. |
| `U`, `Gamma`, `delta` or `[extra]` changed without a new `data` | The results are those of the old Hamiltonian. | As above. |
| An operator pair that does not match any block in `data` | No file is written for this pair. The solver prints `WARNING: specd: no operators in data match ...`. | Add the operators to `ops` and generate `data` again. |
| A misspelled key, e.g. `delat=0.3` | The default is used. | Read the list `Unused settings` at the start of the output. It also contains valid initializer keys, so look for unknown names. |
| `fdmexpv=true` with `fdmexpvn` outside $\mathtt{Ninit}\le\mathtt{fdmexpvn}<\mathtt{Nmax}$, e.g. the default `0` with `Ninit=1` | `customfdm` contains only the header. The solver prints a warning. | Set `fdmexpvn=Ninit` or larger. |
| `bcsgap` with a symmetry that conserves charge, `globalB` with `polarized=false`, or `globalh` in `QSZ` | The term is ignored. | See the [band parameters](initializer-parameters.md#fields-and-gaps-in-the-band). |

A field in the list of unused settings is not necessarily an error: `nrg` does
not read `model`, `band`, `U` and other settings of the initializer.

## Energy Units

There is one unit of energy for the parameters and the results. It is
the unit in which `bandrescale` gives the half-bandwidth $D$ of the
conduction band; $k_B=\hbar=1$. With the default `bandrescale=1` all
energies and temperatures are in units of $D$. With, e.g., `bandrescale=2.5`
the band extends from $-2.5$ to $2.5$, and `U=1` means $U=0.4D$. Multiplying
`bandrescale` and all energies by the same factor changes only the unit.

| Quantity | Unit |
| --- | --- |
| `U`, `delta`, `Gamma`, `t`, `T`, `Tmin`, and the energies in `[extra]` (levels, fields, exchange constants, phonon frequencies) | Unit of energy. They are not multiplied by `bandrescale`. |
| `broaden_min`, `broaden_max`, `emin`, `emax`, `omega0`, `accumulation`, `linstep` | Unit of energy |
| Frequencies in the spectra, `T` in `td`, `custom` and `tdfdm`, `E_fdm`, `F_fdm`, the ground-state energy | Unit of energy |
| Spectral functions | Inverse unit of energy times the unit of the operators |
| The tables `Delta.dat`, `xi`, `zeta`, `theta`, `scdelta`, `sckappa` and `chain_file` | Unit of energy; they already contain `bandrescale`. |
| `bcsgap`, `globalB`, `globalh`, `bulkh`, `boundary`, and the argument `eps` in `[dmft] gamma` | Half-bandwidth: these numbers **are** multiplied by `bandrescale`. |
| `keepenergy`, `goodE`, eigenvalues in `annotated.dat` and `flow.jsonl` | Scale $\omega_N$ of the shell |
| `safeguard`, `fixeps`, `grouptol` | Scale $\omega_N$ of the shell; unit of energy if `absolute=true` |
| `<E>`, `<E^2>`, `F` in `td` | Dimensionless, $\beta\langle H\rangle$, $\beta^2\langle H^2\rangle$ and $\beta F$ |

The scale of shell $N=0,1,\ldots$ is

$$
\omega_N=D\thinspace s_\Lambda\thinspace\Lambda^{1-z-N/2},\qquad
s_\Lambda=\begin{cases}(1+\Lambda^{-1})/2, & \text{Y},\cr (1-\Lambda^{-1})/\ln\Lambda, & \text{C, Z}.\end{cases}
$$

The letters denote the values of `discretization`. With `substeps=true` and
$K$ channels the exponent for substep $N$ is $3/2-z-(N+1)/(2K)$. The scale does
not depend on `absolute`.

## Initializer Parameters

The settings that define the model, the discretization and the contents of
`data` are described on a separate page:

- [model and initialization](initializer-parameters.md#model-and-initialization)
- [discretization and Wilson chain](initializer-parameters.md#discretization-and-wilson-chain)
- [symplectic Kondo and impurity models](initializer-parameters.md#symplectic-kondo-and-impurity-models)
- [initializer options](initializer-parameters.md#initializer-options)
  and [hooks](initializer-parameters.md#advanced-initializer-hooks)
- [the `[extra]` block](initializer-parameters.md#the-extra-block)

Shared settings also appear in the following tables because `nrg` validates or
uses them again.

## Runtime Parameters

The following tables contain all settings read by `nrg`.
An empty string default means that the feature or list is disabled.

### Chain, Iteration, Truncation, And Temperature

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `symtype` | string | empty, but required | Symmetry name; it must match the header in `data`. |
| `Lambda` | number | `2.0` | Logarithmic discretization; must be finite and greater than `1`. |
| `discretization` | string | `Z` | `Y`, `C`, or `Z`; legacy names beginning with that uppercase character are accepted. |
| `z` | number | `1.0` | Logarithmic-mesh twist. |
| `bandrescale` | number | `1.0` | Band and energy rescaling factor. |
| `polarized` | boolean | `false` | Use spin-dependent Wilson coefficients. |
| `pol2x2` | boolean | `false` | Use the full `2x2` spin structure for `U1` with `substeps=false`. |
| `rungs` | boolean | `false` | Enable channel mixing for two-channel `QS` or `QSZ` with `substeps=false`. Also accepted for legacy `SPU1` input with `tri=manual_nambu`. |
| `chain_file` | path | empty | Load the iterative Hamiltonian from a [matrix Wilson chain](matrix-wilson-chains.md). |
| `tri` | string | `old` | Coefficient source; exact `cpp` selects C++ tridiagonalization. |
| `tridiag_method` | string | `lanczos` | C++ scalar backend for `tri=cpp`: `lanczos` or `rkpw`, case-sensitive; unknown names are always rejected. |
| `preccpp` | non-negative integer | automatic, at least `4096` | GMP precision in bits for `tri=cpp` with `tridiag_method=lanczos`, where it must exceed `10`; parsed but unused by `rkpw`. |
| `diag` | string | `default` | Eigensolver. See [Eigensolvers and backends](#eigensolvers-and-backends). |
| `saveram` | boolean | `false` | Request minimal documented LAPACK workspace sizes. |
| `diag_fallback` | boolean | `true` | If `dsyevd` or `zheevd` fail to converge, diagonalize the block again with `dsyev` or `zheev`. See [Eigensolvers and backends](#eigensolvers-and-backends). |
| `cuda_min_dim` | non-negative integer | `512` | With `diag=cuda`, `cuda_dsyevd`, or `cuda_zheevd`, blocks of smaller dimension are diagonalized on the CPU with `dsyevd` or `zheevd`. |
| `mult` | string | `blas` | Matrix multiplication backend, `blas` or `cuda`; case-insensitive. |
| `diagratio` | number | `1.0` | Fraction of eigenpairs computed by `dsyevr` and `zheevr` in each subspace, or more if truncation or ground-state diagnostics require them; must be finite and in `(0,1]`. |
| `keep` | non-negative integer | `100` | Maximum number of retained **multiplets**; must be greater than `1`. |
| `keepenergy` | number | `-1.0` | Positive values enable an energy cutoff in units of the shell scale $\omega_N$; retention extends through the first multiplet above the cutoff, subject to `keep`. |
| `keepmin` | non-negative integer | `0` | Minimum number of retained multiplets with energy-cutoff truncation; cannot exceed `keep`. |
| `keepall` | string | empty | `even`, `odd`, or comma-separated zero-based iteration numbers. Whitespace around numbers is ignored. Retains all computed states on matching iterations. |
| `safeguard` | number | `1e-5` | Near-degeneracy tolerance in current eigenspectrum units; non-positive disables it. |
| `safeguardmax` | non-negative integer | `200` | Maximum extra states retained by `safeguard`. |
| `fixeps` | number | `1e-15` | Threshold in current eigenspectrum units for correcting floating-point eigenvalue splitting. |
| `floquet` | boolean | `false` | Interpret energies as Floquet quasi-energies; requires `[extra] Omega` and an operator named `m` in `data`. Also writes [`customfloquet`](output-formats.md#customfloquet), the averages over one period. See [Floquet truncation](floquet-truncation.md). |
| `T` | number | `0.001` | Temperature $k_BT$ in the [unit of energy](#energy-units), finite and strictly positive. |
| `betabar` | number | `1.0` | Inverse-temperature factor for shell thermodynamics, finite and strictly positive. |

`Lambda`, `discretization`, `z`, `bandrescale` and `Ninit` must have the values
used to [generate `data`](initializer-parameters.md#discretization-and-wilson-chain).
A difference is [not detected](#inconsistent-settings-that-run-without-an-error).

**Truncation.** After each Wilson-chain site is diagonalized, the spectrum is
truncated to the `keep` (or `keepenergy`-selected) lowest-energy states.
`keep` counts the levels of the reduced Hamiltonian, i.e. multiplets of the
selected symmetry. The number of physical states is the sum of their
degeneracies, so the same `keep` retains more states with `QS` than with
`QSZ`. An energy cutoff `keepenergy` gives the same truncation for all
symmetry types, provided that `keep` does not limit it. This
is the approximation that makes the exponentially growing many-body Hilbert
space tractable, and its validity rests on the energy-scale separation
between successive NRG shells (Wilson 1975). `safeguard`/`safeguardmax` avoid
truncating in the middle of a near-degenerate multiplet — cutting through one
would break the symmetry of the discarded spectrum and can produce
unphysically asymmetric spectral functions or level flows. Žitko (2011)
quantifies how `keep`, `Lambda`, and the broadening width jointly set the
discretization and truncation error bars of a computed spectral function, and
describes a practical procedure for estimating them by varying `keep`; see
also `discard_trim`/`discard_immediately` under
[Spectral binning, patching, and formatting](#spectral-binning-patching-and-formatting)
below.

**Effective temperature for thermodynamics.** Thermodynamic averages at shell
`N` are evaluated at `Teff = energyscale(N)/betabar` in both energy
conventions. Here `energyscale(N)` is the physical Wilson scale of the
current shell. `Teff` is the value printed in the `T`
column of `td` (see [Output formats](output-formats.md)). `betabar` is
discussed by Krishna-murthy, Wilkins & Wilson (1980a), p. 1009: the value
`0.46` used there is closer to a single shell's own temperature, but it
requires a correspondingly larger `keep`/`keepenergy` to converge, which is
why this project defaults to the more conservative `betabar=1.0`.

### Operators And Algorithms

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `ops` | string list | empty | Operators requested during input generation. With an impurity entropy seed, distinguishes user observables from automatically added operators. |
| `impurity_entanglement` | boolean | `false` | Write the [bare impurity entropy](output-formats.md#bare-impurity-entropy) and spectrum for the final ground space. Requires a native seed with one orbital or spin, `QS`, `QSZ`, `SPSU2` or `SPU1`, `floquet=false`, and empty `project`. |
| `specs` | string list | empty | Singlet correlator pairs. |
| `specd` | string list | empty | Doublet spectral-function pairs. |
| `spect` | string list | empty | Spin-triplet response pairs; also the spin-quadrupole autocorrelator in `SP2KSU2` and `SP2KGSU2`. |
| `specq` | string list | empty | Fermionic quadruplet spectral-function pairs in `QJ`, from custom `q` operator blocks. |
| `specot` | string list | empty | Bosonic orbital-triplet response pairs in `QST`, from `mtOrbTripletOp` operator blocks. |
| `doublet_transfer_mask` | boolean | `false` | Recalculate each doublet operator only for the quantum-number transfers present in its seed; supported by `QSTZ` and `QSZTZ`, ignored by other symmetry types. |
| `specgt` | string list | empty | Operator pairs for the zeroth temperature-dependent transport moment used for conductance. |
| `speci1t` | string list | empty | Operator pairs for first transport moments. |
| `speci2t` | string list | empty | Operator pairs for second transport moments. |
| `gtp` | number | `0.7` | Temperature factor for transport moments, finite and strictly positive when any of them is requested. |
| `specchit` | string list | empty | Scalar or spin-triplet operator pairs for `k_B*T*chi(T)`, emitted with the `chit` prefix. |
| `chitp` | number | `1.0` | Temperature factor for susceptibility, finite and strictly positive after any ratio override when `specchit` is set. |
| `chitp_ratio` | number | `-999` | If positive, overrides `chitp` with `chitp_ratio/betabar`. |
| `finite` | boolean | `false` | Enable the finite-temperature Costi-Hewson-Zlatic algorithm. |
| `dmnrg` | boolean | `false` | Enable DM-NRG real-frequency spectra. |
| `cfs` | boolean | `false` | Enable complete-Fock-space spectra. |
| `cfsgt` | boolean | `false` | Enable CFS greater correlators. |
| `cfsls` | boolean | `false` | Enable CFS lesser correlators. |
| `fdm` | boolean | `false` | Enable full-density-matrix NRG spectra and thermodynamics. |
| `fdm_sqrt` | boolean | `false` | **Experimental.** [Square-root FDM](#square-root-fdm) can create spurious peaks. Requires `fdm`, `fdmgt`, `fdmls` or `fdmmats`. Sets unspecified trimming thresholds to zero. |
| `fdm_cutoff` | number | `1e-16` | Non-negative shell-weight cutoff for FDM thermodynamics. The retained shells (`w_n > fdm_cutoff`) are renormalized. At least one must remain. |
| `fdmgt` | boolean | `false` | Enable FDM greater correlators. |
| `fdmls` | boolean | `false` | Enable FDM lesser correlators. |
| `fdmexpv` | boolean | `false` | Calculate FDM expectation values. |
| `fdmexpvn` | non-negative integer | `0` | Iteration at which to write [`customfdm`](output-formats.md#customfdm). Global operators extend through this shell. Local observables include all shells. |
| `finitemats` | boolean | `false` | Enable finite-temperature Matsubara output. |
| `dmnrgmats` | boolean | `false` | Enable DM-NRG Matsubara output. |
| `fdmmats` | boolean | `false` | Enable FDM Matsubara output. |
| `mats` | non-negative integer | `100` | Number of Matsubara frequencies. |
| `dm` | boolean | `false` | Internal second-phase/storage switch automatically enabled by algorithms that need density matrices; setting it alone does not prepare one. |
| `checkrho` | boolean | build-dependent | Check density-matrix trace normalization; default is `true` in debug and `false` in release builds. |

Spectrum lists contain whitespace-separated operator pairs. The usual token is
`operator1-operator2`; polarized variants can add `-u` or `-d`. Every named
operator must have been included in the generated `data` file. For symmetry
types that conserve $S_z$ but not total spin (for example `QSZ`, `SPU1`, and
`QSZTZ`), doublet spectra exist only per spin: request
`specd=A_d-A_d-u A_d-A_d-d`; `nrg` stops with an error for a name without
the suffix. This applies to `specd`, `specgt`, `speci1t`, and `speci2t`.
Check that the requested file was written in the current run. The solver
matches pair names against the operator blocks in `data`, so a misspelled
name or an operator of the wrong type can leave the requested output absent
even after a successful run. [Output locations and lifecycle](output-formats.md#locations-and-lifecycle)

**Optional QSTZ doublet optimization.** With `doublet_transfer_mask=true`,
`QSTZ` skips the orbital transfers absent from a named doublet. The default
`false` uses the usual dense recalculation. Other symmetry types ignore the
parameter.

For each name, the solver reads the set of `TZ_bra - TZ_ket` values from
exactly nonzero seed matrix elements. For example, an operator with transfers
`0` and `+1` skips only `-1`. Both reduced-spin branches are kept for each
allowed transfer, even if an individual seed block is zero. There is no
amplitude cutoff. This does not change `data`, the initial `calc0` matrices,
or the Wilson-chain operators; no `nrginit` rerun is needed.

**Optional QSZTZ doublet optimization.** With `doublet_transfer_mask=true`,
`QSZTZ` skips absent *joint* spin and orbital transfers of each named doublet. In
`QSZTZ`, spin projection is additive: the transfer labels are the pair of
bra-minus-ket differences in `2*Sz` and `Tz`, not reduced-spin branches.
For example, a sum of spin-up creation at `Tz=0` and spin-down creation at
`Tz=+1` retains `(+1,0)` and `(-1,+1)`, not all four combinations of those
spin and orbital labels. A name with all six pairs stays dense. As in `QSTZ`,
support comes from exactly nonzero seed elements, not the operator name or
individual zero blocks. The default `false` keeps the usual dense behavior. This
switch does not affect triplets, Wilson-chain operators, or other symmetries.

For both optimizations the solver keeps dense recalculation for `h5ops`, `checksumrules`, logging
letters `f`, `r`, or `R`, and nonempty `specgt`, `speci1t`, or `speci2t`
requests, where explicitly stored zero blocks can affect diagnostic output
or which temperature rows are written.

For `QSTZ`, local spin dynamics uses a spin-triplet operator and `spect`,
including `fdm=true` and/or `fdmmats=true`. With the usual `mtTripletOp`
normalization, the response is one Cartesian component, not the sum over
three components. The bosonic zero-frequency Matsubara Green function is
minus the static susceptibility when the mean spin vanishes. `specchit`
also accepts spin-triplet pairs, using the same Cartesian-component spin
factor, to obtain a shell-by-shell local-spin `T*chi(T)` curve. This uses
the CHIT algorithm, not an FDM temperature sweep; `fdm` is not required.
The existing scalar/global-scalar pairings are unchanged. In `QSZTZ`, a longitudinal
local `Sz` operator can instead be declared explicitly with `mtSingletOp`
and requested through `specs`; do not assume the stock `SZd` initializer
operator is enabled for that symmetry.
For explicit QSZTZ ladders, request the desired names in `ops` and use their
same-name pairs in `spect` or in `specchit` for shell susceptibilities.
Both initializers accept these declarations.
[Transverse spin operators](nrginit-legacy.md#transverse-spin-operators)

**`gtp` and `chitp`.** In the default rescaled mode, the transport and CHIT
response temperatures are `gtp * energyscale(N)` and
`chitp * energyscale(N)`. Setting `chitp_ratio=1` then matches the
temperature printed in `td`. With `absolute=true`, the response
temperatures are fixed at `gtp` and the effective `chitp` for every
shell, even while `td` follows the Wilson scale.
[Temperature-dependent output](output-formats.md#temperature-dependent-dat)

**`finite`/`dmnrg`/`cfs`/`fdm`.** These select among the available methods for
computing finite-temperature dynamical (spectral, correlation) quantities,
which differ in how the density matrix used to weight matrix elements is
constructed:

- `finite` — the finite-temperature Lehmann-sum approach of Costi,
  Hewson & Zlatic (1994). Each shell uses its own kept-state partition
  function evaluated at the fixed physical input temperature `T`. The
  solver patches frequency ranges from the different shells.
- `dmnrg` — density-matrix NRG (Hofstetter 2000), which propagates a reduced
  density matrix down the chain from the final shell so that spectra are
  evaluated at the physical temperature `T` rather than a shell-dependent one.
- `cfs`/`cfsgt`/`cfsls` — the complete-Fock-space construction (Anders &
  Schiller 2005, 2006; Peters, Pruschke & Anders 2006), which sums
  transitions in the complete basis of discarded states using the reduced
  density matrices propagated from the last shell.
- `fdm`/`fdmgt`/`fdmls`/`fdmexpv` — full-density-matrix NRG (Weichselbaum & von
  Delft 2007; Costi & Zlatic 2010; Zhang, Xie & Sun 2010), which builds the
  density matrix from the complete Fock space at a single, fixed physical
  temperature `T`. The complete-basis formulation conserves the zeroth
  spectral moments before binning, trimming, and broadening. `fdm_cutoff` affects
  thermodynamic functions only. The density matrix, expectation values and
  spectra use the full distribution of shell weights.

**Warning: CFS sum rules.** Keep `lastalloverride=false` for ordinary CFS
calculations. With `lastalloverride=true` and `lastall=false`, truncation
can remove final-shell transitions from `cfs`, `cfsgt` and `cfsls`. Even
states with negligible Boltzmann weight can carry appreciable spectral
weight as transition endpoints. Reserve the override for calculations
that deliberately restrict the last shell.

FT and CFS thermal factors, the final DM-NRG density matrix, transport
moments and CHIT use the same `fixeps`-corrected energies as their partition
functions. FDM uses the shell eigenvalues before clustering for both its
discarded-state populations and its transition energies. All `td` traces
also use the shell eigenvalues before clustering, including symmetry moments.

**Parity projection.** `project=evenQ` or `oddQ` in `QS` selects the parity
of the total charge relative to half filling. In `SPSU2`, `even` selects
integer total spin and `odd` half-integer total spin, corresponding to
even and odd electron number for an electronic impurity. `trivial` leaves
the ensemble unrestricted.

The projector acts on the statistical ensemble of the entire chain used
by each method. For `td`, `custom`, FT and temperature-dependent responses,
this is the finite chain at the current iteration. DM-NRG and CFS project
the final thermal density matrix before tracing out sites. FDM counts
the compatible environment configurations for every discard. With $r>0$
sites remaining, each shell state has $d^r/2$ compatible copies, where $d$
is the dimension of one added site. At $r=0$ only the selected sector is
populated. Projected runs recompute reduced density matrices on resume.
FT and temperature-dependent responses require kept states of the selected
parity. Increase `keep` if truncation removes the entire sector.

Intermediate states of both parities enter the spectral sums. For an
electron operator the two orders of the correlator can no longer be related
by the usual grand-canonical detailed balance relation. The fermionic
Matsubara tables evaluate the projected retarded spectral representation
at imaginary frequencies. Transport moments integrate this spectrum
against the usual Fermi derivative.

See [Output formats](output-formats.md) for how these methods differ in
what they write to `td`/`tdfdm` and the `spec_*`/`corr_*` families.

**Time-dependent NRG (quench).** Compute $O(t)$ for each singlet in `ops`
after a change of Hamiltonian (two runs) or a
[local operator quench](tdnrg.md#local-operator-quenches) (one run).

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `tdnrg` | string | empty | `initial` for the run with $H_i$, `final` for the run with $H_f$. Both need `seed.vec` from `nrginit++` or `instantiate --seed-vectors`. `local` applies an operator at $t=0$ and evolves with the same Hamiltonian. All three modes enable the DM sweep and keep all states at the last shell. |
| `tdnrg_initial` | string | empty | `tdnrg=final`: the checkpoint directory of the initial run. |
| `tdnrg_state` | string | `ground` | `tdnrg=local` only. `ground` mixes the final shell's ground states equally within `grouptol`; `thermal` uses the full density matrix at `T`. |
| `tdnrg_apply` | string | empty | Required for `tdnrg=local` only. Local operator $A$ in $A\rho A^\dagger/\langle A^\dagger A\rangle$, e.g. `P1`, `A_d-u` or `adjoint:A_d-d` (`QSZ`). Include the seed name (`P1` or `A_d`) in `ops`. `1` selects the identity. |
| `tdnrg_tmin`, `tdnrg_tmax` | double | `0.1`, `0` | Time range of `tdnrg_*.dat`, in units of $\hbar/\text{energy unit}$. `tdnrg_tmax=0` means $100/\omega_{N}$ of the last shell. |
| `tdnrg_ppd` | integer | `20` | Output times per decade. |
| `tdnrg_bins` | integer | `1000` | Bins per decade (at least 10) for singlet frequencies and for the distance of signed work from the nearer of zero and $\Delta E_0$. The phase error of a frequency displaced by $\delta\omega$ is $t\thinspace\delta\omega$. |
| `tdnrg_work` | boolean | `false` | In `tdnrg=final`, compute the [work distribution and Loschmidt echo](tdnrg.md#work-distribution-and-loschmidt-echo) from the thermal initial state. Writes `tdnrg_work.bin` and `tdnrg_echo.dat`; no `ops` required. Uses `tdnrg_bins` and the TDNRG time mesh. Resolves transitions between all pairs of discard shells. |
| `tdnrg_alpha` | double | `0` | Damping $e^{-\alpha\thinspace\omega_m t}$ of the oscillating terms of shell $m$ in `tdnrg_<op>.dat`, with $\omega_m$ the energy scale of the shell (Anders and Schiller 2006, Eq. 42). It imitates the continuum of the bath, but it also damps physical oscillations. The static part and $O(0)$ are not changed, and the weights in `tdnrg_*.bin` and the Loschmidt echo are undamped. |
| `tdnrg_spec` | string | empty | Spectral functions $A(\omega,t)$ after the quench, for $t>0$: correlators of doublet operators, named as in `specd` (e.g. `A_d-A_d`; per spin, e.g. `A_d-A_d-u`, for symmetry types with a field). Written to `tdnrg_spec_<name>.bin` ([formalism](tdnrg.md#spectral-function-after-the-quench)). |
| `tdnrg_spec_bins` | integer | `100` | Bins per decade of `tdnrg_spec_<name>.bin`, both in the excitation energy and in the frequency of the time dependence (10 to $10^6$). The phase error of a cell grows as $t\thinspace\lvert\Omega\rvert$ times the relative bin width. |

The `tdnrg=initial` run needs `nrg --checkpoint-dir DIR` with `resume=true`; it
computes the full density matrix at `T` and leaves its unitaries and density
matrices in `DIR`. A local preparation needs no `seed.vec` or second run
and excludes `tdnrg_initial` and `tdnrg_work`. Real and complex calculations are supported, but not
`project`, `floquet`, `substeps` or partial diagonalization.

### Square-Root FDM

For transitions from a discarded state to the kept space, conventional
FDM uses $P_k\rho$, where $P_k$ projects onto a kept energy and $\rho$
is the reduced density matrix. The experimental fermionic contraction
(`fdm_sqrt=true`) replaces this product with
$\sqrt{\rho}\thinspace P_k\sqrt{\rho}$.

> **Warning: `fdm_sqrt=true` can create spurious electron peaks and
> self-energy poles.** Positive residues and correct normalization
> can coexist with [large low-energy errors](fdm-sqrt.md#a-positive-peak-inside-an-empty-interval).

The solver forms the positive Hermitian square root once per block
and shell. Summing over $k$ preserves the integrated weights.
When $\rho$ mixes states with different energies, the redistribution
can change higher moments and Matsubara correlators.

This setting affects fermionic `FDM`, `FDMgt`, `FDMls` and `FDMmats`.
Bosonic contractions, thermodynamics and expectation values use the
usual density matrices. Changing the contraction requires a new solver run.

For [discrete full IFG](solver-workflow.md#discrete-pole-expansion),
the square root gives positive semidefinite joint residues in exact
arithmetic before trimming. Keep `discard_immediately=0` and `discard_trim=0`.
These are the defaults for the entire run with `fdm_sqrt=true`; explicit
values take precedence. Trimming entries independently can destroy
positivity. Even with zero trimming, [underflow](fdm-sqrt.md#underflow-in-saved-residues)
can cause extraction to fail. Check the saved residues and compare weak
lines with independent results at several cutoffs and twists.

### Broadening And Execution Control

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `broaden_max` | number | `10` | Largest positive frequency on the broadening mesh. |
| `broaden_min` | number | `-99` | Lower cutoff in frequency magnitude; non-positive selects `broaden_min_ratio` times the final shell scale. |
| `broaden_min_ratio` | number | `3.0` | Multiplier for the automatic `broaden_min`. |
| `broaden_ratio` | number | `1.05` | Ratio of consecutive geometric mesh points; must be finite and greater than `1`. |
| `alpha` | number | `0.3` | Width of logarithmic-Gaussian broadening; must be positive when used. |
| `omega0` | number | `-1.0` | Frequency $\omega_0$ below which the broadening changes from logarithmic to Gaussian, see [the choice of `omega0`](#choosing-omega0). Negative selects `omega0_ratio*T`, while zero is invalid when broadening is used. |
| `omega0_ratio` | number | `1.0` | Ratio $\omega_0/T$ used by the automatic `omega0`. |
| `diagth` | integer | `1` | Threads for the application OpenMP loop over independent diagonalization tasks; ignored without application OpenMP and separate from BLAS threading. |
| `taskth` | non-negative integer | `1` | Threads for the application OpenMP loops over operators (recalculation), subspaces (DMNRG and FDM density matrices), and spectra; BLAS/LAPACK runs single-threaded inside these loops. Ignored without application OpenMP and with `mult=cuda`. Results do not depend on `taskth`. |
| `substeps` | boolean | `false` | Enable interleaved diagonalization for supported `QS`, `QSZ`, `SPSU2`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `NONE`, or `U1` calculations. |
| `strategy` | string | `kept` | Calculate the operator matrices for the `kept` states or for `all` states. Any value other than `kept` acts as `all`. CFS and FDM use all states in the backward sweep. |
| `Ninit` | non-negative integer | `0` | Highest Wilson site included in the seed problem; must be below `Nmax` from `data`. |
| `reim` | boolean | `false` | Add an imaginary column for real-frequency and temperature-dependent spectra. Matsubara text always includes both components. |
| `clip_tol_imag` | number | `1e-10` | Non-negative relative tolerance for clipping imaginary values in text output. |

`substeps` is implemented for `QS`, `QSZ`, `SPSU2`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `NONE`, and `U1`,
including spin-polarized chains (`polarized=true`) for all but `QS` and `SPSU2`; other symmetry
types are rejected when the symmetry is initialized from `data`. With many channels,
interleaved diagonalization adds the four states of one site at a time instead of
4^K states per step. Channel mixing (`rungs` in `QS` or `QSZ`) and spin mixing
(`pol2x2` in `U1`) require `substeps=false`. The solver checks this combination
when it reads the symmetry and channel count from `data`.

For global operators the active channel is $N\bmod K$ at substep $N$ of
a $K$-channel run (zero-based). The added Wilson site has index
$1+\lfloor N/K\rfloor$. Channel charges change only on their own substeps;
the staggered transverse isospin sign changes once per physical site.

Direct `nrginit++` generation accepts `substeps=true` at `Ninit=0`.
Specify the physical chain length in `Nmax`.

**Broadening kernel.** For a delta peak at $\epsilon$, the log-Gaussian
on the same-sign half-axis has prefactor $1/(\alpha|\omega|\sqrt{\pi})$
and exponent $-[\ln(|\omega/\epsilon|)/\alpha-\alpha/4]^2$.
The ordinary Gaussian is
$\exp[-((\omega-\epsilon)/\omega_0)^2]/(\omega_0\sqrt{\pi})$,
with standard deviation $\omega_0/\sqrt{2}$. The solver weights the
log-Gaussian by $h(\omega)=\exp[-(\ln(|\omega|/\omega_0)/\alpha)^2]$
for $0<|\omega|<\omega_0$, with $h(0)=0$ and $h(\omega)=1$ for
$|\omega|\ge\omega_0$. The ordinary Gaussian gets weight $1-h(\omega)$.
Using the **output frequency** in this blend can change a peak's area.
The peak-frequency crossover in the paper, available in
`broaden -n`, preserves area on the full axis for the unshifted kernel.
[Weichselbaum & von Delft, Eq. (14)](https://arxiv.org/pdf/cond-mat/0607497)

### Choosing `omega0`

The levels of a Wilson chain are spaced logarithmically, so a kernel with a
width proportional to the frequency joins them into a smooth curve. This fails
near $\omega=0$: the width of the log-Gaussian vanishes there, and at a
temperature $T$ the chain has no structure below $\lvert\omega\rvert\sim T$
apart from a few discrete transitions. The crossover frequency $\omega_0$
separates the two regions. Above it a peak at $\epsilon$ has the width
$\alpha\lvert\epsilon\rvert$. Below it all peaks have the same width
$\omega_0$ and merge into a curve that is continuous through $\omega=0$.

- **Use $\omega_0\approx T$**, the default of `nrg` (`omega0_ratio=1`). The
  exact spectral function varies on the scale $T$ in this region, and a kernel
  of width $T$ does not remove much structure.
- **Too small a value** ($\omega_0\ll T$) leaves the discrete transitions
  below $T$ visible as narrow, high peaks. They are artifacts of the finite
  chain and depend on `z`.
- **Too large a value** smears all features narrower than $\omega_0$, e.g. it
  lowers a Kondo resonance if $\omega_0\gtrsim T_K$, and it reduces the
  resolution of a gap edge.
- **Check** by changing $\omega_0$ by a factor of two in both directions. The
  spectrum at $\lvert\omega\rvert\gtrsim 2T$ should not change. If the value at
  $\omega=0$ changes, average over more values of `z` before reducing $\omega_0$.
- For $T$ far below all physical scales (a zero-temperature spectrum) the choice
  affects only the lowest frequencies, where the spectral function of a Fermi
  liquid is constant.

The program [`broaden`](tools.md#broaden) for saved bins has a **different
default**, $\omega_0=10^{-9}T$. It is meant for a two-stage broadening in which a second
convolution with a kernel of width $\sim T$ (`-x` or `-f`) follows. Without this
second stage pass the ratio as the last argument, e.g.
`broaden name.bin 4 0.25 0.001 1` for $\omega_0=T=0.001$.

### Choosing `alpha`

The discretization parameter `Lambda` limits how small `alpha` can
usefully be. Too small an `alpha` leaves
discretization oscillations and individual delta peaks visible; too large an
`alpha` over-broadens genuine spectral features (such as the Kondo
resonance). Žitko (2011) gives a quantitative procedure, based on varying
`keep`, for estimating the discretization and truncation error bars of a
broadened spectral function and choosing `alpha` accordingly; see also
`keep`/`safeguard` under
[Chain, iteration, truncation, and temperature](#chain-iteration-truncation-and-temperature)
above.

### Spectral Binning, Patching, And Formatting

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `dumpannotated` | non-negative integer | `0` | Emit at least this many low-energy states per iteration to `annotated.dat`. |
| `dumpabs` | boolean | `false` | Add the accumulated ground-state energy to diagnostic energies. |
| `dumpscaled` | boolean | `true` | Report diagnostics in units of the shell scale $\omega_N$ rather than in the [unit of energy](#energy-units). |
| `dumpEscale` | number | `1.0` | Final divisor applied to diagnostic energies. |
| `dumpprecision` | non-negative integer | `8` | Significant digits in `annotated.dat`. |
| `dumpgroups` | boolean | `true` | Group degenerate entries in `annotated.dat`. |
| `dumpflow` | non-negative integer | `0` | Write at least this many low-energy levels per iteration to `flow.jsonl` (and the metadata to `flow.json`) for the RG flow viewer; `0` disables the output. |
| `grouptol` | number | `1e-6` | Degeneracy tolerance in current eigenspectrum units for diagnostic grouping and ground-state selection with `discarded_weight`, `entanglement_flow`, `tdnrg=local` or `impurity_entanglement`. Ground-state selection requires a finite, non-negative value. |
| `dumpdiagonal` | non-negative integer | `0` | Print diagonal singlet matrix elements to standard output. |
| `reportdiagonal` | non-negative integer | `0` | Emit this many states per sector to `report.nrg`. |
| `reportdiagonallast` | boolean | `true` | Limit `report.nrg` to the final iteration. |
| `savebins` | boolean | `false`, or `true` with adaptive broadening | Save unbroadened real-frequency spectra as native `.bin` files, or as `.h5` files for spectra with z sensitivities. An explicit `false` conflicts with `adaptive_broadening=true`. |
| `adaptive_broadening` | boolean | `false` | Track physical z derivatives and save the sensitivity bins for real-frequency FDM, CFS, and DMNRG. Requires `dhdz.in` from the initializer or a matching prepared run. Use [version 2](nrginit-workflow.md#matrix-chain-derivatives) with `chain_file`. Requires a static Hamiltonian and `accumulation=0`. |
| `adaptive_dz` | number | `0.0001` | Finite-difference step in z for derivative preparation. The scalar initializer and spinless matrix runner require `(0, 0.25]`. |
| `broaden` | boolean | `true` | Save broadened real-frequency text spectra. |
| `emin` | number | `-1.0` | Explicit lower binning limit; non-positive selects a chain-derived limit. |
| `emax` | number | `-1.0` | Explicit upper binning limit; non-positive selects a chain-derived limit. |
| `bins` | positive integer | `1000` | Spectral bins per energy decade; zero is rejected when binning is used. |
| `accumulation` | number | `0.0` | Shift logarithmic-mesh accumulation points away from zero. |
| `linstep` | number | `0` | Linear bin width near a nonzero accumulation point. |
| `discard_trim` | number | `1e-16` | Relative final peak-trimming threshold. Defaults to zero with `fdm_sqrt=true`. |
| `discard_immediately` | number | `1e-16` | Relative on-the-fly peak-trimming threshold. Defaults to zero with `fdm_sqrt=true`. |
| `goodE` | number | `2.0` | Lower edge of an interior FT/DM-NRG patching window in units of the physical Wilson scale. |
| `NN1` | boolean | `false` | Use N/N+1 rather than N/N+2 patching. |
| `NN2even` | boolean | `true` | Use even iterations for N/N+2 patching. |
| `NN2avg` | boolean | `false` | Average even and odd N/N+2 results. |
| `NNtanh` | number | `0.0` | Positive values select a smooth tanh patching window. Values near zero use the linear limit. |
| `width_td` | integer | `16` | Minimum column width in `td` and `tdfdm`. |
| `width_custom` | integer | `16` | Minimum column width in `custom` and `customfdm`. |
| `prec_td` | integer | `10` | Significant digits in `td` and `tdfdm`. |
| `prec_custom` | integer | `10` | Significant digits in custom expectation-value output. |
| `prec_xy` | integer | `10` | Significant digits in spectral text output. |
| `resume` | boolean | `false` | Save and reuse per-iteration checkpoints. Requires `nrg --checkpoint-dir DIR`; cached iterations are replayed to rebuild outputs and in-memory state. |

`dumpabs=true` and `dumpscaled=true` are mutually incompatible. Widths are
minimum padding widths, not fixed field boundaries; parse output as
whitespace-separated text.

**Accumulation and linear mesh.** `accumulation` shifts the logarithmic
binning mesh's accumulation point away from `omega=0`. A positive
`linstep` adds a linear mesh inside the shifted window. This
is intended for resolving sharp sub-gap features, such as Andreev or Shiba
bound-state peaks in superconducting calculations (Hecht, Weichselbaum,
von Delft & Bulla 2008).

**Check the bin range for narrow or zero-frequency features.** The standard
grid rounds its endpoints out to whole decades. Weights below `emin`,
including exact zero, go to the innermost bin on the appropriate side
(the positive side for zero). High-energy weights beyond the grid go to its
outermost bin. With `accumulation>0`, weights outside the constructed grid
are discarded. Its smallest representative energy is strictly positive, so
this also discards exact zero.

**Peak trimming.** `discard_trim` and `discard_immediately` clip spectral
bins whose weight magnitude falls below a threshold set relative to the bin
width or peak energy, respectively. Because spectral density is weight *per interval*,
overly aggressive trimming can shift the zeroth moment reported in the spectral
summary (see [Output formats](output-formats.md)). The discretization and
truncation error analysis of Žitko (2011) is the relevant reference for choosing
these thresholds together with `keep` and `alpha`.

**Patching.** FT and DM-NRG combine shells according to the magnitude of
the frequency. In an interior shell $N$ with physical Wilson scale $\omega_N$,
let $p=\mathtt{goodE}\times\omega_N$. The weight rises from zero at $p$ to
one at $pr$ and falls to zero at $pr^2$. The ratio of successive selected
scales is $r=\Lambda^{s/(2m)}$. The stride $s$ is 1 for `NN1=true` and 2
otherwise. Simultaneous channels use $m=1$; interleaving uses $m$ equal to
the number of channels. These scales also apply with `absolute=true`.

The first selected shell extends with unit weight above its peak and the
last below its peak. Adjacent windows sum to one for both linear and
normalized tanh interpolation. With stride 2, `NN2even` selects the parity
or `NN2avg=true` averages the two sequences, each with its own endpoints.
A single available shell covers all frequencies. `NN1=true` uses every
shell and ignores the parity options. With `calc0=true`, FT includes the
seed one step before the first iteration (normally $N=-1$); DM-NRG starts
at the first iteration.

**Warning: patching loses spectral weight if too few states are kept.** The
window of shell $N$ extends up to $\mathtt{goodE}\thinspace r^2\omega_N$,
that is $\mathtt{goodE}\thinspace\Lambda\thinspace\omega_N$ with `NN1=true` and
$\mathtt{goodE}\thinspace\Lambda^2\omega_N$ otherwise. The transitions in the
window can only be found if the states with these excitation energies are
retained, because FT and DM-NRG sum over the retained states of the shell only, also with
`strategy=all`. Otherwise a part of the weight is missing in each window and the spectrum is
too low at all frequencies covered by truncated shells, without a warning.
Choose

$$
\mathtt{keepenergy}\gtrsim \mathtt{goodE}\thinspace\Lambda^2 ,
$$

e.g. 8 for $\Lambda=2$ and 18 for $\Lambda=3$ with the default `goodE=2`, and
`keep` large enough not to limit the number of states. Always compare the
`sum` printed for the spectrum with the exact value, $\langle\lbrace A^\dagger,B\rbrace\rangle$ for
fermionic operators (one for `A_d-A_d`). For example, for the symmetric Anderson model with $U=1$,
$\Gamma=0.1$, $T=0.005$ and `keep=5000` the sums are:

| `keepenergy` | FT, $\Lambda=2$ | DM-NRG, $\Lambda=2$ | FT, $\Lambda=3$ | DM-NRG, $\Lambda=3$ | FDM, both |
| --- | --- | --- | --- | --- | --- |
| 4 | 0.396 | 0.347 | 0.219 | 0.188 | 1.000 |
| 8 | 0.992 | 0.986 | 0.687 | 0.663 | 1.000 |
| 10 | 1.004 | 0.995 | 0.763 | 0.752 | 1.000 |
| 12 | 1.010 | 0.998 | 0.956 | 0.904 | 1.000 |
| 18 | | | 1.011 | 0.995 | 1.000 |

`NN1=true` or a smaller `goodE` lowers the required cutoff, at the price of
taking the spectrum closer to the lowest levels of each shell. In `cfs` and
`fdm` spectra the integrated weight does not depend on the truncation, but
the positions of the peaks do. A correct sum is therefore no proof of a
converged spectrum.

Real-frequency spectra use the bin centres. `finitemats` and `dmnrgmats`
weight each unbroadened transition before evaluating the Matsubara sum.
When no state was truncated, the Matsubara result is the final finite-chain
Lehmann sum. With truncation, patching is an approximation and need not
preserve the exact spectral moments.

With the default `resume=false`, `nrg` does not hash `param` or `data`, scan
files for provenance, look for a prior chain, or generate random checkpoint
IDs. DM and FDM runs still write and read the workdir files needed between
sweeps and check their structure on read.

To make a run resumable, set `resume=true` before its first invocation and use
the same exact checkpoint directory each time:

```sh
nrg --checkpoint-dir /scratch/my-calculation
```

The directory is created if necessary, exclusively locked while `nrg` owns it,
and never recursively removed by `nrg`. Exact checkpoint directories reject
runs with `resume=false`. Unitary checkpoints must form a contiguous chain
beginning at `Ninit`; every discovered unitary archive is validated before
result files are opened. Restart requires the same build and matching 64-bit
hashes of both `param` and `data`. For `tri=cpp` with automatic Lanczos
precision, the `param` hash includes the effective bit count. A resumed run replays cached
shells rather than appending to partial result files, so statistics, operators,
and outputs are rebuilt consistently. Resumable artifacts are retained after
both failed and successful runs, independently of `removefiles`; remove the
checkpoint directory explicitly when it is no longer needed.

Only a complete unitary restart in an unrestricted ensemble can reuse
matching density files. See [State and persistence](state-and-persistence.md#workdir-owned-state)
for the chain checks.

### Logging, Diagnostics, HDF5, And Compatibility

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `log` | string | empty | Letters selecting diagnostic messages, see [below](#logging-diagnostics-hdf5-and-compatibility). |
| `logall` | boolean | `false` | Enable every logging category. |
| `silent` | boolean | `false` | Reduce standard-output verbosity. |
| `done` | boolean | `true` | Create `DONE` after requested phases return. |
| `calc0` | boolean | `true` | Calculate observables for the seed iteration. |
| `lastall` | boolean | `false` | Keep all last-step states for DM-NRG. |
| `lastalloverride` | boolean | `false` | Prevent CFS/FDM from automatically enabling last-step retention. **Warning:** truncating the last shell can violate CFS spectral sum rules. |
| `dumpsubspaces` | boolean | `false` | Write `subspaces.dat`. |
| `dump_f` | boolean | `false` | Print irreducible Wilson-chain `f` matrix elements after recalculation on nonfinal forward NRG steps. |
| `dumpenergies` | boolean | `false` | Write all diagonalized energies to `energies.nrg`. |
| `dumpcorr` | boolean | `false` | Add corrected energies to `energies.nrg`; requires `dumpenergies`. |
| `dumpcrit` | boolean | `false` | Add truncation criteria to `energies.nrg`; requires `dumpenergies`. |
| `dumpstates` | boolean | `false` | Write energies and all computed vector diagnostics to `states.nrg`. |
| `dumpenergiesunscaled` | boolean | `false` | Convert the energies in `energies.nrg` and `states.nrg` from shell units to the [unit of energy](#energy-units). |
| `dumpabsenergies` | boolean | `false` | Write `absolute_energies.dat`. |
| `removefiles` | boolean | `true` | Remove temporary phase files as they are consumed. Resumable artifacts are retained when `resume=true`. |
| `checksumrules` | boolean | `false` | Report operator sum rules during the forward NRG sweep. |
| `discarded_weight` | boolean | `false` | Estimate the truncation error from reduced density matrices (Weichselbaum 2011) after the NRG sweep and write `discarded_weight.dat`. Stores the unitary checkpoints, but does not start a DM-NRG sweep. Not available for symplectic symmetry types. |
| `discarded_weight_n0` | positive integer | `6` | Number of later shells traced out. Use $n_0 \gtrsim \lceil \ln M_K / \ln d \rceil$ ($M_K$ kept states, $d$ states per site); a warning reports shells where the kept space exceeds the rank bound $g d^{n_0}$. |
| `discarded_weight_chi` | number in $(0,1)$ | `0.05` | Window of the highest kept energies, $E_r \ge (1-\chi) \max E_r$, over which the weights are averaged. |
| `entanglement_flow` | non-negative integer | `0` | Write at least this many entanglement levels $-\ln\rho_r$ per shell of the reduced density matrices $\rho^{[n;n_0]}$ (`discarded_weight_n0`) to `entanglement/flow.json` and `entanglement/flow.jsonl` for the RG flow viewer; `0` disables the output. Runs the discarded-weight sweep, also without `discarded_weight`. Not available for symplectic symmetry types. |
| `td_truncation` | boolean | `false` | Estimate the truncation error of the shell thermodynamics `td` and write `td_truncation.dat`: the multiplets discarded at shell $N-1$ are restored approximately in the partition function of shell $N$. |
| `absolute` | boolean | `false` | Run without the usual NRG energy rescaling; generated input must also use `data_has_rescaled_energies=false`. |
| `diag_mode` | string | `default` | Scheduling mode: `default`, `MPI`, `OpenMP`, or `serial`. |
| `h5raw` | boolean | `false` | Enable `raw.h5` and, when needed, `raw-dm.h5`. |
| `h5all` | boolean | `false` | Store HDF5 data at every iteration. |
| `h5last` | boolean | `true` | Store HDF5 data at the final iteration. |
| `h5ham` | boolean | `false` | Include Hamiltonian matrices in HDF5 output. |
| `h5ops` | boolean | `false` | Include iteration operator matrices in HDF5 output; a seed group written by `h5all` includes operators independently. |
| `h5vectors` | boolean | `false` | Include iteration eigenspectrum vectors in HDF5 output, reconstructing them from blocks after dense-vector release; a seed group written by `h5all` can include vectors independently. |
| `h5U` | boolean | `false` | Include block transformation matrices in HDF5 output. |
| `h5struct` | boolean | `false` | Include ancestor/subspace structure in HDF5 output. |
| `project` | string | empty | Thermal ensemble parity: `evenQ` or `oddQ` in `QS`, `even` or `odd` in `SPSU2`. Empty or `trivial` retains everything. |
| `data_has_rescaled_energies` | boolean | `true` | Interpret seed energies using the current rescaled convention; set it to `false` during generation and runtime for `absolute=true`. |

The letters in `log` select the messages on standard output:

| Letter | Message |
| --- | --- |
| `@` | Program flow |
| `0` | Function calls in the recalculation of the operators |
| `i` | List of the subspaces in each iteration |
| `s` | Ancestor subspaces while the Hamiltonian matrices are built |
| `m` | Hamiltonian matrix of each subspace (very long) |
| `e` | Eigenvalues |
| `A` | Eigensolver routine and matrix size |
| `(` | Start of each diagonalization with task and thread numbers |
| `#` | LAPACK workspace sizes |
| `t` | Timing of the eigensolver |
| `f`, `F` | Recalculation of the Wilson-chain operators; `F` also prints the matrix elements (very long) |
| `r`, `R` | Recalculation of the other operators; `R` also prints the matrix elements (very long) |
| `w` | Weights $w_n$ of the shells in FDM |
| `D` | Density-matrix calculation |
| `Y` | Profiling summary of the density-matrix calculation |
| `Z` | Partition functions |
| `M` | MPI parallelization |
| `1` | Floquet: diagonal matrix elements of the mode number |
| `2`, `3` | Floquet: truncation criterion of each state in units of the shell scale (`2`) or in the unit of energy (`3`) |
| `4` | Floquet: eigenvalues sorted by the criterion |
| `!` | Internal variables |

Common combinations are `@0` for high-level flow, `is` for
matrix construction, `eAt` for diagonalization, and `fr` for
the recalculation of the operators. Wilson-chain `f` recalculation and its
logging occur during the forward NRG sweep. The text is meant for reading, not
for processing by other programs.

The [native workflow diagnostic-file overloads](solver-workflow.md#diagnostic-routing)
route console output to an exclusively created combined stdout/stderr log.
The filename is an API argument, not a `param` key or environment variable;
relative names are calculation-directory-relative. Routing does not change
`log`, `logall`, `silent`, or any physical-output parameter.

### Eigensolvers And Backends

`diag=default` selects `dsyevd` for real data and `zheevd` for complex data.
Real-data choices are `dsyev`, `dsyevd`, `dsyevr`, `cuda`, and `cuda_dsyevd`.
Complex-data choices are `zheev`, `zheevd`, `zheevr`, `cuda`, and
`cuda_zheevd`. CUDA choices require a CUDA-enabled build and a usable device.

The divide-and-conquer solvers `dsyevd` and `zheevd` (also used by
`default`, for the first pass of partial diagonalization, and for the CPU
blocks with `cuda_min_dim`) occasionally fail to converge (LAPACK
`INFO>0`). This has been seen with Apple Accelerate for the highly degenerate
spectra of noninteracting models with many kept states. With
`diag_fallback=true` (the default) the block is then diagonalized again with
`dsyev` or `zheev`, and a line `dsyevd failed to converge ... Retrying with
dsyev` is printed. The retry needs the original matrix, so a copy of each
block is kept while it is diagonalized: the memory of the largest block is
doubled. `diag_fallback=false` avoids the copy, and a convergence failure then
stops the calculation. Invalid-argument errors (`INFO<0`) are never retried.

`diagratio` applies to the partial `dsyevr` and `zheevr` solvers. With
`diagratio<1`, each step first computes all eigenvalues (without eigenvectors)
to determine the truncation, then computes in each subspace the fraction
`diagratio` of the eigenpairs, or all states that the truncation retains if
there are more. For `discarded_weight` and `entanglement_flow` the solver
also computes all eigenvectors within `grouptol` of the ground state on
shells that initialize the backward trace. These extra vectors do not
raise the truncation cutoff. The thermodynamics in `td` use all eigenvalues from the first
pass, so they are the same as with full diagonalization. CFS, FDM, and
Floquet calculations require `diagratio=1`; the Floquet runtime sequence is
described in [Floquet truncation](floquet-truncation.md).

## Effective Defaults And Interactions

Several declared defaults are sentinels rather than literal runtime values:

| Setting | Effective behavior |
| --- | --- |
| `broaden_min<=0` | Use `broaden_min_ratio` times the final shell scale. |
| `omega0<0` | Use `omega0_ratio*T`. |
| `emin<=0`, `emax<=0` | Derive the binning interval from Wilson-chain scales. |
| `keepenergy<=0` | Use fixed-count truncation controlled by `keep`. |
| `safeguard<=0` | Disable extra near-degenerate-state retention. |
| `NNtanh<=0` | Use the linear patching window. |
| positive `chitp_ratio` | Replace `chitp` with `chitp_ratio/betabar`. |
| any DM-NRG/CFS/FDM algorithm | Enable `dm` automatically. |
| `discarded_weight=true` or `entanglement_flow>0` | Store unitary checkpoints in the workdir without enabling `dm`. |
| CFS or FDM algorithm | Keep all states at the last step unless `lastalloverride=true`. |
| [`fdm_sqrt=true`](#square-root-fdm) | Set `discard_immediately` and `discard_trim` to zero unless specified individually. |
| positive `Tmin_ratio` with explicit positive `T` and no explicit `Tmin` | Regenerate the chain length from `T*Tmin_ratio`, replacing an explicit `Nmax`. |
| `absolute=true` | Use `data_has_rescaled_energies=false` in both generation and runtime so seed and iterative energies use one convention. |

Validation is partly feature-dependent. For example, mesh and broadening bounds
are checked only when spectra are actually produced. An accepted startup
configuration can therefore still fail when a selected algorithm first uses
one of its parameters.

See [Output format reference](output-formats.md) for the files controlled by
the output parameters and [Getting started](getting-started.md) for a complete
minimal calculation.

## References

The parameters above implement specific numerical schemes from the NRG
literature. This list collects the papers cited by name above; it is not a
general NRG bibliography (see [Research using NRG Ljubljana](publications.md)
for applications).

- K. G. Wilson, "The renormalization group: Critical phenomena and the Kondo
  problem," *Rev. Mod. Phys.* **47**, 773 (1975),
  [doi:10.1103/RevModPhys.47.773](https://doi.org/10.1103/RevModPhys.47.773).
- H. R. Krishna-murthy, J. W. Wilkins, K. G. Wilson, "Renormalization-group
  approach to the Anderson model of dilute magnetic alloys. I. Static
  properties for the symmetric case," *Phys. Rev. B* **21**, 1003 (1980),
  [doi:10.1103/PhysRevB.21.1003](https://doi.org/10.1103/PhysRevB.21.1003).
- H. R. Krishna-murthy, J. W. Wilkins, K. G. Wilson, "...II. Static
  properties for the asymmetric case," *Phys. Rev. B* **21**, 1044 (1980),
  [doi:10.1103/PhysRevB.21.1044](https://doi.org/10.1103/PhysRevB.21.1044).
- M. Yoshida, M. Whitaker, L. N. Oliveira, "Renormalization-group calculation
  of excitation properties for impurity models," *Phys. Rev. B* **41**, 9403
  (1990),
  [doi:10.1103/PhysRevB.41.9403](https://doi.org/10.1103/PhysRevB.41.9403).
- V. L. Campo Jr., L. N. Oliveira, "Alternative discretization in the
  numerical renormalization-group method," *Phys. Rev. B* **72**, 104432
  (2005),
  [doi:10.1103/PhysRevB.72.104432](https://doi.org/10.1103/PhysRevB.72.104432).
- R. Žitko, T. Pruschke, "Energy resolution and discretization artifacts in
  the numerical renormalization group," *Phys. Rev. B* **79**, 085106
  (2009),
  [doi:10.1103/PhysRevB.79.085106](https://doi.org/10.1103/PhysRevB.79.085106).
- R. Žitko, "Adaptive logarithmic discretization for numerical
  renormalization group methods," *Comput. Phys. Commun.* **180**, 1271
  (2009),
  [doi:10.1016/j.cpc.2009.02.007](https://doi.org/10.1016/j.cpc.2009.02.007).
- R. Žitko, "Quantitative determination of the discretization and truncation
  errors in numerical renormalization-group calculations of spectral
  functions," *Phys. Rev. B* **84**, 085142 (2011),
  [doi:10.1103/PhysRevB.84.085142](https://doi.org/10.1103/PhysRevB.84.085142).
- R. Bulla, T. A. Costi, T. Pruschke, "Numerical renormalization group method
  for quantum impurity systems," *Rev. Mod. Phys.* **80**, 395 (2008),
  [doi:10.1103/RevModPhys.80.395](https://doi.org/10.1103/RevModPhys.80.395).
- T. A. Costi, A. C. Hewson, V. Zlatic, "Transport coefficients of the
  Anderson model via the numerical renormalization group," *J. Phys.:
  Condens. Matter* **6**, 2519 (1994),
  [doi:10.1088/0953-8984/6/13/013](https://doi.org/10.1088/0953-8984/6/13/013).
- W. Hofstetter, "Generalized numerical renormalization group for dynamical
  quantities," *Phys. Rev. Lett.* **85**, 1508 (2000),
  [doi:10.1103/PhysRevLett.85.1508](https://doi.org/10.1103/PhysRevLett.85.1508).
- F. B. Anders, A. Schiller, "Real-time dynamics in quantum-impurity systems:
  A time-dependent numerical renormalization-group approach," *Phys. Rev.
  Lett.* **95**, 196801 (2005),
  [doi:10.1103/PhysRevLett.95.196801](https://doi.org/10.1103/PhysRevLett.95.196801);
  "Spin precession and real-time dynamics in the Kondo model: Time-dependent
  numerical renormalization-group study," *Phys. Rev. B* **74**, 245113
  (2006),
  [doi:10.1103/PhysRevB.74.245113](https://doi.org/10.1103/PhysRevB.74.245113).
- H. T. M. Nghiem, T. A. Costi, "Generalization of the time-dependent
  numerical renormalization group method to finite temperatures and general
  pulses," *Phys. Rev. B* **89**, 075118 (2014),
  [doi:10.1103/PhysRevB.89.075118](https://doi.org/10.1103/PhysRevB.89.075118).
- R. Peters, T. Pruschke, F. B. Anders, "Numerical renormalization group
  approach to Green's functions for quantum impurity models," *Phys. Rev. B*
  **74**, 245114 (2006),
  [doi:10.1103/PhysRevB.74.245114](https://doi.org/10.1103/PhysRevB.74.245114).
- A. Weichselbaum, J. von Delft, "Sum-rule conserving spectral functions from
  the numerical renormalization group," *Phys. Rev. Lett.* **99**, 076402
  (2007),
  [doi:10.1103/PhysRevLett.99.076402](https://doi.org/10.1103/PhysRevLett.99.076402).
- A. Weichselbaum, "Discarded weight and entanglement spectra in the numerical
  renormalization group," *Phys. Rev. B* **84**, 125130 (2011),
  [doi:10.1103/PhysRevB.84.125130](https://doi.org/10.1103/PhysRevB.84.125130).
- T. A. Costi, V. Zlatic, "Thermoelectric transport through strongly
  correlated quantum dots," *Phys. Rev. B* **81**, 235127 (2010),
  [doi:10.1103/PhysRevB.81.235127](https://doi.org/10.1103/PhysRevB.81.235127).
- H. Zhang, X.-C. Xie, Q. Sun, "Scaling feature of magnetic field induced
  Kondo-peak splittings," *Phys. Rev. B* **82**, 075111 (2010),
  [doi:10.1103/PhysRevB.82.075111](https://doi.org/10.1103/PhysRevB.82.075111).
- T. Hecht, A. Weichselbaum, J. von Delft, R. Bulla, "Numerical
  renormalization group calculation of near-gap peaks in spectral functions
  of the Anderson model with superconducting leads," *J. Phys.: Condens.
  Matter* **20**, 275213 (2008),
  [doi:10.1088/0953-8984/20/27/275213](https://doi.org/10.1088/0953-8984/20/27/275213).
- M. Yoshida, A. C. Seridonio, L. N. Oliveira, "Universal zero-bias
  conductance for the single electron transistor. II: Comparison with
  numerical results," *Phys. Rev. B* **80**, 235317 (2009),
  [doi:10.1103/PhysRevB.80.235317](https://doi.org/10.1103/PhysRevB.80.235317).
