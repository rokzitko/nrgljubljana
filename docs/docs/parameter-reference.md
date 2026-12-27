# Parameter Reference

Save `param` in the calculation directory and run both stages there:

1. `nrginit++` reads the model, discretization and operator settings and writes
   the initial Hamiltonian, operators and Wilson chain to `data`. For models
   requiring Mathematica, use `nrginit` for this step.
2. `nrg` reads `data` and the solver and output settings in `param`.

Defaults in the tables apply when a key is absent. See
[what to rerun after an edit](input-and-configuration.md#what-to-rerun-after-an-edit)
when reusing a calculation, [Output formats](output-formats.md) for the files written by `nrg`,
and [Log and error messages](troubleshooting.md) for the meaning of its console
output and for the causes of errors. [Getting started](getting-started.md) contains a complete minimal calculation.

## Parameters To Set First

These settings define an Anderson impurity calculation with spectral functions.
Set them explicitly and keep the defaults of the others until there is a reason
to change them.

| Quantity | Parameters | Starting point |
| --- | --- | --- |
| Impurity | `model`, `U`, `delta` ($\epsilon_d+U/2$), and model-specific keys in `[extra]` | See the [model catalogue](model-catalogue.md). |
| Coupling to the bath | `Gamma`, `band` | $\Gamma=\pi\rho\lvert V\rvert^2$ for `band=flat`. For other bands see [the meaning of `Gamma`](initializer-parameters.md#meaning-of-gamma-for-each-band). |
| Conserved quantities | `symtype` | The largest symmetry of the Hamiltonian, see [Choosing a symmetry type](choosing-symmetry.md). |
| Discretization | `Lambda`, `z` | `Lambda=2` to `3` for spectra, with an average over several values of `z` in $(0,1]$, e.g. 0.25, 0.5, 0.75 and 1. |
| Temperature and chain length | `T`, `Tmin_ratio` or `Nmax` | `Tmin_ratio=0.1` for `fdm` spectra at temperature `T`: the chain extends to an energy scale of about $T/10$. The algorithms `finite`, `dmnrg` and `cfs` need a chain that [ends at $T$](#temperature-and-chain-length): `Tmin_ratio=1`. |
| Truncation | `keep`, `keepenergy` | `keepenergy=10`, the default, with `keep` large enough that the energy cutoff, not `keep`, decides. The algorithms `finite` and `dmnrg` need [at least](#patching) $2\Lambda^2$. |
| Observables | `ops` | Operators for expectation values and correlators, see [native observables](native-observables.md). |
| Spectral functions | `specd`, `specs` or `spect`, **and** an algorithm, e.g. `fdm=true` | `specd=A_d-A_d` with `ops=A_d`. |
| Broadening | `alpha`, or `savebins=true` and the tool [`broaden`](tools.md#broaden) | `alpha` between 0.2 and 0.6, depending on `Lambda` and on the number of values of `z`, see [the choice of `alpha`](#choosing-alpha). |

**Value of `keep`.** For the one-channel Anderson model with $U=0.1$, $\Gamma=0.005$, $\delta=0$ and `z=0.25` in `QS`, up
to 2230 multiplets lie below `keepenergy=10` for $\Lambda=2$, 1010 for $\Lambda=2.5$ and 720 for $\Lambda=3$. Set `keep` above
these numbers; the default is `keep=10000`. If only `keep` is set, there is no energy cutoff and `keep` is the number of multiplets: with
`keep=100` the shells for $\Lambda=2$ are cut at energies between 3 and $5\thinspace\omega_N$.

Repeat the calculation with a larger `keepenergy` and `keep`, and with a
smaller `Lambda`, before using the results. The change shows the size of the
truncation and discretization errors.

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
| `keepenergy`, `goodE`, eigenvalues in `flow.jsonl` | Scale $\omega_N$ of the shell |
| `safeguard`, `fixeps`, `grouptol` | **Eigenvalue units**: the scale $\omega_N$ of the shell, or the unit of energy if `absolute=true` |
| Eigenvalues in `annotated.dat` and `report.nrg` | Eigenvalue units; with `dumpscaled=false` the unit of energy |
| `<E>`, `<E^2>`, `F` in `td` | Dimensionless, $\beta\langle H\rangle$, $\beta^2\langle H^2\rangle$ and $\beta F$ |

The scale of shell $N=0,1,\ldots$ is

$$
\omega_N=D\thinspace s_\Lambda\thinspace\Lambda^{1-z-N/2},\qquad
s_\Lambda=\begin{cases}(1+\Lambda^{-1})/2, & \text{Y},\cr (1-\Lambda^{-1})/\ln\Lambda, & \text{C, Z}.\end{cases}
$$

The letters denote the values of `discretization`. With `substeps=true` and
$K$ channels the exponent for substep $N$ is $3/2-z-(N+1)/(2K)$. The scale does
not depend on `absolute`.

## Portable File Syntax

`[param]` holds the initialization and solver settings. `[extra]` holds
the parameters of the model. For example, a local field term $+B S_z$ on an
Anderson impurity breaks spin rotation symmetry but preserves total spin
projection and charge (`QSZ`). Save this as `param` and run `nrginit++`
followed by `nrg`:

```ini
[param]
model=SIAM
variant=MAGFIELD
symtype=QSZ
band=flat
Lambda=2.0
Nmax=4
keep=100
ops=n_d SZd

[extra]
U=0.5
delta=0
Gamma=0.1
B=0.03
```

Check `custom` for the occupation `n_d` and spin projection `SZd`. Positive
`B` favors negative `SZd`. The parameters of the model must be in `[extra]`: the
initializers stop if `U`, `Gamma`, `delta` or `t` is in `[param]`.

- Put one `key=value` assignment on each line.
- Block names and keys are case-sensitive.
- Leading and trailing ASCII spaces around a key or value are ignored. Do not
  use tabs: the `nrginit` parser does not strip them.
- Blank lines and lines whose first character after stripping ASCII spaces is
  `#` are ignored. `nrginit` does not recognize a comment that is indented with a tab.
- Inline comments are not supported: everything after the first `=` is the
  value. `T=0.1 # kelvin` and `strategy=kept # note` stop with an error, but in
  the names of files and operators the comment becomes part of the value: with `specd=A_d-A_d # note` the
  solver also looks for operators named `#` and `note`.
- Do not quote strings. Quotes become part of the value.
- Write integers with digits only. `keep=1e3` and `keep=100.0` are errors. Real
  numbers can have an exponent (`T=1e-4`), but `nrg` does not evaluate
  expressions such as `T=1/1000`.
- Do not repeat a key. `nrg`, `nrginit++` and `instantiate` reject duplicates. [`adapt`, `nrgchain` and
  `mixchain`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/README.md#parameter-file) use the last value; `nrginit` uses the last value in `[param]` and the
  first one in `[extra]`.
- `nrg` skips a line without `=`, e.g. `fdm true`, without a message. It reads only the first
  `[param]` block. Settings that a script appends in a second one have no
  effect. A file cannot include another one, and there is no command-line option that sets a parameter.
- Write a block header as exactly `[name]`, with nothing else on the line. `nrg`
  also finds an indented header or one followed by spaces or a CR (Windows line
  ending). `nrginit++` stops at such a line; `adapt`, `nrgchain` and `mixchain` do not find the block and keep their defaults.
- Boolean values are case-insensitive and accept `yes`, `true`, or `1` and
  `no`, `false`, or `0`.
- List-valued parameters such as `ops` and `specd` use whitespace-separated
  tokens unless their entry below states otherwise.

`nrg` prints all its parameters with the values in use at the start of the
output. A trailing `*` marks those that were set in `param`, e.g. `keep=600 *`. Use this
list to check that a setting was understood.

`nrginit` evaluates the values of its parameters that begin with `!` as Mathematica
expressions. `nrginit++` accepts `!` expressions for documented
fields such as `U`, `Gamma`, `delta`, `bcsgap`, and numeric `[extra]`
bindings, using its [supported Wolfram subset](native-models.md#models-and-local-operators).
`nrg` does not evaluate them: write its settings as literal values. The value of `perturb`
and the [hook files](initializer-parameters.md#advanced-initializer-hooks) of the initializers are code.

## Settings Shared By The Initializer And `nrg`

`nrg` does not read `model`, `band` and other settings of the initializers. It lists
the `[param]` keys that it does not use under `Unused settings` and the `[extra]` keys under
`Extra params`.

The following settings are read by both programs. They are generation-locked: run the
initializer again after changing any of them.

`symtype`, `Lambda`, `z`, `discretization`, `bandrescale`, `polarized`,
`pol2x2`, `rungs`, `tri`, `Ninit`, `floquet`, `ops`, `impurity_entanglement`, and
`data_has_rescaled_energies`.

**Chain length.** For a scalar chain the initializer stores the chain length in `data`, and `nrg` uses
this number. A change of `Nmax`, `Tmin` or `Tmin_ratio` in `param` therefore has no effect until `data` is
generated again. The same holds for `T` if it determines the length: a positive `Tmin_ratio` with an explicit positive `T` and no
explicit `Tmin` sets the chain length from `T*Tmin_ratio`, and an explicit `Nmax` is then an error. With `chain_file`, `nrg`
itself reads `Nmax`, `Tmin` and `Tmin_ratio` and selects the length of the run.

**Tridiagonalization.** `tridiag_method` selects the algorithm for scalar chains, in the initializer
for `tri=cpp` and `tri=none`, and in `nrg` for `tri=cpp`, where `nrg` tridiagonalizes the
star saved in `data`. Generate `data` again after changing it, so that the seed
and the chain use the same method. The coefficient files and `data` written by `nrgchain` or
`instantiate` must also be generated again, but not the tables of `adapt`. A change of only `preccpp`
with `tri=cpp` does not require a new `data`. [Methods and precision](initializer-parameters.md#tridiagonalization)

### Inconsistent Settings That Run Without An Error

`nrg` compares some of the shared settings with `data`: it stops if `symtype`
or the use of `tri=cpp` differs, or if `data` lacks what
`impurity_entanglement=true` needs, and it checks `z`, `Lambda` and
`bandrescale` against the header of a `chain_file`. It also stops if

- a method that calculates quantities at the temperature `T` is enabled and `T` is not set,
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
| `model`, `variant`, `ops` or `options` changed, then `instantiate` with an old template | The template determines the Hamiltonian and the operators. The results are those of the old model. | [Generate a new template](nrginit-workflow.md#reusable-templates). |
| The shape of the hybridization changed without a new run of `adapt` (`band=asymode`) | The initializer uses the old representative energies. The hoppings are wrong. A change of `Lambda` or `bandrescale` is [detected](initializer-parameters.md#tabulated-hybridization-functions). | Run `adapt P` and `adapt N` again. |
| `B` or `eps` in `[extra]` without the corresponding `variant` | The parameter has no effect. `nrginit++` prints a [warning](native-models.md#parameters-of-the-model), the other initializers do not. | Set `variant=MAGFIELD` or `EPS`; see the [model catalogue](model-catalogue.md). |
| `Nmax`, `Tmin` or `Tmin_ratio` changed without a new `data` (scalar chains) | The length stored in `data` is used. A convergence test in `Nmax` compares identical runs. | Run the initializer again. The length in use is printed as `length_coef_table=... Nmax=...`. |
| `keep` set, but not `keepenergy` | There is no energy cutoff: every shell keeps `keep` multiplets, whatever their energies. | Set `keepenergy=10` too, and [check the log](#how-the-number-of-states-is-determined). |
| A misspelled name in a list of spectra, an operator of the wrong type, or one that is not in `data` | No file is written for this pair. The solver prints `WARNING: specd: no operators in data match ...`. | Correct the name, or add the operator to `ops` and generate `data` again. Check that each requested file was [written in this run](output-formats.md#locations-and-lifecycle). |
| A misspelled key, e.g. `delat=0.3` | The default is used. | Read the list `Unused settings` at the start of the output. It also contains valid initializer keys, so look for unknown names. |
| `fdmexpv=true` with `fdmexpvn` outside $\mathtt{Ninit}\le\mathtt{fdmexpvn}<\mathtt{Nmax}$, e.g. `fdmexpvn=0` with `Ninit=1` | `customfdm` contains only the header. The solver prints a warning. | Omit `fdmexpvn`, or set it to `Ninit` or larger. |
| `bcsgap` with a symmetry that conserves charge, `globalB` with `polarized=false`, or `globalh` in `QSZ` | The term is ignored. | See the [band parameters](initializer-parameters.md#fields-and-gaps-in-the-band). |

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

The following tables contain all settings read by `nrg`, except `Nmax`, `Tmin` and `Tmin_ratio`,
which it reads [only with `chain_file`](#settings-shared-by-the-initializer-and-nrg).
An empty string default means that the feature or list is disabled.

### Chain, Iteration, Truncation, And Temperature

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `symtype` | string | empty, but required | Symmetry type; it must match the header in `data`. |
| `Lambda` | number | `2.0` | Discretization parameter $\Lambda$; must be finite and greater than `1`. |
| `discretization` | string | `Z` | `Y`, `C`, or `Z`; longer names beginning with that uppercase character are accepted. |
| `z` | number | `1.0` | Twist of the logarithmic mesh. |
| `bandrescale` | number | `1.0` | Half-bandwidth $D$, see [Energy Units](#energy-units). |
| `polarized` | boolean | `false` | Use spin-dependent Wilson coefficients. |
| `pol2x2` | boolean | `false` | Use the full `2x2` spin structure for `U1` with `substeps=false`. |
| `rungs` | boolean | `false` | Enable channel mixing for two-channel `QS` or `QSZ` with `substeps=false`. Also accepted for `SPU1` input from `nrginit` with `tri=manual_nambu`. |
| `chain_file` | path | empty | Load the iterative Hamiltonian from a [matrix Wilson chain](matrix-wilson-chains.md). |
| `tri` | string | `rkpw` | Source of the coefficients. With `cpp`, `nrg` tridiagonalizes the star in `data`. |
| `tridiag_method` | string | `rkpw` | Method for `tri=cpp`: `lanczos` or `rkpw`, case-sensitive. Unknown names are errors for any `tri`. |
| `preccpp` | nonnegative integer | automatic, at least `4096` | GMP precision in bits for `tri=cpp` with `tridiag_method=lanczos`, where it must exceed `10`; not used by `rkpw`. |
| `diag` | string | `default` | Eigensolver. See [Eigensolvers and backends](#eigensolvers-and-backends). |
| `saveram` | boolean | `false` | Use the minimum LAPACK workspace instead of the optimal one. |
| `diag_fallback` | boolean | `true` | If `dsyevd` or `zheevd` fail to converge, diagonalize the block again with `dsyev` or `zheev`. See [Eigensolvers and backends](#eigensolvers-and-backends). |
| `cuda_min_dim` | nonnegative integer | `512` | With `diag=cuda`, `cuda_dsyevd`, or `cuda_zheevd`, blocks of smaller dimension are diagonalized on the CPU with `dsyevd` or `zheevd`. |
| `mult` | string | `blas` | Matrix multiplication with `blas` or `cuda`; case-insensitive. |
| `diagratio` | number | `1.0` | [Fraction of eigenpairs](#eigensolvers-and-backends) computed by `dsyevr` and `zheevr` in each subspace, or more if truncation or ground-state diagnostics require them; must be finite and in `(0,1]`. |
| `keep` | nonnegative integer | `10000` | Maximum number of kept **multiplets**; must be greater than `1`. |
| `keepenergy` | number | `10.0`, or `-1.0` if `keep` is set | If positive, keep the multiplets up to and including the first one above this energy, in units of the shell scale $\omega_N$, but at most `keep`. Otherwise keep `keep` multiplets. |
| `keepmin` | nonnegative integer | `0` | Minimum number of kept multiplets with `keepenergy>0`; cannot exceed `keep`. |
| `keepall` | string | empty | `even`, `odd`, or comma-separated zero-based iteration numbers. Keeps all computed states in matching iterations. The numbers are smaller by one than those in the log: `even` acts in iterations 1, 3, 5, … of the log. Other values, such as `Even` or `3-5`, are errors. |
| `safeguard` | number | `1e-5` | Near-degeneracy tolerance in [eigenvalue units](#energy-units), [see below](#how-the-number-of-states-is-determined); a nonpositive value disables it. |
| `safeguardmax` | nonnegative integer | `200` | Maximum number of extra multiplets kept by `safeguard`. |
| `fixeps` | number | `1e-15` | Threshold in [eigenvalue units](#energy-units) for removing the roundoff splitting of degenerate eigenvalues. A large value [changes the energies](#how-the-number-of-states-is-determined). |
| `floquet` | boolean | `false` | Interpret energies as Floquet quasienergies; requires `[extra] Omega` and an operator named `m` in `data`. Not available with `fdm`, `fdmgt`, `fdmls`, `fdmmats` and `fdmexpv`, see [algorithms in Floquet mode](floquet-formalism.md#spectral-algorithms-in-floquet-mode). Also writes [`customfloquet`](output-formats.md#customfloquet), the averages over one period. See [Floquet truncation](floquet-truncation.md). |
| `T` | number | none | Temperature $k_BT$ in the [unit of energy](#energy-units), finite and strictly positive. Required by all methods for spectra, `fdmexpv`, `tdnrg=initial` and `tdnrg_state=thermal`; the log contains `T=0` if it is not set. Used for spectra, FDM thermodynamics and expectation values, the automatic `omega0`, and with `Tmin_ratio` for the chain length. **`td` and `custom` do not depend on it**: their rows have the temperatures of the shells. |
| `betabar` | number | `1.0` | Ratio $\omega_N/T_N$ of the shell scale and the temperature of the averages in `td` and `custom`, finite and strictly positive. |

`Lambda`, `discretization`, `z`, `bandrescale` and `Ninit` must have the values
used to [generate `data`](initializer-parameters.md#discretization-and-wilson-chain).
A difference is [not detected](#inconsistent-settings-that-run-without-an-error).

**Temperature of the shells.** The averages of shell $N$ in `td` and `custom` are evaluated at
$T_N=\omega_N/\mathtt{betabar}$, also with `absolute=true`. $T_N$ is the value in the `T`
column of [these files](output-formats.md). A state at the energy cutoff has the Boltzmann factor
$\exp(-\mathtt{betabar}\times\mathtt{keepenergy})$. For `keepenergy=10` this is $4.5\times10^{-5}$ with `betabar=1` and
0.010 with `betabar=0.46`, the value used by Krishna-murthy, Wilkins & Wilson (1980a), p. 1009, for which $T_N=2.2\thinspace\omega_N$.
A smaller `betabar` therefore requires a `keepenergy` larger by the factor $1/\mathtt{betabar}$.

### How The Number Of States Is Determined

The spectrum is truncated after each site is diagonalized. The energy cutoff is given in units of $\omega_N$ because the
truncation relies on the separation of the energy scales of successive shells (Wilson 1975).
With `keepenergy>0` the number of kept multiplets is

$$
\min\left(\mathtt{keep},\thinspace\max(\mathtt{keepmin},\thinspace 1+n)\right),
$$

where $n$ is the number of multiplets with $E\le\mathtt{keepenergy}\thinspace\omega_N$. Otherwise it is `keep`.
The same `keep` retains more states with `QS` than with `QSZ`, because it counts multiplets and not their
degeneracies. The energy cutoff gives the same truncation for all symmetry types, provided that `keep` does not limit it.

If `param` contains neither parameter, `keepenergy=10` and `keep=10000` apply. If it contains only `keep`, the energy cutoff is
disabled (`keepenergy=-1`). With several channels, or with a small `Lambda`, the number of multiplets below the default cutoff can be too large
for the available [memory and time](parallelism.md#memory-and-disk-space); set both parameters in this case.

Every iteration prints two lines, for example

```text
Cmax=5.0281467 nrkept=71 nrkeptmult=149 nrall=126 nrallmult=256
Kept: 71 out of 126, ratio=0.563
```

`Cmax` is the energy of the highest kept state in units of $\omega_N$, `nrkept` and `nrall` are the numbers of
kept and of all multiplets, and `nrkeptmult` and `nrallmult` the corresponding numbers of states.

- `nrkept=nrall`: nothing was truncated.
- `Cmax` slightly above `keepenergy`: the energy cutoff decided.
- `Cmax` below `keepenergy` with `nrkept<nrall`: **`keep` limited the number of states**. At the end of the NRG
  iteration the solver prints a warning with the shells concerned. Increase `keep` if the energy cutoff is meant to decide.

`dumpflow` writes the same numbers to [`flow.jsonl`](output-formats.md#flowjson-and-flowjsonl).

`safeguard` then moves the cut to a gap in the spectrum, because a cut through a group of degenerate levels breaks the
symmetry and can give asymmetric spectral functions and level flows. The next multiplet is added as long as its distance from the
previous one is at most `safeguard`, up to `safeguardmax` multiplets. The number of kept
multiplets can therefore exceed `keep`. The output contains `Safeguard: keep additional n states`, where $n$ counts multiplets. If
$n$ equals `safeguardmax`, the cut may still split a group of nearly degenerate levels. In a dense
spectrum a large `safeguard` finds no gap and only increases the cost. With `safeguard=0` a cut through a
spin multiplet in `QSZ` gave $\langle S_z\rangle\approx10^{-4}$ without a magnetic field.

`fixeps` does more than shift the cut: levels within `fixeps` of the lowest level of a group are **set to
the energy of that level**. The new energies are used in the next iteration, in `custom`, in FT, DM-NRG and CFS spectra, and in
transport moments and CHIT. The traces in `td`, including the symmetry moments, and the populations and transition energies of
FDM use the original eigenvalues. `fixeps` is meant for rounding errors. Keep it far below the smallest physical splitting, e.g.
at `1e-10`. `fixeps=0.5` changed the entropy of the last shell of an Anderson model from 3.25 to 4.44.

Žitko (2011) describes how to estimate the truncation and discretization errors of a broadened spectral function by varying
`keep`, and how they depend on `Lambda` and on the broadening width.

### Operators And Algorithms

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `ops` | string list | empty | Operators that the initializer writes to `data`. With a seed for the impurity entropy, `nrg` uses the list to separate them from the operators added automatically. With the symplectic symmetry types `nrg` stops if one of them is missing in `data`. |
| `impurity_entanglement` | boolean | `false` | Write the [bare impurity entropy](output-formats.md#bare-impurity-entropy) and spectrum for the final ground space. Requires a seed from `nrginit++` with one orbital or spin, `QS`, `QSZ`, `SPSU2` or `SPU1`, `floquet=false`, and empty `project`. |
| `specs` | string list | empty | Singlet correlator pairs. |
| `specd` | string list | empty | Doublet spectral-function pairs. |
| `spect` | string list | empty | Spin-triplet response pairs; also the spin-quadrupole autocorrelator in `SP2KSU2` and `SP2KGSU2`. |
| `specq` | string list | empty | Fermionic quadruplet spectral-function pairs in `QJ`, from custom `q` operator blocks. |
| `specot` | string list | empty | Bosonic orbital-triplet response pairs in `QST`, from `mtOrbTripletOp` operator blocks. |
| `doublet_transfer_mask` | boolean | `false` | `QSTZ` and `QSZTZ`: recalculate each doublet operator only for the [quantum-number transfers](#skipping-absent-transfers-of-doublets) present in its seed. Ignored by other symmetry types. |
| `specgt` | string list | empty | Operator pairs for the zeroth temperature-dependent transport moment, used for the conductance. |
| `speci1t` | string list | empty | Operator pairs for first transport moments. |
| `speci2t` | string list | empty | Operator pairs for second transport moments. |
| `gtp` | number | `0.7` | [Temperature factor](#temperatures-of-transport-moments-and-susceptibilities) for transport moments, finite and strictly positive when any of them is requested. |
| `specchit` | string list | empty | Scalar or spin-triplet operator pairs for `k_B*T*chi(T)`, written to files with the prefix `chit`. |
| `chitp` | number | `1.0` | [Temperature factor](#temperatures-of-transport-moments-and-susceptibilities) for the susceptibility, finite and strictly positive after any ratio override when `specchit` is set. |
| `chitp_ratio` | number | `-999` | If positive, overrides `chitp` with `chitp_ratio/betabar`. |
| `finite` | boolean | `false` | Finite-temperature spectra (FT) of [Costi, Hewson and Zlatić](#algorithms). |
| `dmnrg` | boolean | `false` | DM-NRG real-frequency spectra. |
| `cfs` | boolean | `false` | Complete-Fock-space spectra. |
| `cfsgt` | boolean | `false` | CFS greater correlators. |
| `cfsls` | boolean | `false` | CFS lesser correlators. |
| `fdm` | boolean | `false` | Full-density-matrix NRG spectra and thermodynamics. |
| `fdm_sqrt` | boolean | `false` | **Experimental.** [Square-root FDM](#square-root-fdm) can create spurious peaks. Requires `fdm`, `fdmgt`, `fdmls` or `fdmmats`. Sets unspecified trimming thresholds to zero. |
| `fdm_cutoff` | number | `1e-16` | Nonnegative cutoff of the shell weights for FDM thermodynamics only; spectra, expectation values and the density matrix use all weights. The shells with `w_n > fdm_cutoff` are renormalized. At least one must remain. |
| `fdmgt` | boolean | `false` | FDM greater correlators. |
| `fdmls` | boolean | `false` | FDM lesser correlators. |
| `fdmexpv` | boolean | `false` | FDM expectation values. |
| `fdmexpvn` | nonnegative integer | `Ninit` | Iteration at which to write [`customfdm`](output-formats.md#customfdm). Global operators extend through this shell. Local observables include all shells. |
| `finitemats` | boolean | `false` | FT correlators at Matsubara frequencies. |
| `dmnrgmats` | boolean | `false` | DM-NRG correlators at Matsubara frequencies. |
| `fdmmats` | boolean | `false` | FDM correlators at Matsubara frequencies. |
| `mats` | nonnegative integer | `100` | Number of Matsubara frequencies. |
| `dm` | boolean | `false` | Internal switch for the backward sweep, set automatically by the algorithms that need density matrices. Setting it alone does not calculate one. |
| `checkrho` | boolean | build-dependent | Check the trace of the density matrices; default is `true` in debug and `false` in release builds. |

**Operators and algorithms for each list.** The type of an operator is that of its
block in `data`, see [native observables](native-observables.md); the name has no meaning for the solver.

| Parameter | Pairs of | Statistics | Algorithm | Prefix of the files |
| --- | --- | --- | --- | --- |
| `specd` | doublets | fermionic | required | `spec` |
| `specs` | singlets and global operators, also mixed | bosonic | required | `corr` |
| `spect` | triplets; quintets in `SP2KSU2` and `SP2KGSU2` | bosonic | required | `spin` |
| `specot` | orbital triplets (`QST`) | bosonic | required | `orbspin` |
| `specq` | quadruplets (`QJ`) | fermionic | required | `specq` |
| `specgt`, `speci1t`, `speci2t` | doublets | fermionic | none | `gt`, `i1t`, `i2t` |
| `specchit` | singlets of even parity and global operators; triplets | bosonic | none | `chit` |

"Required" means at least one of `finite`, `dmnrg`, `cfs`, `fdm` and their variants. Each switch
writes only its own files: `fdm=true` does not produce `FDMgt`, `FDMls` or `FDMmats`. The lists
marked "none" are evaluated for each shell in the NRG iteration, and no switch changes them.

Spectrum lists contain whitespace-separated operator pairs. The usual token is
`operator1-operator2`; polarized variants can add `-u` or `-d`. Names are case-sensitive.
Spaces around `-`, commas between pairs and wildcards are not supported. For symmetry
types that conserve $S_z$ but not total spin (for example `QSZ`, `SPU1`, and
`QSZTZ`), doublet spectra exist only per spin: request
`specd=A_d-A_d-u A_d-A_d-d`; `nrg` stops with an error for a name without
the suffix. This applies to `specd`, `specgt`, `speci1t`, and `speci2t`.
A misspelled name or an operator of the wrong type gives
[only a warning](#inconsistent-settings-that-run-without-an-error).

#### Algorithms

The methods differ in the density matrix that weights the matrix elements:

- `finite` (FT): the finite-temperature Lehmann sum of Costi,
  Hewson & Zlatic (1994). Each shell uses the partition
  function of its own kept states at the physical temperature `T`. The
  solver [patches](#patching) frequency ranges from the different shells.
- `dmnrg`: density-matrix NRG (Hofstetter 2000). The density matrix of the last shell at
  the temperature `T` is reduced to the earlier shells, so that the high-frequency part of the
  spectrum is calculated with the low-energy state of the whole chain. The shells are patched as in FT.
- `cfs`, `cfsgt`, `cfsls`: the complete-Fock-space construction (Anders &
  Schiller 2005, 2006; Peters, Pruschke & Anders 2006), which sums
  transitions in the complete basis of discarded states using the reduced
  density matrices propagated from the last shell.
- `fdm`, `fdmgt`, `fdmls`, `fdmmats`, `fdmexpv`: full-density-matrix NRG (Weichselbaum & von
  Delft 2007; Costi & Zlatic 2010; Zhang, Xie & Sun 2010). The
  density matrix is built from the discarded states of all shells at the
  temperature `T`. The complete basis conserves the zeroth
  spectral moments before binning, trimming, and broadening.

[Output formats](output-formats.md) describes what the methods write to `td`, `tdfdm` and the spectral files.

**Warning: CFS sum rules.** Keep `lastalloverride=false` for ordinary CFS
calculations. With `lastalloverride=true` and `lastall=false`, truncation
can remove final-shell transitions from `cfs`, `cfsgt` and `cfsls`. Even
states with negligible Boltzmann weight can carry appreciable spectral
weight as transition endpoints. Use the override only to
restrict the last shell on purpose.

**CFS, FDM and TDNRG change the DM-NRG results of the same run.** They keep all states of the
last shell. The density matrix of `dmnrg` then contains all these states, so
its spectra and the last row of `custom` differ from those of a run with `dmnrg=true` alone. Set
`lastall=true` in a run with only `dmnrg` to obtain the same truncation.

#### Temperatures of transport moments and susceptibilities

The response of shell $N$ is calculated at the temperature $\mathtt{gtp}\thinspace\omega_N$ for the transport moments and
$\mathtt{chitp}\thinspace\omega_N$ for `specchit`. Setting `chitp_ratio=1` gives the
temperature printed in `td`. With `absolute=true`, these
temperatures are equal to `gtp` and the effective `chitp` for every
shell, although `td` still follows $\omega_N$.
[Temperature-dependent output](output-formats.md#temperature-dependent-dat)

#### Parity projection

`project=evenQ` or `oddQ` in `QS` selects the parity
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

#### Spin response in `QSTZ` and `QSZTZ`

In `QSTZ` declare the local spin with `mtTripletOp` and request it in `spect`, e.g. with
`fdm=true` or `fdmmats=true`. With the usual normalization of `mtTripletOp`
the response is that of one Cartesian component, not the sum over
three components. The bosonic zero-frequency Matsubara Green function is
minus the static susceptibility when the mean spin vanishes. `specchit`
accepts the same pairs, with the same normalization, and gives $T\chi(T)$ of the local spin shell by shell. It
does not need `fdm`.

In `QSZTZ` the longitudinal response is that of a singlet $S_z$ in `specs`. `nrginit++` provides
`SZd`; for `nrginit` declare the operator with `mtSingletOp`. For the transverse response request the
[ladder operators](nrginit-legacy.md#transverse-spin-operators) in `ops` and their
same-name pairs in `spect`, or in `specchit` for shell susceptibilities.

#### Skipping absent transfers of doublets

With `doublet_transfer_mask=true`, `QSTZ` and `QSZTZ` recalculate each doublet operator only for
the transfers of quantum numbers (bra minus ket) that occur in its seed. The default `false` calculates all of them.
The solver reads the transfers of each named operator from the exactly nonzero seed matrix elements in `data`;
there is no amplitude cutoff. The setting does not require a new `data`.

- `QSTZ`: the transfer is the difference of $T_z$. An operator with the transfers
  0 and +1 skips only −1. Both reduced-spin branches are kept for each
  allowed transfer, even if an individual seed block is zero.
- `QSZTZ`: the transfer is the pair of the differences of $2S_z$ and $T_z$. For example,
  a sum of spin-up creation at $T_z=0$ and spin-down creation at
  $T_z=+1$ retains `(+1,0)` and `(-1,+1)`, not all four combinations of those
  spin and orbital labels. For an operator with all six pairs nothing is skipped.

The seed matrices used with `calc0`, triplets and the Wilson-chain operators are not affected. The solver calculates all
transfers in spite of the setting with `h5ops`, `checksumrules`, the `log`
letters `f`, `r`, or `R`, and nonempty `specgt`, `speci1t`, or `speci2t`,
where stored zero blocks can affect diagnostic output
or which temperature rows are written.

### Temperature And Chain Length

`finite`, `dmnrg` and `cfs`, including their variants, use Boltzmann factors at the temperature `T` with the
states of a single shell: each shell in turn for `finite`, the last one for the others. The states with
excitation energies of the order of $T$ must be present in the last shell. If $\omega_N\ll T$ they were
already discarded, and the density matrix is wrong. Set `Tmin_ratio` between 0.5 and 1 for these algorithms. In FDM each shell contributes with its own weight, and
the chain can extend below $T$. If $\omega_N\gg T$ the chain is too short for all algorithms. `nrg` prints a warning if spectra or `fdmexpv` are
requested and $\omega_N>5\thinspace T$, and for `finite`, `dmnrg` and `cfs` also if $\omega_N<T/5$.

Example: Anderson model with $U=0.5$, $\Gamma=0.1$, $\delta=0.05$, $T=0.02$, $\Lambda=2$, `keepenergy=10`. The
table gives the weight of the spin response `sigma_d-sigma_d` at $\omega>0$.

| `Tmin_ratio` | $\omega_N/T$ | FT | DM-NRG | CFS | FDM |
| --- | --- | --- | --- | --- | --- |
| 1 | 1.13 | 0.1395 | 0.1394 | 0.1410 | 0.1410 |
| 0.5 | 0.56 | 0.1373 | 0.1377 | 0.1429 | 0.1424 |
| 0.1 | 0.14 | 0.1215 | 0.1502 | 0.1656 | 0.1433 |

The integrated weight of the CFS spectrum of `A_d-A_d` is exactly 1 in all three cases and does not reveal the error.

### Quench Parameters

Compute $O(t)$ for each singlet in `ops`, except global operators,
after a change of Hamiltonian (two runs) or a
[local operator quench](tdnrg.md#local-operator-quenches) (one run).

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `tdnrg` | string | empty | `initial` for the run with $H_i$, `final` for the run with $H_f$. Both need `seed.vec` from `nrginit++` or `instantiate --seed-vectors`. `local` applies an operator at $t=0$ and evolves with the same Hamiltonian. All three modes calculate density matrices and keep all states of the last shell. |
| `tdnrg_initial` | string | empty | `tdnrg=final`: the checkpoint directory of the initial run. |
| `tdnrg_state` | string | `ground` | `tdnrg=local` only. `ground` mixes the final shell's ground states equally within `grouptol`; `thermal` uses the full density matrix at `T`. |
| `tdnrg_apply` | string | empty | Required for `tdnrg=local` only. Local operator $A$ in $A\rho A^\dagger/\langle A^\dagger A\rangle$, e.g. `P1`, `A_d-u` or `adjoint:A_d-d` (`QSZ`). Include the seed name (`P1` or `A_d`) in `ops`. `1` selects the identity. |
| `tdnrg_tmin`, `tdnrg_tmax` | number | `0.1`, `0` | Time range of `tdnrg_*.dat`, in units of $\hbar/\text{energy unit}$. `tdnrg_tmax=0` means $100/\omega_{N}$ of the last shell. |
| `tdnrg_ppd` | integer | `20` | Output times per decade. |
| `tdnrg_bins` | integer | `1000` | Bins per decade (at least 10) for singlet frequencies and for the distance of signed work from the nearer of zero and $\Delta E_0$. The phase error of a frequency displaced by $\delta\omega$ is $t\thinspace\delta\omega$. |
| `tdnrg_work` | boolean | `false` | In `tdnrg=final`, compute the [work distribution and Loschmidt echo](tdnrg.md#work-distribution-and-loschmidt-echo) from the thermal initial state. Writes `tdnrg_work.bin` and `tdnrg_echo.dat`; no `ops` required. Uses `tdnrg_bins` and the time mesh below. Transitions between the discarded states of all pairs of shells are resolved. |
| `tdnrg_alpha` | number | `0` | Damping $e^{-\alpha\thinspace\omega_m t}$ of the oscillating terms of shell $m$ in `tdnrg_<op>.dat`, with $\omega_m$ the energy scale of the shell (Anders and Schiller 2006, Eq. 42). It imitates the continuum of the bath, but it also damps physical oscillations. The static part and $O(0)$ are not changed, and the weights in `tdnrg_*.bin` and the Loschmidt echo are undamped. |
| `tdnrg_spec` | string | empty | Spectral functions $A(\omega,t)$ after the quench, for $t>0$: correlators of doublet operators, named as in `specd` (e.g. `A_d-A_d`; per spin, e.g. `A_d-A_d-u`, for symmetry types with a field). Written to `tdnrg_spec_<name>.bin` ([formalism](tdnrg.md#spectral-function-after-the-quench)). |
| `tdnrg_spec_bins` | integer | `100` | Bins per decade of `tdnrg_spec_<name>.bin`, both in the excitation energy and in the frequency of the time dependence (10 to $10^6$). The phase error of a cell grows as $t\thinspace\lvert\Omega\rvert$ times the relative bin width. |

The `tdnrg=initial` run needs `nrg --checkpoint-dir DIR` with `resume=true`; it
computes the full density matrix at `T` and leaves its eigenvectors and density
matrices in `DIR`. A local preparation needs no `seed.vec` or second run
and excludes `tdnrg_initial` and `tdnrg_work`. Real and complex calculations are supported, but not
`project`, `floquet`, `substeps`, `lastalloverride=true` or the eigensolvers `dsyevr` and `zheevr`.

The output times are $t=0$ and a logarithmic mesh from `tdnrg_tmin` to `tdnrg_tmax`. If `tdnrg_tmax` is smaller than
`tdnrg_tmin`, only $t=0$ and `tdnrg_tmin` are written. The temperature of $O(t)$, of the work distribution and of
$A(\omega,t)$ is that of the [initial run](tdnrg.md#running-a-quench).

### Square-Root FDM

For transitions from a discarded state to the kept space, conventional
FDM uses $P_k\rho$, where $P_k$ projects onto a kept energy and $\rho$
is the reduced density matrix. The experimental fermionic contraction
(`fdm_sqrt=true`) replaces this product with
$\sqrt{\rho}\thinspace P_k\sqrt{\rho}$.

> **Warning: `fdm_sqrt=true` can create spurious electron peaks and
> self-energy poles.** Positive residues and correct normalization
> can coexist with [large low-energy errors](fdm-sqrt.md#a-positive-peak-inside-an-empty-interval).

Here $\sqrt{\rho}$ is the positive Hermitian square root of each block. Summing over $k$ preserves the integrated weights.
When $\rho$ mixes states with different energies, the redistribution
can change higher moments and Matsubara correlators.

This setting affects fermionic `FDM`, `FDMgt`, `FDMls` and `FDMmats`.
Bosonic correlators, thermodynamics and expectation values do not depend on it. A change requires a new run of `nrg`; saved bins
cannot be converted.

For the self-energy from [discrete poles](solver-workflow.md#discrete-pole-expansion) (full IFG),
the square root gives positive semidefinite joint residues in exact
arithmetic before trimming. Keep `discard_immediately=0` and `discard_trim=0`.
These are the defaults for the entire run with `fdm_sqrt=true`; explicit
values take precedence. Trimming entries independently can destroy
positivity. Even with zero trimming, [underflow](fdm-sqrt.md#underflow-in-saved-residues)
can cause extraction to fail. Check the saved residues and compare weak
lines with independent results at several values of `keepenergy` and `z`.

### Broadening And Execution Control

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `broaden_max` | number | `10*bandrescale` | Largest frequency on the broadening mesh, in the [unit of energy](#energy-units). An explicit value is not multiplied by `bandrescale`. Spectral weight beyond it is missing in the `.dat` files. Set it to several times the largest of the half-bandwidth, `U` and the level energies. |
| `broaden_min` | number | `-99` | Smallest frequency on the broadening mesh; a nonpositive value selects `broaden_min_ratio` times the scale of the last shell, but at most $T/10$. |
| `broaden_min_ratio` | number | `3.0` | Multiplier for the automatic `broaden_min`. If it is set, the limit $T/10$ does not apply. |
| `broaden_ratio` | number | `1.05` | Ratio of consecutive points of the geometric mesh; must be finite and greater than `1`. |
| `alpha` | number | `0.3` | Width of the log-Gaussian, see [the choice of `alpha`](#choosing-alpha); must be positive when used. |
| `omega0` | number | `-1.0` | Frequency $\omega_0$ below which the broadening changes from logarithmic to Gaussian, see [the choice of `omega0`](#choosing-omega0). Negative selects `omega0_ratio*T`, while zero is invalid when broadening is used. |
| `omega0_ratio` | number | `1.0` | Ratio $\omega_0/T$ used by the automatic `omega0`. |
| `diagth` | integer | `1` | Threads for the application OpenMP loop over independent diagonalizations. Used only in a build with [application OpenMP](parallelism.md#application-openmp) and with `diag_mode=OpenMP`; separate from the threads of the BLAS library. |
| `taskth` | nonnegative integer | `1` | Threads for the application OpenMP loops over operators (recalculation), subspaces (DM-NRG and FDM density matrices), and spectra; BLAS/LAPACK runs single-threaded inside these loops. Ignored without application OpenMP and with `mult=cuda`. Results do not depend on `taskth`. |
| `substeps` | boolean | `false` | [Interleaved diagonalization](#interleaved-diagonalization): add the channels of a Wilson site one at a time. |
| `strategy` | string | `kept` | Calculate the operator matrices for the `kept` states or for `all` states. Other values are errors. CFS and FDM use all states in the backward sweep. The averages in `custom` are [over the same states](output-formats.md#expectation-values-custom). |
| `Ninit` | nonnegative integer | `0` | Highest Wilson site included in the seed problem; must be below `Nmax` from `data`. |
| `reim` | boolean | `false` | Add an imaginary column for real-frequency and temperature-dependent spectra. Matsubara text always includes both components. **With the default, the imaginary part of a complex spectrum is lost**: set `reim=true` for a pair of different operators in a complex calculation (`options=COMPLEX`). |
| `clip_tol_imag` | number | `1e-10` | Imaginary values smaller than this fraction of the real part are written as zero in text output; must be nonnegative. |

**Checks.** If broadened spectra are requested, invalid values such as `broaden_ratio=1`, `omega0=0` or `broaden_min` larger than `broaden_max` stop `nrg` before the calculation. The binning
parameters `bins`, `emin` and `emax` are checked at the beginning of the sweep that calculates the spectra. An unsuitable but valid width cannot be corrected afterwards: for long
calculations set `savebins=true` as well, and broaden the saved bins with [`broaden`](tools.md#broaden).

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
- **Area.** The kernel does not conserve the weight of peaks below about $3\omega_0$. Narrow structures of this width violate sum rules by
  [up to 34 % for $\alpha=0.3$ and 40 % for $\alpha=0.1$](https://github.com/rokzitko/nrgljubljana/blob/master/tools/broaden/README.md#area-of-a-peak-in-the-default-mode), although the bins fulfil them.
- For $T$ far below all physical scales (a zero-temperature spectrum) the choice
  affects only the lowest frequencies, where the spectral function of a Fermi
  liquid is constant.

The program [`broaden`](tools.md#broaden) for saved bins also uses $\omega_0=T$. With a second
convolution with a kernel of width $\sim T$ (`-x` or `-f`) its default is $\omega_0=10^{-9}T$.
Another ratio $\omega_0/T$ is given as the last argument, e.g.
`broaden name.bin 4 0.25 0.001 0.5` for $\omega_0=T/2=0.0005$.

### Choosing `alpha`

Above $\omega_0$ the kernel smears every feature at $\omega$ that is narrower than $\alpha\lvert\omega\rvert$, and it lowers the Kondo
resonance if `alpha` is too large. If `alpha` is too small, the discrete transitions remain visible as oscillations.
A constant spectral function sampled by peaks with the spacing $s$ in $\ln\lvert\omega\rvert$ acquires oscillations with the relative
amplitude $2\exp[-(\pi\alpha/s)^2]$. With one peak per factor $\Lambda$ and $N_z$ equally spaced values of `z`, $s=\ln\Lambda/N_z$. For the default
`alpha=0.3` the amplitude is

| $\Lambda$ | $N_z=1$ | $N_z=2$ | $N_z=4$ |
| --- | --- | --- | --- |
| 2 | 31 % | 0.12 % | below $10^{-12}$ |
| 3 | 96 % | 11 % | $1.5\times10^{-5}$ |

This is an estimate: a shell has several transitions with different weights, and their positions depend on the truncation. Decrease
`alpha` together with $1/N_z$, and check that no new structure appears that depends on the set of `z` values. For the error of the
broadened spectrum see [Žitko (2011)](#how-the-number-of-states-is-determined). The width in the tool `broaden` after
[adaptive broadening](adaptive-broadening.md) has a different definition.

### Interleaved Diagonalization

With `substeps=true` the solver adds the $K$ channels of a Wilson site one after the other, with four states in each step, instead of all
$4^K$ states in one step. It is implemented for `QS`, `QSZ`, `SPSU2`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `NONE`, and `U1`,
including spin-polarized chains (`polarized=true`) for all but `QS` and `SPSU2`. Other symmetry
types, and channel mixing (`rungs` in `QS` or `QSZ`) or spin mixing (`pol2x2` in `U1`), are rejected when `data` is read.

Set `Ninit=0`: `nrginit++` requires it, and `nrg` for several channels with a scalar chain. Give the number of physical Wilson
sites, not of substeps, in `Nmax`. At substep $N$ (zero-based) the active channel is
$N\bmod K$ and the added Wilson site has the index $1+\lfloor N/K\rfloor$. In the global operators the charge of a channel changes only
in its own substeps, and the staggered sign of the transverse isospin changes once per physical site.

### Spectral Binning, Patching, And Formatting

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `dumpannotated` | nonnegative integer | `0` | Write at least this many low-energy states per iteration to [`annotated.dat`](output-formats.md#annotateddat). |
| `dumpabs` | boolean | `false` | Add the accumulated ground-state energy to the energies in `annotated.dat` and `report.nrg`. Requires `dumpscaled=false`, and [a higher `dumpprecision`](output-formats.md#annotateddat) in long chains. |
| `dumpscaled` | boolean | `true` | Write the energies in `annotated.dat` and `report.nrg` in units of the shell scale $\omega_N$ rather than in the [unit of energy](#energy-units). No effect with `absolute=true`. |
| `dumpEscale` | number | `1.0` | Divisor applied to the energies in `annotated.dat` and `report.nrg`. |
| `dumpprecision` | nonnegative integer | `8` | Significant digits in `annotated.dat`. |
| `dumpgroups` | boolean | `true` | Group degenerate entries in `annotated.dat`. |
| `dumpflow` | nonnegative integer | `0` | Write at least this many low-energy levels per iteration to `flow.jsonl` (and the metadata to `flow.json`) for the RG flow viewer; `0` disables the output. |
| `grouptol` | number | `1e-6` | Degeneracy tolerance. For the selection of the ground space (`discarded_weight`, `entanglement_flow`, `tdnrg=local`, `impurity_entanglement`) it is an energy in [eigenvalue units](#energy-units) and must be finite and nonnegative. For grouping levels in `annotated.dat` and `flow.jsonl` it is relative: the levels $x$ and $y$ share a row if $\lvert x-y\rvert<\mathtt{grouptol}\thinspace(\lvert x\rvert+\lvert y\rvert)$ or if both are below `grouptol`. |
| `dumpdiagonal` | nonnegative integer | `0` | Print this many diagonal matrix elements of each singlet to standard output. |
| `reportdiagonal` | nonnegative integer | `0` | Write this many states per subspace to [`report.nrg`](output-formats.md#reportnrg). |
| `reportdiagonallast` | boolean | `true` | Limit `report.nrg` to the final iteration. |
| `savebins` | boolean | `false`, or `true` with adaptive broadening | Save unbroadened real-frequency spectra as binary `.bin` files, or as `.h5` files for spectra with $z$ sensitivities. An explicit `false` conflicts with `adaptive_broadening=true`. |
| `adaptive_broadening` | boolean | `false` | Calculate the derivatives of the energies with respect to $z$ and save the sensitivity bins for real-frequency FDM, CFS, and DM-NRG, see [adaptive broadening](adaptive-broadening.md). Requires `dhdz.in` from the initializer or a matching prepared run. Use [version 2](nrginit-workflow.md#matrix-chain-derivatives) with `chain_file`. Requires a static Hamiltonian and `accumulation=0`. |
| `adaptive_dz` | number | `0.0001` | Finite-difference step in $z$ for these derivatives. `nrginit++` and the spinless matrix runner require `(0, 0.25]`. |
| `broaden` | boolean | `true` | Save broadened real-frequency text spectra. With `broaden=false` and without `savebins=true` the spectra are calculated, but **no file is written**. The kernel has a fixed width also with `adaptive_broadening=true`. |
| `emin` | number | `-1.0` | Lower limit of the bins; a nonpositive value selects $\omega_N/100$ of the last shell, rounded down to a power of ten. |
| `emax` | number | `-1.0` | Upper limit of the bins; a nonpositive value selects 100 times the scale one step before the first shell, $100\sqrt\Lambda\thinspace\omega_N$ with $N=0$, rounded up to a power of ten: 1000 for $D=1$, $\Lambda=2$ and `z=1`. If a transition has a higher energy, e.g. for $U\gg D$, [the bins are extended](#accumulation-and-linear-mesh). A positive `emax` is a fixed limit. |
| `bins` | positive integer | `1000` | Spectral bins per energy decade; zero is rejected when binning is used. |
| `accumulation` | number | `0.0` | Shift the accumulation points of the logarithmic bins away from zero. [Requires `linstep>0`](#accumulation-and-linear-mesh). |
| `linstep` | number | `0` | Width of the linear bins between zero and `accumulation`. |
| `discard_trim` | number | `1e-16` | Relative [threshold](#peak-trimming) for bins in the final spectrum. Defaults to zero with `fdm_sqrt=true`. |
| `discard_immediately` | number | `1e-16` | Relative [threshold](#peak-trimming) for single transitions before binning. Defaults to zero with `fdm_sqrt=true`. |
| `goodE` | number | `2.0` | Lower edge of an interior FT/DM-NRG [patching window](#patching) in units of the scale $\omega_N$, also with `absolute=true`. |
| `NN1` | boolean | `false` | Use N/N+1 rather than N/N+2 patching. |
| `NN2even` | boolean | `true` | Use the shells with even zero-based index (odd iteration number in the log) for N/N+2 patching. |
| `NN2avg` | boolean | `false` | Average even and odd N/N+2 results. |
| `NNtanh` | number | `0.0` | A positive value selects a smooth tanh patching window, any other the linear one. Positive values near zero approach the linear window. |
| `width_td` | integer | `16` | Minimum column width in `td` and `tdfdm`. |
| `width_custom` | integer | `16` | Minimum column width in `custom` and `customfdm`. |
| `prec_td` | integer | `10` | Significant digits in `td` and `tdfdm`. |
| `prec_custom` | integer | `10` | Significant digits in custom expectation-value output. |
| `prec_xy` | integer | `10` | Significant digits in spectral text output. |

A longer number exceeds the column width: parse the files as
whitespace-separated text.

#### Accumulation And Linear Mesh

`accumulation` shifts the accumulation point of the logarithmic bins away from `omega=0` to $\pm a$, usually the
gap edge. A positive `linstep` adds linear bins at $\lvert\omega\rvert \lt a$. This
resolves sharp sub-gap features, such as Andreev or Shiba
bound-state peaks in superconducting calculations (Hecht, Weichselbaum,
von Delft & Bulla 2008).

**Set `linstep` together with `accumulation`**, smaller than the
required resolution. `nrg` stops if `accumulation` is positive and `linstep` is not, because without linear bins between zero and $a$ the weight of a bound state
would be divided between $\omega\approx0$ and $\omega\approx a$, which gives two false peaks. The setting affects only the bins. The `.dat`
file of `nrg` is broadened with the ordinary kernel centered at $\omega=0$; for a sharp gap edge use
`savebins=true` and [`broaden -a`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/broaden/README.md).

**Weight outside the bins.** The standard
grid rounds its endpoints out to whole decades. Weights below `emin`,
including exact zero, go to the innermost bin on the appropriate side
(the positive side for zero). At high energies the grid is extended by whole decades, for each
sign separately, up to the highest excitation energy of the transitions that
pass `discard_immediately`. The other bins do not change.
With an explicit `emax` the grid is not extended, and the weights beyond it go to its
outermost bin, which falsifies the moments and the real part of the Green function.

With `accumulation>0` the grid is extended in the same way, but weights below the constructed grid, and
above it with an explicit `emax`, are discarded. Its smallest representative energy is strictly positive, so
this also discards exact zero. In `fdmgt`, `fdmls`, `cfsgt` and `cfsls` spectra of bosonic operators this is
the entire elastic part.

A transition between two bins contributes to both, linearly in $\ln\lvert\omega\rvert$ on the standard grid and linearly in $\omega$ with
`accumulation>0`. This conserves the weight. The first moment is conserved exactly in the second case and approximately in the first.

#### Peak Trimming

A bin is written if its weight is at least `discard_trim` times the distance to the
next bin; the outermost bin of each sign is always written, even if its weight is zero. A transition with energy
$E$ is dropped before binning if its weight is smaller than `discard_immediately` times $\lvert E\rvert$.
With `discard_trim=0` all bins are written, including the empty ones. If the total weight removed exceeds $10^{-8}$, the solver
prints `WARNING: we are probably discarding too much weight!`. The thresholds are relative because spectral density is weight per frequency interval.
The removed weight is missing in the zeroth moment reported in the spectral
summary (see [Output formats](output-formats.md)).

#### Patching

FT and DM-NRG combine shells according to the magnitude of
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
kept, because FT and DM-NRG sum over the kept states of the shell only, also with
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

Real-frequency spectra use the bin centers. `finitemats` and `dmnrgmats`
weight each unbroadened transition before evaluating the Matsubara sum.
When no state was truncated, the Matsubara result is the final finite-chain
Lehmann sum. With truncation, patching is an approximation and need not
preserve the exact spectral moments.

### Logging, Diagnostics, HDF5, And Compatibility

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `log` | string | empty | Letters selecting diagnostic messages, see the [table below](#letters-of-log). |
| `logall` | boolean | `false` | Enable all letters of `log`. |
| `silent` | boolean | `false` | Omit the coefficients, the total energy and the expectation values of each iteration from the output. The parameters, `Cmax`, `Kept`, timings and spectral sums remain. |
| `done` | boolean | `true` | Create the file `DONE` at the end of a successful calculation. |
| `calc0` | boolean | `true` | Calculate observables for the seed iteration, the first row of `td` and `custom`. |
| `lastall` | boolean | `false` | Keep all states of the last shell, in any calculation. CFS, FDM and `tdnrg` do this automatically, `finite` and `dmnrg` do not. Takes precedence over `lastalloverride`. |
| `lastalloverride` | boolean | `false` | CFS and FDM do not keep all states of the last shell automatically. **Warning:** truncating the last shell can violate [CFS spectral sum rules](#algorithms). |
| `dumpsubspaces` | boolean | `false` | Write `subspaces.dat`. |
| `dump_f` | boolean | `false` | Print the irreducible matrix elements of the Wilson-chain operators `f` after each iteration of the forward sweep except the last. |
| `dumpenergies` | boolean | `false` | Write all diagonalized energies to `energies.nrg`. |
| `dumpcorr` | boolean | `false` | Add the energies after the `fixeps` correction to `energies.nrg`; requires `dumpenergies`. |
| `dumpcrit` | boolean | `false` | Add truncation criteria to `energies.nrg`; requires `dumpenergies`. |
| `dumpstates` | boolean | `false` | Write the energies and all computed eigenvectors to `states.nrg`. |
| `dumpenergiesunscaled` | boolean | `false` | Convert the energies in `energies.nrg` and `states.nrg` from shell units to the [unit of energy](#energy-units). |
| `dumpabsenergies` | boolean | `false` | Write `absolute_energies.dat`. |
| `removefiles` | boolean | `true` | Remove temporary files as soon as they have been read. With `false` they stay until the end of the run, when the temporary workdir is deleted in any case. To keep them use [`resume=true` with `--checkpoint-dir`](#checkpoints-and-restart). |
| `resume` | boolean | `false` | Save a checkpoint after each iteration and continue an interrupted run, see [checkpoints](#checkpoints-and-restart). Requires `nrg --checkpoint-dir DIR`. |
| `checksumrules` | boolean | `false` | Report operator sum rules during the forward NRG sweep. |
| `discarded_weight` | boolean | `false` | Estimate the truncation error from reduced density matrices (Weichselbaum 2011) after the NRG sweep and write `discarded_weight.dat`. Stores the eigenvectors of all shells in the workdir, but does not start a DM-NRG sweep. Not available for symplectic symmetry types. |
| `discarded_weight_n0` | positive integer | `6` | Number of later shells traced out. Use $n_0 \gtrsim \lceil \ln M_K / \ln d \rceil$ ($M_K$ kept states, $d$ states per site); a warning reports shells where the kept space exceeds the rank bound $g d^{n_0}$. |
| `discarded_weight_chi` | number in $(0,1)$ | `0.05` | Window of the highest kept energies, $E_r \ge (1-\chi) \max E_r$, over which the weights are averaged. |
| `entanglement_flow` | nonnegative integer | `0` | Write at least this many entanglement levels $-\ln\rho_r$ per shell of the reduced density matrices $\rho^{[n;n_0]}$ (`discarded_weight_n0`) to `entanglement/flow.json` and `entanglement/flow.jsonl` for the RG flow viewer; `0` disables the output. Runs the sweep of `discarded_weight` even if this is `false`. Not available for symplectic symmetry types. |
| `td_truncation` | boolean | `false` | Estimate the truncation error of the shell thermodynamics `td` and write `td_truncation.dat`: the multiplets discarded at shell $N-1$ are restored approximately in the partition function of shell $N$. |
| `absolute` | boolean | `false` | Do not rescale the energies by $\omega_N$. Requires `data_has_rescaled_energies=false` in both programs. |
| `data_has_rescaled_energies` | boolean | `true` | The seed energies in `data` are in units of the shell scale; set it to `false` for the initializer and for `nrg` if `absolute=true`. |
| `diag_mode` | string | `default` | Distribution of the diagonalizations: `default`, `MPI`, `OpenMP`, or `serial`, case-sensitive. `default` selects [MPI](parallelism.md#mpi) if there is more than one rank. |
| `h5raw` | boolean | `false` | Write [`raw.h5`](hdf5-output.md) and, with a density-matrix sweep, `raw-dm.h5`. **The other `h5` switches have no effect without it.** |
| `h5all` | boolean | `false` | Store HDF5 data at every iteration. Also stores the seed with its operators and eigenvectors, independently of `h5ops` and `h5vectors`. |
| `h5last` | boolean | `true` | Store HDF5 data at the final iteration. |
| `h5ham` | boolean | `false` | Include Hamiltonian matrices in HDF5 output. |
| `h5ops` | boolean | `false` | Include the operator matrices of each stored iteration in HDF5 output. |
| `h5vectors` | boolean | `false` | Include the eigenvectors of each stored iteration in HDF5 output. |
| `h5U` | boolean | `false` | Include block transformation matrices in HDF5 output. |
| `h5struct` | boolean | `false` | Include ancestor/subspace structure in HDF5 output. |
| `project` | string | empty | [Parity of the thermal ensemble](#parity-projection): `evenQ` or `oddQ` in `QS`, `even` or `odd` in `SPSU2`. Empty or `trivial` selects no parity. |

#### Letters of `log`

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

Common combinations are `@0` for the program flow, `is` for
matrix construction, `eAt` for diagonalization, and `fr` for
the recalculation of the operators. The letters `f` and `F` act only in the forward NRG sweep. The text is meant for reading, not
for processing by other programs. C++ programs that call the solver can write it
[to a file](solver-workflow.md#log-files).

### Checkpoints And Restart

With `resume=true` an interrupted run can be continued. Set it before the first invocation and use
the same directory each time:

```sh
nrg --checkpoint-dir /scratch/my-calculation
```

`nrg` creates the directory if necessary, locks it while it runs, and never removes it, not even after a successful run and
with `removefiles=true`. Delete the directory when it is no longer needed. `--checkpoint-dir` with `resume=false` is an error.

After a restart `nrg` reads the completed iterations, which must form a contiguous sequence beginning at `Ninit`, and continues with the
next one. All result files are written again from the beginning.

Checkpoints can only complete an interrupted run. They cannot be used to add spectra or
another temperature. Restart requires the same build and matching 64-bit
hashes of `param` and `data`, which include every byte: after a change of a comment, of `log`, of `T` or of an
output option the run stops with `Checkpoint DIR/unitary0 is incompatible with the current calculation`.
With `tri=cpp` and automatic Lanczos precision, the resulting number of bits must also be the same.

Density matrices are reused only if all iterations of the forward sweep were completed and `project` selects no parity. See
[State and persistence](state-and-persistence.md#workdir-owned-state) for the checks of the files.

### Eigensolvers And Backends

`diag=default` selects `dsyevd` for real data and `zheevd` for complex data.
Real-data choices are `dsyev`, `dsyevd`, `dsyevr`, `cuda`, and `cuda_dsyevd`.
Complex-data choices are `zheev`, `zheevd`, `zheevr`, `cuda`, and
`cuda_zheevd`. CUDA choices require a CUDA-enabled build and a usable device.

The name is case-sensitive. A misspelled name, a real routine with complex data or a complex one with real data stops the run
before the first iteration, and the message lists the possible values. For example, `param` with `diag=dsyevd` fails after `options=COMPLEX` is added. `diag=default` is correct in both cases. Only with
[`chain_file`](matrix-wilson-chains.md) are the names of the real routines replaced by those of the corresponding complex ones.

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
`diagratio` of the eigenpairs, or all kept states if
there are more. For `discarded_weight` and `entanglement_flow` the solver
also computes all eigenvectors within `grouptol` of the ground state on
shells that initialize the backward trace. These extra vectors do not
raise the truncation cutoff. The thermodynamics in `td` use all eigenvalues from the first
pass, so they are the same as with full diagonalization. CFS, FDM, and
Floquet calculations require `diagratio=1`. [Floquet truncation](floquet-truncation.md) describes the sequence of
steps in Floquet calculations.

## Settings That Require Another Setting

The following settings have no effect unless a second one is set. No message is printed.

| Setting | Requires |
| --- | --- |
| `h5all`, `h5last`, `h5ham`, `h5ops`, `h5vectors`, `h5U`, `h5struct` | `h5raw=true` |
| `keepmin` | `keepenergy>0` |
| `safeguardmax` | `safeguard>0` |
| `diagratio` | `diag=dsyevr` or `zheevr` |
| `diagth` | build with application OpenMP and `diag_mode=OpenMP` |
| `cuda_min_dim` | `diag=cuda`, `cuda_dsyevd` or `cuda_zheevd` |
| `dumpcorr`, `dumpcrit` | `dumpenergies=true` |
| `dumpscaled`, `dumpabs`, `dumpEscale` | `dumpannotated>0` or `reportdiagonal>0`; no effect on `flow.jsonl` |
| `dumpprecision`, `dumpgroups` | `dumpannotated>0`; no effect on `flow.jsonl` |
| `reportdiagonallast` | `reportdiagonal>0` |
| `linstep` | `accumulation>0` |
| `tridiag_method`, `preccpp` in `nrg` | `tri=cpp` |
| `reim`, `savebins`, `broaden` and the binning and broadening parameters | a list of spectra and an algorithm |

## References

Papers cited on this page and on the pages that link to this list. For
applications see [Research using NRG Ljubljana](publications.md).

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
