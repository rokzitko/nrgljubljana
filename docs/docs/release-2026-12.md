# NRG Ljubljana 2026.12

These notes describe the changes since version 2026.09. For the earlier
releases of this year see
[2026.09](https://github.com/rokzitko/nrgljubljana/blob/master/WHATS_NEW_2026.md).
Read [changed conventions](#changed-conventions-and-corrected-results) before
you repeat an older calculation with this version. [`paramupdate`](tools.md#paramupdate-old-param-files)
adapts old `param` files and lists the settings that need a decision.

## Model initialization without Mathematica

The C++ initializer `nrginit++` prepares the input of the solver for most models
without Mathematica, which was required until now. It constructs the symmetry-adapted basis,
diagonalizes the initial Hamiltonian, evaluates the requested operator
matrices, calculates the Wilson chain, and writes `data` for `nrg`.

Run `nrginit++ && nrg` in a calculation directory with `param`; see the
[first calculation](getting-started.md#first-end-to-end-calculation).

- **Built-in models and baths.** Anderson and Kondo
  models, multiple impurities and channels, spinless models, spin-polarized
  and superconducting bands, and local phonons. Selected configurations
  also accept tabulated baths, a density given by a Wolfram expression, or
  imported Wilson coefficients.
- **Your own models and operators.** `model.m` and `modeloperators.m` keep the syntax of the Wolfram Language and
  SNEG. `nrginit++` evaluates functions, patterns and replacement rules, lists and
  matrices, scalar
  and matrix hopping, pairing, number and spin operators, currents,
  projectors, `Simplify` based on anticommutation, and phonon operators.
- **Observables and basis options.** Among them
  `sigma_a`, `pair_a`, `neven`, `nodd`, the displacement and occupation projectors of a phonon mode, and phonon-dressed
  fermions; bases with restricted occupancy, neutral spin
  and orbital states, and selected basis hooks; Floquet models with one drive frequency and `SPU1`.
- **Templates.** `nrginit++` generates templates for the
  Anderson model in QS and for supported local QS and SPSU2 models;
  `instantiate` evaluates them for new parameters.

The Mathematica initializer `nrginit` remains available for models and basis transformations
outside this subset. The two initializers do not accept exactly the same input, and in some cases
`nrginit` ignores an invalid setting that `nrginit++` refuses. See
[differences between `nrginit` and `nrginit++`](nrginit-differences.md) and, for the supported combinations
of symmetry, bath, and model, the [model initialization guide](nrginit-workflow.md).

## Changed conventions and corrected results

- **Matsubara functions of `finitemats` and `dmnrgmats`.** Version 2026.09 added the contributions of all shells without the patching window, so
  the functions in `spec_FTmats_*`, `spec_DMNRGmats_*` and the corresponding `corr_*` and `spin_*` files were too large, by a factor of 10–15 in a
  typical calculation. The transitions of each shell are now weighted with the window. `fdmmats` was not affected.
  [Matsubara files](output-formats.md#matsubara-dat)
- **`cfs` for bosonic correlators.** The terms from all shells except the last one had the wrong sign in the spin, charge and other
  commutator spectra calculated with `cfs`. Spectra of electron operators from `cfs` do not change. `cfsgt` and `cfsls` contained each other's terms from these
  shells, for bosonic and fermionic operators. `fdm` was not affected.
  [Operator order and sign](output-formats.md#operator-order-and-spectral-sign)
- **Patched spectra at low and high frequencies.** `finite` and `dmnrg` omitted the weight below the window of the last shell and above the
  window of the first shell. In an Anderson model with $T$ close to the scale of the last shell the spin spectrum contained about half of the weight, and
  the spectral function of the impurity 3–6 % too little. With `absolute=true` the window did not follow the scale of the shell, and
  the spectra could be empty. [Patching](parameter-reference.md#patching)
- **`fdmexpv` on later shells.** For `fdmexpvn` after the start of the truncation, `customfdm` did not include the discarded states, so that
  even $\langle I\rangle$ was lower than 1. The error is large if $T$ is higher than the scale of the shell `fdmexpvn`. Results with the previous
  default `fdmexpvn=0` are correct if no states are discarded on that shell. [`customfdm`](output-formats.md#customfdm)
- **Parity projection.** With `project`, spectra of electron operators were zero, and the environment of the discarded states contained both parities.
  [Parity projection](parameter-reference.md#parity-projection)
- **`ISO2LR`.** The parities of the subspaces were combined incorrectly, and all results were wrong. Repeat calculations with this symmetry type.
- **Spin spectra in `ISO`, `ISO2`, `ISOSZ` and their mirror variants.** `spect` omitted the multiplicities of the isospin and the spin.
  In `QST` the orbital spectra `specot` omitted the multiplicity of the spin. Repeat these calculations; the error is not a constant factor.
- **Charge operators in `SL` and `SL3`.** `N1`, `N2` and `N3` stopped the calculation in `SL` with three channels, and `Qtot` in `SL3` was wrong.
- **`bandrescale` and imported coefficient tables.** With `band=manual` or
  `tri=manual` the initializers take `xi`, `zeta`, `theta`, `xiR`, `zetaR`,
  `scdelta` and `sckappa` in the energy units of the calculation, exactly as
  `nrgchain` and `mixchain` write them. Earlier versions of `nrginit`
  multiplied them by `bandrescale` once more. Results for `bandrescale=1` do
  not change. For `bandrescale=D` with $D\ne1$, tables written by hand in units of the
  half-bandwidth must be multiplied by $D$, and `Gamma` must no longer contain
  a compensating factor $1/D$. [Imported coefficient tables](initializer-parameters.md#imported-coefficient-tables)
- **`Gamma1`, `Gamma2`, `Gamma3`.** The hybridizations of the individual channels
  in `[extra]` are multiplied by `bandrescale` in the same way as `Gamma`, so
  all of them are in the energy units of the calculation. Earlier versions omitted the
  factor, which made these hybridizations too small by $1/D$.
- **Symplectic Kondo and Anderson models.** `instantiate` multiplies exchange
  constants by the correction factor $A_\Lambda$ of the Yoshida discretization, and hoppings by
  $\sqrt{A_\Lambda}$, as the other initializers do. The values in `param`
  are the physical ones. Development versions omitted the factor: to
  reproduce their results with `discretization=Y`, divide the exchange constants by $A_\Lambda$.
  [Couplings to the bath](sp2k-impurities.md#couplings-to-the-bath-and-the-discretization)
- **Total observables of three or more impurity orbitals.** In `nrginit++` the
  operators `ntotUP`, `ntotDO`, their squares and `SZtot` sum over all impurity
  orbitals, like `ntot`. Development versions included at most two orbitals.
  [Native observables](native-observables.md)
- **Default truncation.** Without `keep` and `keepenergy` in `param`, `nrg` keeps the states up to `keepenergy=10`, at most
  `keep=10000` multiplets. Earlier versions kept 100 multiplets, for $\Lambda=2$ and one channel
  up to 3–5 $\omega_N$. This gave an entropy too small by about 20 % and broadened FT and DM-NRG spectra that lost half of the
  spectral weight. If only `keep` is set, the number of kept multiplets is `keep`, as before. If only `keepenergy` is set, the limit
  is now 10000 multiplets instead of 100. The solver prints a warning if `keep` limits the number of states below `keepenergy`.
  [How the number of states is determined](parameter-reference.md#how-the-number-of-states-is-determined)
- **Low frequencies in `broaden`.** The default is $\omega_0=T$, as in `nrg`, unless a second convolution is requested with `-x` or `-f`. With the
  previous default $\omega_0=10^{-9}T$ the curve had narrow spurious peaks at $\lvert\omega\rvert\lesssim T$. Give the last argument `1e-9` to
  reproduce earlier curves. `BroadeningOptions` of the C++ library has the same default. [Choosing `omega0`](parameter-reference.md#choosing-omega0)
- **Range of the broadened spectra.** The default of `broaden_max` is `10*bandrescale` instead of 10. In `broaden` and `bw` the mesh extends to twice the
  highest frequency of the spectrum if this is larger than 2, the previous default of `-M`. For a half-bandwidth larger than 1 the
  curves lacked the weight at higher frequencies: with `bandrescale=50` a spectrum of `nrg` contained 39 % of the weight.
  [Broadening parameters](parameter-reference.md#broadening-and-execution-control)
- **Lowest frequency of the broadened spectra.** The mesh of the `.dat` files extends down to $T/10$ or lower. With the previous default, three
  times the scale of the last shell, the spectra of chains that end at $T$ started at about $4\thinspace T$ and did not contain the thermal
  region. The values at the other frequencies do not change. Set `broaden_min_ratio=3` to obtain the previous mesh.
  The mesh of `broaden` starts at $T/10$ if this is lower than $10^{-7}$, the previous default of `-m`: for $T=10^{-9}$ the
  curve contained 1 % of the weight of a peak of width $T$.
  [Broadening parameters](parameter-reference.md#broadening-and-execution-control)
- **Binning of high excitation energies.** Unless `emax` is given, the bins extend to the highest excitation energy. Earlier versions
  put all weight above about $1000D$ in the last bin, so that for $U=10^4D$ the upper Hubbard peak was at $1000D$, with wrong
  moments and a wrong real part of the Green function. Spectra without such energies do not change.
  [Weight outside the bins](parameter-reference.md#accumulation-and-linear-mesh)
- **`accumulation` without `linstep`.** `nrg` stops with an error. Earlier versions divided the weight of in-gap bound states between
  zero frequency and the frequency `accumulation`, which gave two false peaks.
  [Accumulation and linear mesh](parameter-reference.md#accumulation-and-linear-mesh)
- **`Tmin_ratio` and the chain length.** `Nmax` together with positive `T` and `Tmin_ratio` is an error; earlier versions replaced `Nmax`
  without a message. `nrg` prints a warning if the energy scale of the last shell differs from `T` by more than a factor of five and the
  requested results depend on it. [Temperature and chain length](parameter-reference.md#temperature-and-chain-length)
- **Model parameters only in `[extra]`, without default values.** `U`, `Gamma`, `delta` and `t` must be in `[extra]`, like all other parameters of the model. `nrginit`,
  `nrginit++` and `instantiate` stop if one of them is in `[param]`, or if the model contains it and it is not set. Earlier versions used
  `U=0.1`, `Gamma=0.1`, `delta=0` and `t=0` without a message; set these values to reproduce such a calculation. To adapt an existing `param`, move the four parameters to
  `[extra]`, or run [`paramupdate`](tools.md#paramupdate-old-param-files). `nrg` does not read them, so calculations with existing `data` are not affected.
  [Model parameters](initializer-parameters.md#model-and-initialization)
- **Temperature.** `T` has no default value. `nrg` stops if it is not set and a method that depends on it is enabled: the methods for spectra,
  `fdmexpv`, and TDNRG with a thermal initial state. Earlier versions used `T=0.001` without a message, which can be close to the Kondo temperature: for $U=0.5$ and
  $\Gamma=0.05$ the Kondo peak was 12 % lower than at $T\ll T_K$. Set `T=0.001` to reproduce such a calculation. `td` and `custom` do not depend on `T`.
  [Temperature](parameter-reference.md#chain-iteration-truncation-and-temperature)
- **Flat and tabulated bands.** `nrgchain`, and `instantiate` with a template of legacy `nrginit`, stop if `band` is not set. Their default was the tabulated
  hybridization function, whereas the initializers use a flat band. Add `band=asymode` to a `param` that relied on it. All these programs and the initializers also stop if `dos`
  is set for a flat band: earlier versions of the initializers ignored the table without a message if `band=asymode` was missing.
  [Values of `band`](initializer-parameters.md#values-of-band)
- **Gap edge and bulk field.** `hardgap=true` requires `boundary`, and `band=flat_with_bulk_field` requires `bulkh`. The previous default 0 gave the results of an
  ordinary band without a message. [Fields and gaps in the band](initializer-parameters.md#fields-and-gaps-in-the-band)
- **Gap of a superconducting bath.** `SPSU2` and `SPU1` require `bcsgap`, or `bcsgap1`, `bcsgap2`, … Earlier versions used a bath without pairing if it was missing.
  Set `bcsgap=0` for this case. [Fields and gaps in the band](initializer-parameters.md#fields-and-gaps-in-the-band)
- **Model.** The initializers stop if `model` is not set. Its default was `SIAM`, so a missing or misspelled line gave the Anderson model without a message.
  [Model and initialization](initializer-parameters.md#model-and-initialization)
- **Fields and gaps without effect.** The initializers and `instantiate` stop if `bcsgap` is set for a symmetry type without pairing, `globalB` or `globalh` without
  `polarized=true` or for a symmetry type that does not use it, and `bulkh` for a band other than `flat_with_bulk_field`. Earlier versions ignored these
  settings without a message. The value 0 is allowed. [Fields and gaps in the band](initializer-parameters.md#fields-and-gaps-in-the-band)
- **`Gamma` as a multiplier.** For `band=dmft` and `manual`, `Gamma` multiplies the given hybridization, and the previous default 0.1 reduced it tenfold.
  Set `Gamma=1` if the function or `theta.dat` is the physical hybridization.
  [Meaning of `Gamma`](initializer-parameters.md#meaning-of-gamma-for-each-band)
- **Tridiagonalization.** The default of `tri` and `tridiag_method` is `rkpw` instead of `old` and `lanczos`, in the initializers, `nrg`, `nrgchain` and
  `instantiate`. The method is stable in double precision, and the coefficients agree with those of the Lanczos method to about $10^{-15}$. It takes less
  than 0.1 s, compared with one minute for `Nmax=300`. Legacy `nrginit` still uses `old` for pairing and other chains that are not scalar.
  Symplectic symmetry types accept both values. [Tridiagonalization](initializer-parameters.md#tridiagonalization)
- **`fdmexpvn`.** The default is the first calculated shell, `Ninit`, instead of 0, so that `customfdm` contains the
  expectation values also for `Ninit>0`. [`customfdm`](output-formats.md#customfdm)
- **Number of intervals of the star.** Without a hard gap the default of `mMAX` in `nrgchain`, `mixchain` and `instantiate` is `max(80, 2*Nmax)`, as in the
  initializers, instead of `2*Nmax`. For $\Lambda=2$ and `Nmax=20` the last hopping coefficient changes by a relative amount of $10^{-10}$, for shorter chains by more.
  [Number of intervals](initializer-parameters.md#number-of-intervals)
- **Inconsistent settings.** `nrg` stops if spectra are requested without an
  algorithm, and if `absolute=true` is used with the default
  `data_has_rescaled_energies=true`. It prints a warning if a pair of
  operators in `specd` and the similar lists matches nothing in `data`, and if
  `fdmexpvn` lies outside the calculated shells. `nrginit` stops if `ops`
  contains a name that is not defined; earlier versions omitted the operator.
  [Inconsistent settings](parameter-reference.md#inconsistent-settings-that-run-without-an-error)
- **Averages over one period in Floquet calculations.** With `floquet=true`
  the solver also writes `customfloquet`, with averages over one period of the
  drive in which each Floquet state is counted once. The file `custom`
  contains averages with the Boltzmann weights of the quasienergies of the kept replicas.
  [Averages over one period](floquet-formalism.md#averages-over-one-period)
- **Discarded replicas in Floquet calculations.** If the truncation discarded the
  states with the lowest quasienergies and the kept ones were much higher than the
  temperature, all Boltzmann weights of the shell vanished numerically. `custom`,
  $G(T)$ and the Matsubara functions contained `nan`, the `FT` spectra
  lost spectral weight without a message, and `dmnrg` runs could stop in the test of the density matrix.
  The energies are now measured from the lowest kept state, and
  the solver prints the affected shells. Repeat finite-temperature
  spectra of earlier Floquet runs if `custom` contains `nan`.
  [What can be used](floquet-formalism.md#what-can-be-used)
- **Orbitals that are not in the model.** `nrginit` stops with an error if the Hamiltonian or an operator in `ops`
  contains an orbital that is not in the basis, for example `n_d` in the
  Kondo model, or a symbol without a value. Such requests crashed the
  Mathematica kernel, or wrote zeros or text to `data`.
  [Local model files](nrginit-differences.md#differences-in-local-model-files)
- **Terms lost at a line break.** In Mathematica a line that starts with `+` after a complete
  expression is a separate statement. Earlier versions of `nrginit` omitted
  such a term of the Hamiltonian without a message; now `nrginit` stops. Check
  local model files used with earlier versions.
  [A Hamiltonian on several lines](nrginit-differences.md#a-hamiltonian-on-several-lines)
- **Templates of `nrginit` with a flat band.** `instantiate` ignored `Gamma` and used
  $\Gamma=1/2D$ for `band=flat`. It now uses `Gamma`, the chain and the correction for
  `discretization=Y` as in direct generation, and stops if `Gamma` is
  missing. For all templates of `nrginit` it also divided the seed energies by the
  scale of the template. If `Lambda`, `z`, `bandrescale` or `discretization` differed from the
  values used to generate the template, the seed Hamiltonian was multiplied by the ratio of the
  two scales. Repeat such calculations; results of averaging over `z` with one
  template are affected too. Calculations with `data_has_rescaled_energies=false` in the template and in `param` are not.
  [Templates and the hybridization strength](nrginit-differences.md#templates-and-the-hybridization-strength)
- **Triplet operators in `QSZ` and `SPU1`.** `nrginit++` multiplies the components of an operator declared with `mtTripletOp` by $1/\sqrt3$, so that its correlator is
  that of one Cartesian component of the spin, as in `QS` and `SPSU2`. Development versions gave a value larger by a factor of three.
  [Declaring operators](native-observables.md#declaring-operators)
- **Spectra in `SL3`.** The solver calculates the fermion spectra of all three channels. Earlier versions gave zero for the
  second and third channel and for the orbitals coupled to them. Expectation values and thermodynamics do not change.
- **Exchange constants with `discretization=Y`.** In the Kondo variants `SW` and `SWU` of `nrginit` the exchange is
  calculated from the hopping at the first site, i.e. it contains `bandrescale` and the correction $A_\Lambda$. Earlier versions
  used `Gamma` without these factors. The Dzyaloshinskii–Moriya coupling `JkondoDM` contains $A_\Lambda$, like `Jkondo`.
  [Models of `nrginit++` and `nrginit`](model-catalogue.md#models-of-nrginit-and-nrginit)
- **`Himp` and `Hhyb`.** In the models `KONDO`, `ONEKONDO2CH`, `TWOKONDO`, `SIDE`, `SU4` and `SL3` these operators were zero or did not contain all
  terms. They now contain the complete Hamiltonian of the impurity and its coupling to the bath.
  [Impurity and hybridization energy](native-observables.md#impurity-and-hybridization-energy)
- **Charge operators with isospin symmetries.** `nrginit` and `nrginit++` refuse `n_d`, `P0` and other operators that are not scalars of
  the symmetry type. Earlier versions wrote wrong expectation values.
  [Occupations and charge](native-observables.md#occupations-and-charge)
- **Full density matrix in Floquet calculations.** `nrg` refuses `fdm`, `fdmgt`, `fdmls`, `fdmmats` and `fdmexpv` with `floquet=true`, because the results
  describe the outermost replica. Use `cfs` or `dmnrg`, and `customfloquet` for averages.
  [Spectral algorithms in Floquet mode](floquet-formalism.md#spectral-algorithms-in-floquet-mode)
- **Substeps.** `nrg` refuses `substeps=true` for several channels if `data` was generated with `Ninit>0`. Earlier versions
  added the sites of the seed twice, and all results were wrong.
- **Checks of the input.** Several errors that changed the results without a message now stop the programs or give a warning:
  `FSOL` tables for other values of `Lambda` or `bandrescale`, an index column in imported coefficient tables, a value of `mMAX` that is too small,
  misspelled values of `strategy`, `keepall` and `diag`, unknown names in templates evaluated with `matrix`, unknown parameters of `instantiate --sp2k-kondo`, and entries of `[extra]` that
  `nrginit++` does not use. The initializers and `nrgchain` refuse `FSOL` tables with negative values, and `nrginit` prints a warning if all matrix elements of an operator are zero.
  Messages about invalid numbers name the parameter. `nrg` stops if a result file cannot be written. It checks `alpha`, `omega0` and the mesh of the broadened spectra before the
  calculation instead of when the first spectrum is written, and prints a warning if all matrix elements of an operator in the requested spectra are zero. `nrginit++` prints a warning
  if `mtDoubletOp` declares an orbital in `SU2` or `DBLSU2`, and `kk` if the quadrature misses its tolerance.
  [Log and error messages](troubleshooting.md)
- **Representative energies.** `adapt` uses the integral method by default. The differential equation, the previous default, loses accuracy as $\Lambda^x$. In the test
  cases with a smooth $\Gamma(\omega)$ on the fixed mesh the hopping coefficients change by less than $3\times10^{-5}$; for bands with steps the last ones change by 0.4–5 %. On the adaptive mesh
  $f(30)$ changes by $2\times10^{-5}$ for $\Lambda=2$ and by 6 % for $\Lambda=2.5$. Set `f_method=ode` to reproduce earlier tables.
  [Which method to use](https://github.com/rokzitko/nrgljubljana/blob/master/tools/adapt/README.md#which-method-to-use)
- **Old `data` files.** `nrginit`, `nrginit++` and `instantiate` delete `data`,
  `seed.vec` and `dhdz.in` at the start. After a failed
  initialization `nrg` stops instead of repeating the previous calculation.
  [Files of an earlier run](nrginit-workflow.md#files-of-an-earlier-run)

## Wilson chains and spectral resolution

- `mixchain` discretizes matrix-valued hybridizations. The solver accepts
  a matrix Wilson chain through `chain_file`, with normal and anomalous
  coefficients subject to the selected symmetry. [Matrix Wilson chains](matrix-wilson-chains.md)
- With `tri=none` and `chain_file` in `param`, `nrginit++` takes the
  hybridization, the site-zero energy and the site-zero gap of the seed from
  the same chain file that `nrg` reads. `impuritybasis` can list
  several indexed orbitals; orbitals beyond the number of channels are
  side-coupled. [Seeds from the chain](matrix-wilson-chains.md#seeds-from-the-chain)
- Version 2 of `chain_file` stores spin modes and has no `gauge` field.
  `mixchain` writes it with `chain_gauge=nambu` and `chain_version=2`; it
  represents normal, spin-polarized and superconducting baths with several
  mixed channels.
- `matrix` reads every coefficient file that is present, so a template
  without pairing terms does not need `scdelta` and `sckappa`. The switch
  `-s` has no effect.
- Adaptive broadening sets the width from the change of the transition energy
  with the twist $z$, for scalar chains and for matrix chains with derivatives.
  [Adaptive spectral broadening](adaptive-broadening.md)
- The [spinless examples](https://github.com/rokzitko/nrgljubljana/tree/master/discretization/SL)
  compare scalar and matrix Wilson chains with exact resonant-level results.
- With a shifted accumulation point (`broaden -a a`), peaks beyond $a$ no
  longer add weight inside the gap $[-a,a]$. Earlier versions applied the
  unshifted log-Gaussian there, which was visible only on a custom mesh
  (`-L`). Output on the generated mesh is unchanged.
  [Accumulation point](https://github.com/rokzitko/nrgljubljana/blob/master/tools/broaden/README.md#accumulation-point)

## Symmetries, performance, and C++ library

- Symplectic `SP2KSU2` and `SP2KSZ` symmetries support an integer or half-integer
  Kondo spin coupled to up to six equivalent channels. Prepare the calculation with
  `instantiate --sp2k-kondo`. [Kondo example](howto-multichannel.md#kondo-model-with-symplectic-symmetry)
- The solver generates coefficients for Abelian, SU(2), orbital, and
  reflection symmetries at run time. Interleaved NRG supports additional
  symmetry types and spin-polarized chains. `QSTZ` and `QSZTZ` support
  orbital-indexed doublets and `QSZTZ` provides spin-resolved spectra.
  [Choosing a symmetry](choosing-symmetry.md)
- Partial diagonalization uses all eigenvalues for the thermodynamics of a shell
  and computes only the eigenvectors needed after truncation. Checkpoint files, MPI transfers,
  spectral functions, and CUDA calculations need less time.
- With the C++ library `nrgljubljana_workflow` (API level 7) a program can discretize a
  scalar or matrix hybridization, generate the seed with a template
  or with `nrginit++`, run the solver, read its output and extract the self-energy.
  [Calculations from C++ programs](solver-workflow.md) lists the functions and the
  level at which each was introduced. Check the level with `>=`, not for equality.

## Time-dependent NRG and analysis tools

- Quench dynamics with the time-dependent NRG: expectation values, work
  distribution, Loschmidt echo and the time-resolved spectral function.
  [Time-dependent NRG](tdnrg.md)
- `autotune` measures the change of an occupation, a level splitting, an entropy or a spectral weight
  under refinement of the NRG parameters. [Tools](tools.md#autotune-observable-convergence)
- `nrgflow` displays RG flows in a web browser and identifies fixed points.
  [Flow viewer](https://github.com/rokzitko/nrgljubljana/blob/master/tools/flowviewer/README.md)
- The self-energy can be calculated from the correlators with several estimators, on the real and on the Matsubara axis.
  [Choosing a self-energy estimator](siam-self-energy.md)
- `impurity_entanglement=true` calculates the entropy of the reduced density matrix of the impurity.
  [Bare impurity entropy](output-formats.md#bare-impurity-entropy)
- `nrg-bcft` compares finite-size spectra with boundary conformal field
  theory. [Conformal spectra](kondo-bcft.md)
- The solver reports the discarded weight and the truncation error of the
  thermodynamic functions, and `tdavg -e` the spread over the twist parameter.
  [Diagnostics](https://github.com/rokzitko/nrgljubljana/blob/master/diagnostics/README.md)
- Local operators and output routines can be added with compiled hooks,
  without changes to the solver. [Hooks](https://github.com/rokzitko/nrgljubljana/blob/master/hooks/README.md)

## Installation and existing calculations

Check the installed version with `nrginit++ --version`.
[Installation and build instructions](getting-started.md)

Generate `data` again with the initializer of the installed release.
Start with an empty checkpoint directory if you use `nrg --checkpoint-dir`.
