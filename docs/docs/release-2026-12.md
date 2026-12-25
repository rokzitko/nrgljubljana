# NRG Ljubljana 2026.12

These notes describe the changes since version 2026.09. For the earlier
releases of this year see
[2026.09](https://github.com/rokzitko/nrgljubljana/blob/master/WHATS_NEW_2026.md).
Read [changed conventions](#changed-conventions-and-corrected-results) before
you repeat an older calculation with this version.

## Native model initialization without Mathematica

For roughly 20 years, preparing a new impurity model in NRG Ljubljana
required Mathematica. The December 2026 release introduces `nrginit++`,
so most users can now specify a model and run the entire calculation using
the C++ programs. The initializer constructs the symmetry-adapted basis,
diagonalizes the starting Hamiltonian, evaluates the requested operator
matrices, and prepares the Wilson chain. The solver reads the resulting
`data` file.

Run `nrginit++ && nrg` in a calculation directory with `param`. The
[first calculation](getting-started.md#first-end-to-end-calculation) uses
a built-in Anderson model and generates all inputs locally.

- **Built-in models and baths.** Native workflows cover Anderson and Kondo
  models, multiple impurities and channels, spinless models, spin-polarized
  and superconducting bands, and local phonons. Selected configurations
  also accept tabulated baths, a density given by a Wolfram expression, or
  precomputed scalar Wilson coefficients.
- **Your own models and operators.** Keep Wolfram `.m` syntax and reuse
  supported SNEG definitions in `model.m` and `modeloperators.m`. The native
  evaluator handles functions, patterns and replacement rules, lists and
  matrices, and common second-quantized operations. These include scalar
  and matrix hopping, pairing, number and spin operators, currents,
  projectors, anticommutation-based `Simplify`, and phonon operators.
- **More observables and basis options.** Native implementations include
  `sigma_a`, `pair_a`, `neven`, `nodd`, and single-mode phonon observables
  such as the displacement, occupation projectors, and phonon-dressed
  fermions. Local basis options include occupancy projectors, neutral spin
  and orbital states, and selected basis hooks. The native initializer also
  supports single-frequency Floquet models with `SPU1`.
- **Reusable seed templates.** Generate templates with `nrginit++` for the
  QS Anderson model and supported local QS and SPSU2 models, then use
  `instantiate` to evaluate the recipes for new parameter sets.

The two initializers do not accept exactly the same input, and in some cases
the legacy one ignores an invalid setting that the native one rejects. See
[differences between `nrginit` and `nrginit++`](nrginit-differences.md).

The legacy `nrginit` launcher remains available for specialized inputs that
need a Wolfram kernel, including arbitrary Mathematica code and custom
basis transformations outside the native subset. Check the
[model initialization guide](nrginit-workflow.md) for supported combinations
of symmetry, bath, and model, and for adapting an existing definition.

## Changed conventions and corrected results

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
  contains averages with the Boltzmann weights of the quasienergies of the retained replicas.
  [Averages over one period](floquet-formalism.md#averages-over-one-period)
- **Discarded replicas in Floquet calculations.** If the truncation discarded the
  states with the lowest quasienergies and the retained ones were much higher than the
  temperature, all Boltzmann weights of the shell vanished numerically. `custom`,
  $G(T)$ and the Matsubara functions contained `nan`, the `FT` spectra
  lost spectral weight without a message, and `dmnrg` runs could stop in the test of the density matrix.
  The energies are now measured from the lowest retained state, and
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
- Derivative-based adaptive broadening uses the change in transition energy
  with the logarithmic twist `z` to set the spectral width. The workflow
  supports scalar chains and matrix chains with matching derivatives.
  [Adaptive spectral broadening](adaptive-broadening.md)
- The [spinless examples](https://github.com/rokzitko/nrgljubljana/tree/master/discretization/SL)
  compare scalar and matrix Wilson chains with exact resonant-level results.
- With a shifted accumulation point (`broaden -a a`), peaks beyond $a$ no
  longer add weight inside the gap $[-a,a]$. Earlier versions applied the
  unshifted log-Gaussian there, which was visible only on a custom mesh
  (`-L`). Output on the generated mesh is unchanged.
  [Accumulation point](https://github.com/rokzitko/nrgljubljana/blob/master/tools/broaden/README.md#accumulation-point)

## Symmetries, performance, and library workflows

- Symplectic `SP2KSU2` and `SP2KSZ` symmetries support an integer or half-integer
  Kondo spin coupled to up to six equivalent channels. Prepare the calculation with
  `instantiate --sp2k-kondo`. [Kondo example](howto-multichannel.md#kondo-model-with-symplectic-symmetry)
- The solver generates coefficients for Abelian, SU(2), orbital, and
  reflection symmetries at run time. Interleaved NRG supports additional
  symmetry types and spin-polarized chains. `QSTZ` and `QSZTZ` support
  orbital-indexed doublets and `QSZTZ` provides spin-resolved spectra.
  [Choosing a symmetry](choosing-symmetry.md)
- Partial diagonalization uses all eigenvalues for shell thermodynamics
  and computes the eigenvectors needed by truncation. Bulk checkpoint I/O,
  chunked MPI transfers, spectral contractions, and CUDA buffer reuse
  reduce overhead in the corresponding calculations.
- The C++ workflow library has API level 7. A host program can discretize a
  scalar or matrix hybridization in memory, generate the seed with a template
  or with `nrginit++`, run the solver, read its output and extract the self-energy. The page
  [Native solver workflow](solver-workflow.md) lists the functions and the
  level at which each was introduced. Consumers that check for one exact
  level need a comparison with `>=`.

## Time-dependent NRG and analysis tools

- Quench dynamics with the time-dependent NRG: expectation values, work
  distribution, Loschmidt echo and the time-resolved spectral function.
  [Time-dependent NRG](tdnrg.md)
- `autotune` measures the change of an occupation, a level splitting, an entropy or a spectral weight
  under refinement of the NRG parameters. [Tools](tools.md#autotune-observable-convergence)
- `nrgflow` displays RG flows in a web browser and identifies fixed points.
  [Flow viewer](https://github.com/rokzitko/nrgljubljana/blob/master/tools/flowviewer/README.md)
- `nrg-bcft` compares finite-size spectra with boundary conformal field
  theory. [Conformal spectra](kondo-bcft.md)
- The solver reports the discarded weight and the truncation error of the
  thermodynamic functions, and `tdavg -e` the spread over the twist parameter.
  [Diagnostics](https://github.com/rokzitko/nrgljubljana/blob/master/diagnostics/README.md)
- Local operators and output routines can be added with compiled hooks,
  without changes to the solver. [Hooks](https://github.com/rokzitko/nrgljubljana/blob/master/hooks/README.md)

## Installation and existing calculations

Check the installed version with `nrginit++ --version`. Mathematica is
optional when building from source. The legacy launcher and its integration
tests use a separately installed Wolfram kernel.
[Installation and build instructions](getting-started.md)

Regenerate `data` with the initializer for the release used by your solver.
Start a fresh checkpoint directory when upgrading a resumable calculation.
