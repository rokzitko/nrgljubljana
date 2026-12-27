# Initializer Parameters

These settings in `param` define the model, the discretization of the bath and
the contents of `data`. `nrginit++`, `nrginit` and `instantiate` read them;
`nrg` checks the shared ones. Regenerate `data` after changing any of them.
The [parameter reference](parameter-reference.md) gives the file syntax, the
[parameters to set first](parameter-reference.md#parameters-to-set-first), the
[energy units](parameter-reference.md#energy-units) and the settings of the solver.
`nrginit++` and `nrginit` do not support the same models and settings: see
[Differences between nrginit and nrginit++](nrginit-differences.md).

## Model And Initialization

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `symtype` | string | required | Symmetry type, e.g. `QS`. See [Choosing a symmetry type](choosing-symmetry.md). |
| `model` | string | required | Name of a [built-in model](model-catalogue.md), or a local Wolfram Language file ending in `.m`. `instantiate` does not need it: the template contains the Hamiltonian. |
| `variant` | string | empty | [Variant of the model](model-catalogue.md). Local models can read it as `VARIANT`. |
| `options` | string list | empty | [Initializer options](#initializer-options), e.g. `COMPLEX`. |
| `ops` | string list | empty | Operators written to `data`. See [Observables in nrginit++](native-observables.md). |
| `spinless` | boolean | `false` | QS only: keep the seed states with spin-up electrons. `SL` and `SL3` are always spinless. |
| `impurity_entanglement` | boolean | `false` | Write the additional operators required for the [bare impurity entropy](native-observables.md#bare-impurity-operators) (`nrginit++`, direct generation). |
| `mmadebug` | integer | `1` | Verbosity of the initializer. In `nrginit++` it sets the threshold for `MyVPrint`. |
| `perturb` | Mathematica expression | empty | Legacy `nrginit` only: expression added to the Hamiltonian after its normal check. |
| `checkHc` | boolean | `true` | Legacy `nrginit` only: check the Hamiltonian before adding `perturb`. |
| `readdir` | path | `.` | Legacy `nrginit` only: first directory searched for saved basis, Hamiltonian and operator expressions; `..` is a fallback. |
| `writedir` | path | empty | Legacy `nrginit` only: prefix for saved Mathematica expressions; it does not relocate `data` or `mmalog`. |

The parameters of the model are in the block [`[extra]`](#the-extra-block). The most common ones are:

| Parameter in `[extra]` | Meaning |
| --- | --- |
| `U` | Electron repulsion on each impurity orbital |
| `Gamma` | Hybridization strength for a flat band, $\Gamma=\pi\rho V^2$. For the other bands see [below](#meaning-of-gamma-for-each-band) |
| `delta` | Asymmetry $\delta=\epsilon_d+U/2$ of the Anderson model |
| `t` | Hopping between orbitals in the models that use it |

They have no default values: the initializers and `instantiate` stop if the model contains a parameter that is not set, also if it should be zero,
and if one of these four is in `[param]`. The model parameters and `bcsgap` accept
a number or an expression prefixed with `!`, such as `delta=!1/10` or `phi=!Pi/4` ([rules](#the-extra-block)).

The impurity term of the standard SIAM is
$\delta n_d+U(n_d-1)^2/2$. `delta=0` is the particle-hole-symmetric
level, and $\epsilon_d=\delta-U/2$ in the $\epsilon_d n_d+U n_{d\uparrow}n_{d\downarrow}$ convention.
The two forms differ by the constant $U/2$ in the absolute energies. A local field is
added as $+BS_z$, so a positive `B` lowers the spin-down level.

### Meaning of `Gamma` for each band

The hybridization function of one channel and spin is
$\Gamma(\omega)=\pi\rho(\omega)V(\omega)^2$. The hopping $V_0$ from the
impurity to Wilson site zero follows from its integral over the band:

$$
V_0^2=\frac{A_\Lambda}{\pi}\int_{-D}^{D}\Gamma(\omega)\thinspace d\omega .
$$

$D$ is the half-bandwidth (`bandrescale`). $A_\Lambda$ is the
[correction factor of the Yoshida discretization](#correction-factor-of-the-yoshida-discretization)
for `discretization=Y` and one for `C` and `Z`. For a flat band
$V_0=\sqrt{2D\Gamma A_\Lambda/\pi}$.

The parameter `Gamma` is the hybridization strength only for the flat and the
cosine band. For the others it multiplies a function that can already
contain the hybridization, or it is not used:

| `band` | $\Gamma(\omega)$ | $\int\Gamma\thinspace d\omega$ | Role of `Gamma` |
| --- | --- | --- | --- |
| `flat`, `flat_with_bulk_field` | `Gamma` inside the band | $2D\thinspace$`Gamma` | the hybridization strength $\Gamma$ |
| `cosine` | `Gamma` $\sqrt{1-(\omega/D)^2}$ | $(\pi/2)D\thinspace$`Gamma` | the value at $\omega=0$ |
| `dmft` | `Gamma` $\gamma(\omega/D)$, where $\gamma(\epsilon)$ is the expression `[dmft] gamma` with $\epsilon$ = `eps` | $D\thinspace$`Gamma` $\int_{-1}^{1}\gamma(\epsilon)\thinspace d\epsilon$ | a dimensionless **multiplier** |
| `asymode` | the function in the `dos` file (`Delta.dat`) | the integral of this function | **not used** |
| `manual` | defined by the imported chain | `Gamma` $\theta$ with $\theta$ from `theta.dat` | a **multiplier** of the imported weight |
| chain from `chain_file` | defined by the block `V` of the file | contained in $VV^\dagger$, used without $A_\Lambda$ | not allowed |

`Gamma` has no default value: except for `asymode` and `chain_file`, the initializers stop if the model contains the hybridization and
`Gamma` is missing. If the expression `[dmft] gamma` or the weight in `theta.dat` is already the
physical hybridization, set `Gamma=1`. A negative value of `Gamma` has the
same effect: the magnitude is ignored and the multiplier is one. For a flat
band a negative `Gamma` therefore gives $\Gamma=1$, not $\lvert\mathtt{Gamma}\rvert$.

For example, `band=dmft` with `gamma=0.2` and `Gamma=1` is the model with $\Gamma=0.2$,
identical to `band=flat` with `Gamma=0.2`; with `Gamma=0.1` it is the model with $\Gamma=0.02$.

The exchange constants of the Kondo models (`KONDO` and the variants `KONDO`)
refer to the normalized Wilson orbital at site zero. They do not depend on `Gamma`, and only the shape of
the band matters. For a flat band the density of states of this orbital is $\rho=1/2D$. For the models
with several orbitals or channels the [catalogue](model-catalogue.md) states
whether `Gamma` is the hybridization of each channel or their sum, and which
of them use `Gamma1`, `Gamma2`, … from `[extra]`.

### Bands and symmetries supported by nrginit++

`nrginit++` stops with an error naming the setting if a combination is not
supported. For direct generation of `data`:

| Symmetry type | `band` | `polarized=true` | `substeps=true` |
| --- | --- | --- | --- |
| `QS` | `flat`, `cosine`, `dmft`, `asymode`, `manual` | no | yes |
| `QSZ` | the same and `flat_with_bulk_field` | yes | yes |
| `U1`, `QSZ4` | `flat`, `cosine`, `dmft` | yes | yes |
| `SPSU2` | `flat`, `cosine`, `dmft`, `manual` with pairing tables | no | yes |
| `SPU1` | the same as `SPSU2` | yes | yes |
| `NONE`, `P`, `SPZ4` | `flat`, `cosine`, `dmft` | yes | yes |
| `PP` | the same, two channels, no impurity orbitals, `Ninit=0` | yes | no |
| `ISO`, `ISO2`, `ISOSZ`, `SU2`, DBL types, LR variants, `SL`, `SL3` | `flat` | no | no |
| `QST`, `QSTZ`, `QSZTZ`, `QJ` | `flat`, three equal channels, `Ninit=0` | no | no |

- `asymode` requires `discretization=Z` and `polarized=false`,
  `flat_with_bulk_field` requires `Z` and `polarized=true`, `dmft` requires `Y`
  or `C`, and `cosine` requires `Y` or `Z`.
- `Ninit` can be 0, 1 or 2; `substeps=true` requires `Ninit=0`.
- Isospin symmetries (`ISO`, `ISO2`, `ISOSZ`, `SU2`, `DBLSU2`, `DBLISOSZ`)
  require particle-hole symmetry: `delta=0` in the built-in models.
- A model can have up to four channels and up to three impurity orbitals. With
  the Wilson sites up to `Ninit` the seed can contain six orbitals with spin,
  or eight without.
- The symplectic types use [`instantiate`](#symplectic-kondo-and-impurity-models).
- All symmetry types are included in a default build. A build with
  `-DSYM_ALL=OFF` or `-DSYM_MORE=OFF` lacks some of them, see the column
  "Build" of the [table of capabilities](choosing-symmetry.md#capabilities).

For pairing gaps and complex phases, see
[superconducting baths](howto-superconducting.md) and
[complex seeds](native-models.md#complex-seeds).

### Number of channels

The number of channels supported by the solver depends on the symmetry type:

| Channels | Symmetry types |
| --- | --- |
| any | `NONE`, `P`, `U1`, `QSZ`, `SPU1`, `QSZ4`, `SPZ4`, `QS`, `SPSU2`, `ISO`, `ISOSZ`, `SU2`, `SL` (`nrginit++` provides up to four channels and `nrginit` up to five; without `substeps`, a step with $K$ channels multiplies the number of states by $4^K$, for `SL` by $2^K$) |
| 1–2 | `ISO2`, `SPU1LR` |
| 1–6 | `SP2K`, `SP2KX4`, `SP2KY4`, `SP2KZ4`, `SP2KSU2`, `SP2KSZ`, `SP2KGSU2`, `SP2KGSZ` ([`instantiate`](#symplectic-kondo-and-impurity-models)) |
| 2 | `PP`, `DBLQSZ`, `DBLSU2`, `DBLISOSZ`, `ISOLR`, `ISO2LR`, `ISOSZLR`, `QSLR`, `QSZLR`, `SPSU2LR` |
| 3 | `QST`, `QSTZ`, `QSZTZ`, `QJ`, `SL3` |

Local models select the number of channels with `def1ch[n]` ... `def4ch[n]`,
where `n` is the number of impurity orbitals. Legacy `nrginit` also has `def5ch[n]`.

`QST`, `QSTZ`, `QSZTZ` and `QJ` describe three equivalent orbitals `f[1]`, `f[0]`, `f[-1]` with
`Ninit=0`. All three have the Wilson chain of channel zero; `QSTZ` and `QSZTZ` permit different
hybridization amplitudes to the impurity. `nrg` stops if the $\xi_n$ or $\zeta_n$ of the channels in `data` or from `tri=cpp`
differ by more than $10^{-12}$ of the local scale, which is the coefficient itself and for $\zeta_n$
also the preceding hopping. The message names the channel and the coefficient, counted from zero.
A model must declare the orbital quantum numbers of its impurity orbitals:

| Symmetry type | Declaration in the model | `nrginit++` | Legacy `nrginit` |
| --- | --- | --- | --- |
| `QSTZ` | `qstzImpurityCharges` | [orbital-projection models](native-models.md#native-orbital-projection-models) | [QSTZ basis](nrginit-legacy.md#qstz-basis) |
| `QSZTZ` | `qsztzImpurityCharges` | the same | [QSZTZ basis](nrginit-legacy.md#qsztz-basis) |
| `QJ` | `qjImpurityTriplets`: each impurity triplet in decreasing order of the orbital projection | [no impurity orbitals](native-models.md#native-qst-and-qj-baths) | [QJ basis](nrginit-legacy.md#qj-basis) |

## Discretization And Wilson Chain

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `Lambda` | number | `2.0` | Discretization parameter $\Lambda$, finite and greater than `1`. |
| `z` | number | `1.0` | [Twist](#choice-of-the-discretization) of the logarithmic mesh, $0<z\le1$. |
| `discretization` | string | `Z` | [Discretization scheme](#choice-of-the-discretization) `Y`, `C`, or `Z`. Only the first character is used; it must be in upper case. |
| `band` | string | `flat`; required by `nrgchain` and for templates of legacy `nrginit` | [Shape of the band](#values-of-band). |
| `bandrescale` | number | `1` | Half-bandwidth $D$. The band extends from $-D$ to $D$ and the energies of the chain and of the output are in the same units as `U`, `Gamma` and `T`. See [energy units](parameter-reference.md#energy-units). The frequency mesh of the spectra does not follow it: set `broaden_max` for $D\gg1$. |
| `dos` | path | `Delta.dat` | Tabulated [hybridization function](#tabulated-hybridization-functions) $\Gamma(\omega)$ for `band=asymode`, `adapt` and `nrgchain`. It is an error for a flat band, also if `band` is not set. |
| `density_interpolation` | string | `linear` | Interpolation of the `dos` table: `linear` or `steffen` (monotone cubic). Use the same setting in `adapt` and in the initializer. Legacy `nrginit` ignores it and interpolates linearly. |
| `solpath` | path | `..` | Directory with the `FSOL*` files for `band=asymode`. It applies to the initializers and the symplectic modes of `instantiate`; `nrgchain` reads the files in the working directory. |
| `hardgap` | boolean | `false` | Mesh for a [band with a hard gap](#bands-with-a-hard-gap). |
| `boundary` | number | required with `hardgap=true` | Gap edge $b$ in units of $D$, finite and in `[0,1)`: the gap extends from $-bD$ to $bD$. Ignored if `hardgap=false`. |
| `Ninit` | nonnegative integer | `0` | Last Wilson site included in the initial Hamiltonian. |
| `Nmax` | integer | required unless derived | Last Wilson site: the chain has the sites 0 to `Nmax` in each channel. The range is `1..998` and `Nmax` must exceed `Ninit`; `nrginit++` also accepts zero with `Ninit=0`. `Nmax` excludes `Tmin` and `Tmin_ratio`. |
| `Tmin` | number | unset | Finite and positive: `Nmax` is the smallest $N$ for which the [energy scale](parameter-reference.md#energy-units) $\omega_N$ is below `Tmin`. The program stops if it is 0 or exceeds 998. Used by the initializers and for templates of `nrginit++`. `nrgchain`, `mixchain`, templates of legacy `nrginit` and the symplectic modes require `Nmax`; otherwise they stop with `mMAX must be greater than 0.` |
| `Tmin_ratio` | number | unset | If `T` and `Tmin_ratio` are both given and positive, `Tmin=T*Tmin_ratio`, which must be finite. An explicit `Tmin` takes precedence. `Nmax` together with positive `T` and `Tmin_ratio` is an error. |
| `mMAX` | integer | derived | Largest index of the logarithmic intervals, giving `mMAX+1` intervals on each side of the Fermi level. The default is `max(80, 2*Nmax)`; with a [hard gap](#bands-with-a-hard-gap) `nrgchain`, `mixchain` and `instantiate` use `2*Nmax`, because the tables of `adapt` must cover all intervals. The supported range is `1..998`, so set `mMAX` explicitly for `Nmax>=500`. [Too small a value](#number-of-intervals) gives wrong hoppings at the end of the chain. |
| `tri` | string | `rkpw`; in legacy `nrginit` `old` for the chains that [RKPW does not support](nrginit-legacy.md#wilson-chain-reconstruction) | [Who calculates the Wilson chain](#tridiagonalization), and with which method. |
| `tridiag_method` | string | `rkpw`; in legacy `nrginit` `lanczos` for symmetry types with pairing | [Method](#tridiagonalization) `lanczos` or `rkpw` in `nrgchain` and `instantiate`, in `nrg` with `tri=cpp`, and for the seed with `tri=cpp` and `none`. |
| `preccpp` | nonnegative integer | automatic, at least `4096` | [Precision](#precision-of-the-lanczos-method) of the C++ Lanczos method in **bits**; not used by `rkpw`. |
| `prec` | integer | `1000` for `tri=old`, otherwise `30` | Legacy `nrginit` only: number of decimal digits in the discretization and tridiagonalization. `nrginit++` accepts a positive integer and ignores it. |
| `polarized` | boolean | `false` | Generate spin-dependent coefficients. With a flat band the two spins have the same `Gamma`; for [ferromagnetic leads](howto-multichannel.md#different-hybridization-for-channels-or-spins) write a local model. Supported by `QSZ`, `U1`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `PP`, and `NONE`. |
| `pol2x2` | boolean | `false` | Wilson chain with full $2\times2$ spin structure for `U1` with `substeps=false` and `polarized=false`. Legacy `nrginit` only; for `nrginit++` use a [matrix chain](matrix-wilson-chains.md). |
| `rungs` | boolean | `false` | Channel mixing for two-channel `QS` or `QSZ` with `substeps=false`; in `nrginit++` only for [imported tables](#imported-coefficient-tables). For polarized `QSZ`, coefficient sets 1 and 2 of `xiR` and `zetaR` are spin up and sets 3 and 4 are spin down. |
| `floquet` | boolean | `false` | Generate input for Floquet quasienergies. `nrg` also requires `[extra] Omega` and `ops=m`. See [Floquet model construction](floquet-nrginit.md). |
| `data_has_rescaled_energies` | boolean | `true` | `true`: the seed energies in `data` are divided by the energy scale $\omega_N$ of `Ninit`. `false`: they are in the energy units of the calculation, as `absolute=true` requires. `nrg` must have the same setting. |
| `wilsonchain` | string | `legacy` | `matrix` writes an experimental format of the coefficients that a normal build of `nrg` does not read. `nrginit++` requires `legacy`. |
| `adapt` | boolean | `false` | Use the mesh adapted to the density in `nrgchain`, `mixchain` and `instantiate`. The initializers require `false`. |
| `rescalexi` | boolean | `false` | `nrgchain` and `instantiate --wilson-only`: divide the hoppings $\xi_n$, but not $\zeta_n$, by the scale of the shell. The solver requires unrescaled hoppings, and the other modes of `instantiate` stop if the value is `true`. |
| `xmax` | number | `30` | Extent of the tables that [`adapt`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/adapt/README.md#input) writes. For a [hard gap](#bands-with-a-hard-gap) they must reach `z+mMAX+1`. |

### Choice of the discretization

`discretization` selects the scheme that represents each logarithmic interval of the
band by one level ([References](parameter-reference.md#references)):

- `Y`: the conventional logarithmic discretization (Wilson 1975; Krishna-murthy, Wilkins & Wilson
  1980a,b) with the twisted meshes of Yoshida, Whitaker & Oliveira (1990). It requires the
  correction factor $A_\Lambda$.
- `C`: the scheme of Campo & Oliveira (2005), which improves the accuracy of
  dynamical quantities for a given $\Lambda$.
- `Z` (default, recommended for production runs): the scheme of Žitko & Pruschke (2009), which removes
  systematic artifacts that otherwise survive $z$ averaging, especially as
  $\Lambda$ approaches 1.

`z=1` is the conventional mesh. A single mesh introduces oscillations with the period
$\ln\Lambda$ in $\ln T$ or $\ln\omega$ into thermodynamic and spectral quantities. Averaging over
several values of `z` spread over $(0,1]$ ($z$ averaging) cancels them; see
[Parallelism](parallelism.md) for running such a set. The tool [`adapt`](tools.md#adapt)
can also calculate a mesh adapted to the density (Žitko 2009).

### Correction factor of the Yoshida discretization

The Yoshida discretization reduces the hybridization. The factor

$$
A_\Lambda=\begin{cases}
\dfrac{1}{2}\dfrac{1+\Lambda^{-1}}{1-\Lambda^{-1}}\ln\Lambda & \text{Yoshida discretization},\cr
1 & \text{discretizations C and Z}
\end{cases}
$$

corrects this; it is 1.040 for $\Lambda=2$ and 1.155 for $\Lambda=4$. All initializers apply it
themselves: to $V_0^2$ and, in the built-in Kondo models, to the exchange constants, which
are of second order in the hopping. Always set the physical values of `Gamma` and of
the exchange in `param`. Multiply by $\sqrt{A_\Lambda}$ only if you write the
matrix element of the hopping in your own code. The exchange constants of local models are
[treated differently](nrginit-differences.md#exchange-constants-and-the-yoshida-discretization) by the two initializers.
For a chain that you generate in your own C++ program see
[the normalization of the bath](solver-workflow.md#discretization-from-gamma-in-memory).

### Values of `band`

| `band` | Band | Input | Available in |
| --- | --- | --- | --- |
| `flat` | constant density of states | | all |
| `flat_with_bulk_field` | flat bands for spin up and down shifted by `bulkh` | | `nrginit++`, `nrginit` |
| `cosine` | semicircular hybridization | | `nrginit++`, `nrginit` |
| `dmft` | hybridization given by an expression | `[dmft] gamma`; legacy also [`[dmft] run=<path>`](nrginit-legacy.md#custom-bands) | `nrginit++`, `nrginit` |
| `asymode` | tabulated hybridization | `dos` file and the tables `FSOL.dat`, `FSOLNEG.dat` of [`adapt`](tools.md#adapt) in `solpath` | `nrginit++`, `nrginit`, symplectic `instantiate` |
| `manual` | imported Wilson chain | `xi.dat`, `zeta.dat`, `theta.dat` | `nrginit++`, `nrginit` |
| `powerlaw` | $\lvert\omega\rvert^r$ | `exponent` | symplectic [`instantiate`](#symplectic-kondo-and-impurity-models) |
| `manual_V` | imported chain with the hopping instead of the weight | tables | `nrginit` |
| `asymode`, `manual` or `adapt`; `flat` | tabulated density; flat density | `dos`, `FSOL*` in the working directory | `nrgchain`; `instantiate` for templates of `nrginit` and with `--wilson-only` |
| `name.m` | [custom band script](nrginit-legacy.md#custom-bands) | | `nrginit` |

The allowed combinations with the symmetry type and the discretization are in the
[table above](#bands-and-symmetries-supported-by-nrginit). The branch `nambu` of
`nrginit` is a placeholder without function.
For `band=dmft`, an interval without
weight has zero amplitude and its midpoint as the energy.

### Tabulated hybridization functions

The `dos` file (default `Delta.dat`) holds the energy $\omega$ and the
**hybridization function** $\Gamma(\omega)$ of one
channel and spin, both in the energy units of the calculation. It is not the density of states
normalized to one: for a flat band with $D=1$ and $\Gamma=0.1$ the second
column is 0.1. The hopping to the impurity is $V_0=\sqrt{\theta/\pi}$ with
$\theta=\int_{-D}^{D}\Gamma(\omega)\thinspace d\omega$, and `Gamma` in `param` is not used.

Both initializers require `discretization=Z`, `adapt=false` and
`polarized=false`. Calculate the tables `FSOL.dat` and `FSOLNEG.dat` of the
representative energies with `adapt P` and `adapt N` and set
`solpath=.` if they are in the calculation directory. See the
[example](nrginit-workflow.md#tabulated-hybridization), [`adapt`](tools.md#adapt) and the
[format of the table](https://github.com/rokzitko/nrgljubljana/blob/master/tools/adapt/README.md#input).

For the second and further channels append the number of the channel to the three
names (`Delta.dat2`, `FSOL.dat2`, `FSOLNEG.dat2`).
`adapt` always writes `FSOL.dat` and `FSOLNEG.dat`, so rename the files for the second channel:

```sh
adapt P Gamma2.param && adapt N Gamma2.param   # dos=Delta.dat2
mv FSOL.dat FSOL.dat2 && mv FSOLNEG.dat FSOLNEG.dat2
adapt P && adapt N                             # dos=Delta.dat
```

`nrgchain` treats one channel: run it in a separate directory for each
channel.

- Between zero and the innermost tabulated energy the function is constant,
  with separate values for positive and negative energies.
- If the table ends inside the band, its last value is continued to $\pm D$. Set `bandrescale` to the end of the table, or add a row with zero. Both signs of $\omega$ must be present.
- **The `FSOL` tables belong to one set of parameters.** Their first line contains `Lambda`, `bandrescale`, `adapt` and the edge of the hard gap. `nrginit++`, `nrginit`, `nrgchain` and `instantiate` compare them with `param` and
  stop if they differ: `FSOL.dat was calculated with Lambda=2, but Lambda=1.8 now.` Tables without this line, e.g. from an older version of `adapt`, are accepted without a check. The dependence on the shape of
  $\Gamma(\omega)$ is not checked: run `adapt` again after a change of the hybridization function. The tables do not depend on `z`, `Nmax` or a constant factor of $\Gamma$.
- For a band without a gap the coefficient $f(x)$ of the representative energy is taken
  as constant beyond $x=\mathtt{xmax}-1$ (default `xmax=30`).
- The representative energies must be positive on both branches. The initializers stop at the first interval for which
  $f(x)\le0$: `Representative energies must be positive and finite: FSOL.dat gives E=... at x=...`. Such tables were calculated with
  `f_method=ode`, which is [inaccurate at large $x$](https://github.com/rokzitko/nrgljubljana/blob/master/tools/adapt/README.md#which-method-to-use) and was the default of earlier versions of `adapt`. Run `adapt --integral` for both branches.

### Bands with a hard gap

With `hardgap=true` the intervals accumulate at the gap edges $\pm bD$ ($b$ = `boundary`) instead of at
zero energy. In units of $D$ the edges of the intervals are

$$
\epsilon_0=1,\qquad \epsilon_m=b+(1-b)\Lambda^{1-z-m},\quad m\ge1 .
$$

Set `hardgap` and `boundary`, calculate both `FSOL` tables with the integral method of `adapt`, and then generate `data`.
Repeat both steps after a change of $\Gamma(\omega)$, `Lambda`, `bandrescale`, `hardgap` or `boundary`.
A nonzero $b$ requires `band=asymode`, `discretization=Z` and `adapt=false`; `adapt` itself refuses
`f_method=ode` and `adapt=true`. `boundary=0` gives the mesh without a gap.

A row $x_i,f_i$ of the table gives the representative energy $E_i=f_i\Lambda^{2-x_i}$ in units of $D$, which already contains the gap.
The initializers interpolate these energies linearly in $x$ and stop in these cases:

- The table does not cover the range from $x=$ `z+1` to `z+mMAX+1`, its $x_i$ do not increase strictly, or a value is not finite
  or $f_i\le0$. There is no extrapolation. For a longer table increase `xmax` and, because $f(x)$ grows as $\Lambda^x$,
  also [`max_abs`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/adapt/README.md#bounded-hardgap) of `adapt`.
- Two neighboring edges, or an edge and the gap, are equal in double precision. The condition is
  $b<\epsilon_{m+1}<\epsilon_m\le1$ for all intervals. Reduce `mMAX`.
- A representative energy is not strictly inside its interval. It may be on an edge only if the
  interval has no weight. Reduce `outputstep` of `adapt`, or `mMAX`.

The hopping $V_0$ contains the weight of the intervals in the star, without the gap and the intervals beyond `mMAX`.
`hardgap` changes the mesh; the parameter [`gap`](#fields-and-gaps-in-the-band) is an onsite energy that is added to the finished chain.
See also the [hard gaps in `nrginit`](nrginit-legacy.md#bounded-hard-gaps).

The tools `nrgchain` and `instantiate`, except its symplectic modes, also accept a flat band with a hard gap. They calculate its star analytically,
without tables, and require `adapt=false`, for a flat band even without a gap. If they read a saved star (`nrgchain l`), they use neither the tables nor `adapt` and check only
that all energies are in the band and outside the gap.

### Imported coefficient tables

With `band=manual` and `tri=manual` (QS and QSZ) the initializer reads the
hoppings `xi.dat`, the onsite energies `zeta.dat` for the sites
$0,\dots,\mathtt{Nmax}$ and the weight `theta.dat`. For several coefficient
sets number the files from one (`xi1.dat`, `xi2.dat`, …), with all spin-up
channels before the spin-down channels.

The files contain only the values, one for each index from 0 to at least `Nmax`. `#` begins a comment.
There is no index column: a line with two numbers is an error, except with
`options=COMPLEX`, where the two columns are the real and the imaginary part.

**Units.** `xi`, `zeta` and the pairing tables are in the energy units of the
calculation, the same as `U` and `T`. `theta` is $\int\Gamma(\omega)\thinspace d\omega$ in the
same units, and the initializer multiplies it by `Gamma`. This is the form in which `nrgchain`,
`mixchain` and `chain_file` provide them: set `Gamma=1`. For `band=flat`, however, `nrgchain` writes $\theta=1$; set `Gamma` $=2D\Gamma=\pi V^2$. `bandrescale` is not applied to
them again. It must nevertheless be equal to the half-bandwidth used for the
chain, because the solver uses it for the energy scale of the shells.

**Discretization.** `adapt`, `nrgchain` and `mixchain` always calculate the chain of the discretization `Z`. Set `discretization=Z` in `param`. With `Y` the
initializers multiply $V_0^2$ by $A_\Lambda$ also for imported tables, so the hybridization is too strong by 4 % for $\Lambda=2$ and 16 % for $\Lambda=4$, and the energy scale
of the shells is that of `Y`. Use `Y` only for tables from your own program with the Yoshida discretization.

SPU1 and SPSU2 also accept pairing: use `tri=manual_nambu_new` and add the tables
`scdelta` (onsite) and `sckappa` (between sites), which can be complex.
The onsite energies `zeta`
and the hybridization weight `theta` are real. The value
`tri=manual_nambu` selects an older format of legacy `nrginit` for SPU1, in which
`zetaR` holds the onsite pairing if `rungs=true`.

For channel mixing, `rungs=true` adds the tables `xiR` and `zetaR` in `QS` or `QSZ` with two channels and
`substeps=false`. `xiR` is indexed by the channel on the previous
site. The onsite mixing uses the first channel's `zetaR` for
each spin block, and Hermiticity fixes the reverse element.
`nrginit++` requires `tri=manual`. With `band=flat`, the hybridization has
the weight of the flat band and the chain uses the input tables.

For spin mixing with `pol2x2=true` (`nrginit`), the coefficient blocks are up-up,
down-down, up-down, down-up, with all channels within each block. For
$\xi_{n,\sigma\sigma'}$ the first spin labels the creation operator on
the previous site, $f^\dagger_{n\sigma}f_{n+1,\sigma'}$. Supply a Hermitian
onsite $\zeta$ so the two spin-mixing elements are complex conjugates.

### Number of intervals

The star has the intervals $m=0,\dots,\mathtt{mMAX}$ with energies down to about $D\Lambda^{-\mathtt{mMAX}}$. The energy scale of the last site of the chain is $D\Lambda^{-\mathtt{Nmax}/2}$. `mMAX` must therefore exceed `Nmax/2` by a
margin that determines the relative error of the last hopping, $\varepsilon\approx\Lambda^{-(\mathtt{mMAX}-\mathtt{Nmax}/2+2)}$ for a band without a gap. The errors decrease towards the beginning of the chain. Example for
$\Lambda=2$, `Nmax=20`:

| `mMAX` | $\varepsilon$ | Message |
| --- | --- | --- |
| 10 (`Nmax/2`) | 0.25 | warning |
| 16 | $4\times10^{-3}$ | warning |
| 20 (`Nmax`) | $2\times10^{-4}$ | warning |
| 30 | $2\times10^{-7}$ | none |
| 80 (default) | $10^{-22}$ | none |

`nrginit++`, `instantiate` and `nrgchain` print a warning with the estimate of $\varepsilon$ and a sufficient value of `mMAX` if $\varepsilon>10^{-4}$. They do not stop, because a chain with all $2(\mathtt{mMAX}+1)$ levels of a
short star is exact for this star. Such a chain is useful for comparisons with other solutions of the same finite system, but not as an approximation of the continuous band. The default is sufficient unless $\Lambda$ is close to 1. The check does not apply to `band=manual`, to a band with a hard gap, whose hoppings do not decrease, and to `mixchain`. Legacy `nrginit` instead stops if the weight of the omitted intervals,
about $\Lambda^{-(\mathtt{mMAX}+z)}$, exceeds $10^{-10}$ ([`Oops. Check your discretization code.`](nrginit-legacy.md#working-directory-and-results)).

### Tridiagonalization

`tri` selects who computes the Wilson chain and when:

| `tri` | Chain |
| --- | --- |
| `old` | The initializer computes the complete chain with the Lanczos method in high precision. The time grows rapidly with the length: 0.5 s for `Nmax=100`, 8 s for 200, 60 s for 300. |
| `rkpw` | The initializer computes the complete chain with the Rutishauser–Kahan–Pal–Walker (RKPW) method, which is stable in double precision. It takes less than 0.1 s for all lengths, and the hoppings agree with those of `old` to about $10^{-15}$. |
| `cpp` | The initializer writes the coefficients through `Ninit` and the discretized band; `nrg` computes the chain with the method `tridiag_method` (`lanczos` or `rkpw`). |
| `none` | The initializer writes only the seed, using `tridiag_method` through `Ninit`. Supply the chain with [`chain_file`](matrix-wilson-chains.md) or another program. |
| `manual`, `manual_nambu_new` | The chain is [imported](#imported-coefficient-tables). |

For example, this selects the Lanczos method for the seed and for the solver:

```ini
tri=cpp
tridiag_method=lanczos
```

`nrgchain` and `instantiate` with a template of legacy `nrginit` select the method with
`tridiag_method`; with a template of `nrginit++`, `instantiate` follows `tri=old` or `tri=rkpw`.
An unknown `tridiag_method` is an error even if the setting is not used.

`rkpw` combines levels of the star with exactly equal energies and omits those with zero amplitude. The
number of sites, `Nmax+1`, must not exceed the number of remaining levels; if they are equal, the last $\xi$ is exactly zero.
`rkpw` requires a finite positive `bandrescale` and stops if the multiplication by it gives a
coefficient that is not finite or rounds a nonzero one to zero.
The star must be real also with `options=COMPLEX`.

With `tri=cpp`, `nrg` calculates the chain from the star alone and cannot add an onsite energy to all sites. `gap` must therefore be
absent or a literal zero, and also `globalh` when
`polarized=true` and `symtype` is `SPU1`, `SPZ4`, `P`, `PP`, or `NONE`. Write the zero as a number such as `0`, `-0.0`,
or `0e-20`; an expression such as `!1-1` and any nonzero number, however small, are rejected. The
initializer and `nrg` both check this, also when `param` is changed after `data` was generated. For a nonzero value supported by the
initializer use `tri=old` or `rkpw` and regenerate `data`.

In legacy `nrginit`, RKPW for symmetry types with pairing requires `tri=rkpw`, `band=flat`
and an explicit real `bcsgap`, or one for each channel; `tri=cpp` and `none` are refused. See the
[list of restrictions](nrginit-legacy.md#constant-pairing-in-superconducting-symmetries).

### Precision of the Lanczos method

The C++ Lanczos method (`nrginit++`, `nrg` with `tri=cpp`, and the tools) uses `preccpp` bits. The value must exceed 10. If it is omitted, it is

$$
\max\left(4096,\left\lceil N(N+1)\log_2(\Lambda)/4+2(N+1)+256\right\rceil\right),
$$

where $N$ is the largest hopping index. The quadratic term estimates error growth from successive divisions by
$t_n\propto\Lambda^{-n/2}$.
The calculation stops on a zero vector, nonpositive squared hopping, invalid
coefficient or absolute overlap above $10^{-8}$ between normalized Lanczos
vectors. These checks detect a breakdown, but do not prove convergence.
For long chains or a strongly structured hybridization function, compare the last hoppings and onsite
energies at higher precision or with `rkpw` on the same star.

### Fields and gaps in the band

These parameters change the bath. Most of them act only for certain
symmetry types or settings. The initializers and `instantiate` stop if `bcsgap`, `globalB`, `globalh` or `bulkh` is not zero and the condition in the table is not satisfied.
All except the local fields of the last row are in units of the half-bandwidth: the energy is the value
multiplied by `bandrescale`.

| Parameter | Effect | Conditions |
| --- | --- | --- |
| `bcsgap` | constant superconducting pairing $\Delta$ on every Wilson site, in all channels | pairing symmetries: `SPSU2`, `SPU1`, their LR variants, `SPZ4`, `NONE`, `P`, `PP`. Required for the first two and their LR variants, also if it is zero |
| `bcsgap1`, `bcsgap2`, … | the same for each channel; give one for every channel and omit `bcsgap` | the same |
| `globalB` | Zeeman splitting on Wilson site zero: $+$`globalB`$/2$ for spin up and $-$`globalB`$/2$ for spin down; opposite signs in `U1` | `polarized=true` with `QSZ`, `QSZ4` or `U1` |
| `globalh` | the same splitting on all Wilson sites | `polarized=true` with `SPU1`, `SPZ4`, `P`, `PP` or `NONE`; complete chains (`tri=old` or `rkpw`) |
| `bulkh` | shift of the whole band by $+$`bulkh`$/2$ for spin up and $-$`bulkh`$/2$ for spin down, $\lvert\mathtt{bulkh}\rvert<2$ | `band=flat_with_bulk_field`, which requires `bulkh` |
| `hardgap`, `boundary` | gap of a tabulated band between $-D\thinspace$`boundary` and $+D\thinspace$`boundary` | `band=asymode`, see [above](#bands-with-a-hard-gap) |
| `gap` | alternating onsite energy, $-$`gap` on even and $+$`gap` on odd sites | legacy `nrginit`; `nrginit++` requires zero |
| `[extra] B`, `Bx`, `By`, `Bz` | field on the impurity spin, in the energy units of the calculation | [variants](model-catalogue.md) with a field |

Conflicting or incomplete sets of `bcsgap` parameters are errors, also
together with the pairing tables of `tri=manual_nambu_new`. In `SPZ4`, `NONE`, `P` and `PP` the pairing is zero if neither is given.
In a polarized calculation with two channels the gaps in `data` are ordered
gap 1, gap 2, gap 1, gap 2.

## Symplectic Kondo And Impurity Models

`instantiate` generates `data` for the symmetry types of the `SP2K` family, for one to six equivalent
channels. The impurity is selected on the command line:

| Command | Impurity | Settings in `[extra]` |
| --- | --- | --- |
| `--sp2k-kondo` (alias `--spin1-kondo`) | [localized spin](howto-multichannel.md#kondo-model-with-symplectic-symmetry) $S$ with an exchange coupling | [table below](#parameters-of-the-kondo-model) |
| `--sp2k-fundamental-kondo` | [moment in the fundamental representation](sp2k-impurities.md#fundamental-symplectic-kondo-impurity) of $\mathrm{Sp}(2k)$; `SP2KSU2` | `channels` (1–6) and the exchange `jsp`, positive for antiferromagnetic coupling. `jsp` is optional and ignored with `--bath-only` |
| `--sp2k-anderson-hund` | [degenerate orbitals](sp2k-impurities.md#multiorbital-andersonhund-impurity), one per channel, with Hund coupling; `SP2KSU2` | `channels` (1–6), `JH` (coefficient of $-\mathbf S_d^2$) and `V` (real hopping to site zero for each spin and orbital). All three are required; `JH` and `V` may be zero |
| `--sp2k-impurity FILE` | defined by a [model file](sp2k-impurities.md): number of channels, Hamiltonian, interactions and operators; `SP2KSU2`, `SP2KSZ` | none; an optional `channels` must agree with the file |

All couplings are finite numbers in the energy units of the calculation. `jz`, `jperp`, `exchange`, `jsp` and `V` are
the physical values: with `discretization=Y` the initializer multiplies the
exchange constants by $A_\Lambda$ and the hoppings by $\sqrt{A_\Lambda}$; see
[couplings to the bath](sp2k-impurities.md#couplings-to-the-bath-and-the-discretization).
Regenerate `data` after any change of the model, the band, the tables, the chain or `ops`.
With `options=COMPLEX` the elements of `data` are complex.

> **Warning.** These modes ignore `model`, `variant`, unknown words in `options`, `Gamma`, `bcsgap`, `globalB`, `bulkh` and `gap` without a message.
> An unknown name in `[extra]`, e.g. `D` instead of `anisotropy`, `J` or `Jkondo` instead of `jz`, is an error. The exception is `--sp2k-impurity`: it
> refuses the parameters of the Kondo model, but ignores other names.

### Parameters of the Kondo model

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `channels` | integer | required | Total number of spinful channels, from one to six. |
| `spin` | integer or half-integer | `1` | Nonnegative impurity spin $S$, e.g. `2`, `1.5` or `3/2`. |
| `jz` | number | required for ungrouped impurity runs | Longitudinal exchange to each channel in physical energy units. |
| `jperp` | number | `jz` | Transverse exchange to each channel in the same units (ungrouped). |
| `groups` | integer list | required for grouped symmetries only | Ordered positive group sizes summing to `channels`, e.g. `3 2`. |
| `exchange` | number list | required for grouped impurity runs only | One finite isotropic exchange per group, in physical energy units, e.g. `0.404 0.394`. |
| `anisotropy` | number | `0` | Impurity anisotropy $D$ multiplying $S_z^2$. |
| `B` | number | `0` | Local Zeeman energy multiplying $+S_z$ on the impurity. |
| `D4` | number | `0` | Quartic impurity anisotropy $D_4$ multiplying $S_z^4$ in the same energy units. |
| `E` | number | `0` | Rhombic anisotropy multiplying $S_x^2-S_y^2$. |
| `Bx`, `By` | numbers | `0` | Local Zeeman energies multiplying $+S_x$ and $+S_y$; `B` is the $z$ component. |
| `spinmatrix` | matrix entries | absent | Additional Hermitian impurity Hamiltonian in the energy units of `jz`. Supply $(2S+1)^2$ whitespace-separated real or `(real,imag)` entries in row-major order. |

- `SP2KSU2` requires `jperp=jz`, `anisotropy=0`, `D4=0`, and `B=0`.
- `E`, `Bx`, `By` and `spinmatrix` require `SP2K` or a [single conserved pi rotation](howto-multichannel.md#rhombic-anisotropy-and-transverse-fields).
  The basis of `spinmatrix` is in ascending $m$ along $z$ for `SP2K` and along the selected axis for a rotation symmetry.
  `E`, `Bx`, `By`, `B`, `anisotropy`, `D4` and exchange always refer to the physical $x,y,z$ axes.
- For [groups of equivalent channels](howto-multichannel.md#groups-of-equivalent-channels)
  use `SP2KGSU2` with `groups` and `exchange` in place
  of `jz` and `jperp`. It requires `anisotropy=0`, `D4=0`, `B=0`, identical
  chains, and `substeps=false`. `SP2KGSZ` permits `anisotropy`, `B` and `D4`. The groups are named A through F in order,
  including repeated sizes.
- `--bath-only` writes the reference bath for impurity contributions. Omit `ops` and the requests for
  correlators; grouped symmetries still require `groups`.

### Bath of the symplectic models

All channels have the same particle-hole-symmetric chain with the
half-bandwidth $D$ (`bandrescale`). `Ninit=0`, `tri=rkpw` or `old`, `rescalexi=false` and `adapt=false` are required; `tridiag_method` selects the method. `Nmax` must be
given. `discretization=C` is not supported.

| `[param] band` | Inputs and discretization |
| --- | --- |
| `flat` (default) | `Y` at `z=1` gives the analytic Yoshida chain; `Z` accepts $0<z\le1$. |
| `powerlaw` | Set the real `[param] exponent` $r>-1$. The DOS per spin and channel is $(1+r)\lvert\omega/D\rvert^r/(2D)$ inside the band. Both `Y` (energies from the first moment of each interval) and `Z` accept $0<z\le1$; for `Y` the factor $A_\Lambda$ [depends on the exponent](howto-multichannel.md#structured-baths). |
| `asymode` | `Z` with a single two-column `dos` file (default `Delta.dat`) and `FSOL.dat`, `FSOLNEG.dat` under `solpath` (default `..`). Supply nonzero energies $\pm\omega_i$ in pairs with identical nonnegative densities; the two tables of representative energies must agree numerically row for row. |


- `powerlaw`: the intervals are integrated analytically. The star contains the fraction $1-\Lambda^{-(1+r)(\mathtt{mMAX}+z)}$
  of the weight of the band, and its orbital at site zero is normalized to one. Check convergence in `mMAX` for
  exponents close to $-1$. The program stops if an energy or an amplitude of the star is not representable in double precision.
- `asymode`: the [conventions for tables](#tabulated-hybridization-functions) apply,
  including the constant value below the innermost nonzero frequency, and a [hard gap](#bands-with-a-hard-gap) is possible.
  Only the shape of the tabulated function matters: a constant factor
  does not change the couplings to the impurity.
- See the [two-channel benchmark](sp2k-pseudogap.md) for a power-law band.

### Operators and correlators of the symplectic models

`--sp2k-kondo` provides these operators. Use them in the requests without suffixes, e.g. `specgt=T_imp-T_imp`.

| Symmetry type | `ops` | Request | Algorithms |
| --- | --- | --- | --- |
| `SP2KSZ` | `Sz_imp`, `Qzz_imp` | `specs`, pairs of them | `finite`, `finitemats`, `fdm`, `fdmgt`, `fdmls`, `fdmmats` |
| `SP2KSU2` | `S_imp`, `Q_imp`, `X_imp`, `Channel_imp` (at least two channels), `Potential_0`: [boundary probes](howto-multichannel.md#boundary-perturbations-at-isotropy) | `spect`: autocorrelators and the pairs `Q_imp-X_imp` and `X_imp-Q_imp` | `finite`, `finitemats` |
| `SP2KSU2` | `f0`, `T_imp`: local electron and [Kondo scattering vertex](howto-multichannel.md#single-particle-scattering) | `specd`; `specgt` for the thermal average | `finite`, `finitemats` |
| `SP2KGSU2` | `S_imp`, `Q_imp` | `spect` | `finite`, `finitemats` |
| `SP2KGSZ` | `Sz_imp`, `Qzz_imp` | `specs` | `finite`, `finitemats` |
| `SP2KGSU2`, `SP2KGSZ` | `E_A`, `E_B`, … and, for two groups, `Channel_imp` | `specs` | `finite`, `finitemats` |
| `SP2KGSU2`, `SP2KGSZ` | `f0_A`, `T_imp_A`, …; in `SP2KGSZ` with fixed spin transfer $+1/2$ | `specd`, `specgt`; both operators of the same group | `finite`, `finitemats` |

With `--sp2k-impurity` the model file defines the operators, in `SP2KSU2` also
[ordered products](sp2k-impurities.md#coupled-observables). Both operators in a pair must have the same tensor labels and grading
and belong to the same [storage family](operator-conventions.md#general-symplectic-tensors):

| Request | `SP2KSU2` | `SP2KSZ` |
| --- | --- | --- |
| `specs` | Hermitian scalars | Even tensors at the specified spin component |
| `spect` | Other even tensors | Unavailable |
| `specd` | Odd tensors | Odd tensors at the specified spin component |
| `specgt` | Odd spin doublets in the symplectic fundamental | Unavailable |

Use `finite` or `finitemats` for spectra, in `SP2KSZ` with `specs` also FDM.

## Advanced Initializer Hooks

`nrginit++`
supports `hook_basis` and stops if one of the other hooks is set.
The files are executed as code: use only those that you trust.

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `disccheck` | presence flag | absent | Legacy `nrginit` only: print checks of the Wilson coefficients when the key is present. |
| `Hcsimpl` | Mathematica file | empty | Legacy `nrginit` loads code while simplifying and checking the conduction Hamiltonian. |
| `hook_basis` | Wolfram Language file | empty | Code executed during basis construction. For `nrginit++` see [native basis hooks](native-models.md#native-basis-hooks). |
| `hook_pre_lanczosinit` | Mathematica file | empty | Legacy `nrginit` loads code before Wilson-chain initialization. |
| `hook_post_lanczosinit` | Mathematica file | empty | Legacy `nrginit` loads code after Wilson-chain initialization. |
| `hook_bcs` | Mathematica file | empty | Legacy `nrginit` loads code while applying superconducting coefficient changes. |

## Initializer Options

`options` is a whitespace-separated list. An option marked with a value is
written as `name=value`, for example `options=COMPLEX Nph=20`.

| Option | Effect | Available in |
| --- | --- | --- |
| `COMPLEX` | complex matrix elements in `data`; the solver then needs [twice the memory and several times the time](parallelism.md#memory-and-disk-space) | both |
| `Nph=N`, `Nph1=N`, `Nph2=N` | largest occupation of one or two [oscillators](native-models.md#oscillators) | both, if the model uses it |
| `Ncut=N` | cutoff of the [Floquet](floquet-nrginit.md) index, a nonnegative decimal integer; required exactly once in Floquet models | both |
| `GENERATE_TEMPLATE` | write a [template](nrginit-workflow.md#reusable-templates) `data.in` for `instantiate` instead of `data` | both |
| `GENERATE_TEMPLATE_ALL` | `nrginit`: also write the operators as templates; `nrginit++`: only for [a QS model with a localized spin next to a dot](native-models.md#a-localized-spin-next-to-a-dot) | both |
| `GENERATE_TEMPLATE_F` | also write the fermion matrices of the last site as templates | `nrginit` |
| `PARAMPRE` | insert the parameter values before the matrix representation is calculated | both; no effect on the result |
| `SCHUR` | accepted for compatibility | `nrginit++` |
| `NOSCHUR` | diagonalize with `Eigensystem` instead of the Schur decomposition. The eigenvectors of degenerate levels may then not be orthogonal | `nrginit` |
| `NOGSSHIFT` | do not subtract the ground-state energy of the seed | `nrginit` |
| `LRTRICK` | two channels: use basis states with definite mirror parity without labeling the subspaces by parity; the model must set `lrchain` | `nrginit` |
| `LRSPIN` | construct the states with definite parity after adding the spin kets instead of before | `nrginit` |
| `EPSCLIP` | write numbers with magnitude below $10^{-300}$ as zero; [refused](nrginit-legacy.md#scaling-and-diagnostics) with RKPW | `nrginit` |
| `CHOP` | write numbers with magnitude below $10^{-12}$ as zero; refused with RKPW, also with `tri=cpp` or `none` and `tridiag_method=rkpw` | `nrginit` |
| `WRITE` | write the basis, Hamiltonian and operators to files | `nrginit` |
| `READBASIS`, `READHAM`, `READOPS` | read the basis, Hamiltonian and operators from files | `nrginit` |

`nrginit++` stops if it finds an option from the rows marked `nrginit`.

`READHAM`, `READOPS`, and `READBASIS` reuse files by name without checking
which model or basis produced them. For a changed model or sign convention,
follow the [clean regeneration procedure](nrginit-legacy.md#working-directory-and-results).

A template contains the values of `ops` and of model options such as `Nph=N`; `instantiate` reads the model parameters, `bcsgap`,
the band and the settings of the chain from `param`. The
[section on templates](nrginit-workflow.md#reusable-templates) gives the supported models and symmetry types.
A template of legacy `nrginit` for single-channel `SPSU2` with real coefficients requires `band=flat` and `bcsgap` or `bcsgap1`.

## The `[extra]` Block

`[extra]` contains the parameters of the model. The [model catalogue](model-catalogue.md)
lists those of the built-in models; a local model can use any names.

- A value is a number (`0.1`, `1e-3`) or an expression with a leading `!` (`!1/3`, `!Pi/4`). The expression can contain
  numbers and the [functions of the language](native-models.md#the-language), but no other parameters.
- `nrginit++` replaces the names of these entries in the Hamiltonian by their values. With another value, e.g. `eps=1/3`, it stops with
  `Unresolved symbol eps`. The spins of the built-in Kondo models are an exception: they accept `1/2`.
- `nrginit++` [warns](native-models.md#parameters-of-the-model) about entries that nothing reads. Legacy `nrginit` and `instantiate`
  with a template ignore them without a message.
- Model files can read the text of an entry with `param[name, "extra"]`.
- With `floquet=true`, `nrg` requires `Omega` in `[extra]` and an operator named `m`
  in `data` (`ops=m`). `Omega` must be a finite positive decimal number,
  not an `!` expression. See [Floquet model construction](floquet-nrginit.md).
