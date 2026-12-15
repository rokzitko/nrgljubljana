# Model Initialization

Run `nrginit++` from the directory containing `param`. It constructs the
symmetry-adapted basis, diagonalizes the initial Hamiltonian, and writes the
requested operators and Wilson-chain data for `nrg`. Built-in models and
local `.m` models using the supported Wolfram Language and SNEG subset run
without an external kernel. Start with the
[first end-to-end calculation](getting-started.md#first-end-to-end-calculation).
With `tdnrg=initial` or `tdnrg=final` in `[param]`, `nrginit++` also writes
`seed.vec`, the seed eigenvectors for a [Hamiltonian quench](tdnrg.md#running-a-quench).
For a [local operator quench](tdnrg.md#local-operator-quenches), put the
preparation operator and observables in `ops`; `tdnrg=local` uses `data` alone.

For models that need arbitrary Wolfram code, custom band scripts, or
legacy basis and chain hooks beyond the native subset, use the
[legacy `nrginit` launcher](#legacy-mathematica-initialization).

<a id="native-qs-anderson-initialization"></a>

## Native initialization

For normal bands, QS and QSZ support flat bands with discretization
`Y` (Yoshida), `C` (Campo–Oliveira), or `Z`, and tabulated bands with `Z`.
Builds with `SYM_MORE=ON` support real SPU1
and SPSU2 seeds with the same flat-band discretizations and constant
superconducting pairing. Use SPSU2 for a spin-rotation-invariant
Hamiltonian with `polarized=false`. The same build supports `ISO`,
`ISO2`, and `ISOSZ` with particle-hole-symmetric flat bands and
`polarized=false`, `substeps=false`. Use `delta=0` for an isospin-symmetric
SIAM. ISO and ISO2 conserve both isospin and SU(2) spin. ISOSZ
conserves isospin and spin projection. ISO2 shifts the isospin
staggering by one site in the second channel.

Builds with `SYM_ALL=ON` also support real flat-band seeds for U1,
NONE, P, PP, QSZ4, and SPZ4. U1 preserves total charge, P preserves
total fermion parity, and PP preserves parity in each channel. Use
`model=ZERO` and `Ninit=0` for two independent Wilson orbitals with PP.
NONE groups all seed states into one sector. QSZ4 preserves charge
and the spin label modulo four, while SPZ4 preserves the spin label
modulo four and permits pairing.

The same build supports QSLR, QSZLR, ISOLR, ISO2LR, ISOSZLR,
SPSU2LR, and SPU1LR with identical flat bands, `polarized=false`,
and `substeps=false`. Both channels use the same pairing in SPSU2LR
and SPU1LR. A one-channel SPU1LR seed has parity `+1` in every sector.

With `SYM_ALL=ON`, real flat-band SU2 seeds use total isospin as their
sector label. Set `delta=0` for a built-in SU2 Anderson model.
DBLSU2 and DBLISOSZ keep separate isospins for the two channels.
DBLQSZ keeps separate charges. DBLQSZ and DBLISOSZ also resolve
total spin projection. These seeds use `polarized=false` and
`substeps=false`.

The same build supports spinless flat-band seeds for `SL` and `SL3`
with `polarized=false` and `substeps=false`. The basis retains the
spin-up modes of the model operators. `SL` conserves total charge
and `SL3` conserves the charge of each of three channels.

With `SYM_ALL=ON`, native `QSTZ` and `QSZTZ` seeds use three identical
flat-band channels with `Ninit=0`, `polarized=false`, and `substeps=false`.
Supply a local model with zero or one impurity orbital and declare its
orbital charge as shown below.

The same build supports `QST` and `QJ` bath seeds with three
identical flat bands, `Ninit=0`, `polarized=false`, and `substeps=false`.
Use `model=ZERO3CH` or a local model declaring `def3ch[0]`. A local
`QST` or `SPSU2` model can also include neutral impurity states.

Use [`instantiate --sp2k-kondo`](howto-multichannel.md#kondo-model-with-symplectic-symmetry)
to prepare an ordinary spin coupled to a symplectic bath. A [structured bath](howto-multichannel.md#structured-baths)
uses `band=powerlaw` and `exponent` or `band=asymode` and a mirrored DOS table;
regenerate `data` after changing the bath. Set the integer or
half-integer impurity `spin` in `[extra]` (default `1`). Regenerate `data` when
changing the spin or couplings, including `anisotropy`, `B` and `D4` for `SP2KSZ`, or adding
`Sz_imp` or `Qzz_imp` to `[param] ops`. For `SP2KSU2`, set `ops=S_imp Q_imp`
before generating `data` for the rank-1 and rank-2 tensors, or `ops=f0 T_imp`
for the [local electron and scattering vertex](howto-multichannel.md#single-particle-scattering).
The [fixed-point analysis](howto-multichannel.md#boundary-perturbations-at-isotropy)
also requests `X_imp`, `Channel_imp` and `Potential_0` before generation.
For `SP2KGSU2` and `SP2KGSZ` supply [group sizes and exchanges](howto-multichannel.md#groups-of-equivalent-channels)
in `[extra]`. Regenerate `data` after changing their values or order.
For a [spin-mixing impurity](howto-multichannel.md#rhombic-anisotropy-and-transverse-fields)
set `symtype=SP2K` or select a conserved $\pi$ rotation. Regenerate `data`
after changing the rotation axis, `E`, `Bx`, `By` or `spinmatrix`.
For an [impurity in the symplectic fundamental](sp2k-impurities.md#fundamental-symplectic-kondo-impurity),
use `instantiate --sp2k-fundamental-kondo` with `SP2KSU2`. Regenerate
`data` after changing `[extra] channels`, `jsp`, the chain or `ops`.
For a [reduced impurity model](sp2k-impurities.md), use `instantiate --sp2k-impurity FILE`.
The file supplies the channel count, Hamiltonian blocks, reduced tensors
and optional [coupled observables](sp2k-impurities.md#coupled-observables).
Regenerate `data` after editing it or adding operators to `ops`.
`instantiate --sp2k-anderson-hund` generates the reduced model directly
for [equivalent Hund-coupled orbitals](sp2k-impurities.md#multiorbital-andersonhund-impurity);
regenerate after changing `channels`, `JH`, `V` or the requested operators.
With a [matrix Wilson chain](matrix-wilson-chains.md), prepare a matching seed
for site `Ninit` and give `chain_file` to the solver. With `tri=none` and
`chain_file` in `param`, `nrginit++` takes the seed's coupling and site-zero
energy from that file ([seeds from the chain](matrix-wilson-chains.md#seeds-from-the-chain)).

The built-in SIAM has one channel and one impurity orbital. At
`Ninit=0`, `1`, or `2`, the seed includes Wilson sites
`0..Ninit`. Set `Nmax` or derive the chain length with `Tmin` or
`Tmin_ratio`. For an iterative run, `Nmax` must exceed `Ninit`.

Use `tri=old` for native Lanczos or `tri=rkpw` for native RKPW to write
the full chain. With `tri=cpp`, `nrginit++` writes the coefficients
through `Ninit` and the star tables for reconstruction by `nrg` using
`tridiag_method`. Existing inputs can keep a positive integer `prec`
for Mathematica. Use `preccpp` to set the native Lanczos precision.
Use `tri=none` for a seed that will receive Wilson coefficients from an
external source. `tridiag_method` still selects the backend through `Ninit`.
Omit `gap` or set `gap=0`. `nrginit++` rejects a nonzero staggered onsite
shift. Use `bcsgap` for constant superconducting pairing or `hardgap=true`
and `boundary` for a supported tabulated hard-gap bath.

The default model is `SIAM`. To include a local Zeeman term $B S_z$ on the
impurity, set `variant=MAGFIELD` and supply a finite `B` in `[extra]`.
Use QSZ, SPU1, SPU1LR, ISOSZ, SU2, U1, NONE, P, QSZ4, or SPZ4 for a nonzero local
field. The same variant accepts `B=0` in SPSU2, ISO, and ISO2.
Use `variant=EPS` to supply the impurity level `eps` directly in
`[extra]`. The `MAGFIELDEPS` variant also reads the longitudinal field
`B` from that section.

With `symtype=QSZ`, `polarized=true` writes separate coefficient sets
for spin up and spin down. For a bulk Zeeman field, also set
`band=flat_with_bulk_field` and `discretization=Z`. The finite parameter
`bulkh` defaults to zero and satisfies `|bulkh| < 2`. It shifts the
spin-up band center by `bulkh/2` and the spin-down center by
`-bulkh/2` in units of the half bandwidth. `bandrescale` sets the
physical half bandwidth. In either flat band, `globalB` with
`polarized=true` adds a field on Wilson site zero of every channel in
the same units. The site-zero term is included in the seed with
`tri=cpp`. In a polarized flat band QSZ4 adds `globalB/2` to the
spin-up coefficient, and U1 adds `-globalB/2`. Both make the opposite
shift for spin down.

For a tabulated hybridization use `band=asymode`, `polarized=false`,
and `discretization=Z`. The two-column `dos` file (default
`Delta.dat`) supplies energies and densities in physical units. Generate
`FSOL.dat` and `FSOLNEG.dat` with `adapt P` and `adapt N`. Set
`solpath=.` for tables in the calculation directory. The default
`solpath=..` looks in the parent directory. Use the same
`density_interpolation` in `adapt` and `nrginit++`.
For each channel after the first, append its one-based number to all
three input names. Channel two uses `Delta.dat2`, `FSOL.dat2`, and
`FSOLNEG.dat2`. Each channel is discretized from its own inputs.

The hybridization amplitude is $\sqrt{\theta/\pi}$ with
$\theta$ the integrated tabulated density. For ungapped bands, the
representative-energy coefficient at `xmax-1` (default `xmax=30`)
sets the tail of the logarithmic mesh. A representative can fall on either
side of zero and carries the weight integrated over its original shell.
For `hardgap=true` with
nonzero `boundary`, use the fixed-mesh integral preparation and tables
that cover every representative energy. The hybridization weight
then uses the retained star above the gap. See
[bounded hard gaps](#bounded-hard-gaps).

### Manual scalar chains

In QS and QSZ, select `band=manual` with `tri=manual` to import real
Wilson coefficients from the calculation directory. For a single set,
supply `xi.dat`, `zeta.dat`, and `theta.dat`. For multiple sets, number
each file starting at one, as in `xi1.dat`. In polarized QSZ, list all
spin-up channels before all spin-down channels.

The initializer reads the hopping and onsite coefficients from site zero
through `Nmax` and multiplies them by `bandrescale`. The onsite energy
at site zero contributes to the seed Hamiltonian. `theta` is the
nonnegative weight for the impurity hopping. A negative `Gamma` uses
the tabulated weight directly, and a nonnegative `Gamma` multiplies it.

For SPU1 and SPSU2, `band=manual` with `tri=manual_nambu_new` also reads
`scdelta.dat` and `sckappa.dat` for onsite and intersite pairing.
Supply both through `Nmax`, using the same numbering and units as `xi`
and `zeta`. These **files** still follow the coefficient-set layout: in a
polarized one-channel calculation supply both numbered file sets, with
the same singlet pairing for both spins. The initializer includes pairing on all retained sites and
bonds in the seed Hamiltonian.
Use `options=COMPLEX` and two columns for complex hopping or pairing
coefficients. The columns give the real and imaginary parts on each site.

For two-channel QS and QSZ, `tri=manual` can also import channel mixing.
Set `rungs=true` and supply numbered `xiR` hopping and `zetaR` onsite
tables. With `polarized=true` in QSZ, give both spin-up sets before the
spin-down sets. Use `band=flat` for the flat-band hybridization weight
or `band=manual` to import the weight from the `theta` tables.

### Yoshida DMFT bands

Set `band=dmft` and `discretization=Yoshida` or `C` for a real hybridization
specified by a scalar Wolfram Language expression in `[dmft] gamma`.
Native support covers QS, QSZ, SPSU2, SPU1, U1, NONE, P, PP, QSZ4,
and SPZ4 in builds that include the selected symmetry.

`eps` is the band energy in units of `bandrescale`, in the interval
$[-1,1]$. `ch` numbers coefficient sets starting at one. With
`polarized=true`, all spin-up channels precede the spin-down channels.
The following parameters give the two spin components of a one-channel
SIAM different densities.

```ini
[dmft]
gamma=If[ch==1, 1+0.7 eps, 1-0.5 eps]

[param]
symtype=QSZ
polarized=true
band=dmft
discretization=Yoshida
Nmax=8
```

The hybridization must be finite and nonnegative. `nrginit++`
numerically integrates its weight and energy moments on each logarithmic
shell. Yoshida uses the weighted arithmetic mean of the shell energy,
and Campo–Oliveira (`C`) uses the weighted harmonic mean. Empty shells
have zero amplitude and use the shell midpoint. The initializer normalizes the retained
weights and checks their sum against the integrated band weight, using
`[dmft] discchecksum` with a default of `1e-10`. Increasing `mMAX`
retains more shells near zero. The same star supplies full and deferred
chains.

The local hopping to each band is
$\sqrt{A_\Lambda\thinspace\mathrm{bandrescale}\thinspace\Gamma\thinspace\theta_{\rm ch}/\pi}$,
where $\theta_{\rm ch}$ is the integral of `gamma` over the normalized
band. A negative `Gamma` selects a unit multiplier for $\theta_{\rm ch}$.
`thetaCh[ch]` gives the integrated band weight in a local model.
Native integration uses machine arithmetic.
Select `band=cosine` with `discretization=Yoshida` or `Z` for the legacy
semicircular hybridization. It has $\gamma(\epsilon)=\sqrt{1-\epsilon^2}$
on the normalized band and integrated weight $\pi/2$. For Z, the
initializer integrates the logarithmic shell weights and obtains the
representative energies from the integrated discretization equation.
The pole equation uses the legacy $10^{-5}$ band-edge regularizer.

### Models and local operators

For direct seed generation, `U`, `delta`, and `Gamma` can be real
expressions prefixed with `!`. For example, `delta=!1/10` sets the
impurity level shift to one tenth. These values follow the same
`[extra]` precedence as numeric literals.

A direct QS seed can also use the legacy `spinless=true` projection.
The initializer retains the fully spin-up highest weights and labels
their sectors by the electron count and spin multiplicity. The solver
then runs the QS iteration.

Set `Nmax=0` and `Ninit=0` to generate the site-zero seed with no further
Wilson iterations. The file still includes the site-zero coefficient tables.
The iterative solver uses a positive chain length.

A local model can set `MAKEPHONON=1` and construct a truncated oscillator
with `phononnumber[nph]`, `phononplus[nph]`, and `phononminus[nph]`.
Read `nph` from `options=Nph=5` with `ToExpression[optionvalue["Nph"]]`.
`phononx[nph]` is the sum of the raising and lowering operators. The
oscillator preserves the fermionic sector labels.

For two independent oscillators, set `MAKEPHONON=2` and supply both
occupation cutoffs. The two-argument forms such as
`phononnumber[2, {nph1, nph2}]` act on the specified mode, numbered from one.
Use `options=Nph1=1 Nph2=2` to provide separate cutoffs to the local model.
`phononbasis[nph]` or `phononbasis[{nph1, nph2}]` lists the occupation
kets from zero through each cutoff.

For a local spin followed by one oscillator, declare `MAKESPINKET = j`
and `MAKEPHONONTENSOR = 1` and give the occupation cutoff as `nph`.
Use `ketbratensorproduct[spinketbraZ[j], phononx[nph]]` for the
longitudinal interaction. The spin supplies its usual contribution to the
sector labels. The oscillator multiplies the number of states per sector.
`phononid[nph]` is the oscillator identity. In a two-coordinate oscillator
basis, `nc[ket[m,p], bra[n,q]]` acts as the matrix unit
$|m,p\rangle\langle n,q|$.

A local QS model can put one localized spin next to a spinful dot at
`Ninit=0` in a single channel. For example, use `def1ch[1]`,
`MAKESPINKET = 1/2` and
`spinKetExchange[1/2, {1}, d[]]` in the exchange term.
Spin constructors accept integer and half-integer $S$ up to 6.
In `modeloperators.m`, `calcopq["name"]` checks the requested `ops`
list and `mtDoubletOp` accepts a creation/annihilation callback returning a
local tensor operator.
The same real QS model can generate a reusable bath template with
`options=GENERATE_TEMPLATE GENERATE_TEMPLATE_ALL`. Supply the numerical
local parameters at generation time, and run `instantiate --template-dir .`
with the current bath and twist to obtain `data`. Regenerate the bundle when
changing the local model.

The spin-flip hopping term `spinfliphopphi[a, b, phi]` carries
$e^{i\phi}$ from orbital `b` to `a` with the opposite spin.
For a phase current, take `D[Hc, phi]` with `phi` still symbolic,
then substitute the numerical `params` in the observable.

To instantiate an archived real, single-channel SPSU2 template, specify
`band=flat` with a real `bcsgap` or `bcsgap1` and run `instantiate --template-dir DIR`
with the saved `data.in` and recipes in `DIR`.

A local SPSU2 model, such as the Anderson–Holstein model with
`options=GENERATE_TEMPLATE Nph=value`, writes a new symbolic bundle like any
other [reusable template](#reusable-templates). Set `band=flat` and keep the phonon cutoff fixed
when changing `omega`, `g`, the pairing gap, or the impurity parameters
with `instantiate`.

Local SPU1 models can append a finite Floquet mode coordinate with
`floquet=true` and an `Ncut` option. The model declares `MAKEFLOQUET=1`
and exports the mode number operator `m`. See [Floquet model construction](floquet-nrginit.md).

`model=CLEAN` prepares one conduction channel with zero impurity orbitals.
`model=ZERO` prepares two such channels. Set `variant=COUPLED` to add
$t$ times the hopping operator between their site-zero orbitals. The
initializer reads `t` from `[extra]` or `[param]` with a default of zero.
`model=ZERO3CH` supplies three independent conduction channels for
symmetries that support three channels.
A local QS model can use `def4ch[0]; H = H0;` for four independent
conduction channels at `Ninit=0`.
`model=ONE` with `variant=SIAM` couples one Anderson impurity orbital to
both channels. With QSZ, SPU1, ISOSZ, their LR variants, SU2, U1, NONE, P,
QSZ4, or SPZ4, `variant=SIAMFIELD` adds the local field `[extra] B`
to that model.
For `model=SIAM`, the archived `variant=MAGFIELD` inputs also work in
QS and SPSU2 with `[extra] B=0`.

`model=SIDE` hybridizes `d[]` with one conduction channel and couples
the second dot `a[]` to `d[]` by hopping `t`. Both dots use the same
`U` and `delta`. Use `variant=MAGFIELD` to apply the longitudinal
field `[extra] B` to both dots with a compatible symmetry such as QSZ.
In QS and QSZ, `ops=n_d n_a SaSd` gives the two occupations and
the interdot spin correlation.

`model=SIAM` with `variant=MAJORANAUPDO` adds anomalous hopping
between `f[0]` and `d[]`. The `[extra]` factors `majdeltaup` and
`majdeltado` scale the equal-spin terms, and `anodelta` scales the
opposite-spin terms. Use `symtype=P` for general real couplings.
Local models can also use `anomaloushop[f[0], d[]]` and SNEG
fermion expressions such as `f[CR, 0, UP]` and `d[AN, DO]`.

`model=SU4` hybridizes `d[]` and `a[]` with separate Wilson channels
and uses the charging term $U(n_d+n_a-\varphi)^2/2$. For a polarized
bath the up-spin hoppings use coefficient sets 1 and 2, the down-spin
hoppings sets 3 and 4, in the same dot order. Set `phi` for
$\varphi$ and use `B` and `Borb` for the spin and orbital fields.
In QSZ, `Ppar` and `Pperp` measure parallel and antiparallel spin
occupations of the two singly occupied dots. `Sz` and `Sxy` give the
longitudinal and transverse parts of `SaSd`.

`model=SL3` couples the spinless orbitals `d[]`, `a[]`, and `b[]`
to Wilson channels 0, 1, and 2, respectively. Their levels and
hybridization widths use `eps1` through `eps3` and `Gamma1` through
`Gamma3` in `[extra]`. The repulsion `V` multiplies each pair of dot
occupations. Use `symtype=SL3` to conserve each channel's charge.

Use `variant=KONDO` with `model=SIAM`, `ONE`, or `3CH1` for a singly
occupied impurity coupled by spin exchange to one, two, or three
channels. Set `Jkondo` in `[extra]` for the one-channel model and
`Jkondo1`, `Jkondo2`, and, for `3CH1`, `Jkondo3` for the other models.
Use `Ninit=0` for `ONE` and `3CH1`. The exchange uses the Yoshida
correction factor for `discretization=Y`. For `ISOLR`, set equal
couplings in `ONE`. Use `substeps=true` for interleaved iteration with
a symmetry such as `QS`. The archived `ONE` inputs also use `JKONDONEW`.

`model=ONE` with `variant=SDS` prepares a [symmetric superconducting junction](howto-superconducting.md#sds-junction-in-even-and-odd-channels).
Use an unpolarized flat band, a pairing symmetry such as `SPSU2`, and
opposite real gaps, e.g. `bcsgap1=0.05` and `bcsgap2=-0.05`. Each gap
keeps its supplied sign from site zero onward. Set `phi` in `[extra]`
and request `ops=jc2` for the current. A local model using the same real
hoppings can call `sdsgapcheck[]` after `def2ch[1]` to check its inputs.

For SPU1, SPSU2, their LR variants, SPZ4, P, PP, or NONE, set
`bcsgap` in `[param]` for all channels or specify `bcsgap1`, ..., `bcsgapK`
for all K physical channels. Do not mix the two forms. Spin
polarization doubles the number of normal tables, not the number of
independent onsite singlet gaps. In a one-channel run `bcsgap1` suffices
and nonzero `bcsgap2` is an error. Omitting these settings gives zero
pairing. Each gap has the same sign on
every Wilson site. `bandrescale` multiplies each pairing coefficient. This term
appears in `H0` on all retained Wilson sites and is written through
`Nmax` for either full or deferred normal-chain reconstruction.
`coefdelta[ch,i]` gives the physical pairing coefficient in a local
superconducting model. In a polarized SPU1, SPZ4, P, PP, or NONE
flat band with `tri=old` or `rkpw`, `globalh` shifts every spin-up onsite energy by
`bandrescale * globalh / 2` and every spin-down onsite energy by its negative.

Set `substeps=true` to add one channel at a time in the solver. Use
`Ninit=0` for direct seed generation with interleaved iteration. `Nmax`
still gives the last Wilson site in each channel. Direct generation
accepts `options=PARAMPRE` and resolves the parameters before building
the numerical Hamiltonian.

To supply a local Wolfram Language model, set `model=custom.m` and
assign the Hamiltonian to `H`. Put the file next to `param`. The following
example starts from the bath `H0` and hybridization `Hc` prepared by `def1ch[1]`
and raises the Anderson level by one third in the input energy units.

```mathematica
def1ch[1];
H1 = (delta + 1/3) number[d[]] + (U/2) isozsq[d[]];
H = H0 + H1 + Hc;
```

When adapting an existing definition, copy its channel declaration,
Hamiltonian terms, and supporting functions into the local `.m` file.
Put model-specific numbers in `[extra]` and any requested operator
definitions in `modeloperators.m`. Keep `H1` and `Hc` available when an
operator definition uses them. Run `nrginit++` with the intended symmetry
and check the seed spectrum and requested observables before a parameter
sweep. See [native observables](#native-observables) for the operator
registration forms.

For a direct seed, assign a fermionic projector to `BASISRULE` as an
expression or a string. For example, `BASISRULE = "projector1[d[]]"`
retains one electron on the indicated spinful impurity. Use `nc` to
combine commuting projectors or use a creation callback to project
onto the occupation of a rotated orbital. The projector must be
Hermitian, idempotent, and preserve the selected symmetry. The
initializer restricts the Hamiltonian, Wilson boundary operators,
and observables to its unit-eigenvalue space.

The subset supports numeric arithmetic, quoted strings, and immediate
assignments to symbols. Function definitions accept literal arguments
and blanks such as `n_Integer`, `basis_List`, or `orbital_Function`.
Use `__` to match one or more arguments and `___` to match zero or
more arguments, with one sequence blank per argument list.
For example, `op_[j___]` matches a native orbital such as `f[0]` and
binds its head `op` and labels `j`. A definition can then form the creation
operator with `op[CR, j, UP]`. Delayed definitions also accept numeric conditions.
`If` evaluates the selected branch of a Boolean
condition. Use `!` to negate a condition, `&&` and `||` to combine conditions
with short-circuit evaluation, and `===` for strict equality.
`MyAssert[expr]` requires `expr` to evaluate to `True`. A pure function written `expr &`
uses `#` or `#1` for its first argument and `#2`, `#3`, and so on for
later arguments. `##` passes the argument sequence. Use
`Function[{x, y}, expr]` to name the arguments.
`Sum`, `Table`, and `Do` accept finite ranges over integers or exact
rationals and iterators over explicit lists.
`Length[list]` counts list entries. Use `list[[i]]` to select an entry
or `list[[i,j]]` to index nested lists. Negative indices count from the end.
`Module[{locals}, expr]` provides scoped variables and `With[{x = val}, expr]`
binds local constants. The forms `f @ x` and `x // f` apply `f` to
one argument. Use `x ~ f ~ y` for two arguments.
`Map` (`/@`), `Apply` (`@@`), and `Apply[f, expr, {1}]` (`f @@@ expr`)
transform lists or other supported calls. Parenthesize a pure function
before an infix mapping, as in `(#^2 &) /@ values`.
`Cases[expr, pattern]` matches immediate elements of an expression and
accepts replacement values via `pattern -> value` or `pattern :> value`.
`SetAttributes[f, Listable]` makes a local function thread over lists.
`Dot` (`.`) contracts vectors and matrices, including scalar matrices
acting on operator vectors. Use `Transpose` to transpose a rectangular matrix and
`MatrixExp` to exponentiate a numerical square matrix.
Use `Normal[Series[expr, {x, x0, n}]]` to build a truncated Taylor
polynomial for scalar expressions supported by `D`.
`param[name, section]` reads a string from `[param]` or `[extra]`.
`paramexists[name, section]` checks whether that section contains the key.
`MyError[message]` stops generation and reports the message.
`Print2` prints diagnostics, and `MyVPrint[level, message]` prints
when `mmadebug` is at least `level`.
Use `ToExpression` to evaluate a string in the supported subset.
Use semicolons to separate expressions.

A local model defaults to one channel and one impurity orbital. Use
`def1ch[n]`, `def2ch[n]`, `def3ch[n]`, or `def4ch[n]` to declare the
channel and impurity counts before using orbitals. For a spinful seed,
the argument `n` selects zero, one, or two impurity orbitals. Their names
are `d[]` and `a[]`. A model can instead write its impurity orbitals with
an integer index, `d[1]`, `d[2]`, and list them in `impuritybasis`, one entry
per declared orbital: entry k becomes impurity orbital k of the seed, in
place of the k-th declared name, so

```mathematica
def2ch[2];
impuritybasis = {d[1], d[2]};
H = H0 + U hubbard[d[1]] + U hubbard[d[2]]
  + gammaPolCh[1] hop[f[0], d[1]] + gammaPolCh[2] hop[f[1], d[2]];
```

gives the seed of the same model with `d[]` and `a[]`. Every impurity
orbital the model and its operators use must then be in the list.
`f[ch]` selects Wilson site zero and `f[ch,i]` selects site `i`. The orbital
channel index `ch` starts at zero. The declarations set `H0` to the band
Hamiltonian through `Ninit`. Coefficient functions `coefxi[ch,i]`,
`coefzeta[ch,i]`, and `thetaCh[ch]` number their sets from one.
With `polarized=true`, the spin-up sets precede the spin-down sets.
Channels share the coefficients in a flat band. A spinful seed can
contain up to four orbitals, counting the impurity orbitals and all
retained Wilson sites. A spinful seed with three channels can include
one impurity at `Ninit=0`. Spinless models can use `b[]` as a third
impurity and include up to eight orbitals.

For an isospin-symmetric model, `nnop[d[]] = -1` assigns the impurity
the opposite phase to site zero of the first Wilson channel. The
isospin phase is $(-1)^n$ for the assigned integer $n$. An impurity
hopping to a Wilson orbital needs the opposite phase. The Wilson
site phases follow their site indices, with the ISO2 shift in channel 1.

For a two-channel LR seed, a model can assign `lrchain` to a list
of all retained orbitals. Reflection reverses the order of the list.
For example, `lrchain = {f[0], d[], f[1]}` exchanges the channel ends
and fixes the central impurity. Each Wilson orbital must reflect to the
same site index in the other channel. If `lrchain` is omitted, the
initializer places the impurity orbitals between the two Wilson chains.
Keep `lrextrarule={}` for reflection of the orbitals alone.
The `nnop` phases agree on reflected orbitals for ISOLR and ISOSZLR
and have opposite signs for ISO2LR.

In a DBL model, the two halves of an explicit `lrchain` supply
the orbital groups for channel 0 and channel 1. Each half includes
its own Wilson sites. With the default grouping, `d[]` belongs to
channel 0 and `a[]` belongs to channel 1. The Hamiltonian must preserve
the charge of each group for DBLQSZ or the staggered isospin of each
group for DBLSU2 and DBLISOSZ.

An `SL3` model uses three orbital groups. By default, `d[]`, `a[]`,
and `b[]` belong to channels 0, 1, and 2, respectively. If the model
assigns `lrchain`, its three equal-sized groups each include the
retained Wilson sites of their channel.

`nc[a,b]`, `a ** b`, and `a \[CenterDot] b` preserve the product order.
`conj[op]` gives the adjoint. `pow[op,n]`, `fastpow[op,n]`, and `op^n`
use ordered multiplication for nonnegative integer powers of an operator.
Most local constructors accept bare impurity names such as `d` and
orbitals defined by pure functions. The function returns the creation
operator for its `CR` and spin arguments. The initializer uses the
adjoint to obtain the annihilation operator. For example,
`even = (d[#1,#2] + f[#1,0,#2])/Sqrt[2]&` defines an even orbital for
`number[even]` or `hop[even, d[]]`. Listable constructors such as
`number`, `hubbard`, `hop`, `conj`, and `spinxyz` thread over lists.

`number[orbital, UP]` and `number[orbital, DO]` select a single spin.
`hubbard[orbital]` measures double occupation, `chargecharge[a,b]`
multiplies unshifted occupations, and `isozsq[orbital]` gives
$(n-1)^2$. `projector[orbital, PROJ0]`, `PROJUP`, `PROJDO`, `PROJ2`,
`PROJ1`, and `PROJ02` select the empty, spin-up, spin-down, doubly
occupied, singly occupied, and even-charge subspaces. The corresponding
standalone constructors are `projector0`, `projectorUP`, `projectorDO`,
`projector2`, `projector1`, and `projector02`.
`outofdiag20` and `outofdiag02` map between the empty and doubly occupied
states. `projectorE` and `projectorO` project onto their symmetric and
antisymmetric superpositions. `projectorEphi[orbital, phi]` and
`projectorOphi[orbital, phi]` include a relative phase.

`hop[a,b,spin]` selects one spin and `hop[a,b,sa,sb]` couples spin
`sb` on `b` to spin `sa` on `a`, including the adjoint.
`spinfliphop[a,b]` couples opposite spins.
`holehop[hole,particle]` couples a hole and a particle orbital.
`twohop[a,b]` transfers an opposite-spin pair in either direction
with the SNEG fermion sign.
`U`, `Gamma`, and `delta` are available as numeric model parameters.
The local pairing operators are `isospinplus[orbital]` for pair creation
and `2 isospinx[orbital]` for the sum of pair creation and annihilation.

`matrixhop[T, a, b]` forms $a^\dagger T b$ plus its adjoint. Supply a
$2\times 2$ matrix with row and column order `{UP, DO}`. A dense list
of rows or `SparseArray[{{row, column} -> value, ...}, {2, 2}]` works.
`clusterhop[T, a, b, delta, dimensions]` sums periodic bonds with
displacement `delta` and scalar or spin-matrix amplitude `T`.
Supply site functions `a` and `b` that return declared orbitals for a
zero-based site index in one dimension or a list of indices in several
dimensions. An optional final `"Twist" -> phases` sets the boundary
phases as a list, or as a scalar shared by all dimensions.
`bcs[orbital]` gives unit on-site pairing. Use `bcs[orbital, phase]`
for a phase or `bcs[Delta, orbital]` for an explicit amplitude.
`anhop[a,b]` is the spin-singlet interorbital pairing term, and
`genanhop[t,a,b]` multiplies the creation term by `t` and the
annihilation term by its conjugate. An optional final `UP` or `DO`
argument selects one pair component.

`PauliX`, `PauliY`, `PauliZ`, `PauliPlus`, and `PauliMinus` are
the SNEG spin matrices with `{UP, DO}` ordering.
`spinmatrixX[j]`, `spinmatrixY[j]`, `spinmatrixZ[j]`,
`spinmatrixP[j]`, `spinmatrixM[j]`, and `spinmatrixI[j]` give
angular-momentum matrices in descending magnetic quantum number.
`spinxyzgen[g]` accepts a creation callback `g[spin]`. The form
`spinxyzgen[g,j]` passes magnetic quantum numbers from $j$ to $-j$.
`spinxyz[orbital]` returns the three spin components and
`spinss[orbital]` builds the squared spin. `spinspin[a,b]` gives the
spin exchange. The `x`, `y`, `z`, `xy`, `pm`, and `mp` suffixes
select individual Cartesian or ladder terms. `spinspinsymmetric[list]`
averages the spin exchange over distinct pairs.

`isospinxyz[orbital, index]` and `isospin[orbital, index]` return the
three isospin components. The integer index supplies the transverse
phase $(-1)^{\mathrm{index}}$ and defaults to zero. It also applies to
the transverse component constructors and the Nambu spinor
`nambu[orbital, index]`. `isoiso[a,b]` takes the scalar product of
the two isospins with sublattice indices from `nnop`.
`spinall[orbital]`, `manyspin[orbitals]`, and
`manyisospin[orbitals, indices]` return the three components followed
by their squared total. Omit `indices` to use zero indices on all orbitals.

`vev[op]` evaluates the empty-vacuum expectation of a numerical
fermionic operator or scalar. `normalorder[op]` subtracts this expectation
from the expression. For example, `normalorder[nc[d[AN,UP], d[CR,UP]]]`
has the matrix elements of `-number[d[],UP]`.
The model layer expands operator sums and products during evaluation.
It accepts `Expand[expr]` for these expressions and `snegrealconstants`
declarations for real parameters.

`Simplify[expr]` uses the fermion anticommutation relations to put
creation operators before annihilation operators, with increasing mode
indices within each group. It combines identical strings, discards
exactly zero coefficients, and returns a scalar when only the identity
contributes. For example,
`Simplify[nc[d[AN,UP], d[CR,UP]] + number[d[],UP]]` gives `1`.
For tensor operators, the same rules apply to the fermion factor of
each term. Use `Chop` for tolerance-based cleanup.

`Simplify` also collects matching scalar terms, including products of
the same factors, and reduces pairs such as `Sin[phi]^2 + Cos[phi]^2`.
It applies to each entry of a list. A deferred operator expression is
simplified when its numerical parameters are substituted.

Numeric entries in `[extra]` also produce `name -> value` rules in the
list `params` and bind `extraname` to the same value. A leading `!`
evaluates a numeric Wolfram expression, as in `phi=!Pi/4`. A model can append
symbol rules using `Join[params, {...}]`. The initializer applies the
resulting list to `H` before diagonalization. Use `expr /. rules` to
apply such rules within a model, or `expr //. rules` to repeat the
replacement until the expression stabilizes. Delayed replacements `pattern :> expr`
also match symbolic calls with literal arguments and named blanks.
Use explicit orbital labels when constructing nonzero fermion operators.
`thetaCh[ch]` is the normalized flat-band
weight of two or the integrated weight for `asymode` and `dmft`. For `Y`,
`gammaA` is the Yoshida hybridization correction
$A_\Lambda=\frac{\Lambda+1}{2(\Lambda-1)}\log\Lambda$. For `C` and `Z`,
`gammaA` is one. The single-orbital regression uses these bindings for
the impurity level, interaction, and hybridization.
[`test42_model_1orb` model](https://github.com/rokzitko/nrgljubljana/blob/master/test/c%2B%2B/test42_model_1orb/model.m)

The build-tree executable is `build/nrginit++/nrginit++`.

### Native basis hooks

Set `hook_basis=basis.m` for direct seed generation and put the basis
operation in that file. For example, a spectator spin can be declared
with `basisSpectatorSpin[1/2];`. Its spin matrices use the local factor
in the model, and both of its states carry the electronic sector label.
The charge operators `chargenumber[NQ]`, `chargeplus[NQ]`, and
`chargeminus[NQ]` use a local charge ladder from `-NQ` to `NQ`.
`basisChargeLadder[NQ];` declares that factor in the hook when the
Hamiltonian leaves it implicit. The raising and lowering operators
vanish at the ends of the ladder.

For two oscillator coordinates with cutoffs `{Nph, 1}`,
`basisParityMatch[f[0]];` retains states whose last coordinate matches
the fermion parity of `f[0]`. Hopping into that orbital must flip the
parity coordinate. The initializer applies the same parity flip to the
boundary fermion when that orbital is the boundary site.
The Hamiltonian must preserve the matched space.

For explicit electronic states, `vacuum[]` makes the empty Fock ket,
`ap[op, state]` applies an ordered fermionic operator, and
`nc[conj[left], right]` forms the overlap of two kets.
Delayed replacement rules can address elementary fermion factors by
orbital. For example, `H /. f[t_, ch_, s_] :> f[t, ch, 1-s]` flips the
spin index of site-zero Wilson fermions.

### Native orbital-projection models

Declare the channel count with `def3ch`. Wilson orbitals `f[1]`, `f[0]`,
and `f[-1]` carry orbital charges `+1`, `0`, and `-1`, respectively.
The coefficient functions number the corresponding sets from one.
For example, a local `QSTZ` Anderson model with an impurity of charge zero
can use the middle Wilson channel.

```mathematica
def3ch[1];
qstzImpurityCharges = {d[] -> 0};
H = H0 + H1 + gammaPolCh[2] hop[f[0], d[]];
```

For `QSZTZ`, use the name `qsztzImpurityCharges`. The Hamiltonian may
then include a local `spinz[d[]]` term. Declare an empty charge list with
`def3ch[0]` for a bath-only model. Use `impuritybasis = {d[index]}` to
retain a single indexed impurity and use the same `d[index]` in the
charge rule and the Hamiltonian (see [models and local operators](#models-and-local-operators)
for `impuritybasis` in general).

The original flat-band regression models can retain their delayed
replacement on `H0`. The flat band contributes zero to `H0` at
`Ninit=0`. Request `A_d` for `d[]` or register a named doublet for an
indexed impurity with `mtTzDoubletOp[name, d[index]]` in
`modeloperators.m`. The impurity charge for a doublet must be
`-1`, `0`, or `1`. For `QSZTZ`, use the `-u` or `-d` suffix
in `specd` to select the spin component.

For a custom doublet, `mtDoubletOp[name, callback]` evaluates the
callback with `(CR, deltaTz, spin)`, where `spin` is `UP` or `DO`.
The following QSZTZ example selects creation of a spin-up electron
in the central Wilson orbital.

```mathematica
mtDoubletOp["A0", If[#2 == 0 && #3 == UP, f[#1, 0, UP], 0]&]
```

In such expressions, `f[CR, tz, spin]`, `d[CR, spin]`, and
`d[CR, index, spin]` create fermions. Use `AN` for annihilation.
For transverse spin dynamics in QSZTZ, declare the physical spin ladders
with `mtQSZTZLadderOps`. QSTZ models use `sigma_d` or `sigma_f` for
the standard local spin-triplet spectra.
[Transverse spin operators](#transverse-spin-operators)

### Native QST and QJ baths

The three Wilson orbitals are `f[1]`, `f[0]`, and `f[-1]`, ordered by
descending orbital projection. For a local bath-only model, use

```mathematica
def3ch[0];
H = H0;
```

In `QST`, the seed conserves charge, SU(2) spin, and SU(2) orbital
momentum. Use `ops=orbsigma_F` and `specot=orbsigma_F-orbsigma_F` for
the bath orbital-moment spectrum. A model can supply its own
`orbmomentz[F]`, `orbmomentplus[F]`, and `orbmomentminus[F]` components.
To use a different argument and operator name, declare
`mtOrbTripletOp[name, orbital]` in `modeloperators.m` with the corresponding
component definitions. The initializer evaluates observable declarations
in the model's Wolfram Language context.

In `QJ`, the seed conserves charge and total angular momentum
$J=L+S$. A tensor component `fj[CR, j, m]` creates a bath electron
with total angular momentum `j` and projection `m`. For example,
declare a quadruplet in `modeloperators.m` and set
`ops=A_q` and `specq=A_q-A_q`.

```mathematica
mtOp["A_q", Function[{creation, projection}, fj[creation, 3/2, projection]], "q",
     (ireducTableQJ[ReleaseHold[#], 3/2]&)]
```

Use the `"d"` tag and rank `1/2` for a total-angular-momentum doublet.

### Native spin and orbital impurity states

`model=KONDO` selects a built-in single-channel spin impurity at
`Ninit=0`. Set `spin` and `Jkondo` in `[extra]`. Supply `B` for the
default longitudinal field, `B`, `anD`, and `anE` for
`variant=ANISONEW`, or `Bx`, `By`, and `Bz` for `variant=FIELDXYZ`.
Use zero for field or anisotropy components you omit from the Hamiltonian.
`model=KONDO2CH` couples the same impurity to two channels with
`Jkondo1` and `Jkondo2` in `[extra]`. It accepts the default
longitudinal field and `ANISONEW` variants. In both models the exchange
uses the Yoshida correction factor for `discretization=Y`.
[Magnetic anisotropy](howto-anisotropy.md)

`model=ONEKONDO2CH` couples `spin1` to two bath channels at `Ninit=0`.
`variant=FULL` uses exchange couplings `Jkondo1` and `Jkondo1ch2`, a
field in the $xz$ plane, and separate squared-spin terms along the three
axes. `variant=FULLBY` adds the $y$ component of the field. Set
`options=COMPLEX` for a nonzero $y$ field. Use equal exchanges in both
channels for `SPU1LR` reflection symmetry.
[Initializer parameters](parameter-reference.md#model-and-initialization)

`model=TWOKONDO` couples two neutral spins to one bath channel at
`Ninit=0`. Set `spin1`, `spin2`, `Jkondo1`, `Jkondo2`, and `B` in `[extra]`.
`model=TWOKONDO2CH` with `variant=FULL` adds exchange to the second bath,
direct exchange between the impurities, and separate field and anisotropy
couplings. Use a symmetry without channel reflection for this variant,
such as `SU2` for bath isospin. The bath exchange uses the Yoshida
correction factor for `discretization=Y`.
[Two-impurity parameters](parameter-reference.md#model-and-initialization)

Use a local model with `Ninit=0` and a flat unpolarized band to add
neutral impurity states. Declare zero fermionic impurities with
`def1ch[0]`, `def2ch[0]`, or `def3ch[0]` for one, two, or three channels.
Set `MAKESPINKET` and `MAKEORBKET` to exact integer or half-integer angular
momenta between `0` and `6` for the local spin and orbital factors. QST
uses integer orbital momentum. For two impurity spins, use
`MAKESPINKET = {spin1, spin2}` in a spin-projection or spin-independent
symmetry. Both spins contribute to any conserved spin projection.

Use the SNEG operators `spinketbraX`, `spinketbraY`, `spinketbraZ`,
`spinketbraP`, `spinketbraM`, and `spinketbraI` to build the local
spin matrices. A position of `{1,0}` selects the first factor, and
`{0,1}` selects the orbital or second spin factor. Combine these with
bath operators using `nc` and take the adjoint with `conj`.
The `spinmatrixX`, `spinmatrixY`, and `spinmatrixZ`
matrices work with `VMV` to construct the bath orbital moment from
vectors of creation and annihilation operators.

`spinket[j,position]` and `spinbra[j,position]` enumerate the local states
in descending magnetic quantum number and default to position `{1}`.
Use `VMV[spinket[j,position], matrix, spinbra[j,position]]` to place a
numerical matrix on the declared spin or orbital factor. For example,
`su3g[1]` through `su3g[8]` supply the Gell-Mann matrices for an orbital
factor with `MAKEORBKET = 1`. For two impurity spins,
`spinketbraspinspin[{j1,j2}]` gives their exchange operator.

QS, QSLR, SPSU2, and SPSU2LR couple the impurity spin to the bath spin
and keep the orbital states within each total-spin sector. QST couples
both impurity angular momenta to the corresponding bath multiplets.
Use `ops=S` for the reduced impurity spin triplet in these symmetries.

QSZ, SPU1, ISOSZ, their LR variants, DBLISOSZ, and DBLQSZ add the
impurity spin projection to the bath spin projection. Under DBLSU2,
SU2, U1, NONE, P, and PP, the spin states contribute to each sector's
dimension. Use `ops=SZ` for the impurity's longitudinal spin component
in the symmetries listed under [Native observables](#native-observables).
Archived SPU1LR and total-spin fixtures accept requests for `SZ` and
`SZ2` as compatibility settings. The archived SPU1LR `ONEKONDO2CH`
fixture also accepts its indexed spin component requests in this way.

QSZ4 and SPZ4 add the impurity spin projection to the bath projection
modulo four. Use `spect=SX-SX` for the transverse spin response.
The operators `SX`, `SY`, `SP`, and `SM` connect sectors separated
by two units in the spin label.

In the LR variants the neutral impurity is even under channel
reflection. Use `isLR[]` to select reflection-specific model declarations.
The `legacy_qst_benchmark1` and `legacy_spsu2-3ch-*` fixtures provide
three-channel exchange models.

Local anisotropy terms can use products such as `pow[spinketbraZ[2], 2]`
and `nc[spinketbraX[1], spinketbraZ[1]]`. Request
`options=COMPLEX` for `SY` or `SYtot`. For an example with global `SXtot`,
`SYtot`, and `SZtot`, see the `legacy_su2_aniso3` fixture's
`modeloperators.m`.

The Kondo composite fermion uses the commutator of the unit exchange
$\mathbf{S}\cdot\mathbf{s}_0$ with the creation operator at site zero.
Use `O_f` in QSZ or ISOSZ. The ISOSZ operator combines two spin
projections with particle and hole components. In SU2 use the
isospin doublets `O_f_u` and `O_f_d`.
For two impurity spins in SU2, `O_fS1_u` and `O_fS1_d` use the exchange
of the first spin with bath channel zero. Use `S1Z`, `S1Z2`, `S2Z`, and
`S2Z2` for the separate longitudinal components and their squares, and
`S1S2` for the spin scalar product.

### Complex seeds

Use `options=COMPLEX` with direct `data` generation. A gap expression
such as `bcsgap=!0.1+0.1I` sets the coefficient of pair creation.
Its complex conjugate multiplies pair annihilation. Each physical channel
can supply its own gap, shared by both spins. Reflected channels use equal gaps for
the left–right symmetries. The normal Wilson chain can be full or
deferred.

`model=SIAM` with `variant=MAGFIELDXYZ` adds the local field
$B_x S_x + B_y S_y + B_z S_z$ on `d[]`. Set `Bx`, `By`, and `Bz` in
`[extra]`. With U1 or SU2, `ops=SXd SYd SZd` measures the three
components. `By` and `SYd` use complex matrix elements.

A local model can use `hopphi[a,b,phi]` to multiply the hopping
from `b` to `a` by $e^{i\phi}$ and the reverse hopping by
$e^{-i\phi}$. The form `hopphi[a,b,spin,phi]` selects one spin.
`current[a,b]` gives the current from `b` into `a` and
`current[a,b,spin]` selects one spin component.
`currentphi[a,b,phi]` uses the hopping phase `phi` and gives the
negative phase derivative of `genhop[Exp[I phi],a,b]`.
`currentphi[a,b,spin,phi]` selects one spin component. These operators use
imaginary coefficients and can be registered in `modeloperators.m`
with `options=COMPLEX`.
The evaluator supports `I`, `Complex[re,im]`, `Exp`, `Sin`, `Cos`, and `Conjugate`.
For a flat band, the legacy symbols `gammaPolch1` through
`gammaPolch3` use the corresponding numeric `Gamma1` through
`Gamma3` entries in `[extra]`.

The initializer accepts `COMPLEX` with `SCHUR` in legacy phase-model
inputs. Its complex Hermitian diagonalization uses LAPACK.

<a id="native-qs-observables"></a>

### Native observables

Select observables by name in the whitespace-separated `ops` list.
The same Wolfram Language definitions supply the operators for direct
initialization and template generation.
For a name outside the standard list, place a declaration in
`modeloperators.m` in the calculation directory. For example, the
three-channel QSZ regression defines `SZdz` with
`mtSingletOp["SZdz", spinz[d[]]]`. Local definitions can use the native
operator primitives and orbital names. The `mtSingletOp`, `mtDoubletOp`,
and `mtTripletOp` declarations evaluate the operator expression when its
name is requested.

Legacy export lists can place `ireducTable[orbital]` or
`ireducTable[callback]` after a header `{"dname"}` in
`texportable`. A callback takes a creation or annihilation flag and a spin.
In a single-block isospin symmetry, supply an explicit sublattice index
as the second argument of `ireducTable` for a callback. In U1, the
second argument selects `UP` or `DO`. In SU2 and DBLSU2, supply the spin
followed by the sublattice index for a callback. With four fermion blocks, the
second argument is a block index from zero through three.
For a triplet, place `ireducsigmaTable[orbital]` after `{"tname"}`.
It also accepts a list of spherical tensor components in a symmetry
that supports that triplet.

| Tensor rank | Names |
| --- | --- |
| Singlet | `I`, `n_d`, `n_d^2`, `n_d_ud`, `q_d`, `q_d^2`, `n_f`, `n_f^2`, `q_f`, `q_f^2`, `flm`, `P0`, `P1`, `P2`, `hop0`, `hop0-n_d`, `SdSd`, `SdSf`, `n_dn_f`, `q_dq_f`, `ntot`, `ntot^2`, `s^2` |
| Impurity orbital occupation singlet | `neven`, `nodd` |
| Single-oscillator singlet | `acr`, `aan`, `nph`, `nph^2`, `ph0` through `ph9`, `displ`, `displ^2`, `displq`, `displhop0` |
| Single-oscillator doublet in compatible single-block symmetries | `M_d`, `N_d` |
| `ONE/SDS` current singlet | `jc2` |
| Hamiltonian parts in direct seeds | `Himp`, `Hhyb`, `Hpot` |
| Doublet | `A_d`, `A_f` |
| Composite doublet | `B_d` in QS and other single-fermion-block symmetries with an impurity doublet |
| SPU1 anomalous doublet with positive coefficients for both spin components | `AC_d` |
| Two reflected impurities doublet | `A_lr` |
| QS and SPSU2 triplet | `sigma_d`, `sigma_a`, `sigma_f` |
| QSLR and SPSU2LR triplet on a central impurity | `sigma_d` |
| QS, QSLR, SPSU2, SPSU2LR, and QST triplet on a spin ket | `S` |
| QSZ, QSZLR, SPU1, ISOSZ, ISOSZLR, DBLISOSZ, and DBLQSZ spin ket singlets (same-sector projections only) | `SZ`, `SZ2`; `SX2`, `SY2` for expectations, not full dynamics; `SX`, `SY` have no transverse matrix elements in these blocks |
| DBLSU2, SU2, U1, NONE, P, and PP spin ket singlets | `SX`, `SY`, `SZ`, `SX2`, `SY2`, `SZ2` |
| QSZ4 and SPZ4 spin ket singlets | `SZ`, `SZ2`, `SX2`, `SY2` |
| QSZ4 and SPZ4 spin ket triplets | `SX`, `SY`, `SP`, `SM` |
| QSZ and ISOSZ spin ket composite fermion | `O_f` |
| ISO projected `SIAM` Kondo composite doublet | `O_fxx` |
| SU2 spin ket composite isospin doublets | `O_f_u`, `O_f_d` |
| `ONEKONDO2CH` spin components in compatible sectors | `S1X`, `S1Y`, `S1Z`, `S1X2`, `S1Y2`, `S1Z2` |
| Two-spin ket singlets | `S1Z`, `S1Z2`, `S2Z`, `S2Z2`, `S1S2` |
| Two-spin SU2 composite isospin doublets | `O_fS1_u`, `O_fS1_d` |
| Pairing singlet | `pair_f`, `pairing_f`, `pair_d`, `pair_a`, `Ix_f`, `Ix_f^2`, `Iy_f^2`, `Iz_f`, `Iz_f^2`, `Ix_d`, `Ix_d^2`, `Iy_d^2`, `Iz_d`, `Iz_d^2`, `Ixy_d^2`, `Ix_f1` |
| Complex pairing singlet | `Iy_f`, `Iy_d`, `Iy_f1` |
| SPU1, SPSU2, SPZ4, and pairing LR doublet | `Ac_d`, `Ac_f`, `Ac_f1` |
| U1, NONE, P, SU2, and DBLSU2 doublet | `A_d_u`, `A_d_d`, `A_f_u`, `A_f_d`, `A_f1_u`, `A_f1_d` |
| NONE and P doublet | `A_d_0`, `A_d_1`, `A_d_2`, `A_d_3` |
| NONE singlet | `sA_d_u`, `sA_d_d`, `sAc_d_u`, `sAc_d_d` |
| QSZ, QSZ4, U1, SU2, DBLSU2, DBLISOSZ, and DBLQSZ global operator | `SZtot` |
| QS, SPU1, and SPSU2 global charge operators | `Qtot`, `Q1`, `Q2` on available channels |
| SL and SL3 global operators | `Qtot`, `N1`, `N2`, `N3` on available channels |
| SL global operator with two or more channels | `Qdiff` |

For direct seeds, a local model can assign `Himp`, `Hhyb`, and `Hpot` to
specify the exported Hamiltonian parts. The initializer substitutes
`[extra]` parameters into each part. `name := expression` evaluates the
expression each time the model or an observable reads the name.
`ValueQ[symbol]` tests whether a symbol has an immediate or delayed value.
Define the pure function `selfopd` to export the composite doublet
`self_d` from a local model. Its arguments are the creation or
annihilation flag and spin component. `Chop[operator]` removes small real
and imaginary components of approximate coefficients, with a default
tolerance of `1e-10`. For local tensors the cutoff applies after
multiplying the fermion coefficient and local matrix elements.
Local models can form commutators with `komutator[a, b]` and
anticommutators with `antikomutator[a, b]`. In `modeloperators.m`,
`mtDoubletOp[name, orbital, index]` or `mtDoubletOp[name, callback, index]`
accepts an integer sublattice index for the isospin components.
Local models can also use `number[d]` and `number[a]` for total impurity
occupations. For two dots in SPU1, `selfopd`, `selfopcd`, `selfopa`, and
`selfopca` supply the normal and anomalous self-energy doublets.

`A_d` and `A_f` are fermion creation operators for the impurity and
Wilson site zero. In the isospin symmetries these tensors include the
staggered annihilation components. `B_d` is the composite impurity
fermion for the particle-hole-symmetric self-energy. Its creation
component for spin $\sigma$ is $d^\dagger_\sigma(n_{\bar\sigma}-1/2)$.
`O_fxx` is the ISO doublet of commutators of the unit Kondo exchange
with the Wilson site-zero fermion components.
The `sigma_d`, `sigma_a`, and `sigma_f` blocks contain the reduced spin
operators on those orbitals. `pair_d` and `pair_a` create a local pair on
the respective impurity. Models with `a[]` additionally provide
`n_a`, `n_a^2`, and the spin correlation `SaSd` as singlets. The
totals `ntot`, `ntot^2`, and `s^2` include all impurity orbitals.
The interdot charge correlation `q_aq_d` measures $(n_a-1)(n_d-1)$.
`neven` measures the occupation of the normalized, equal-weight combination
of all impurity orbitals. With at least two impurity orbitals, `nodd` measures
the occupation of $(d-a)/\sqrt{2}$.

In a model with one ordinary oscillator, `acr` and `aan` raise and lower
its occupation. The `ph0` through `ph9` projectors use the oscillator cutoff
resolved from the model. Projectors for occupations above that cutoff are
zero. `displq` and `displhop0` multiply $b^\dagger+b$ by the impurity charge
$n_d-1$ and the impurity–site-zero hopping, respectively. `M_d` and `N_d`
dress the impurity and site-zero fermion doublets with the same displacement.

A local QS or ISO2 model can declare a doublet in `modeloperators.m`
using `mtDoubletOp[name, callback, nn]`. The callback receives the
SNEG creation or annihilation flag and the spin component. The
integer `nn` sets the alternating isospin phase in ISO2.

For a two-channel LR calculation, use `A_d` on a central impurity
or `A_lr` for the even combination $(d^\dagger+a^\dagger)/\sqrt{2}$
of two reflected impurity orbitals. In the isospin variants the
annihilation components carry the orbital phases from `nnop`.
Local singlets use the part of the operator within each parity sector.

Models with at least two channels add `A_f1`, `n_f1`, `n_f1^2`, `q_f1`, and
`q_f1^2` for site zero of the second channel. The interchannel
observables are `hop_f_f1`, `q_f*q_f1`, and `q_f^2*q_f1^2`.
Three-channel models add `n_f2`, `n_f2^2`, `q_f2`, and
`q_f2^2` on the third channel, plus `q_f012` for the total occupation
of the three site-zero orbitals minus three. Symmetries with one
fermion block per channel also provide the third-channel doublet
`A_f2`. `n_b` is available on a third impurity orbital.
`A_f_i1` denotes the doublet on site one of channel zero when that
site is retained in the seed.

In QS, SPU1, and SPSU2, `Qtot` sums the charge relative to half filling
over the retained Wilson and impurity orbitals. `Q1` and `Q2` count the
electrons in the retained Wilson sites of channels 0 and 1. Use
`substeps=false` for the global correlations.
SPU1 and SPSU2 also expose `Iztot`, `Ixtot`, `Iptot`, and `Imtot`.
`Iztot` equals `Qtot/2`. The transverse components use the alternating
sign from `nnop` on each retained orbital. Local isospin operators such
as `isospinx[site, nn]` accept the same explicit site index.

For `SL` and `SL3`, `Qtot` sums $n-1$ over the retained Wilson and
impurity orbitals. `N1`, `N2`, and `N3` sum $n-1$ over the retained Wilson
sites of channels 0, 1, and 2, respectively. `Qdiff` uses `N2 - N1`.
The solver adds the contributions of each subsequent Wilson site to
these seed values.

QSZ, SPU1, ISOSZ, their LR variants, U1, NONE, P, PP, QSZ4, SPZ4, SU2, and the DBL types add
`SZd`, `SZ2d`, `SZf0`, `SZ2f0`, and the single-occupancy projectors
`Pu` and `Pd` on their available orbitals. `SZf` is an alias for `SZf0`, the spin projection
at site zero of the first Wilson channel. The spin occupations are `n_d_up` and
`n_d_down`, with aliases `n_d_u` and `n_d_d`. The corresponding squares
are `n_d_up^2` and `n_d_down^2`. For totals over the impurity orbitals,
use `ntotUP`, `ntotDO`, `ntotUP^2`, and `ntotDO^2`.
In QSZ, SPU1, ISOSZ, their LR variants, QSZ4, SPZ4, DBLQSZ, and DBLISOSZ, select spin-up and spin-down
spectra by appending `-u` or `-d` to the operator pair in `specd`.
For U1, NONE, P, SU2, and DBLSU2 use the spin-specific operator names. The
transverse operators `SXd`, `SPd`, and `SMd` use `s` blocks for
U1, NONE, P, SU2, and DBLSU2 and `t` blocks for QSZ4 and SPZ4.
In QSZ and SPU1, `SPd` and `SMd` are separate `t` blocks for raising
and lowering the impurity spin.
`SZtot` starts with the spin projection summed over the retained
Wilson and impurity orbitals. The solver adds each new Wilson site.

### Bare impurity operators

Set `impurity_entanglement=true` in `[param]` and regenerate `data` directly
with `nrginit++`. Use `QS`, `QSZ`, `SPSU2`, or `SPU1` and a single spinful
impurity orbital (e.g. `model=SIAM`) or a single localized spin
(e.g. `model=KONDO` with `[extra] spin=1/2`). The singly occupied orbital
of `model=SIAM` with `variant=KONDO` counts as a spin $1/2$. Additional
local spins, orbitals, oscillators and general basis projections are
unsupported. Use direct generation rather than `GENERATE_TEMPLATE`.

The initializer adds these local operators to the seed:

- **Anderson orbital:** `P0` and `P2`, plus `P1` for `QS` and `SPSU2`
  or `Pu` and `Pd` for `QSZ` and `SPU1`. Both superconducting symmetries
  also use the pair creation operator `pair_d`.
- **Kondo spin:** for `QSZ` and `SPU1`, one projector per spin projection.
  For spin $1/2$ these are `Pu` and `Pd`; otherwise `Pm0`, `Pm1`, … run
  from $m=S$ to $m=-S$. For `QS` and `SPSU2`, spin rotation symmetry fixes
  the reduced density matrix without extra operators.

Only operators explicitly requested in `ops` appear as observables in
`custom`. The solver reuses them for the
[bare impurity entropy](output-formats.md#bare-impurity-entropy).

### Reusable templates

A template keeps the model parameters symbolic, so one bundle serves many
parameter sets. Set `Ninit=0` and `options=GENERATE_TEMPLATE` in `[param]`
(add `COMPLEX` for a complex model),
with any symmetry type except the symplectic types (which have
their own seed, `instantiate --sp2k-kondo`), and any model: the built-in
SIAM (with its variants, including the projected `variant=KONDO`), KONDO,
TWOKONDO, SIDE, CLEAN, the several-channel ONE, 3CH1 and SL3, or a local
model file, with any number of impurity orbitals and channels, spin kets, a
phonon mode, or a basis projector `BASISRULE` (which must not depend on the
model parameters).
Model options such as `Nph=3` follow `GENERATE_TEMPLATE` in `options`.
Leave `substeps=false`. `instantiate` reads the values of the model parameters
(`U`, `delta`, `eps`, `B`, `t`, `Jkondo`, `omega`, `g`, ...) from `[extra]`;
a parameter of the template missing there is an error.
The symmetries that admit pairing (SPSU2, SPU1, NONE, P, SPZ4, PP, and the
mirror SPSU2LR and SPU1LR) take the constant bath gap `bcsgap` (zero if
omitted), also resolved by `instantiate`.

With several channels, the band must be flat (`band=flat`); `instantiate`
uses the same Wilson chain in every channel, as direct generation does. The
gap is `bcsgap` for all channels or `bcsgap1`, `bcsgap2`, ... per channel,
and the legacy hybridizations `gammaPolch1` to `gammaPolch3` (as in
`model=SL3`) take `Gamma1` to `Gamma3` from `[extra]`. With mirror
symmetry (the LR types), each term of a template must conserve the mirror
parity on its own: mirror-related terms must share one parameter, as
`Jkondo` in
`projectedKondo[Jkondo (spinspin[f[0], d[]] + spinspin[f[1], d[]])]`.
Separate couplings (`model=ONE` with `Jkondo1` and `Jkondo2`) are refused;
generate such `data` directly. Unequal gaps with mirror symmetry are refused
as in direct generation.

A term that breaks the symmetry, such as a field $B S_z$ with spin SU(2)
(QS, SPSU2, ISO, ISO2, SL) or the level $\delta(n_d-1)$ with isospin
symmetry (ISO, ISOSZ, ISO2, SU2), is allowed, as in direct generation, only
if its coefficient vanishes. The template then fixes these parameters at
zero (a `# fixed` line in `data.in`), and `instantiate` refuses other values.
A complex template keeps phases symbolic: a hopping
`genhop[t Exp[I phi], d[], a[]]` stays a function of `t` and `phi`, and
`instantiate` evaluates it in complex arithmetic. The model parameters in
`[extra]` are real numbers.
Templates and direct generation give the same solver results; the `data`
files can differ by rotations within degenerate levels. For the symplectic
types, use `instantiate --sp2k-kondo`. For other cases excluded by the
[restrictions of `instantiate`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/instantiate/README.md#implementation-gaps),
generate `data` directly with `nrginit++`.
Set `band=flat` with `tri=old` or `tri=rkpw` for a flat band, or (QS and QSZ
without pairing) `band=manual` and `tri=manual` for
[imported scalar tables](#manual-scalar-chains).

```sh
nrginit++
instantiate --template-dir .
nrg
```

`nrginit++` writes `data.in`, the Hamiltonian recipe for each seed sector,
and companions for the selected `ops`. `instantiate` evaluates the
recipes, diagonalizes the seed, and generates the full chain in `data`.
The build-tree executable for this step is `build/tools/instantiate`.
In manual mode, `instantiate` reads the coefficient tables beside `param`.
The bundle binds the scaled site-zero onsite energy and uses the table's
weight for the hybridization. Use a freshly generated bundle for a chain
with nonzero site-zero onsite energy.

Update the model parameters, `Gamma`, `bcsgap`, or the Wilson-chain settings in `param`
and rerun `instantiate` to reuse the bundle. This also applies when
changing `discretization`, `z`, `Lambda`, `bandrescale`, or the chain
length. Generate a new bundle when changing the model, variant, model options or observable list.

## Prepare adaptive spectra

Set `adaptive_broadening=true` in `[param]` before preparing each numbered
z directory. For a directly generated scalar chain, `nrginit` or
scalar-template `instantiate` writes `dhdz.in` beside `data`. The derivative
step defaults to `0.0001` and can be changed with `adaptive_dz`. The
initializer keeps the seed basis, chain length, and star grid size fixed
across the two nearby z evaluations. It uses a centered difference where
both shifts fit in $0<z\leq1$ and a second-order inward difference near
either endpoint. For `tri=cpp`, `nrginit` stores the neighboring star tables
for the solver's selected tridiagonalizer.
For real or complex QS and QSZ calculations with `band=flat` or
`asymode`, `nrginit++` writes `data` and `dhdz.in` together.
It writes Wilson-coefficient derivatives with `tri=old` or `rkpw`.
With `tri=cpp`, it writes the two neighboring star snapshots for
runtime reconstruction.

For native template preparation, run `nrginit++` with
`options=GENERATE_TEMPLATE` for a flat band without pairing. The template can use
`variant=EPS` to take the impurity level from `[extra] eps`. Enable
`adaptive_broadening=true` when running `instantiate` with that template.

A prepared calculation may supply `dhdz.in` directly using the following
whitespace-delimited records.

1. `NRGLJUBLJANA-DHDZ 1`.
2. The unsigned decimal 64-bit FNV-1a fingerprint of the exact `data` bytes,
   followed by `z Lambda bandrescale symtype channels Nmax`.
3. `seed <sector_count>` and then each seed sector's invariant quantum
   numbers, dimension, and full Hermitian derivative matrix in the `data`
   eigenbasis. Write every element as `real imag` in row-major order.
4. `chain` and the `d(xi)/dz` tables followed by the `d(zeta)/dz` tables, one of
   each per channel, or `stars z1 z2` for deferred reconstruction. Each
   coefficient table starts with its last index and then includes the
   coefficients from index 0. The two star snapshots use the order
   `ep, em, u0p, u0m` from the `data` file. Use physical energy units for the
   seed and chain derivatives.

Keep `data`, `param`, and `dhdz.in` together. The solver checks the data
fingerprint and chain metadata before iteration. [Adaptive broadening guide](adaptive-broadening.md)

### Matrix chain derivatives

With `chain_file`, the solver reads the following version 2 layout.

1. `NRGLJUBLJANA-DHDZ 2`.
2. The unsigned decimal 64-bit FNV-1a fingerprints of the exact `data` and
   `chain_file` bytes in that order, then
   `z Lambda bandrescale symtype channels Ninit last_site`.
   `channels` is the channel count in the seed. `Ninit` and `last_site`
   are physical Wilson sites, including when `substeps=true`. Derivatives
   must cover the requested cutoff, and `last_site` can extend up to the
   final site supplied by `chain_file`.
3. The `seed` section as in version 1. Each full Hermitian block includes all
   z dependence of the Hamiltonian through site `Ninit`, expressed in the
   ordered eigenbasis of `data` at the base twist.
4. `matrix` on its own line, then `block n i j Re Im` rows for Wilson
   coefficients differentiated with respect to z. Use the same indexing and
   conjugation conventions as [`chain_file`](matrix-wilson-chains.md) and
   always provide the full physical mode dimension. Write the real and
   imaginary columns even for real matrices. Include every entry of `T`
   for bonds `Ninit..last_site-1` and `E` for sites `Ninit+1..last_site`.
   Optional `A` and `D` on those bonds and sites default to zero.

Write both seed and chain derivatives in physical energy units. Use a smooth
common gauge across z and the same symmetry and orbital order as the base
calculation. For a manually supplied chain, align nearby Hamiltonians in that
basis before differencing their coefficients. The solver checks symmetry,
matrix structure, and interleaving compatibility. A real calculation requires
zero imaginary derivatives. For a complex derivative of an otherwise real
Hamiltonian, select complex arithmetic in the base input.

## Legacy Mathematica initialization

The legacy initializer runs models and extensions that require the Wolfram
kernel and uses the bundled SNEG package for symbolic operator algebra.

### Entry Script

The entry point is the `nrginit` shell launcher. Run it from a
calculation directory containing `param`:

```sh
nrginit
```

It runs the command `math` by default. If `math` is not on `PATH`, it tries the
standard macOS application bundles, `/Applications/Wolfram.app` and then
`/Applications/Mathematica.app` (`Contents/MacOS/wolfram`, then `WolframKernel`).
To select another kernel executable, pass it as the only positional argument:

```sh
nrginit /path/to/WolframKernel
```

`nrginit -h` prints the short launcher usage. The launcher does not accept
model settings as command-line options; those belong in `param`.

The launcher locates and loads `nrginit/nrginit.m` from the installation.
By default, `~` and `~/nrg` are also searched for packages. Set
`NRG_INIT_NO_USER_MODULES=1` to omit these directories and start the kernel
and its adaptive probes with `-noinit`. Calculation-local modules and hooks
remain available.

Its top-level flow is compact and helpful to keep in mind:

1. define package search paths
2. load `sneg.m`
3. load `initialparse.m`
4. parse `param`
5. load `initial.m`
6. call `makedata["data"]`

### Working Directory And Results

`nrginit` preserves the caller's current directory. Its normal persistent
artifacts are:

| Artifact | Purpose |
| --- | --- |
| `data` | Generated seed input consumed by `nrg`. |
| `dhdz.in` | Seed and chain derivatives for an adaptive run. |
| `mmalog` | Mathematica messages, progress, generated expressions, and timings. |
| `data.in` | Template form generated instead of `data` by template options. |

Set `options=GENERATE_TEMPLATE` to write the Hamiltonian recipes referenced
in `data.in`. Run `instantiate --template-dir .` to evaluate the recipes and
write numerical `data`. `WRITE` can also produce `basis`, `ham_*`, `op.*`, and `opf*`
debugging dumps. `writedir` sets the output directory for these Mathematica
expressions. `data`, `data.in`, and `mmalog` go in the calculation directory.

After changing a model, operator definition, or sign convention, regenerate in
a fresh calculation directory with `READHAM` and `READOPS` omitted. Omit
`READBASIS` too if the basis changed. These files are looked up by name, not
checked against the current definitions; `readdir` and the parent directory can
supply old copies. Removing only `data` is not sufficient. For a template,
regenerate `data.in` and its referenced recipes together. No cache files need
to be deleted to do a clean regeneration.

A normal successful invocation exits with status zero and prints `Success!`.
Initialization errors normally print `Aborting.` and exit nonzero. Always check
the process status before running `nrg`: a failed rerun does not remove an old
`data` file. `mmalog` is diagnostic output and can vary with the Mathematica
version.

### QSTZ Basis

For the native workflow, see [native orbital-projection models](#native-orbital-projection-models).

The installed `QSTZbasis.m` constructs highest-weight states labelled by
`{Q, 2*S+1, Tz}`. `Q` is already relative to half filling; `Tz` is the sum
of the declared orbital charges times occupations, with no doubling or
half-filling shift. It uses explicit metadata rather than impurity names:

```mathematica
def3ch[3];
qstzImpurityCharges = {d[] -> 1, a[] -> 0, b[] -> -1};

(* def3ch uses ordinary 0,1,2 bath labels; QSTZ uses +1,0,-1. *)
H0 = H0 /. f[ca_, ch_, spin_] :> f[ca, 1-ch, spin];
Hc = gammaPolCh[1] hop[f[1], d[]] +
     gammaPolCh[2] hop[f[0], a[]] +
     gammaPolCh[3] hop[f[-1], b[]];
(* Supply a QSTZ-invariant Himp, then H = H0 + Himp + Hc. *)
```

Supply exactly one integer-charge rule per impurity orbital. Indexed or
renamed orbitals work. A bath-only model uses `def3ch[0]` and
`qstzImpurityCharges={}` and must omit the default impurity coupling from H.
The adapter replaces the generic bath basis inventory with `{f[1],f[0],f[-1]}`;
it does not rewrite a model's Hamiltonian. All three boundary components
are stored in the runtime's `f 0 0` slot and identified by their Tz transfer.

The supported initializer contract is three channels, `Ninit=0`, and
spin-1/2 fermion orbitals. Noninteger/missing/duplicate metadata, spinless
projection, cached `READBASIS`, and auxiliary spin/orbital/phonon/Floquet kets
are rejected explicitly. `READBASIS` is rejected before cache loading could
bypass the adapter. Existing calculation-local modules still take part in
module lookup; remove an old local override when intending to use the
bundled implementation.

The reusable constructor `qstzbasisvc[orbitals, chargeRules]` returns the
occupation-vector basis without an initializer adapter when the module is
loaded outside `SYMTYPE="QSTZ"`. The constructor accepts arbitrary integer
charges; this does not extend runtime operator-recalculation selection rules.
QSTZ doublet callbacks have the signature `(creation, deltaTz, spin)` rather
than the ordinary two-argument QS signature. For example, an orbital-resolved
creation callback for charge +1 is `If[#2 == 1, d[#1,#3], 0]&`. The built-in
`A_d` uses `tzDoubletCallback[d[]]`, which builds this callback from the charge
of `d[]` in `qstzImpurityCharges` (QSTZ) or `qsztzImpurityCharges` (QSZTZ).
The charge must be -1, 0, or 1, since a doublet operator changes `Tz` by at
most 1; requesting `A_d` without a charge for `d[]` is an initializer error.
`mtTzDoubletOp[name, orbital]` defines the same operator for any impurity
orbital, e.g. `mtTzDoubletOp["A_d1", d[1]]`.

The initializer is tested on the 64-state pure-bath seed and the 4096-state
three-impurity/three-bath seed, including quantum numbers, orthonormality,
highest weights, and invalid-input paths. The C++ runtime requires
identical normalized bath chains for QSTZ and QSZTZ; unequal impurity
hybridization amplitudes alone do not violate that condition.

### QSZTZ Basis

Use `symtype=QSZTZ` when the Hamiltonian conserves charge, spin projection
`Sz`, and orbital projection `Tz`, but need not conserve total spin. Unlike
QSTZ, `QSZTZbasis.m` retains every occupation vector. Each counts once in its
sector `{Q, 1+2*Sz, Tz}`: the middle label is **not** a spin multiplicity.
`Q` is relative to half filling and `Tz` is the sum of the orbital charges
of all occupied spin modes, without a shift or factor of two.

Use the same bath relabelling and hybridization as in the [QSTZ example](#qstz-basis),
but declare `qsztzImpurityCharges` in the model, for example:

```mathematica
qsztzImpurityCharges = {d[] -> 1, a[] -> 0, b[] -> -1};
```

Supply one integer rule per distinct impurity orbital, including its indices,
in any order. A bath-only model must explicitly set `qsztzImpurityCharges = {}`.
The adapter supplies the boundary charges `f[1] -> 1`, `f[0] -> 0`, `f[-1] -> -1`;
it does not rewrite the Hamiltonian. It requires three channels, `Ninit=0`,
and spin-1/2 fermions, and rejects `READBASIS`, spinless projection, and
auxiliary spin, orbital, phonon, or Floquet kets. Remove calculation-local
`QSZTZbasis.m` overrides to use the bundled module.

With SNEG loaded and `SYMTYPE` unset or different from `"QSZTZ"`, loading the
module defines only `qsztzbasisvc[orbitals, chargeRules]`. This constructor
accepts any number of orbitals with integer charges; `qsztzbasisvc[{}, {}]`
returns the vacuum sector `{0, 1, 0}`. Arbitrary constructor charges do not
extend the runtime's boundary-operator selection rules.

#### Doublet operators and spin-resolved spectra

As for QSTZ, doublet callbacks have the signature `(creation, deltaTz, spin)`.
The built-in `A_d` selects the charge of `d[]` in `qsztzImpurityCharges` (see
the [QSTZ basis](#qstz-basis)). For other impurity orbitals, including orbitals
with indices, use `mtTzDoubletOp` in `modeloperators.m`, which looks up the
charge of the orbital in the same way:

```mathematica
Join[mtTzDoubletOp["A_a", a[]],
     mtTzDoubletOp["A_d1", d[1]]]
```

`test/nrginit/nrginit109_QSZTZ_indexed_orbital` uses an impurity orbital `d[1]`
(`impuritybasis = {d[1]}`) with charge `-1`.

QSZTZ conserves $S_z$, so doublet spectra are spin-resolved, as for `QSZ`:

```ini
ops=A_d
specd=A_d-A_d-u A_d-A_d-d
```

The outputs are `spec_FDM_dens_A_d-A_d-u.*` and `spec_FDM_dens_A_d-A_d-d.*`;
`specd=A_d-A_d` is rejected. `test/c++sym_conventions/conv_spinresolved_3ch_*`
checks them against `QSZ`.

#### Transverse spin operators

Both `nrginit` and `nrginit++` accept `mtQSZTZLadderOps` in
`modeloperators.m`. Supply the physical raising operator and two distinct
names. The initializer derives the lowering operator by Hermitian conjugation.
For example, for one impurity orbital `d[]`:

```mathematica
Join[mtQSZTZLadderOps["SpLoc", "SmLoc", spinplus[d[]]],
     mtSingletOp["SzLoc", spinz[d[]]]]
```

For a total local spin, sum `spinplus` over the desired orbitals. The raising
and lowering blocks conserve `Q` and `Tz` and change `2*Sz` by `+2` and `-2`.
They carry no Clebsch-Gordan or spherical-tensor factors. Unlike the reduced
`mtTripletOp` in QSTZ, the two names can be requested independently in `ops`.
Regenerate `data` after adding the operators. For raw real-frequency spectra:

```ini
ops=SpLoc SmLoc SzLoc
spect=SpLoc-SpLoc SmLoc-SmLoc
specs=SzLoc-SzLoc
fdm=true
savebins=true
broaden=false
```

Use same-name pairs: the first operator in an autocorrelator is adjointed
by the solver. See the [signed-weight convention](output-formats.md#qsztz-transverse-spin).

### QST Orbital-Triplet Operators

Define the vector components used by `mtOrbTripletOp` with
`orbmomentz`, `orbmomentplus`, and `orbmomentminus`. The initializer uses
$O_0=O_z$ and $O_{\pm 1}=\mp O_\pm/\sqrt{2}$. The supplied operator
`orbsigma_F` uses these callbacks on `F`. Set `ops=orbsigma_F` and
`specot=orbsigma_F-orbsigma_F` to obtain its one-component bosonic response.

For a reused `data` file, check the name in the solver's `Reading <||...||>`
line. Older orbital-triplet blocks included an extra leading `t` in the
stored name. Regenerate `data` to use the name from `ops` directly.
[Orbital-triplet output](output-formats.md#qst-orbital-triplets)

### QJ Basis

`QJbasis.m` constructs the highest-weight states of the total angular momentum
$J = L + S$ of p-like orbital triplets, labelled by `{Q, 2*J+1}` with $J_z = J$.
The bath orbitals are `f[1]`, `f[0]`, `f[-1]` (orbital projections
$m_l = +1, 0, -1$, the same relabelling of `def3ch` channels as for QSTZ);
impurity orbitals are given as triplets `{o[1], o[0], o[-1]}` in
`qjImpurityTriplets` (`{}` for a bath-only model). The orbital raising operator
of each triplet is
$L_+ = \sqrt{2}\sum_\sigma (o^\dagger_{1\sigma} o_{0\sigma} + o^\dagger_{0\sigma} o_{-1\sigma})$.
The creation operators of the bath are written
as the $j = 1/2$ and $j = 3/2$ tensors
$\sum \langle 1 m_l; \tfrac12 \sigma | j m\rangle f^\dagger_{m_l\sigma}$ (`fj[]`
in `initial.m`). Use three spinful channels and `Ninit=0`, and supply each impurity
orbital exactly once in `qjImpurityTriplets`. The adapter generates a fresh basis from
fermionic orbitals. It rejects `READBASIS` and auxiliary spin, orbital, phonon, and
Floquet kets. The runtime requires matching normalized bath chains across the three
channels. `test/c++sym_conventions/conv_orbital_3ch_QJ` is a bath-only example.

The initializer exports the two reduced bath tensors. Additional doublets and
quadruplets require custom operator blocks. The two-site bath regression shows
how to write a $j=3/2$ tensor using `ireducTableQJ` and a `q` block, then request
its spectrum with `specq=A_q-A_q`.
[`QJ` quadruplet example](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/fixtures/tensor_spectra/qj/modeloperators.m)

### Bundled SNEG

`nrginit/sneg.m` bundles SNEG 2.2.0, including matrix-valued hopping
and its regression fixes. It filters exact, inexact and complex scalar
zero records in the fast
matrix-construction path. Nonzero matrix coefficients, however small, are
not clipped. Numerical composite operators no longer need rationalization
merely to avoid `First[0.]`/`ReplacePart` errors; retaining exact coefficients
can still be useful for symbolic symmetry identities.

<a id="wilson-chain-reconstruction"></a>

## Legacy Wilson-Chain Reconstruction

The default remains `tri=old`, the existing high-precision recursion in
`wilson.m`. The runtime method default remains `tridiag_method=lanczos`.
For scalar normal-state chains, select the unsquared
Rutishauser/Gragg-Harrod (RKPW) backend in the `[param]` block:

```ini
tri=rkpw
```

Then run `nrginit` normally. This generates the full requested coefficient
table in Mathematica using machine arithmetic for reconstruction only.
There is no C++ reconstruction of that table in this mode.

For C++ runtime reconstruction, select both settings:

```ini
tri=cpp
tridiag_method=rkpw
```

Here Mathematica uses machine RKPW to generate the coefficients needed by
the initial cluster, through `Ninit`; the C++ runtime reconstructs its chain
from the exported star data. With `tri=cpp` and the default
`tridiag_method=lanczos`, the initializer keeps its old high-precision seed
recursion. `tri=none` also honors `tridiag_method=rkpw` for the `Ninit` seed,
without changing its existing coefficient-table output policy.
`tridiag_method` does not override an explicit `tri=old` or `rkpw`.
Unknown `tri` or `tridiag_method` strings are initialization errors, even when
the runtime-method setting would otherwise be unused.

Deferred `tri=cpp` does not transfer all-site onsite corrections added after
reconstruction. Both backends reject nonzero `gap`, and reject active
`globalh` (`polarized=true` with `SPU1`, `SPZ4`, `P`, `PP`, or `NONE`). Omit an
inactive correction or write a literal numeric zero; expressions such as
`!1-1` are not part of this portable handoff. The runtime checks these settings
too, so an old `data` file cannot silently bypass the restriction. Use full
initializer reconstruction and regenerate `data` when those corrections are
needed. The initializer can include site-zero `globalB` in the seed and
encode `bulkh` in the star.

### Precision and support

RKPW does **not** eliminate upstream arbitrary-precision work. `prec` still
controls discretization energies, hybridization integrals, and normalized
initial amplitudes. Its default is 30 for `tri=rkpw`, as for `tri=cpp` and
`tri=none`; the `tri=old` default stays 1000. Increase upstream precision when
the band integration requires it. Increasing `prec` does not turn RKPW
reconstruction into an arbitrary-precision algorithm.

The scalar reconstruction inserts signed energies in shell order,
`+de[m], -deminus[m]`, from the outside inward. It discards exactly zero
amplitudes and merges exactly identical **machine** energies, preserving
their first occurrence and combining amplitudes with a scaled Euclidean
norm. Before merging or reconstruction, all amplitudes receive one common
power-of-two scale that puts the largest amplitude in `[1,2)`. This preserves
common-scale invariance even for the least subnormal input and prevents
amplitude-norm overflow. A nonzero amplitude that rounds to zero under this
normalization is an error, not discarded support. The binary preprocessing
does not change the machine-arithmetic recurrence or the exported `du/dv[0]`.
The backend neither groups all positive energies first nor removes small
coefficients using a bandwidth-relative threshold.

For exactly matched particle/hole star pairs (opposite energies and equal
amplitudes), the initializer preserves zero reconstructed normal-chain onsite
terms. Equality is tested using exact representations of the input values,
not a tolerance or small-value clip. Later physical onsite shifts still apply.

For `count=DISCNMAX+1`, the effective unique nonzero support must have at
least `count` poles. When support equals `count`, the output has `count`
onsite entries, `count-1` positive hoppings, and a terminal zero hopping.
Requests beyond support fail instead of padding a longer chain. A short
requested prefix still incorporates every pole; only coefficient storage and
the insertion sweeps are capped. For `tri=cpp`/`none`, the initializer uses
`DISCNMAX=Ninit` for this check.

Nonfinite or nonrepresentable machine inputs, a nonzero input rounded to
zero, and numerical breakdown are errors. Scaled norms avoid unnecessarily
squaring tiny amplitudes or tail hoppings, but representability still limits
how deep a chain can go. RKPW does not silently retry in arbitrary precision.
Independent scalar channels are supported. Matrix, Nambu, rung, and `pol2x2`
chains are not.

### Constant pairing in superconducting symmetries

In Mathematica `nrginit`, full `tri=rkpw` supports a scalar flat-band path in symmetries
`SPSU2`, `SPU1`, `SPU1LR`, `SPZ4`, `P`, `PP`, and `NONE`. It reconstructs the normal
chain, then adds prescribed constant pairing tables; it is not a general
superconducting tridiagonalization algorithm. This path requires `band=flat`
and an explicit finite real `bcsgap` (including `bcsgap=0`), or a complete
channel-specific set of finite real values `bcsgap1`, ..., `bcsgapK`, one for
each of the K physical channels, even when `polarized=true`.

Custom pairing hooks, other superconducting symmetries, non-flat bands, and
matrix/Nambu/rung/`pol2x2` chains are outside this allowance. Deferred
`tri=cpp`/`none` reconstruction is also rejected for these superconducting
symmetries: its star handoff does not carry the pairing tables. Use the full
initializer path for the supported constant-pairing cases.

### Scaling and diagnostics

For RKPW only, `bandrescale` must be a finite positive machine real. The
initializer also checks the final rescaled coefficient tables, including
onsite adjustments from `gap` and bulk fields. Nonfinite results
or any nonzero coefficient rounded to zero are errors; representable
subnormals and the exact terminal zero hopping are allowed. A very small
positive bandwidth can therefore fail even when the unscaled reconstruction
succeeded. These checks also apply to RKPW seeds with `tri=cpp`/`none`, but
do not change legacy-backend scaling behavior.

RKPW rejects the `CHOP` and `EPSCLIP` options at `maketable`, before table
assembly or output replacement, including RKPW seeds for `tri=cpp`/`none`.
These options could otherwise erase validated small physical seed, chain,
or star coefficients during serialization. Remove them for RKPW; legacy
clipping behavior is unchanged.

The normalized high-precision `du/dv[0]` amplitudes remain available for star
output. With `disccheck` present, RKPW reports the initial-state normalization,
first-moment error, and square-root-of-variance error for each channel. It
does not reconstruct higher Lanczos vectors for orthogonality diagnostics.

For the `asymode` band, the positive and negative densities retain their own
one-sided zero-energy limits when the table is extended to zero. In particular,
asymmetric endpoint densities are not made equal before shell integration.
The `nrginit_mapping_legacy` and `nrginit_mapping_rkpw` tests check analytic
one-sided shell weights, total weight, normalization and first chain moments,
as well as the deferred onsite-correction restrictions.

### Bounded hard gaps

For a nonzero `hardgap`, the scalar initializer supports only
`band=asymode`, `discretization=Z`, and `adapt=false`.
With `hardgap=true`, `boundary=b` must be finite and in `[0,1)`; it is a
normalized band coordinate, so the physical gap magnitude is `bandrescale*b`.
This mesh setting is distinct from the onsite correction `gap`.

Prepare both branches with the `adapt` tool using `adapt=false` and
`--integral` (or `f_method=integral`). Nonzero-gap ODE and adaptive-mesh
calculations are rejected. Premature `max_abs` termination is an error, not
a usable partial table; raise `max_abs` or reduce the requested extent.
The tool validates the complete hard-gap table before publishing it through
a checked temporary file and atomic rename, preserving the previous file on
failure without promising crash durability.

Every channel's `FSOL.dat`/`FSOLNEG.dat` (with channel suffixes where needed)
must have at least two finite `(x, f)` rows, strictly increasing abscissas,
positive coefficients, and actual coverage from `z+1` through `z+mMAX+1`. A larger
declared `xmax` cannot substitute for missing rows. Stored nodes become
`E_i=f_i*Lambda^(2-x_i)` before linear interpolation of **energies**; there is
no extrapolation and no extra affine gap shift. The fixed shell edges do
receive the gap mapping: `eps[0]=1`,
`eps[m]=b+(1-b)*Lambda^(1-z-m)` for `m>=1`.

For every retained shell, `b < lo < up <= 1` must remain resolved. A
positive-mass representative must satisfy `lo < E < up`; only zero-mass
shells may use an endpoint. Refine the tables or reduce `mMAX` on failure.
`thetaCh` includes only the retained weight above `eps[mMAX+1]`, excluding
both the gap and discarded tails. `hardgap=false` or `boundary=0` retains
the ungapped behavior. Regenerate FSOL tables and `data` when these inputs
change. The C++ tools' additional analytic flat-gap path is not an
initializer allowance.

### Empty normal DMFT shells

For normal scalar `band=dmft` with `discretization=Y` or `C`, an exactly
zero shell mass keeps its table slot and zero amplitude but receives the
finite inert midpoint `(km[m+1]+km[m])/2`, avoiding division by zero.
There is no small-weight cutoff. This applies to `wilsonchain=legacy` and
`tri=old`, `rkpw`, `cpp`, or `none`; it does not extend
superconducting, matrix/Nambu, rung, or `pol2x2` support or waive finite-star
support limits.

### Ownership and testing

`tri` is an initializer setting. `tridiag_method` is also read by the
initializer to select the `cpp`/`none` seed and by the runtime to select its
reconstruction method. Regenerate `data` after changing those settings,
`prec`, `Ninit`, the chain length, or the discretization inputs. See the
[parameter reference](parameter-reference.md) for the ownership inventory.

The focused Mathematica-only test needs no model generation or C++ build:

```sh
sh test/nrginit/test_rkpw "$PWD" "$(command -v math)"
```

It checks an independent high-precision asymmetric-star reference, spectral
nodes and weights, the analytic flat-band chain through a long tail, support
and representability boundaries, least-subnormal amplitude scale invariance,
final physical-coefficient scaling, and initializer dispatch/seed behavior.
When the Mathematica test suite is configured (Mathematica detected and
`SYM_ALL` enabled), its CTest name is `nrginit_rkpw`, gated by
`TEST_CHAIN_RKPW`. The `nrginit_pipeline_rkpw` test additionally generates fresh
`data` with both RKPW execution paths, runs the solver against existing physical
references, and checks a nontrivial initial cluster. Build `nrg` before running it.

Other chain-producing fixtures register as `base_legacy` and `base_rkpw`,
with explicit selectors and separate workdirs against shared immutable
references. `chain-rkpw` coverage runs without the production legacy backend
or its generated artifacts, including with `TEST_CHAIN_LEGACY=OFF`.
`nrginit_chain_defaults` is a neutral dispatch-only check that generates no
chain. Implementation crosschecks require the separate, default-off
`TEST_CHAIN_CROSSCHECK` option and both backends; they do not carry the
independent backend labels. See [Testing](testing.md#independent-chain-backends)
for selection commands and gates.

The paired `nrginit_dmft_empty_*`, `nrginit_hardgap_mapping_*`, and
`nrginit_serialization_*` cases check empty-shell moments, bounded hard-gap
mapping, and actual full/`cpp`/`none` serialization respectively, using only
the selected backend. With the Mathematica suite enabled, run:

```sh
ctest --test-dir build -R '^nrginit_(dmft_empty|hardgap_mapping|serialization)_(legacy|rkpw)$' \
  --output-on-failure --no-tests=error
```

## Hand-Off To The C++ Runtime

Both initializers produce `data` for the C++ solver.

From the C++ point of view, `data` contains:

- header information such as symmetry and channel count
- seed eigenspectra
- seed operator blocks
- chain coefficient tables

That file is then read by `InputData<S>` in `c++/read-input.hpp`. Although the
file begins with a format marker, it is a generated same-release hand-off, not
a supported user-editable result format. Regenerate it after changing model,
symmetry, discretization, operator, or Wilson-chain settings.

## Relationship To `param`

The initializer uses `param` to construct the model and write `data`. The
solver uses the same file to configure the iteration and postprocessing.
The [parameter reference](parameter-reference.md) identifies shared,
initializer-only, and runtime settings. The solver reports initializer-only
keys under `Unused settings`. See [Input and configuration](input-and-configuration.md)
and the [output format reference](output-formats.md) for the hand-off.
