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
[legacy `nrginit` launcher](nrginit-legacy.md#legacy-mathematica-initialization).

<a id="native-qs-anderson-initialization"></a>

## Native initialization

A calculation needs four choices:

1. **Symmetry**: `symtype`, the largest symmetry of the Hamiltonian. See
   [Choosing a symmetry type](choosing-symmetry.md).
2. **Model**: `model` and `variant` from the [model catalogue](model-catalogue.md),
   or a [local model file](native-models.md), and the parameters in `[extra]`.
3. **Bath**: `band`, `Gamma`, `bandrescale`, `Lambda`, `z` and `discretization`.
   Check the [meaning of `Gamma`](initializer-parameters.md#meaning-of-gamma-for-each-band)
   if the band is not flat.
4. **Operators**: `ops`, the names of the [observables](native-observables.md)
   needed for expectation values and spectra.

The [table of bands and symmetries](initializer-parameters.md#bands-and-symmetries-supported-by-nrginit)
gives the supported combinations. After every change of these settings run
`nrginit++` again: `nrg` takes the Hamiltonian from `data` and does not notice
most changes made only in `param`
([list](parameter-reference.md#inconsistent-settings-that-run-without-an-error)).

At `Ninit=0`, `1`, or `2`, the seed includes Wilson sites
`0..Ninit`. Set `Nmax` or derive the chain length with `Tmin` or
`Tmin_ratio`. For an iterative run, `Nmax` must exceed `Ninit`.

Symplectic models with several equivalent channels use
[`instantiate`](initializer-parameters.md#symplectic-kondo-and-impurity-models)
in place of `nrginit++`. With a [matrix Wilson chain](matrix-wilson-chains.md),
set `tri=none` and `chain_file`: `nrginit++` takes the coupling and the
site-zero energies from that file
([seeds from the chain](matrix-wilson-chains.md#seeds-from-the-chain)).

Use `tri=old` for native Lanczos or `tri=rkpw` for native RKPW to write
the full chain. With `tri=cpp`, `nrginit++` writes the coefficients
through `Ninit` and the star tables for reconstruction by `nrg` using
`tridiag_method`. Existing inputs can keep a positive integer `prec`
for Mathematica. Native Lanczos chooses at least 4096 bits from `Lambda`
and the length of the chain or prefix being generated. `preccpp` overrides
this choice in bits.
Use `tri=none` for a seed that will receive Wilson coefficients from an
external source. `tridiag_method` still selects the backend through `Ninit`.
Omit `gap` or set `gap=0`. `nrginit++` rejects a nonzero staggered onsite
shift. Use `bcsgap` for constant superconducting pairing or `hardgap=true`
and `boundary` for a supported tabulated hard-gap bath.

### Files of an earlier run

`nrginit++`, `nrginit` and `instantiate` delete the files `data`, `seed.vec` and `dhdz.in` in the
calculation directory at the start. If the initialization fails, `nrg` therefore stops with
the message `Input file 'data' does not exist` and does not repeat the previous calculation. Copy these files
elsewhere if you need them. If `data` is a symbolic link, only the link is deleted.

The files are not deleted if there is no `param`, if `nrginit++` or `nrginit` generates a template
(`options=GENERATE_TEMPLATE`), and by `instantiate --wilson-only` and `instantiate --diag-seed-only`.
The functions of the [workflow library](solver-workflow.md) keep `data` after an error and report the error
to the calling program.

### Magnetic fields

A local field $BS_z$ on the impurity is part of the model: use
`variant=MAGFIELD` and `B` in `[extra]` with a symmetry that conserves only
$S_z$, for example `QSZ`. With `polarized=true` the bath has separate
coefficients for spin up and spin down. A field on the band is set with
`band=flat_with_bulk_field` and `bulkh`, a field on the first Wilson site with
`globalB`. Both are in units of the half-bandwidth; see
[fields and gaps in the band](initializer-parameters.md#fields-and-gaps-in-the-band).

### Tabulated hybridization

For a tabulated hybridization function $\Gamma(\omega)=\pi\rho(\omega)V(\omega)^2$ use `band=asymode` and
`discretization=Z`. For example, this constructs and runs a model with
$\Gamma(\omega)=0.1\sqrt{1-\omega^2}$:

```sh
awk 'BEGIN { n = 2000
  for (i = -n; i <= n; i++) if (i != 0) {
    w = i / n; print w, 0.1 * sqrt(1 - w * w) } }' > Delta.dat
cat > param <<EOF
[param]
symtype=QS
model=SIAM
band=asymode
dos=Delta.dat
solpath=.
Lambda=2
discretization=Z
Nmax=30
keep=300
U=1
delta=0.1
ops=n_d A_d
EOF
adapt P
adapt N
nrginit++
nrg
```

`adapt P` and `adapt N` write the representative energies for positive and
negative energies to `FSOL.dat` and `FSOLNEG.dat`. The parameter `Gamma` is
not used: the second column of `Delta.dat` is the hybridization itself. The
conventions for this file, several channels and gaps are in
[tabulated hybridization functions](initializer-parameters.md#tabulated-hybridization-functions).

### Manual scalar chains

In QS and QSZ, select `band=manual` with `tri=manual` to import real
Wilson coefficients from the calculation directory. For a single set,
supply `xi.dat`, `zeta.dat`, and `theta.dat`. For multiple sets, number
each file starting at one, as in `xi1.dat`. In polarized QSZ, list all
spin-up channels before all spin-down channels.

The initializer reads the hopping and onsite coefficients from site zero
through `Nmax`. They are in the energy units of the calculation, as written by
`nrgchain`, and are used as they are; `bandrescale` must equal the
half-bandwidth of the chain but does not multiply them. The onsite energy
at site zero contributes to the seed Hamiltonian. `theta` is the
integral of the hybridization function. It is multiplied by `Gamma`
(default 0.1), so set `Gamma=1` if `theta` is the physical weight.

For example, a calculation with a chain computed by `nrgchain` from a
tabulated $\Gamma(\omega)$:

```sh
adapt P
adapt N
nrgchain
nrginit++
nrg
```

with `band=manual`, `tri=manual` and `Gamma=1` in the `param` of `nrginit++`.
`nrgchain` normalizes a flat band (`band=flat`) to unit weight, $\theta=1$, because it does not know the
hybridization. For such a table set `Gamma` $=2D\Gamma=\pi V^2$.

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

### Reusable templates

A template keeps the model parameters symbolic, so one bundle serves many
parameter sets. Set `Ninit=0`, `substeps=false` and `options=GENERATE_TEMPLATE`
in `[param]`. Add `COMPLEX` to `options` for a complex model.
Model options such as `Nph=3` follow `GENERATE_TEMPLATE` in `options`.

Supported models include SIAM (including the projected `variant=KONDO`),
KONDO, TWOKONDO, SIDE, CLEAN, ONE, 3CH1 and SL3. Local models can use
[up to four channels](howto-multichannel.md#model-definition), spin kets,
a phonon mode or a basis projector `BASISRULE` independent of the model
parameters. For `model=ONE` with `variant=SDS`, generate `data` directly
with `nrginit++` so it checks the gap signs. For symplectic spin Kondo
models use `instantiate --sp2k-kondo`.

`instantiate` reads the values of the model parameters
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
files can differ by rotations within degenerate levels. For cases excluded by the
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
fingerprint and chain metadata before iteration. Write `dhdz.in` after `data`, because the
initializers [delete an old file](#files-of-an-earlier-run). [Adaptive broadening guide](adaptive-broadening.md)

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
