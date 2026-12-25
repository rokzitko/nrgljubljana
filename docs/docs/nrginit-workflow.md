# Model Initialization

Run `nrginit++` in the directory that contains `param`. It constructs the
symmetry-adapted basis, diagonalizes the initial Hamiltonian, and writes its
eigenstates, the requested operators and the Wilson chain to `data` for `nrg`. The model is
built in or defined in a local `.m` file, in a subset of the Wolfram Language
and SNEG; Mathematica is not needed. See the
[first end-to-end calculation](getting-started.md#first-end-to-end-calculation) for an example.
With `tdnrg=initial` or `tdnrg=final` in `[param]`, `nrginit++` also writes
`seed.vec`, the seed eigenvectors for a [Hamiltonian quench](tdnrg.md#running-a-quench).
For a [local operator quench](tdnrg.md#local-operator-quenches), put the
preparation operator and observables in `ops`; `tdnrg=local` uses `data` alone.

For models that need other Wolfram Language functions, custom band scripts, or
hooks that `nrginit++` does not support, use the
[Mathematica initializer `nrginit`](nrginit-legacy.md#legacy-mathematica-initialization).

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

`tri` selects the calculation of the Wilson chain: `old` (Lanczos) and `rkpw`
(RKPW) write the full chain to `data`, with `cpp` the solver computes it from the discretized
band, and `none` writes only the seed. See
[Tridiagonalization](initializer-parameters.md#tridiagonalization).

### Size of the seed

The seed can contain up to six orbitals: the impurity orbitals and `Ninit+1` sites of each channel. The matrices are dense. Typical times and memory on one processor core:

| Seed | Time | Memory |
| --- | --- | --- |
| 4 orbitals | 0.05 s | |
| 5 orbitals | 0.5 s | 0.2 GB |
| 6 orbitals, `QS` | 24 s | **4 GB** |
| 6 orbitals, `QSZ` or `U1` | 9 s, 18 s | 0.4 GB, 0.5 GB |
| one orbital with an oscillator, `Nph=50`, `100`, `200` | 0.7 s, 5 s, 36 s | 0.1 GB, 0.3 GB, 1.3 GB |

Take the memory into account when several values of `z` are initialized at the same time.

### Output of `nrginit++`

The program accepts only `--help` and `--version`; the input is always `param` in the current directory. The output on the screen contains

- `Unused settings` and `Extra params`. The first list also contains settings that `nrginit++` uses (`Nmax`, `band`, `U`, `model`), and the second all entries of `[extra]`, used or not;
- warnings about [entries of `[extra]` that nothing reads](native-models.md#parameters-of-the-model), about [operators](native-observables.md#declaring-operators) that lose a part or replace a built-in one, and about a small
  [`mMAX`](initializer-parameters.md#number-of-intervals). The warnings go to standard error;
- `int_pos1`, `int_neg1`, `theta1` (only for `band=flat` and `asymode`): the weight of the hybridization at positive and negative energies and their sum. For a tabulated band `theta1` is $\int\Gamma(\omega)\thinspace d\omega$ in the energy units of the
  calculation. **Compare it with your function.** For a flat band it is normalized to 1;
- `1-checksum`: the missing weight of the intervals, of the order $10^{-16}$;
- the coefficients `xi(n)`, `zeta(n)` in units of the half-bandwidth. Those in `data` are multiplied by `bandrescale`;
- the output of `MyPrint` in the model file, the symmetry type and `Success!`.

Errors go to standard error, begin with `nrginit++:` and give the exit status 1. See the [list of messages](native-models.md#error-messages-of-nrginit).

### Files of an earlier run

`nrginit++`, `nrginit` and `instantiate` delete the files `data`, `seed.vec` and `dhdz.in` in the
calculation directory at the start. If the initialization fails, `nrg` therefore stops with
the message `Input file 'data' does not exist` and does not repeat the previous calculation. Copy these files
elsewhere if you need them. If `data` is a symbolic link, only the link is deleted.

The files are not deleted if there is no `param`, if `nrginit++` or `nrginit` generates a template
(`options=GENERATE_TEMPLATE`), or by `instantiate --wilson-only` and `instantiate --diag-seed-only`.
If `nrginit++` is killed, a directory with a random name of six characters remains; it can be deleted.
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

The two calls of `adapt` write the representative energies for positive and
negative energies to `FSOL.dat` and `FSOLNEG.dat`. The parameter `Gamma` is
not used: the second column of `Delta.dat` is the hybridization itself. The
conventions for this file, several channels and gaps are in
[tabulated hybridization functions](initializer-parameters.md#tabulated-hybridization-functions).

### Manual scalar chains

For `QS` and `QSZ`, `band=manual` with `tri=manual` imports the
Wilson coefficients from the files `xi.dat` (hoppings), `zeta.dat` (onsite energies) and
`theta.dat` (integral of the hybridization function) in the calculation directory. The
[format, units and numbering of the files](initializer-parameters.md#imported-coefficient-tables)
are described with the parameters. `theta` is multiplied by `Gamma`
(default 0.1), so set `Gamma=1` if `theta` is the physical weight. The onsite energy
of site zero enters the seed Hamiltonian.

For example, a calculation with a chain computed by `nrgchain` from a
tabulated $\Gamma(\omega)$:

```sh
adapt P
adapt N
nrgchain
nrginit++
nrg
```

with `band=manual`, `tri=manual` and `Gamma=1` in `param`.
`nrgchain` normalizes a flat band (`band=flat`) to unit weight, $\theta=1$, because it does not know the
hybridization. For such a table set `Gamma` $=2D\Gamma=\pi V^2$.

For `SPU1` and `SPSU2`, `band=manual` with `tri=manual_nambu_new` also reads
the onsite pairing `scdelta.dat` and the intersite pairing `sckappa.dat`.
Pairing on all sites and bonds up to `Ninit` is included in the seed Hamiltonian.
The files are numbered by coefficient set: in a
polarized one-channel calculation supply both numbered files, with
the same singlet pairing for both spins.

For two-channel `QS` and `QSZ`, `tri=manual` with `rungs=true` also imports
channel mixing, from numbered `xiR` hopping and `zetaR` onsite
tables. With `polarized=true` in `QSZ`, give both spin-up sets before the
spin-down sets. The hybridization weight is that of the flat band with `band=flat`
and that of the `theta` tables with `band=manual`.

### Yoshida DMFT bands

With `band=dmft` and `discretization=Yoshida` or `C` the hybridization function
is given by a real scalar expression in the Wolfram Language, `[dmft] gamma`. The
[table of bands](initializer-parameters.md#bands-and-symmetries-supported-by-nrginit)
lists the symmetry types.

`eps` is the band energy in units of `bandrescale`, in the interval
$[-1,1]$. `ch` is the number of the coefficient set, starting at one. With
`polarized=true`, all spin-up channels precede the spin-down channels.
The following parameters give the two spin components of a one-channel
SIAM different hybridization functions.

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
shell. The representative energy of a shell is the weighted arithmetic mean of the energy for `Yoshida`
and the weighted harmonic mean for Campo–Oliveira (`C`). Empty shells
have zero amplitude and use the shell midpoint. The integrated weight $\theta_{\rm ch}$ does not appear in the output; in a local model print it with `MyPrint["theta ", thetaCh[1]]`. The initializer normalizes the
weights of the shells $m=0,\dots,\mathtt{mMAX}$ and checks their sum against the integrated band weight, using the tolerance
`[dmft] discchecksum` with a default of `1e-10`. A larger `mMAX`
adds shells near zero energy.

The expression can contain only `eps`, `ch`, numbers and the [arithmetic functions](native-models.md#the-language); parameters of `[param]` and `[extra]`, `Log`, `1e-3` and a
leading `!` are not allowed. Each interval must be integrable to a relative accuracy of $10^{-9}$, otherwise the program stops with
`Could not integrate the hybridization shell to the required accuracy`. Therefore

- a step must be at a boundary of the mesh, $\lvert\epsilon\rvert=\Lambda^{-(m+z)}$. `If[Abs[eps]<0.5, 0.1, 0.2]` works for `Lambda=2`, `z=1`, but not for `z=0.5`. Smooth the step if you average over `z`;
- a power law $\lvert\epsilon\rvert^r$ with $r<1$ must be set to zero below the last interval, $\Lambda^{-(\mathtt{mMAX}+z)}$, with numbers inserted, as in the example below. For $r\ge1$ no cutoff is needed;
- if the band ends inside $[-1,1]$, reduce `bandrescale` instead. `Sqrt[1-(eps/0.8)^2]` is not real beyond the edge;
- with a gap around $\epsilon=0$ only as many sites are possible as there are intervals outside the gap. A longer chain stops with `Lanczos breakdown at n=...`; more precision does not help. Use
  [`hardgap=true`](initializer-parameters.md#bands-with-a-hard-gap) with `band=asymode`;
- for $\Lambda\le1.3$ increase `mMAX` if `DMFT discretization checksum failed` appears.

For example, the pseudogap Anderson model with $\Gamma(\epsilon)=0.1\sqrt{\lvert\epsilon\rvert}$ for `Lambda=2`, `z=1` and the default `mMAX=80` has `Gamma=1` in `[param]` and

```ini
[dmft]
gamma=0.1 If[Abs[eps] <= 2^-81, 0, Abs[eps]^0.5]
```

The hopping between the impurity and the band is
$\sqrt{A_\Lambda\thinspace\mathrm{bandrescale}\thinspace\Gamma\thinspace\theta_{\rm ch}/\pi}$,
where $\theta_{\rm ch}$ is the integral of `gamma` over $[-1,1]$.
`Gamma` is thus a [multiplier](initializer-parameters.md#meaning-of-gamma-for-each-band) with the default 0.1; a negative value acts as one.
The integration uses double precision.

`band=cosine` with `discretization=Yoshida` or `Z` selects the
semicircular hybridization $\gamma(\epsilon)=\sqrt{1-\epsilon^2}$,
with the integrated weight $\pi/2$. For `Z`, the
initializer integrates the weights of the logarithmic shells and obtains the
representative energies from the integrated discretization equation, in which
$10^{-5}$ is added to $\gamma(\epsilon)$ to regularize the band edge.

### Reusable templates

A template keeps the model parameters symbolic, so that one set of template files, a bundle, serves many
parameter sets. Set `Ninit=0`, `substeps=false` and `options=GENERATE_TEMPLATE`
in `[param]`, with `band=flat` and `tri=old` or `tri=rkpw`. For `QS` and `QSZ`
without pairing, `band=manual` with `tri=manual` for
[imported scalar tables](#manual-scalar-chains) is also possible. Then run

```sh
nrginit++
instantiate --template-dir .
nrg
```

`nrginit++` writes `data.in`, the matrix elements of the Hamiltonian in each subspace as expressions,
and files for the selected `ops`. `instantiate` evaluates the
expressions, diagonalizes the seed, and writes the seed and the full chain to `data`.
In the build tree the program is `build/tools/instantiate`.

Templates and direct generation give the same solver results; the `data`
files can differ by rotations within degenerate levels.

To use the bundle again, change the model parameters, `Gamma`, `bcsgap`, `discretization`, `z`, `Lambda`, `bandrescale` or the chain
length in `param` and rerun `instantiate`. Generate a new bundle after a change of the model, variant, model options or observable list.

> **Warning.** `instantiate` does not compare `model`, `variant`, `ops` and the model options in `param` with the bundle. After
> a change of `model=SIAM` to `KONDO` it writes the same `data` as before, with exit status 0. A different `symtype` stops it, but with an unspecific message
> (`FAILED ASSERTION`). `Ninit` of a bundle from `nrginit` must be the value with which the bundle was generated; another value
> gives a wrong chain without a message.

#### Model parameters

`instantiate` reads the values of the model parameters
(`U`, `delta`, `eps`, `B`, `t`, `Jkondo`, `omega`, `g`, ...) from `[extra]`;
a parameter of the template missing there is an error. `U`, `delta` and `Gamma` are exceptions: they may also be in `[param]`, and if they are missing, the
defaults `U=0.1`, `delta=0` and `Gamma=0.1` are used **without a message**. Unlike `nrginit++`, `instantiate` ignores unknown names, e.g. `Delta=0.02`, without a message.
For symmetry types that admit pairing (`SPSU2`, `SPU1`, `NONE`, `P`, `SPZ4`, `PP`, and
`SPSU2LR` and `SPU1LR` with mirror symmetry) it also reads the constant bath gap `bcsgap` (zero if
omitted).

#### Supported models

Templates are available for SIAM (including the projected `variant=KONDO`),
KONDO, TWOKONDO, SIDE, CLEAN, ONE, 3CH1 and SL3. Local models can use
[up to four channels](howto-multichannel.md#model-definition), spin kets,
a phonon mode or a basis projector `BASISRULE` independent of the model
parameters. Add `COMPLEX` to `options` for a complex model, and write
model options such as `Nph=3` after `GENERATE_TEMPLATE`. In these cases use another method:

- `model=ONE` with `variant=SDS`: generate `data` directly
  with `nrginit++`, which checks the signs of the gaps;
- symplectic spin Kondo models: use `instantiate --sp2k-kondo`;
- cases excluded by the
  [restrictions of `instantiate`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/instantiate/README.md#restrictions):
  generate `data` directly with `nrginit++`.

#### Several channels

The band must be flat (`band=flat`). `instantiate`
uses the same Wilson chain in every channel, as direct generation does. The
gap is `bcsgap` for all channels or `bcsgap1`, `bcsgap2`, ... per channel,
and the hybridizations `gammaPolch1` to `gammaPolch3` (as in
`model=SL3`) take `Gamma1` to `Gamma3` from `[extra]`. With mirror
symmetry (the LR types), each term of a template must conserve the mirror
parity on its own: mirror-related terms must share one parameter, as
`Jkondo` in
`projectedKondo[Jkondo (spinspin[f[0], d[]] + spinspin[f[1], d[]])]`.
Separate couplings (`model=ONE` with `Jkondo1` and `Jkondo2`) are refused;
generate such `data` directly. Unequal gaps with mirror symmetry are refused
as in direct generation.

#### Terms that break the symmetry

A field $B S_z$ with spin SU(2)
(`QS`, `SPSU2`, `ISO`, `ISO2`, `SL`) or the level $\delta(n_d-1)$ with isospin
symmetry (`ISO`, `ISOSZ`, `ISO2`, `SU2`) is allowed, as in direct generation, only
if its coefficient vanishes. The template then fixes these parameters at
zero (a `# fixed` line in `data.in`), and `instantiate` refuses other values.

#### Complex templates

The phases stay symbolic: a hopping
`genhop[t Exp[I phi], d[], a[]]` stays a function of `t` and `phi`, and
`instantiate` evaluates it in complex arithmetic. The model parameters in
`[extra]` are real numbers.

#### Imported chains

With `tri=manual`, `instantiate` reads the coefficient tables in the directory of `param`,
uses the weight of the table for the hybridization, and inserts the onsite energy of site zero in the seed Hamiltonian.
If it reports `This nrginit++ SIAM template requires zero bath onsite energy at site zero`, generate the bundle again.

## Prepare adaptive spectra

[Adaptive broadening](adaptive-broadening.md) needs the derivatives of the seed Hamiltonian and of the Wilson chain
with respect to the twist `z`. Set `adaptive_broadening=true` in `[param]` before preparing each numbered
z directory. The initializer then writes them to `dhdz.in` beside `data`:

- `nrginit++`: `QS` and `QSZ`, real or complex, with `band=flat` or `asymode` and
  `tri=old`, `rkpw` or `cpp`;
- `nrginit`: the same values of `tri`, with `Ninit=0` and without `polarized`, `pol2x2`, `rungs` and `substeps`;
- `instantiate`: real scalar templates with a directly generated chain, not with `tri=cpp`. Generate the template with
  `nrginit++` for a flat band without pairing, and set `adaptive_broadening=true` when running `instantiate`. The template can use
  `variant=EPS` to take the impurity level from `[extra] eps`.

The derivative is a finite difference with the step `adaptive_dz` (default `0.0001`): a centered difference where
both shifts fit in $0<z\leq1$ and a second-order inward difference near
either endpoint. The
initializer keeps the seed basis, the chain length, and the number of intervals of the star fixed
in the two nearby evaluations. For `tri=cpp` the file contains the two neighboring discretized bands (stars), from which
the solver computes the chains.

Keep `data`, `param`, and `dhdz.in` together. The solver checks the fingerprint of `data`
and the chain parameters before the iteration.

You can also supply your own `dhdz.in`. Write it after `data`, because the
initializers [delete an old file](#files-of-an-earlier-run). The file consists of the following
whitespace-delimited records.

1. `NRGLJUBLJANA-DHDZ 1`.
2. The unsigned decimal 64-bit FNV-1a fingerprint of the exact `data` bytes,
   followed by `z Lambda bandrescale symtype channels Nmax`.
3. `seed <sector_count>` and then each seed sector's invariant quantum
   numbers, dimension, and full Hermitian derivative matrix in the `data`
   eigenbasis. Write every element as `real imag` in row-major order.
4. `chain` and the `d(xi)/dz` tables followed by the `d(zeta)/dz` tables, one of
   each per channel, or `stars z1 z2` for `tri=cpp`. Each
   coefficient table starts with its last index and then includes the
   coefficients from index 0. The two stars use the order
   `ep, em, u0p, u0m` from the `data` file. Use physical energy units for the
   seed and chain derivatives.

### Matrix chain derivatives

With `chain_file`, the solver reads version 2 of the file `dhdz.in`:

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

Write both seed and chain derivatives in physical energy units. Use a gauge that is
smooth in z and the same symmetry and orbital order as the base
calculation. For a manually supplied chain, transform the nearby Hamiltonians to this
basis before taking the difference of their coefficients. The solver checks the symmetry, the
matrix structure, and the compatibility with interleaving. A real calculation requires
zero imaginary derivatives. For a complex derivative of an otherwise real
Hamiltonian, use `options=COMPLEX` or a `chain_file` with `complex=1`.
