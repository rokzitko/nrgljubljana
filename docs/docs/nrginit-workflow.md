# nrginit Workflow

## Prepare adaptive spectra

Set `adaptive_broadening=true` in `[param]` before preparing each numbered
z directory. For a directly generated scalar chain, `nrginit` or
scalar-template `instantiate` writes `dhdz.in` beside `data`. The derivative
step defaults to `0.0001` and can be changed with `adaptive_dz`. The
initializer keeps the seed basis, chain length, and star grid size fixed
across the two nearby z evaluations. It uses a centered difference where
both shifts fit in \(0<z\leq1\) and a second-order inward difference near
either endpoint. For `tri=cpp`, `nrginit` stores the neighboring star tables
for the solver's selected tridiagonalizer.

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

The `nrginit/` part of the repository is the Mathematica-side initialization layer that prepares the seed input for the C++ runtime.

The native `instantiate --spin1-kondo` workflow prepares the site-zero Hamiltonian,
reduced chain-end fermion, and Wilson coefficients for the
[symplectic spin-1 Kondo model](howto-multichannel.md#spin-1-kondo-model-with-symplectic-symmetry).

## Why It Exists

The C++ executable does not build the model Hamiltonian from symbolic expressions. Instead, that work is done before the iterative run starts.

The initialization layer is responsible for:

- parsing model parameters
- constructing the initial basis
- defining operators
- diagonalizing the initial Hamiltonian
- generating the `data` file consumed by the C++ runtime

## Entry Script

The installed entry point is the `nrginit` shell launcher. Run it from a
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

Its top-level flow is compact and helpful to keep in mind:

1. define package search paths
2. load `sneg.m`
3. load `initialparse.m`
4. parse `param`
5. load `initial.m`
6. call `makedata["data"]`

In other words, `nrginit.m` is primarily the entrypoint and dispatcher; most of the actual initialization logic lives in the auxiliary Mathematica files it loads.

## Working Directory And Results

`nrginit` preserves the caller's current directory. Its normal persistent
artifacts are:

| Artifact | Purpose |
| --- | --- |
| `data` | Generated seed input consumed by `nrg`. |
| `dhdz.in` | Seed and chain derivatives for an adaptive run. |
| `mmalog` | Mathematica messages, progress, generated expressions, and timings. |
| `data.in` | Template form generated instead of `data` by template options. |

Advanced `WRITE` and template options can also produce `basis`, `ham_*`,
`op.*`, and `opf*` Mathematica expressions. The `writedir` parameter affects
those expressions only; it does not relocate `data`, `data.in`, or `mmalog`.

A normal successful invocation exits with status zero and prints `Success!`.
Initialization errors normally print `Aborting.` and exit nonzero. Always check
the process status before running `nrg`: a failed rerun does not remove an old
`data` file. `mmalog` is diagnostic output and can vary with the Mathematica
version.

## QSTZ Basis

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

## QSZTZ Basis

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

### Doublet operators and spin-resolved spectra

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

### Transverse spin operators

In `modeloperators.m`, supply the physical raising operator and two distinct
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

## QST Orbital-Triplet Operators

Define the vector components used by `mtOrbTripletOp` with
`orbmomentz`, `orbmomentplus`, and `orbmomentminus`. The initializer uses
$O_0=O_z$ and $O_{\pm 1}=\mp O_\pm/\sqrt{2}$. The supplied operator
`orbsigma_F` uses these callbacks on `F`. Set `ops=orbsigma_F` and
`specot=orbsigma_F-orbsigma_F` to obtain its one-component bosonic response.

For a reused `data` file, check the name in the solver's `Reading <||...||>`
line. Older orbital-triplet blocks included an extra leading `t` in the
stored name. Regenerate `data` to use the name from `ops` directly.
[Orbital-triplet output](output-formats.md#qst-orbital-triplets)

## QJ Basis

`QJbasis.m` constructs the highest-weight states of the total angular momentum
$J = L + S$ of p-like orbital triplets, labelled by `{Q, 2*J+1}` with $J_z = J$.
The bath orbitals are `f[1]`, `f[0]`, `f[-1]` (orbital projections
$m_l = +1, 0, -1$, the same relabelling of `def3ch` channels as for QSTZ);
impurity orbitals are given as triplets `{o[1], o[0], o[-1]}` in
`qjImpurityTriplets` (`{}` for a bath-only model). The orbital raising operator
of each triplet is $L_+ = \sqrt{2}\sum_\sigma (o^\dagger_{1\sigma} o_{0\sigma} +
o^\dagger_{0\sigma} o_{-1\sigma})$. The creation operators of the bath are written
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

## Bundled SNEG

`nrginit/sneg.m` bundles SNEG 2.2.0, including matrix-valued hopping
and its regression fixes. It filters exact, inexact and complex scalar
zero records in the fast
matrix-construction path. Nonzero matrix coefficients, however small, are
not clipped. Numerical composite operators no longer need rationalization
merely to avoid `First[0.]`/`ReplacePart` errors; retaining exact coefficients
can still be useful for symbolic symmetry identities.

## Wilson-Chain Reconstruction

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
needed. Seed-only `shift0`/`globalB` and star-encoded `bulkh` remain supported;
the external `tri=none` handoff is unchanged. Pairing-table restrictions below
are separate from this onsite-correction rule.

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

Full `tri=rkpw` also supports a narrow scalar flat-band path in symmetries
`SPSU2`, `SPU1`, `SPU1LR`, `SPZ4`, `P`, `PP`, and `NONE`. It reconstructs the normal
chain, then adds prescribed constant pairing tables; it is not a general
superconducting tridiagonalization algorithm. This path requires `band=flat`
and an explicit finite real `bcsgap` (including `bcsgap=0`), or a complete
channel-specific set of finite real values `bcsgap1`, ..., `bcsgapK`, one for
each of the K coefficient channels.

Custom pairing hooks, other superconducting symmetries, non-flat bands, and
matrix/Nambu/rung/`pol2x2` chains are outside this allowance. Deferred
`tri=cpp`/`none` reconstruction is also rejected for these superconducting
symmetries: its star handoff does not carry the pairing tables. Use the full
initializer path for the supported constant-pairing cases.

### Scaling and diagnostics

For RKPW only, `bandrescale` must be a finite positive machine real. The
initializer also checks the final rescaled coefficient tables, including
onsite adjustments from `gap`, `shift0`, and bulk fields. Nonfinite results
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
`band=asymode`, `discretization=Z`, and `adapt=false`. Other band branches,
including initializer `band=flat` and `band=adapt`, are rejected.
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
reconstruction method. Treat these settings, along with `prec`, `Ninit`,
`nrxi`, and discretization inputs, as generation-locked: changing them
requires regenerating `data` before running the solver. See the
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

The key artifact produced by `nrginit` is `data`.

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

Both sides of the project look at `param`, but for different purposes:

- Mathematica initialization uses it to define the model and generate `data`
- the C++ runtime uses it to decide how to run the iterative solver and postprocessing phases

This is why changes to parameter semantics often need to be checked in both `nrginit/` and `c++/params.hpp`.

The [parameter reference](parameter-reference.md) identifies initializer-only,
shared, and runtime settings. Initializer-only keys appearing as `Unused
settings` in the later `nrg` startup report are expected.

## Run A Minimal Model

[Getting started](getting-started.md#first-end-to-end-calculation) contains a
complete SIAM `param` file and commands that run `nrginit` followed by `nrg`.
Use that example to verify a new installation before adding custom models,
band files, or `[extra]` parameters.

## Repository Role

From a contributor perspective, `nrginit/` is the bridge between symbolic/high-level model specification and the low-level iterative runtime.

If you are changing:

- model definitions
- initialization-stage operator content
- `data` file layout
- Mathematica-generated metadata needed by the runtime

then this directory is part of the implementation, not just a frontend wrapper.

## Recommended Companion Reading

- `nrginit/nrginit.m`
- `c++/read-input.hpp`
- `c++/params.hpp`
- [Input and configuration](input-and-configuration.md)
- [Parameter reference](parameter-reference.md)
- [Floquet model construction](floquet-nrginit.md)
- [Output format reference](output-formats.md)
- [Runtime flow](runtime-flow.md)
