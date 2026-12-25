# Writing Models For nrginit++

`nrginit++` evaluates models written in a subset of the Wolfram Language with
SNEG operators, without a Wolfram kernel. This page describes the language and
the constructions available to a local model file. For the models that come
with the code see the [model catalogue](model-catalogue.md), and for the
operators that `ops` accepts the [native observables](native-observables.md).

## Models and local operators

### A first model

Set `model=custom.m` in `param`, put the file `custom.m` next to `param` and
assign the Hamiltonian to `H`. This example starts from the bath `H0` and the
hybridization `Hc` prepared by `def1ch[1]` (one channel, one impurity orbital)
and raises the Anderson level by one third in the input energy units:

```mathematica
def1ch[1];
H1 = (delta + 1/3) number[d[]] + (U/2) isozsq[d[]];
H = H0 + H1 + Hc;
```

Two quantum dots coupled to one channel, with interdot repulsion `V` from `[extra]`:

```mathematica
def1ch[2];
Ha = delta number[a[]] + (U/2) isozsq[a[]];
Hc = hybridizationTerm[1, d[]] + hybridizationTerm[1, a[]];
H = H0 + H1 + Ha + Hc + V chargecharge[d[], a[]];
```

After the declaration `def1ch[n]`, `def2ch[n]`, `def3ch[n]` or `def4ch[n]`
(channels; `n` impurity orbitals, zero to three) these names are defined:

| Name | Meaning |
| --- | --- |
| `f[ch]`, `f[ch, i]` | Wilson orbital at site zero and at site `i` of the channel `ch=0, 1, …` |
| `d[]`, `a[]`, `b[]` | first, second and third impurity orbital |
| `H0` | Hamiltonian of the Wilson sites up to `Ninit`, with pairing if the symmetry permits it |
| `H1`, `Ha`, `Hb` | Anderson terms $\delta n+U(n-1)^2/2$ of the orbitals `d[]`, `a[]`, `b[]` |
| `Hc` | hybridization of `d[]` with all channels |
| `hybridizationTerm[ch]`, `hybridizationTerm[ch, dot]` | hybridization of `d[]` or of another orbital with one channel, `ch=1, 2, …` |
| `andersonDot[dot]` | Anderson term of an orbital |
| `gammaPolCh[ch]` | the hopping $V_0$ of the channel `ch=1, 2, …`, also available as `gammaPol` for the first channel; `gammaPolch1`…`gammaPolch3` use `Gamma1`…`Gamma3` of `[extra]` with a flat band |
| `thetaCh[ch]` | the weight of the band: two for a flat band, otherwise the integrated weight |
| `gammaA` | the correction $A_\Lambda=\frac{\Lambda+1}{2(\Lambda-1)}\ln\Lambda$ for `Y`, one for `C` and `Z`. Multiply the exchange constants of a Kondo model by it |
| `coefxi[ch, i]`, `coefzeta[ch, i]`, `coefdelta[ch, i]`, `coefkappa[ch, i]`, `coefxiR[ch, i]` | coefficients of the Wilson chain. The sets are numbered from one; with `polarized=true` the spin-up sets precede the spin-down sets |
| `U`, `delta`, `Gamma` | numerical values of the parameters |
| `CHANNELS`, `NRDOTS`, `SPINLESS`, `POLARIZED`, `SYMTYPE`, `MODEL`, `VARIANT` | properties of the calculation |

Orbital channel indices in `f` start at **zero**, coefficient sets and
`hybridizationTerm` count from **one**. Without a declaration the model has one
channel and one impurity orbital.

### Parameters of the model

Put model-specific numbers in `[extra]`. In the model file the name of the
parameter is a **symbol**, which the initializer replaces by its value after `H` is
constructed. The number is available as `extra` followed by the name, or by
applying the list of rules `params`:

```mathematica
def1ch[1];
If[extraeps < 0, MyPrint["level below the Fermi energy: ", eps /. params]];
H = H0 + eps number[d[]] + U hubbard[d[]] + Hc;
```

> **Warning.** Use the number, not the symbol, in conditions and in loops:
> `If[eps < 0, …]` stops with the error `If condition must evaluate to True or False`
> and the advice to use `extraeps`.
> In legacy `nrginit` the same statement is skipped without a message.

A value with a leading `!` is evaluated as an expression, as in `phi=!Pi/4`.
`param[name, section]` reads the text of a parameter from `[param]` or
`[extra]`, `paramexists[name, section]` checks whether it is present, and
`optionvalue["name"]` reads the value of an entry `name=value` in `options`.
`ToExpression` converts the text to a number. A model can extend the rules
with `params = Join[params, {name -> value}]`.

### Naming the impurity orbitals

A model can write its impurity orbitals with an integer index and list them in
`impuritybasis`, one entry per declared orbital:

```mathematica
def2ch[2];
impuritybasis = {d[1], d[2]};
H = H0 + U hubbard[d[1]] + U hubbard[d[2]] +
  gammaPolCh[1] hop[f[0], d[1]] + gammaPolCh[2] hop[f[1], d[2]];
```

This gives the seed of the same model with `d[]` and `a[]`. Every impurity
orbital used in the model and its operators must be in the list. The
[predefined observables](native-observables.md) of the orbitals `d[]`, `a[]` and
`b[]`, such as `n_d`, `A_d` and `ntot`, are then not available. `Himp` and
`Hhyb` are available if the model assigns `H1` and `Hc`.
Requesting one stops with an error message that names the operator. Define your own, under
different names, in the file `modeloperators.m`:

```mathematica
mtSingletOp["n1", number[d[1]]];
mtSingletOp["n2", number[d[2]]];
mtDoubletOp["A1", d[1]];
```

and request them with `ops=n1 n2 A1`.

### Projection of the impurity states

`BASISRULE` restricts the impurity to a part of its states. For example,
`BASISRULE = "projector1[d[]]"` retains one electron in the orbital. Use `nc` to
combine commuting projectors, or a creation callback to project
onto the occupation of a rotated orbital. The projector must be
Hermitian, idempotent, and preserve the selected symmetry. The
initializer restricts the Hamiltonian, Wilson boundary operators,
and observables to its unit-eigenvalue space.

### Operators

`nc[a,b]`, `a ** b`, and `a \[CenterDot] b` preserve the product order.
`conj[op]` gives the adjoint. `pow[op,n]`, `fastpow[op,n]`, and `op^n`
use ordered multiplication for nonnegative integer powers of an operator.

| Function | Operator |
| --- | --- |
| `d[CR, UP]`, `d[AN, DO]`, `f[CR, 0, UP]` | elementary creation and annihilation operators |
| `number[o]`, `number[o, UP]` | $n$, $n_\uparrow$ |
| `hubbard[o]`, `isozsq[o]` | $n_\uparrow n_\downarrow$, $(n-1)^2$ |
| `chargecharge[a, b]` | $n_an_b$ |
| `hop[a, b]`, `hop[a, b, UP]`, `hop[a, b, sa, sb]` | $\sum_\sigma(a^\dagger_\sigma b_\sigma+{\rm h.c.})$; one spin; $a^\dagger_{s_a}b_{s_b}+{\rm h.c.}$ |
| `genhop[t, a, b]` | $\sum_\sigma(t\thinspace a^\dagger_\sigma b_\sigma+{\rm h.c.})$ with a real or complex $t$ |
| `hopphi[a, b, phi]`, `currentphi[a, b, phi]`, `current[a, b]` | hopping with the phase $e^{i\phi}$ from $b$ to $a$ and the corresponding currents |
| `matrixhop[T, a, b]` | $a^\dagger Tb+{\rm h.c.}$ with a $2\times2$ matrix, rows and columns in the order `{UP, DO}` |
| `spinfliphop[a, b]`, `spinfliphopphi[a, b, phi]` | hopping between opposite spins, with the phase $e^{i\phi}$ from $b$ to $a$ |
| `twohop[a, b]` | transfer of a pair in either direction, with the SNEG sign |
| `clusterhop[T, a, b, delta, dimensions]` | periodic hopping in a cluster, displacement `delta`; `a` and `b` are functions of the zero-based site index. An optional last argument `"Twist" -> phases` sets the boundary phases |
| `spinx[o]`, `spiny[o]`, `spinz[o]`, `spinplus[o]`, `spinminus[o]`, `spinss[o]` | components of the spin and its square |
| `spinspin[a, b]` | $\mathbf S_a\cdot\mathbf S_b$; the suffixes `x`, `y`, `z`, `xy`, `pm`, `mp` select parts |
| `spinspinsymmetric[list]` | average of $\mathbf S_a\cdot\mathbf S_b$ over all pairs |
| `spinxyz[o]`, `spinall[o]`, `manyspin[list]` | list of the components; with the square appended; the same for a sum of orbitals |
| `spinxyzgen[g]`, `spinxyzgen[g, j]` | spin of a creation function `g[spin]`, for spin 1/2 or $j$ |
| `isospinx[o]`, `isospiny[o]`, `isospinz[o]`, `isospinplus[o]`, `isospinminus[o]` | isospin components; an optional second argument $n$ gives the transverse phase $(-1)^n$. `isospinplus[o]` creates a pair |
| `isospinxyz[o, n]`, `manyisospin[list, indices]`, `isoiso[a, b]`, `nambu[o, n]` | lists of isospin components, scalar product and Nambu spinor |
| `bcs[o]`, `bcs[o, phase]`, `bcs[Delta, o]` | on-site pairing $o^\dagger_\uparrow o^\dagger_\downarrow+{\rm h.c.}$, with a phase or an amplitude |
| `anhop[a, b]`, `genanhop[t, a, b]` | singlet pairing between orbitals |
| `anomaloushop[a, b]`, `pairHopping[a, b, sa, sb]`, `holehop[hole, particle]` | $\sum_\sigma a^\dagger_\sigma b^\dagger_{\bar\sigma}+{\rm h.c.}$, selected spins, and hopping between a hole and a particle orbital |
| `projector0`, `projector1`, `projector2`, `projectorUP`, `projectorDO`, `projector02` | projectors on the empty, singly, doubly occupied, spin-up, spin-down and even-charge states. Also `projector[o, PROJ0]` with `PROJ1`, `PROJ2`, `PROJUP`, `PROJDO`, `PROJ02` |
| `projectorE[o]`, `projectorO[o]`, `projectorEphi[o, phi]`, `projectorOphi[o, phi]` | projectors on even and odd superpositions of the empty and doubly occupied state |
| `outofdiag20[o]`, `outofdiag02[o]` | transitions between the empty and the doubly occupied state |
| `komutator[a, b]`, `antikomutator[a, b]` | $[a,b]$, $\lbrace a,b\rbrace$ |
| `vev[op]`, `normalorder[op]` | expectation value in the empty state; the operator minus this value |
| `PauliX`, `PauliY`, `PauliZ`, `PauliPlus`, `PauliMinus`, `su3g[i]` | Pauli and Gell-Mann matrices |
| `spinmatrixX[j]`, …, `spinmatrixP[j]`, `spinmatrixM[j]`, `spinmatrixI[j]` | matrices of the spin $j$ in descending order of the projection |
| `spinketbraX[S]`, …, `spinKetExchange[S, {1}, o]`, `spinKetDot[S1, S2]` | [localized spins](#native-spin-and-orbital-impurity-states) |

Most constructors accept bare impurity names such as `d` and
orbitals defined by pure functions of the creation flag and the spin. For example,
`even = (d[#1,#2] + f[#1,0,#2])/Sqrt[2]&` defines an even orbital for
`number[even]` or `hop[even, d[]]`. Listable constructors such as
`number`, `hubbard`, `hop`, `conj`, and `spinxyz` thread over lists.
For a phase current, take `D[Hc, phi]` with `phi` still symbolic,
then substitute the numerical `params` in the observable.

### The language

| Construction | Functions |
| --- | --- |
| Arithmetic | `+ - * / ^`, `Sqrt`, `Exp`, `Cos`, `Sin`, `Abs`, `Conjugate`, `Complex`, `Factorial`, `Pi`, `I` |
| Comparison and logic | `== != < <= > >= ===`, `=!=`, `&&`, <code>&#124;&#124;</code>, `!`, `True`, `False`, `MemberQ`, `ValueQ`, `orbitalQ` |
| Control | `If`, `Do`, `Sum`, `Table`, `Module`, `With`, `;`, `MyAssert`, `MyError` |
| Definitions | `=`, `:=`, `+=`, `AppendTo`, `ClearAll`, `SetAttributes`, functions `f[x_, n_Integer] := …` with conditions `/;` |
| Functions | `expr &` with `#`, `#1`, `#2`, `##`; `Function[{x, y}, expr]`; `f @ x`, `x // f`, `x ~ f ~ y`, `/@`, `@@`, `@@@` |
| Lists | `{…}`, `list[[i]]`, `list[[i, j]]`, `Length`, `Join`, `Flatten`, `Total`, `Map`, `Apply`, `Cases` |
| Matrices | `.`, `Transpose`, `MatrixExp`, `SparseArray` |
| Replacement | `->`, `:>`, `/.`, `//.`; patterns `_`, `__`, `___`, `n_Integer`, `basis_List`, `o_Function` |
| Algebra | `Expand`, `Simplify`, `Chop`, `D`, `Normal[Series[expr, {x, x0, n}]]` |
| Output | `Print2`, `MyPrint`, `MyVPrint[level, …]` (printed if `mmadebug` is at least `level`) |

Not available are, among others, `Log`, `Tan`, `Max`, `Mod`, `Range`, `Re`, `Im`, `N`,
`First`, `Which`, `IdentityMatrix`, `KroneckerDelta` and the constant `E`. An
unknown function is an error.

- `Sum`, `Table`, and `Do` accept finite ranges over integers or exact
  rationals and iterators over explicit lists.
- `list[[-1]]` is the last element; negative indices count from the end.
- An argument list can have one sequence pattern (`__` or `___`).
  `op_[j___]` matches an orbital such as `f[0]` and
  binds its head `op` and labels `j`; `op[CR, j, UP]` is then its creation operator.
- Parenthesize a pure function before an infix mapping, as in `(#^2 &) /@ values`.
- `Simplify` uses the anticommutation relations to order the
  operators, combines equal strings and removes zero coefficients:
  `Simplify[nc[d[AN,UP], d[CR,UP]] + number[d[],UP]]` gives `1`. For scalars it collects equal
  terms and reduces $\sin^2\phi+\cos^2\phi$. Use `Chop` to remove small numbers.
- Delayed rules can address elementary fermion factors:
  `H /. f[t_, ch_, s_] :> f[t, ch, 1-s]` flips the
  spin index of site-zero Wilson fermions.

When adapting a definition from legacy `nrginit`, copy its channel declaration,
Hamiltonian terms, and supporting functions into the local `.m` file and check the
[differences](nrginit-differences.md#differences-in-local-model-files).

### Isospin phases, mirror symmetry and channel groups

For an isospin-symmetric model, `nnop[d[]] = -1` assigns the impurity
the opposite phase to site zero of the first Wilson channel. The
isospin phase is $(-1)^n$ for the assigned integer $n$. Orbitals connected by
hopping need opposite phases. The Wilson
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

### Oscillators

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

Local SPU1 models can append a finite Floquet mode coordinate with
`floquet=true` and an `Ncut` option. The model declares `MAKEFLOQUET=1`
and exports the mode number operator `m`. See [Floquet model construction](floquet-nrginit.md).

### A localized spin next to a dot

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
changing the local model. Other local models use
[reusable templates](nrginit-workflow.md#reusable-templates) with symbolic parameters.

### Special seeds

- `substeps=true` adds one channel at a time in the solver and requires `Ninit=0`. `Nmax`
  still gives the last Wilson site in each channel.
- `Nmax=0` with `Ninit=0` generates the site-zero seed without further
  Wilson iterations. The iterative solver uses a positive chain length.
- `spinless=true` with QS retains the fully spin-up highest weights and labels
  their sectors by the electron count and spin multiplicity. The solver
  then runs the QS iteration.
- For a [symmetric superconducting junction](howto-superconducting.md#sds-junction-in-even-and-odd-channels)
  in even and odd channels, a local model with the same hoppings as `ONE/SDS` can call
  `sdsgapcheck[]` after `def2ch[1]` to check the signs of the gaps.

## Native basis hooks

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

## Native orbital-projection models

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

The flat band contributes zero to `H0` at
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
[Transverse spin operators](nrginit-legacy.md#transverse-spin-operators)

## Native QST and QJ baths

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

## Native spin and orbital impurity states

The built-in models `KONDO`, `KONDO2CH`, `ONEKONDO2CH`, `TWOKONDO` and
`TWOKONDO2CH` are in the [model catalogue](model-catalogue.md#kondo-models).
For anisotropic spins see also [Magnetic anisotropy](howto-anisotropy.md).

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
in the symmetries listed under [Native observables](native-observables.md#native-observables).
For a spin ket in SPU1LR or a total-spin symmetry, the initializer accepts
`SZ` and `SZ2` in `ops` but omits their operator blocks. The same holds
for `S1X`, `S1Z`, `S1X2`, `S1Y2` and `S1Z2` in SPU1LR `ONEKONDO2CH`.
Check the column names in `custom` before using a spin expectation value.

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

## Complex seeds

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
