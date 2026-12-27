# Writing Models For nrginit++

`nrginit++` evaluates models written in a subset of the Wolfram Language with
SNEG operators and does not need Mathematica. For the models that come
with the code see the [model catalogue](model-catalogue.md), and for the
operators that `ops` accepts the [native observables](native-observables.md).

## Models and local operators

### A first model

An Anderson impurity with the level $\epsilon_d$ = `eps`,
$H=H_{\rm band}+\epsilon_dn_d+Un_{d\uparrow}n_{d\downarrow}+H_{\rm hyb}$. Put these two files in the
calculation directory. In `param`:

```ini
[param]
symtype=QS
model=custom.m
Lambda=2
Nmax=40
keep=500
ops=n_d n_d^2 Himp

[extra]
U=0.2
Gamma=0.02
eps=-0.05
```

and in `custom.m`:

```mathematica
def1ch[1];
H1 = eps number[d[]] + U hubbard[d[]];
H = H0 + H1 + Hc;
```

`def1ch[1]` declares one channel and one impurity orbital and prepares the bath `H0` and the
hybridization `Hc`. The model must assign the complete Hamiltonian to `H`. Assign the impurity terms to `H1`, because the
operator [`Himp`](native-observables.md#impurity-and-hybridization-energy) is taken from it. Run `nrginit++` and `nrg`. The last line of `custom` gives
$\langle n_d\rangle=0.859$ and $\langle n_d^2\rangle=0.941$, the same as the built-in model `SIAM` with
`variant=EPS`.

Two quantum dots coupled to one channel, with interdot repulsion `V` from `[extra]`:

```mathematica
def1ch[2];
Ha = delta number[a[]] + (U/2) isozsq[a[]];
Hc = hybridizationTerm[1, d[]] + hybridizationTerm[1, a[]];
H = H0 + H1 + Ha + Hc + V chargecharge[d[], a[]];
```

### Names defined by the declaration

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
| `gammaPolCh[ch]` | the hopping $V_0$ of the channel `ch=1, 2, …`, see [the meaning of `Gamma`](initializer-parameters.md#meaning-of-gamma-for-each-band); `gammaPol` is that of the first channel. `gammaPolch1`…`gammaPolch3` use `Gamma1`…`Gamma3` of `[extra]` if the band is flat, and are otherwise equal to `gammaPolCh[1]`…`gammaPolCh[3]` |
| `thetaCh[ch]` | the weight of the band: two for a flat band, otherwise the integrated weight |
| `gammaA` | the [correction factor](initializer-parameters.md#correction-factor-of-the-yoshida-discretization) $A_\Lambda$ for `discretization=Y`, one for `C` and `Z`. Multiply the exchange constants of a Kondo model by it |
| `coefxi[ch, i]`, `coefzeta[ch, i]`, `coefdelta[ch, i]`, `coefkappa[ch, i]`, `coefxiR[ch, i]` | coefficients of the Wilson chain. The sets are numbered from one; with `polarized=true` the spin-up sets precede the spin-down sets |
| `U`, `delta`, `Gamma` | numerical values of the parameters |
| `CHANNELS`, `NRDOTS`, `SPINLESS`, `POLARIZED`, `SYMTYPE`, `MODEL`, `VARIANT` | properties of the calculation |

Orbital channel indices in `f` start at **zero**, coefficient sets and
`hybridizationTerm` count from **one**. Without a declaration the model has one
channel and one impurity orbital, but `H0`, `H1` and `Hc` are not defined. Write the declaration once and as the first statement: it assigns
`H0`, `H1`, `Ha`, `Hb` and `Hc`, so assignments to them before the declaration are lost.

**Values of `U`, `delta` and `Gamma`.** They have no default values: set those that the Hamiltonian contains in `[extra]`, `U` and `delta` for `H1`, `Ha` and `Hb`, and `Gamma`
for `Hc`. In the spinless types `SL` and `SL3` $(n-1)^2=1-n$, and `H1` is a level at $\epsilon=\delta-U/2$. Set `U=0` there and use `delta` as the level.

The program reads these variables after the evaluation of the file: `H` (required), `H1`, `Hc`, `Himp`, `Hhyb`, `Hpot`, `BASISRULE`, `impuritybasis`, `lrchain`, `lrextrarule`, `nnop`, `MAKESPINKET`,
`MAKEORBKET`, `MAKEPHONON`, `MAKEPHONONTENSOR`, `nph`, `MAKEFLOQUET`, `selfopd`, `selfopcd`, `selfopa`, `selfopca`, `jc2`, `qstzImpurityCharges`, `qsztzImpurityCharges` and `qjImpurityTriplets`. Do not use these names for
other purposes.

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

Rules for names and for the order of the statements:

- A variable must have its value before the statement that uses it. If a name is both assigned in the file and present in `[extra]`, the assignment is used if it stands before the
  first use, otherwise the value in `[extra]`.
- `H1`, `Ha`, `Hb` and `Hc` contain the values of `U`, `delta` and `Gamma` at the declaration. `U = 2;` after `def1ch[1];` does **not** change `H1`. Assigning `Gamma` has no effect at all.
- `nrginit++` warns about each entry of `[extra]` that neither the model nor an operator in `ops` reads: `WARNING: [extra] Delta is read neither by the model nor by the operators in ops; it has no effect on data.`
- Some names have a fixed value, and an entry in `[extra]` with such a name has **no effect**: `z` (the twist), `Ninit`, `CHANNELS`, `NRDOTS`, `UP` (1), `DO` (0), `CR` (0), `AN` (1), `Pi`, `I`,
  `gammaA`, `gammaPol`, `gammaPolch1` to `gammaPolch3`, `FERMIONBLOCKS`, and `PROJ0`, `PROJ1`, `PROJ2`, `PROJUP`, `PROJDO`, `PROJ02`. A level called `z` thus has the value of the twist. Other names, also `t`, `D`, `J`, `B` and `N`, can be used.
- A name cannot contain `_`. Write `J1`, not `J_1`.
- Names of the program, e.g. `UP` or `hop`, can be redefined without a message.

A value with a leading `!` is evaluated as an expression, as in `phi=!Pi/4` ([rules](initializer-parameters.md#the-extra-block)).
`param[name, section]` reads the text of a parameter from `[param]` or
`[extra]`, `paramexists[name, section]` checks whether it is present, and
`optionvalue["name"]` reads the value of an entry `name=value` in `options`.
`ToExpression` converts the text to a number. A model can extend the rules
with `params = Join[params, {name -> value}]`.

### The language

| Construction | Functions |
| --- | --- |
| Arithmetic | `+ - * / ^`, `Sqrt`, `Exp`, `Cos`, `Sin`, `Abs`, `Conjugate`, `Complex`, `Factorial`, `Rationalize`, `Pi`, `I` |
| Comparison and logic | `== != < <= > >= ===`, `=!=`, `&&`, <code>&#124;&#124;</code>, `!`, `True`, `False`, `MemberQ`, `ValueQ`, `orbitalQ` |
| Control | `If`, `Do`, `Sum`, `Table`, `Module`, `With`, `;`, `MyAssert`, `MyError` |
| Definitions | `=`, `:=`, `+=`, `AppendTo`, `ClearAll`, `SetAttributes`, functions `f[x_, n_Integer] := …` with conditions `/;` |
| Functions | `expr &` with `#`, `#1`, `#2`, `##`; `Function[{x, y}, expr]`; `f @ x`, `x // f`, `x ~ f ~ y`, `/@`, `@@`, `@@@` |
| Lists | `{…}`, `list[[i]]`, `list[[i, j]]`, `Length`, `Join`, `Flatten`, `Total`, `Map`, `Apply`, `Cases` |
| Matrices | `.`, `Transpose`, `MatrixExp`, `SparseArray` |
| Replacement | `->`, `:>`, `/.`, `//.`; patterns `_`, `__`, `___`, `n_Integer`, `basis_List`, `o_Function` |
| Algebra | `Expand`, `Simplify`, `Chop`, `D`, `Normal[Series[expr, {x, x0, n}]]` |
| Output | `Print`, `Print2`, `MyPrint`, `MyVPrint[level, …]` (printed if `mmadebug` is at least `level`) |

- Every statement must end with a semicolon. A line break counts as a space. Comments are `(* ... *)`, not `#` or `//`.
- Numbers with an exponent are written `1*^-3` or `10^-3`. `1e-3` is valid only for plain values in `param`.
- Numbers without a decimal point are exact, also `1/3`. Loop bounds, cutoffs and spins must be exact: `n=3`, not `n=3.0`.
- `MyPrint` prints **nothing** if an argument has no numerical value, e.g. a parameter of `[extra]`; print `extraeps`. Operators are printed only as `<operator>`.
- If several definitions of a function match, the more specific one is used, and among equally specific ones the **last**. Mathematica uses the first.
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

For missing functions see [Limitations](#limitations).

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
| `hopphi[a, b, phi]`, `current[a, b]`, `currentphi[a, b, phi]` | hopping with the phase $e^{i\phi}$ from $b$ to $a$ and $e^{-i\phi}$ back; the current from $b$ into $a$; the current for the hopping phase $\phi$, i.e. the negative derivative of `genhop[Exp[I phi],a,b]` with respect to $\phi$. With an additional argument, `hopphi[a,b,spin,phi]`, `current[a,b,spin]`, `currentphi[a,b,spin,phi]`, only one spin |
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
| `bcs[o]`, `bcs[o, phase]`, `bcs[Delta, o]` | onsite pairing $o^\dagger_\uparrow o^\dagger_\downarrow+{\rm h.c.}$, with a phase or an amplitude |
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

[Declare your own operators](native-observables.md#declaring-operators) for `ops` in the file `modeloperators.m`.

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
`b[]`, such as `n_d`, `A_d` and `ntot`, are then not available.
Requesting one stops with an error message that names the operator. `Himp` and
`Hhyb` are available if the model assigns them, or `H1` and `Hc`.
Define your own operators in the file `modeloperators.m`:

```mathematica
mtSingletOp["n1", number[d[1]]];
mtSingletOp["n2", number[d[2]]];
mtDoubletOp["A1", d[1]];
```

and request them with `ops=n1 n2 A1`.

### Projection of the impurity states

`BASISRULE` restricts the impurity to a part of its states. For example,
`BASISRULE = "projector1[d[]]"` keeps only the states with one electron in the orbital. Use `nc` to
combine commuting projectors, or a creation callback to project
onto the occupation of a rotated orbital. `projectedKondo[X]` sets this rule, `H1=0` and `Hc=gammaA X`, which gives a Kondo model with a spin 1/2 for any number of channels and symmetry:
`def1ch[1]; projectedKondo[J spinspin[f[0], d[]]]; H = H0 + H1 + Hc;`. The projector must be
Hermitian, idempotent, and preserve the selected symmetry. The
initializer restricts the Hamiltonian, Wilson boundary operators,
and observables to its unit-eigenvalue space.

### Isospin phases, mirror symmetry and channel groups

In a model with an isospin symmetry each orbital has the phase $(-1)^n$, and orbitals connected by
hopping need opposite phases. On Wilson sites $n$ is the site index, in `ISO2` shifted by one in the second channel. For
an impurity orbital assign the integer $n$ to `nnop`, e.g. `nnop[d[]] = -1`.

The default for impurity orbitals is $n=-1$, but with two channels it is $n=-2$ for `d[]`, the same phase as `f[0]`. The hopping is then refused with `H does not conserve isospin`,
although the model is particle-hole symmetric. Set

- `nnop[d[]] = -1;` for one dot coupled to two channels,
- `nnop[a[]] = 0;` for `a[]` coupled to `d[]` in a one-channel model.

`ISO2` requires opposite phases of `f[0]` and `f[1]`, which is impossible for a dot coupled to both: use `ISO`. The same message appears if the Hamiltonian is not particle-hole symmetric, i.e. for `delta`
different from zero or for $Un_\uparrow n_\downarrow$ without $-\frac{U}{2}n$.

For the LR types, `lrchain` lists all orbitals of the seed in an order that the reflection reverses.
For example, `lrchain = {f[0], d[], f[1]}` exchanges the channel ends
and fixes the central impurity. Each Wilson orbital must reflect to the
same site index in the other channel. If `lrchain` is omitted, the
initializer places the impurity orbitals between the two Wilson chains.
Leave `lrextrarule` undefined or empty (`{}`): only the orbitals are reflected.
The `nnop` phases agree on reflected orbitals for ISOLR and ISOSZLR
and have opposite signs for ISO2LR. The function `isLR[]` tells the model file whether `symtype` is an LR type.

In a DBL model, the two halves of an explicit `lrchain` supply
the orbital groups for channel 0 and channel 1. Each half includes
its own Wilson sites. With the default grouping, `d[]` belongs to
channel 0 and `a[]` belongs to channel 1. The Hamiltonian must preserve
the charge of each group for DBLQSZ or the staggered isospin of each
group for DBLSU2 and DBLISOSZ.

An `SL3` model uses three orbital groups. By default, `d[]`, `a[]`,
and `b[]` belong to channels 0, 1, and 2, respectively. If the model
assigns `lrchain`, its three equal-sized groups each include the
Wilson sites of their channel.

### Oscillators

For one oscillator with at most `nph` quanta set `MAKEPHONON=1` and use the operators
`phononnumber[nph]`, `phononplus[nph]`, `phononminus[nph]`, their sum `phononx[nph]` $=b^\dagger+b$ and the identity `phononid[nph]`.
Read `nph` from `options=Nph=5` with `ToExpression[optionvalue["Nph"]]`.
The oscillator multiplies the number of states in each subspace and does not change the quantum numbers.

For two independent oscillators, set `MAKEPHONON=2`. The operators have two arguments, e.g.
`phononnumber[2, {nph1, nph2}]`: the number of the oscillator, counted from one, and both cutoffs.
Provide the cutoffs with `options=Nph1=1 Nph2=2`.
`phononbasis[nph]` or `phononbasis[{nph1, nph2}]` lists the occupation
kets from zero through each cutoff. `nc[ket[m,p], bra[n,q]]` is the matrix unit
$\lvert m,p\rangle\langle n,q\rvert$.

For a localized spin and one oscillator, declare `MAKESPINKET = j`
and `MAKEPHONONTENSOR = 1` and give the occupation cutoff as `nph`.
The longitudinal interaction is
`ketbratensorproduct[spinketbraZ[j], phononx[nph]]`. The spin contributes to
the quantum numbers as [without the oscillator](#native-spin-and-orbital-impurity-states).

SPU1 models can have a finite Floquet mode coordinate with
`floquet=true` and an `Ncut` option. The model declares `MAKEFLOQUET=1`
and exports the mode number operator `m`. See [Floquet model construction](floquet-nrginit.md).

### A localized spin next to a dot

A QS model with a single channel and `Ninit=0` can contain one localized spin and one orbital with spin:

```mathematica
def1ch[1];
MAKESPINKET = 1/2;
H = H0 + H1 + Hc + J spinKetExchange[1/2, {1}, d[]];
```

Other combinations of a spin and an orbital, i.e. two channels or `QSZ`, are refused; then represent a
spin 1/2 by [an orbital with one electron](#projection-of-the-impurity-states).
In `modeloperators.m`, `mtDoubletOp` also accepts a callback that returns a product of fermion and spin operators, and
`calcopq["name"]` tells whether `ops` contains the name.

For this model, if its coefficients are real, `options=GENERATE_TEMPLATE GENERATE_TEMPLATE_ALL` writes a template in which
only the coefficients of the bath at site zero remain symbolic. The
parameters in `[extra]`, the spin and the observables are fixed: generate a new template after changing them.
`instantiate --template-dir .` combines it with a flat or manual chain, or with `asymode` on the fixed mesh, for the current
bath and twist. Other local models use
[reusable templates](nrginit-workflow.md#reusable-templates) with symbolic parameters.

### Special seeds

- `substeps=true` adds one channel at a time in the solver and requires `Ninit=0`. `Nmax`
  still gives the last Wilson site in each channel.
- `Nmax=0` with `Ninit=0` generates the seed with site zero only. `nrg` requires a positive chain length for its iteration.
- `spinless=true` with QS keeps the states of the seed in which all spins are up and labels
  them by the number of electrons and the spin multiplicity. The solver then iterates as for any QS seed.
- For a [symmetric superconducting junction](howto-superconducting.md#sds-junction-in-even-and-odd-channels)
  in even and odd channels, a local model with the same hoppings as `ONE/SDS` can call
  `sdsgapcheck[]` after `def2ch[1]` to check the signs of the gaps.

## Native spin and orbital impurity states

The built-in models `KONDO`, `KONDO2CH`, `ONEKONDO2CH`, `TWOKONDO` and
`TWOKONDO2CH` are in the [model catalogue](model-catalogue.md#kondo-models).
For anisotropic spins see also [Magnetic anisotropy](howto-anisotropy.md).

A local model with localized spins or orbital moments requires `Ninit=0`.
The band need not be flat: the exchange refers to the normalized Wilson orbital $f_0$, so $\rho J$ depends on the shape of the
band and not on `Gamma`. Declare zero impurity orbitals with
`def1ch[0]`, `def2ch[0]`, or `def3ch[0]` for one, two, or three channels.
Set `MAKESPINKET` and `MAKEORBKET` to the local spin and the local orbital momentum, exact integers or half-integers
between `0` and `6`. QST
uses integer orbital momentum. For two impurity spins, use
`MAKESPINKET = {spin1, spin2}` in a symmetry type without conserved total spin.
Both spins contribute to a conserved spin projection.

The operators are `spinketbraX`, `spinketbraY`, `spinketbraZ`,
`spinketbraP`, `spinketbraM`, and `spinketbraI` with the arguments spin and position. The position
`{1,0}` selects the first factor, and
`{0,1}` the orbital momentum or the second spin. Combine them with
bath operators using `nc` and take the adjoint with `conj`.
`spinketbraspinspin[{j1,j2}]` is $\mathbf S_1\cdot\mathbf S_2$ of two impurity spins.
Anisotropy terms are products such as `pow[spinketbraZ[2], 2]`
and `nc[spinketbraX[1], spinketbraZ[1]]`.

`spinket[j,position]` and `spinbra[j,position]` enumerate the local states
in descending magnetic quantum number and default to position `{1}`.
Use `VMV[spinket[j,position], matrix, spinbra[j,position]]` to place a
numerical matrix on the declared spin or orbital factor. For example,
`su3g[1]` through `su3g[8]` supply the Gell-Mann matrices for an orbital
factor with `MAKEORBKET = 1`. The matrices `spinmatrixX`, `spinmatrixY`, and `spinmatrixZ`
in `VMV` give the orbital moment of the bath from
vectors of creation and annihilation operators.

The spin enters the quantum numbers of the seed as follows:

| Symmetry types | Impurity spin | Operators |
| --- | --- | --- |
| QS, QSLR, SPSU2, SPSU2LR | coupled to the bath spin; orbital states remain within each total-spin subspace | `S`, the reduced spin triplet |
| QST | spin and orbital momentum coupled to those of the bath | `S` |
| QSZ, SPU1, ISOSZ, their LR variants, DBLISOSZ, DBLQSZ | its projection is added to that of the bath | `SZ` |
| QSZ4, SPZ4 | the same modulo four | `SZ`; `SX`, `SY`, `SP` and `SM` connect subspaces separated by two units of the spin label. Use `spect=SX-SX` for the transverse response |
| DBLSU2, SU2, U1, NONE, P, PP | its states multiply the number of states in each subspace | `SZ` |

> **Warning.** With a total-spin symmetry and in SPU1LR the initializer accepts
> `SZ` and `SZ2` in `ops` but does **not write** them. The same holds
> for `S1X`, `S1Z`, `S1X2`, `S1Y2` and `S1Z2` in SPU1LR `ONEKONDO2CH`.
> Check the column names in `custom` before using a spin expectation value.

`SY` and `SYtot` require `options=COMPLEX`.
In the LR variants the neutral impurity is even under channel
reflection. The operators for the self-energy of a Kondo impurity, `O_f`, `O_f_u` and `O_fS1_u`, and the components of two spins, such as
`S1Z` and `S1S2`, are listed under [Native observables](native-observables.md#localized-spins-oscillators-and-global-operators).

Examples in the test suite are `legacy_qst_benchmark1` and `legacy_spsu2-3ch-*` (exchange with
three channels) and `legacy_su2_aniso3`, whose
`modeloperators.m` defines the global `SXtot`, `SYtot`, and `SZtot`.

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
`def3ch[0]` for a bath without impurity. To use an
indexed impurity orbital, set [`impuritybasis = {d[index]}`](#naming-the-impurity-orbitals) and write the same `d[index]` in the
charge rule and the Hamiltonian.

The flat band contributes zero to `H0` at
`Ninit=0`. Request `A_d` for `d[]` or declare a named doublet for an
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
with `mtQSZTZLadderOps`; see [Transverse spin operators](nrginit-legacy.md#transverse-spin-operators).
QSTZ models use `sigma_d` or `sigma_f` for
the standard local spin-triplet spectra.

## Native QST and QJ baths

The three Wilson orbitals are `f[1]`, `f[0]`, and `f[-1]`, ordered by
descending orbital projection. For a local bath-only model, use

```mathematica
def3ch[0];
H = H0;
```

In `QST`, the seed conserves charge, SU(2) spin, and SU(2) orbital
momentum. Use `ops=orbsigma_F` and `specot=orbsigma_F-orbsigma_F` for
the spectrum of the orbital moment of the bath. A model can supply its own
`orbmomentz[F]`, `orbmomentplus[F]`, and `orbmomentminus[F]` components.
To use a different argument and operator name, declare
`mtOrbTripletOp[name, orbital]` in `modeloperators.m` with the corresponding
component definitions.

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

## Complex seeds

Set `options=COMPLEX` for complex matrix elements in `data`. They arise from:

- a complex gap. `bcsgap=!0.1+0.1I` is the coefficient of pair creation; its
  complex conjugate multiplies pair annihilation. Each channel
  can have its own gap, shared by both spins. The LR types require equal gaps in
  both channels. The chain can be calculated with `tri=old`, `rkpw` or `cpp`.
- a field along $y$. `model=SIAM` with `variant=MAGFIELDXYZ` adds
  $B_x S_x + B_y S_y + B_z S_z$ on `d[]`, with `Bx`, `By`, and `Bz` in
  `[extra]`. With U1 or SU2, `ops=SXd SYd SZd` measures the three
  components. `By` and `SYd` are complex.
- hopping phases and currents: `hopphi`, `current` and `currentphi` in the [table of operators](#operators).

## Native basis hooks

Set `hook_basis=basis.m` for direct generation of `data` and put one of these declarations in that file:

- `basisSpectatorSpin[1/2];` adds a localized spin that does not enter the quantum numbers: both of its states have the
  labels of the electronic state. Use the spin operators in the model as for any localized spin, but without `MAKESPINKET`.
- `basisChargeLadder[NQ];` adds a charge ladder from `-NQ` to `NQ`.
  The declaration is necessary only if the Hamiltonian does not contain its operators `chargenumber[NQ]`, `chargeplus[NQ]`, and
  `chargeminus[NQ]`. The raising and lowering operators
  vanish at the ends of the ladder.
- `basisParityMatch[f[0]];`, for two oscillator coordinates with cutoffs `{Nph, 1}`, keeps the states whose last coordinate matches
  the fermion parity of `f[0]`. Hopping into that orbital must flip the
  parity coordinate, and the Hamiltonian must preserve the matched space. The initializer applies the same parity flip to the
  fermion operators of the last Wilson site if that orbital belongs to it.

With `floquet=true` the hook can only [convert the basis](floquet-nrginit.md#floquet-basis) and append oscillators with cutoff zero.

For explicit electronic states, `vacuum[]` makes the empty Fock ket,
`ap[op, state]` applies an ordered fermionic operator, and
`nc[conj[left], right]` forms the overlap of two kets.

## Limitations

- The number of channels and orbitals, `Ninit` and the bands are limited by the [supported combinations](initializer-parameters.md#bands-and-symmetries-supported-by-nrginit).
- Not available are, among others, `Log`, `Tan`, `Max`, `Min`, `Mod`, `Range`, `Re`, `Im`, `N`, `Sign`, `Floor`, `Round`,
  `First`, `Which`, `Switch`, `For`, `While`, `Block`, `Return`, `Product`, `UnitStep`, `Eigenvalues`, `IdentityMatrix`, `KroneckerDelta` and the constant `E`. An
  unknown function is an error.
- The operators `++`, `-=`, `*=`, `;;`, `<>` and `!` (factorial), assignments to parts of a list, chained comparisons `a<b<c`, `(#+1)&[2]` and names with Greek or other non-ASCII letters are
  not supported.
- The evaluation depth is limited to 128. A sum of more than about 120 terms in one expression, or `Do[H = H + ..., ...]` with as many symbolic terms, stops with
  `Wolfram evaluation recursion limit exceeded`. Use `Sum[...]`, subtotals or numbers instead of symbols.
- Products of operators are expanded but not simplified, so the time for `op^n` grows exponentially
  with $n$. Simplify after each step:

```mathematica
x = number[d[]]; Do[x = Simplify[nc[x, number[d[]]]], {i, 39}];
```

When adapting a definition from legacy `nrginit`, copy its channel declaration,
Hamiltonian terms, and supporting functions into the local `.m` file and check the
[differences](nrginit-differences.md#differences-in-local-model-files).

## Error messages of `nrginit++`

The messages begin with the file, the line and the column at which the evaluation stopped. Names in angle brackets, such as `<KONDO>` or `<nrginit++ prelude>`, are built-in definitions; `param [extra] J1` is an
expression in `param`.

| Message | Usual cause |
| --- | --- |
| `Cannot assign to built-in function Times` | A semicolon is missing at the end of the **previous** statement, or a comment begins with `#`. |
| `Times requires scalar factors and at most one operator` | Two operators are multiplied with `*` or a space. Use `nc[a,b]` or `a ** b`. |
| `Unresolved symbol e` | A number such as `1e-3`. Write `1*^-3`. |
| `Unresolved symbol X` | `X` is misspelled, is missing in `[extra]`, has a value there that is [not a number](initializer-parameters.md#the-extra-block), or is used in `modeloperators.m` without `extra`. |
| `Unsupported function X` | The function does not exist; `Blank` indicates a name with `_`. |
| `No matching definition for hop` | Wrong number or type of arguments. |
| `Expected a real number` | `If[...]` without the third argument in a sum, a comparison of lists with `==` (use `===`), or an orbital instead of one component in `mtDoubletOp`. |
| `If condition must evaluate to True or False` | A symbol in the condition. Use `extraeps`. |
| `Do expects exact bounds and a nonzero exact step or a list of values` | A bound with a decimal point, or a symbol. |
| `Model must assign the Hamiltonian to H` | `H` is not assigned. |
| `a[] is unavailable for this model`, `Expected a Wilson channel index in [0, CHANNELS)` | The orbital or the channel is not declared by `defNch[n]`. |
| `Expected a Wilson site index in [0, Ninit]` | A site beyond the seed. Only its coefficients are available. |
| `Coefficient channel index is out of range` | The sets of coefficients count from one. |
| `H is not Hermitian` | The Hermitian conjugate is missing, or a real parameter is multiplied by `I`. |
| `H with imaginary coefficients requires options=COMPLEX` | Add `COMPLEX` to `options`. |
| `Operator X does not conserve the SU(2) quantum numbers` | The operator is not a scalar of the symmetry type, e.g. `n_d` with an [isospin symmetry](native-observables.md#occupations-and-charge) or an operator of a single orbital in `QST`. |
| `Operator X is defined twice in modeloperators.m` | Rename one of the operators. |
| `FSOL.dat was calculated with Lambda=...` | The table of representative energies belongs to [other parameters](initializer-parameters.md#tabulated-hybridization-functions). Run `adapt P` and `adapt N`. |
| `Representative energies must be positive and finite` | The tables were calculated with `f_method=ode`, which [is inaccurate at large $x$](https://github.com/rokzitko/nrgljubljana/blob/master/tools/adapt/README.md#which-method-to-use). Run `adapt --integral P` and `adapt --integral N`. |
| `H does not conserve ...` | A term breaks the symmetry `symtype`; see [the check](choosing-symmetry.md). For isospin types see also the [phases](#isospin-phases-mirror-symmetry-and-channel-groups). |

Lines with `WARNING:` do not stop the program. They report [parameters](#parameters-of-the-model) that nothing reads, [operators](native-observables.md#declaring-operators) that lose a part, and a small
[`mMAX`](initializer-parameters.md#number-of-intervals).
