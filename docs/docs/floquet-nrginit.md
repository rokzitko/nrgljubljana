# Floquet Model Construction

Floquet initialization builds a finite one-frequency Floquet factor and
appends it to the model basis. The model defines the drive Hamiltonian and the
mode operators exported to the runtime.

Use `nrginit++` for local SPU1 models with `floquet=true`,
`options=Ncut=value`, and `MAKEFLOQUET=1` in the model alongside the
Hamiltonian and mode operator declarations below.
The seed stores quasi-energies with zero ground-state offset.
The legacy `nrginit` launcher supports the basis transformation hooks
described below for workflows that depend on Mathematica.

## Configuration

The example below drives the
level of an Anderson impurity as $\epsilon_d(t)=\epsilon_d+2g\cos(\Omega t)$
in units with $\hbar=1$. In a new directory, save the following as `param`,
then add the [model](#custom-model-file) and [operators](#mode-operator-export)
shown below. No basis hook is needed.

```ini
[extra]
Omega=0.234
g=0.08
eps=-0.05
U=0.1
Gamma=0.05

[param]
model=model.m
symtype=SPU1
band=flat
bcsgap=0.1
Lambda=4
Nmax=1
floquet=true
options=Ncut=1
ops=m m^2
diagratio=1
data_has_rescaled_energies=false
```

`Ncut` is a non-negative decimal integer. `Omega` must round to a finite,
positive C++ `double`; a positive input that rounds to zero is rejected. The
same `param` file is read by the initializer and the C++ runtime.
`Omega` uses decimal-literal syntax and does not accept the initializer's
`!expression` extension.

## Floquet Basis

`floquetbasis[Ncut]` returns

$$
\left\lbrace|-N_{\mathrm{cut}}\rangle,\ldots,|0\rangle,\ldots,
  |N_{\mathrm{cut}}\rangle\right\rbrace.
$$

`transformtoFL[basis,{Ncut}]` forms the tensor-product basis. Existing invariant
labels are unchanged, and the Floquet index is appended as the final ket and bra
coordinate. Floquet extension is the last built-in basis stage, so spin,
orbital, and phonon factors precede it. A `hook_basis` implementation receives
the completed non-Floquet basis; the initializer applies the Floquet factor
after the hook, so hook-provided auxiliary coordinates also precede it. The
hook must leave `bvc` as a canonical occupation-vector basis: occupation
entries must remain valid, states must be nonzero, and auxiliary factors must
form one consolidated ket without unresolved `Null` coordinates.

The native initializer supports optional zero-cutoff auxiliary factors.
A basis hook can convert `bvc` with `bzvc2bzop`, append
one-state factors with `transformtoPHtensor`, then use `bzop2bzvc` to return
the occupation-vector basis. Each of these factors acts as the identity in
the generated seed.

The initializer sets the global lowercase symbol `ncut` from the exact option
token `Ncut=...`. A model that participates in this basis extension sets
`MAKEFLOQUET = 1`.

## Mode-Space Operators

The built-in constructors are:

| Mathematica expression | Operator |
| --- | --- |
| `floquetid[Ncut]` | $I_F=\sum_m\lvert m\rangle\langle m\rvert$ |
| `floquetnumber[Ncut]` | $\hat M=\sum_m m\lvert m\rangle\langle m\rvert$ |
| `floquetshift[k,Ncut]` | $S_k=\sum_m\lvert m+k\rangle\langle m\rvert$, within the finite window |
| `floquetplus[Ncut]` | $S_1$ |
| `floquetminus[Ncut]` | $S_{-1}=S_1^\dagger$ |
| `floquetcos[Ncut]` | $S_1+S_{-1}$ |
| `floquetlift[op,k,Ncut]` | $op\otimes S_k$ |

These helpers resolve against the state on which they act and preserve all ket
coordinates preceding the final Floquet coordinate. This makes the mode number,
identity, and shifts independent of the number of earlier tensor factors.

For Fourier components $H_k$, the finite Sambe Hamiltonian has the form

$$
H_F=\sum_k H_k\otimes S_k+\Omega I\otimes\hat M.
$$

`floquetcos` contains the sum of the two shifts and no factor of $1/2$. Thus a
term $A O\cos(\Omega t)$ contributes

$$
\frac{A}{2}O\otimes\texttt{floquetcos[Ncut]}.
$$

`floquetlift[op,k,Ncut]` is the direct construction for a Fourier component.
For a static operator that itself contains auxiliary ket/bra factors, use
`floquetlift[op,0,Ncut]` to extend it over the Floquet identity. Fermionic-only
static terms already preserve a trailing auxiliary ket during application.

## Three-Mode Example

For `Ncut=1`, in the ordered basis $(|-1\rangle,|0\rangle,|1\rangle)$,

$$
\Omega\hat M+g(S_1+S_{-1})=
\begin{pmatrix}
-\Omega & g & 0\cr
g & 0 & g\cr
0 & g & \Omega
\end{pmatrix}.
$$

Its eigenvalues are

$$
0,\qquad \pm\sqrt{\Omega^2+2g^2}.
$$

This is the mode part of the driven level in the singly occupied impurity
subspace. For other occupations the off-diagonal entries are $g n_d$.

## Custom Model File

Save the following as `model.m`. `def1ch[1]` declares one channel and one
impurity orbital, and supplies the bath `H0` and hybridization `Hc`.

```mathematica
def1ch[1];
MAKEFLOQUET = 1;
snegrealconstants[g, Omega, eps, U];

H1 = eps number[d[]] + U hubbard[d[]];
Hfl = g floquetlift[number[d[]], 1, ncut] +
      g floquetlift[number[d[]], -1, ncut] +
      Omega floquetnumber[ncut];
opm = floquetnumber[ncut];
opm2 = pow[opm, 2];

H = H0 + Hc + H1 + Hfl;
```

Here `g` is the coefficient of each of the two nearest-mode shifts. Static model
terms act diagonally in the appended mode coordinate.

## Mode Operator Export

The runtime truncation path reads exactly one even-parity singlet declaration
named `m`. Save the following as `modeloperators.m`:

```mathematica
Module[{t = {}},
  t = Join[t, mtSingletOp["m", opm]];
  t = Join[t, mtSingletOp["m^2", opm2]];
  t
]
```

`m^2` is an optional observable and is not used to form the truncation
criterion. The generated `m` declaration contains one Hermitian diagonal block
for every seed invariant sector. The runtime obtains the allowed mode interval
from the spectrum of those seed blocks.

Run in the directory containing the three files:

```sh
nrginit++ && nrg
head -20 data
cat custom
```

In `data`, look for the three-state sectors labeled `-1` and `3`
(`SSZ` $=2S_z+1$). These correspond to total $S_z=\pm1$: both orbitals
are singly occupied with parallel spins, so hopping and onsite pairing
vanish. With `data_has_rescaled_energies=false`, the three energies in
each sector are $-0.05$ and $-0.05\pm\sqrt{\Omega^2+2g^2}$, with spacing
about 0.25992. In `custom`, check that
$-1\leq\langle m\rangle\leq1$ and $0\leq\langle m^2\rangle\leq1$.
These bounds follow from the three-mode cutoff. This short run checks
the basis and operator export; it does not establish convergence in `Ncut`.
The averages in `custom` use Boltzmann weights of the quasienergies.
[`customfloquet`](floquet-formalism.md#averages-over-one-period) contains averages over one period, with each
Floquet state counted once. Neither is the driven steady state; read
[the meaning of the averages](floquet-formalism.md#meaning-of-the-averages) before
interpreting them.

For an example with an additional basis hook, see the
[SPU1 model files](https://github.com/rokzitko/nrgljubljana/tree/master/test/nrginit+nrgrun/floquet_spu1).

## Related Pages

- [Floquet formalism](floquet-formalism.md)
- [Floquet truncation](floquet-truncation.md)
- [nrginit workflow](nrginit-workflow.md)
- [Parameter reference](parameter-reference.md)
