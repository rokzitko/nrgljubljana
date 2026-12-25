# Floquet Model Construction

A [Floquet calculation](floquet-formalism.md) requires a local model file that
contains the drive. The initializer appends the mode index
$m=-N_{\mathrm{cut}},\ldots,N_{\mathrm{cut}}$ to the basis of the model. Three things are needed:

- `floquet=true`, `options=Ncut=value` and `Omega` in `param`,
- `MAKEFLOQUET = 1` and the drive in the Hamiltonian of `model.m`,
- the mode operator `m` in `modeloperators.m` and in `ops`.

`nrginit++` accepts Floquet models only with `symtype=SPU1`. The quasienergies
in `data` are not shifted: the ground-state energy subtracted is zero.

## Configuration

The example drives the
level of an Anderson impurity as $\epsilon_d(t)=\epsilon_d+2g\cos(\Omega t)$
in units with $\hbar=1$. In a new directory, save the following as `param`,
then add the [model](#custom-model-file) and [operators](#mode-operator-export).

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

`Ncut` is a nonnegative decimal integer. `Omega` must be a finite positive
number in double precision; an input that rounds to zero is rejected. Write it
as a decimal number: both `nrginit++` and `nrg` read it, and `nrg` does not
evaluate `!expression`.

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

Here `g` is the coefficient of each of the two nearest-mode shifts. The static
terms `H0`, `Hc` and `H1` act as the identity on the mode index.

## Mode Operator Export

`nrg` needs $\hat M$ for the [truncation](floquet-truncation.md), as exactly one
singlet operator (even under parity) named `m`. Save the following as `modeloperators.m`:

```mathematica
Module[{t = {}},
  t = Join[t, mtSingletOp["m", opm]];
  t = Join[t, mtSingletOp["m^2", opm2]];
  t
]
```

`m^2` is an optional observable; the truncation does not use it. In `data` the
operator `m` has one Hermitian diagonal block for every subspace of the seed.
`nrg` takes the allowed interval of $\langle\hat M\rangle$ from the eigenvalues
of these blocks.

Run in the directory containing the three files:

```sh
nrginit++ && nrg
head -20 data
cat custom
```

In `data`, look for the subspaces `-1` and `3` with three states
(`SSZ` $=2S_z+1$). These correspond to total $S_z=\pm1$: both orbitals
are singly occupied with parallel spins, so hopping and onsite pairing
vanish. With `data_has_rescaled_energies=false`, the three energies in
each subspace are $-0.05$ and $-0.05\pm\sqrt{\Omega^2+2g^2}$, with spacing
about 0.25992 ([derivation](#three-mode-example)). In `custom`, check that
$-1\leq\langle m\rangle\leq1$ and $0\leq\langle m^2\rangle\leq1$.
These bounds follow from the three modes. This short run checks
the basis and the operators; it does not show convergence in `Ncut`.

> **Warning.** Neither the averages in `custom` nor those in
> [`customfloquet`](floquet-formalism.md#averages-over-one-period) are those of the
> driven steady state. Read [the meaning of the averages](floquet-formalism.md#meaning-of-the-averages)
> before you interpret them.

## Mode-Space Operators

| Expression in `model.m` | Operator |
| --- | --- |
| `floquetid[Ncut]` | $I_F=\sum_m\lvert m\rangle\langle m\rvert$ |
| `floquetnumber[Ncut]` | $\hat M=\sum_m m\lvert m\rangle\langle m\rvert$ |
| `floquetshift[k,Ncut]` | $S_k=\sum_m\lvert m+k\rangle\langle m\rvert$, within the finite window |
| `floquetplus[Ncut]` | $S_1$ |
| `floquetminus[Ncut]` | $S_{-1}=S_1^\dagger$ |
| `floquetcos[Ncut]` | $S_1+S_{-1}$ |
| `floquetlift[op,k,Ncut]` | $op\otimes S_k$ |

The last argument is `ncut`, the symbol with the value of the option `Ncut`.
The operators act on the mode index only (`floquetlift` also applies `op`) and
leave a phonon factor of the basis unchanged.

For Fourier components $H_k$, the finite Sambe Hamiltonian has the form

$$
H_F=\sum_k H_k\otimes S_k+\Omega I\otimes\hat M.
$$

`floquetcos` is the sum of the two shifts, without a factor of $1/2$. Thus a
term $A O\cos(\Omega t)$ contributes

$$
\frac{A}{2}O\otimes\texttt{floquetcos[Ncut]}.
$$

Use `floquetlift[op,k,Ncut]` for a Fourier component. In `nrginit`, extend a static
operator that contains `ket` or `bra` factors with `floquetlift[op,0,Ncut]`.
Static terms with only fermionic operators need no extension.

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

This is the mode part of the driven level for a singly occupied impurity.
For other occupations the off-diagonal entries are $g n_d$.

## Floquet Basis

The mode index is the last factor of the basis states, after the spin, orbital
and phonon factors. It does not change the quantum numbers.

`nrginit++` accepts one [oscillator](native-models.md#oscillators) with any cutoff in
addition to the mode index, but no localized spin. With `hook_basis` it accepts the
conversions `bzvc2bzop` and `bzop2bzvc` and factors with a single state,
appended with `transformtoPHtensor` and cutoff zero, which act as the identity. See the
[SPU1 model files](https://github.com/rokzitko/nrgljubljana/tree/master/test/nrginit+nrgrun/floquet_spu1)
for an example.

In `nrginit`, `floquetbasis[Ncut]` returns

$$
\left\lbrace|-N_{\mathrm{cut}}\rangle,\ldots,|0\rangle,\ldots,
  |N_{\mathrm{cut}}\rangle\right\rbrace
$$

and `transformtoFL[basis,{Ncut}]` forms the tensor-product basis. The file
`hook_basis` is read before this step, so the factors that it adds precede the mode index. The
hook must leave `bvc` as a canonical occupation-vector basis: occupation
entries must remain valid, states must be nonzero, and auxiliary factors must
form one consolidated ket without unresolved `Null` coordinates.

## Related Pages

- [Floquet formalism](floquet-formalism.md)
- [Floquet truncation](floquet-truncation.md)
- [nrginit workflow](nrginit-workflow.md)
- [Parameter reference](parameter-reference.md)
