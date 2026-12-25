# Reduced symplectic impurities

Use `instantiate --sp2k-impurity FILE` when the impurity has several multiplets,
transforms under the bath group $\mathrm{Sp}(2k)$, or changes its valence.
The initializer couples the impurity to Wilson site zero and writes `data`.
For one spin with exchange and axial anisotropy, the shorter
[Kondo initializer](howto-multichannel.md#kondo-model-with-symplectic-symmetry)
uses the same seed builder.

## A symmetric Anderson impurity

In a new calculation directory, save this as
`param`:

```ini
[param]
symtype=SP2KSU2
Lambda=4
z=1
discretization=Y
Nmax=20
keep=1000
calc0=true
ops=d I
specd=d-d
spect=I-I
finite=true
T=0.001
savebins=true
broaden=false
```

Save [anderson.sp](examples/sp2k/anderson.sp) in the same directory:

```text
sp2k 1 1
sector spin   1 -1 0 1 -0.1
sector charge 0  1 1 1  0.1
tensor d 1 -1 1
block d charge spin 0 -1.4142135623730951
block d spin charge 0  1.4142135623730951
hybridize d 0.16
tensor I 0 1 2
block I charge charge 0 0.8660254037844386
```

```sh
instantiate --sp2k-impurity anderson.sp
nrg
```

Here $k=1$ and $\mathrm{Sp}(2)$ is charge SU(2). The odd spin doublet
and even charge doublet have energies $-U/4$ and $U/4$. The model is

$$
H_0=U(n_\uparrow-1/2)(n_\downarrow-1/2)
{}+ V\sum_\sigma (d^\dagger_\sigma f_{0\sigma}+f^\dagger_{0\sigma}d_\sigma),
\qquad U=0.4,\quad V=0.16.
$$

With `discretization=Y` the initializer multiplies $V$ by $\sqrt{A_\Lambda}$, here
$\sqrt{1.155}$; see [couplings to the bath](#couplings-to-the-bath-and-the-discretization).
The two `d` blocks have opposite signs in the staggered Nambu convention.
`spec_FT_dens_d-d.bin` gives the local spectral density per spin.
`spin_FT_dens_I-I.bin` gives the response of $I_z=(n-1)/2$; multiply by
four for the charge response. Setting $U=0$ gives a resonant level. At
site zero the sixteen states then have energies $-2V_0,-V_0,0,V_0,2V_0$, with
$V_0=\sqrt{A_\Lambda}\thinspace V$, and degeneracies $1,4,6,4,1$. Detuning the level away from particle–hole
symmetry would split the charge doublet and break this symmetry.

## Fundamental symplectic Kondo impurity

`instantiate --sp2k-fundamental-kondo` couples a $2k$-state impurity in
the defining representation of $\mathrm{Sp}(2k)$ to $k$ identical spinful
leads. Together the leads form **one** symplectic screening channel. With
$\psi$ the column of $2k$ site-zero annihilation operators, the exchange is

$$
H_K=J_{\rm Sp}\sum_{A=1}^{k(2k+1)}
T^A_{\rm imp}\thinspace\psi^\dagger T^A\psi,
\qquad \operatorname{tr}(T^A T^B)=\delta_{AB}/2 .
$$

A particle–hole transformation on the down-spin species, staggered along
the chain, puts the half-filled normal leads into the solver's Nambu basis.
Here the `SP2KSU2` label `SS` is $2I+1$ for **charge isospin**; the remaining
labels describe physical spin and channel in $\mathrm{Sp}(2k)$. In particular,
`Tchi_z` measures isospin fluctuations. The impurity has $I=0$.
`--sp2k-kondo` instead couples an ordinary spin to the SU(2) current.

For example, use the following `param` to measure
the Sp(6) impurity responses in a flat band of half-width one:

```ini
[param]
symtype=SP2KSU2
Lambda=4
z=1
discretization=Y
Nmax=31
keep=2000
keepenergy=8
ops=G_imp C_imp T_imp
spect=G_imp-G_imp C_imp-C_imp
specd=T_imp-T_imp
finitemats=true
T=0.01

[extra]
channels=3
jsp=0.4
```

Run `instantiate --sp2k-fundamental-kondo` followed by `nrg`. The seed uses
the [Casimir difference](#boundary-terms) with $C_2(\omega_1)=(2k+1)/4$.
For positive `jsp` its lowest level is a symplectic singlet with
$I=(k-1)/2$ and energy $-(2k+1)A_\Lambda J_{\rm Sp}/4$, where $A_\Lambda$ is the
[correction for `discretization=Y`](#couplings-to-the-bath-and-the-discretization).

- `G_imp` is an impurity generator (adjoint $2\omega_1$). For $k>1$,
  `C_imp` is a traceless complementary operator ($\omega_2$). Each
  autocorrelator is for **one** component of trace norm squared $1/2$.
  At $k=1$ the three generators exhaust the traceless impurity operators.
- `T_imp` is the scattering vertex $[H_K,\psi^\dagger_\alpha]$ for one
  flavor, including $A_\Lambda J_{\rm Sp}$. `f0` is the corresponding local electron.
- For $S_{\rm imp}=S_{\rm full}-S_{\rm bath}$, run the same chain in a
  separate directory with `--sp2k-fundamental-kondo --bath-only`, omitting
  operator and spectrum requests. At `jsp=0` the difference is $\ln(2k)$.

[Lotem et al.](https://arxiv.org/abs/2407.12093) normalize the generators
to trace norm squared one on **both** legs; with the same local bath
normalization `jsp` is twice their $\lambda$. This initializer describes
their effective Kondo Hamiltonian, Eq. (3). The charging and pairing terms
of the microscopic island Hamiltonian, Eq. (4), are separate physical inputs.

## Multiorbital Anderson–Hund impurity

`instantiate --sp2k-anderson-hund` couples $k$ degenerate impurity orbitals
to $k$ equivalent particle–hole-symmetric bath channels, with $1\le k\le6$.
Use `symtype=SP2KSU2`. With $\mathbf S_d$ the sum of the impurity
orbital spins, the local and hybridization terms in physical energy units are

$$
H_{\rm imp}+H_{\rm hyb}=-J_H\mathbf S_d^2+
 V\sum_{a=1}^k\sum_{\sigma}\left(d^\dagger_{a\sigma}f_{0a\sigma}+
 f^\dagger_{0a\sigma}d_{a\sigma}\right).
$$

For two orbitals, use this `param` and run `instantiate --sp2k-anderson-hund`
followed by `nrg`. No model file is needed.

```ini
[param]
symtype=SP2KSU2
Lambda=4
z=1
discretization=Y
Nmax=20
keep=1000
calc0=true
ops=S2_imp d Orb_imp
specd=d-d
spect=Orb_imp-Orb_imp
finitemats=true
T=0.01

[extra]
channels=2
JH=0.2
V=0.16
```

The full $4^k$-state impurity contains one copy of each spin
$S=(k-a)/2$ and symplectic irrep $\omega_a$, $a=0,\ldots,k$.
For $J_H>0$ the atomic ground state has one electron per orbital,
maximum spin, and no orbital degeneracy. At $k=2$ the atomic spectrum is:

| $S$ | $\mathrm{Sp}(4)$ dimension | Impurity occupancy and orbital content | Energy |
| ---: | ---: | --- | ---: |
| $1$ | 1 | $N_d=2$: orbital singlet | $-2J_H$ |
| $1/2$ | 4 | $N_d=1,3$: one orbital doublet at each occupancy | $-3J_H/4$ |
| $0$ | 5 | $N_d=0,4$: singlets; $N_d=2$: orbital triplet | $0$ |

Thus addition or removal costs $5J_H/4$ in this example. `V` is the physical
hopping: with `discretization=Y` the initializer multiplies it by
$\sqrt{A_\Lambda}$. Hybridization
mixes impurity occupancies; the total charge of impurity plus bath is conserved.
An independent charging term proportional to $(N_d-k)^2$ would split
states within a symplectic multiplet for $k>1$ and is not part of this model.

`S2_imp` gives $\langle\mathbf S_d^2\rangle$ in `custom`. At particle–hole
symmetry $\langle N_d\rangle=k$; the charge variance in a symplectic-invariant
ensemble follows from the same measurement:

$$
\langle(N_d-k)^2\rangle =
\frac{k(k+2)-4\langle\mathbf S_d^2\rangle}{2k+1}.
$$

This is a trace identity, not an operator substitution for a charge correlator.
`d-d` gives the electron spectrum for **one** orbital and spin.
For $k\ge2$, `Orb_imp-Orb_imp` measures the orbital response of
$(n_{d1}-n_{d2})/2$, with $n_{da}$ summed over both spins.
It is a component of the spin-singlet symplectic adjoint; its mean
vanishes by symmetry, but its autocorrelator need not vanish.

## Model records

The header `sp2k 1 k` specifies basis convention 1 and the number of equivalent
channels $1\le k\le 6$. Use the [same flat, power-law or tabulated bath](howto-multichannel.md#structured-baths)
as for `--sp2k-kondo`. Omit the Kondo parameters in `[extra]`; if `channels`
is present it must match the header. Regenerate `data` after changing the
model, symmetry, chain or requested operators.

Each line holds one record. Blank lines and text following `#` are ignored.
Names contain letters, digits and underscores. `total`, `f0` and `T_imp`
are reserved tensor names. All energies and couplings are in physical units
before Wilson rescaling. Write finite numbers as decimals or as `(real,imag)`
without spaces. Nonzero imaginary parts require `options=COMPLEX` in `[param]`;
use `diag=zheevd` for complex diagonalization.

```text
sector NAME 2J parity a1 ... ak m H11 H12 ... Hmm
tensor NAME 2L parity b1 ... bk [2q]
block NAME BRA KET copy entries...
site NAME 2L parity b1 ... bk
site_block NAME bra_degree ket_degree copy entry
```

- Each `sector` represents $m$ copies of $V_J\otimes R_\lambda$ with
  nonnegative Dynkin labels $(a_1,\ldots,a_k)$. `parity` is `1` for even
  and `-1` for odd fermion number. Supply all $m^2$ entries of the Hermitian
  Hamiltonian, row by row. Put copies that mix in the same sector.
- A `tensor` has spin rank $L$, fermion grading and symplectic irrep $\mu$
  with labels $(b_1,\ldots,b_k)$. For `SP2KSZ`, `2q` selects the output
  component, defaulting to `0` for integer rank and `1` for half-integer
  rank. Interactions always use the full tensor.
- Declare sectors and tensors before their blocks. A `block` contains a
  rectangular $m_{\rm bra}\times m_{\rm ket}$ reduced matrix in row order.
  Supply each nonzero direction explicitly. Omitted blocks vanish.
  The zero-based `copy` labels the embedding of the bra in the product of
  the ket with the tensor. It is independent of the sector multiplicities.
- `site` and `site_block` describe site-zero tensors. Primitive degree
  $a=0,\ldots,k$ has spin $(k-a)/2$ and irrep $\omega_a$, with $\omega_0$
  trivial. Each occurs once. The fermion grade of a transition is
  $(-1)^{a_{\rm bra}-a_{\rm ket}}$.

For impurity sectors $\alpha,\beta$, copy indices $i,j$, and symplectic
basis states $x,y,u$, the matrix-element convention is

$$
\langle \beta i M y | A_{qu} | \alpha j M' x\rangle =
\langle J_\alpha M';Lq | J_\beta M\rangle
\sum_\rho C^{\lambda_\beta y,\rho}_{\lambda_\alpha x,\mu u}
(A_{\beta\alpha}^{(\rho)})_{ij}.
$$

The spin CG coefficients use the Condon–Shortley convention. The symplectic
CG matrices are orthonormal embeddings. In convention 1 the product basis
is ordered by increasing lexicographic right weight in orthogonal coordinates,
then left and right weight-state indices. Project coordinate vectors in this
order onto the highest-weight kernel and orthonormalize to fix signs and
outer copies. Weight-state bases use pivoted lowering Gram matrices in
simple-root order, with positive pivots. These choices matter when importing
matrix elements from a different CG convention.

The corresponding C++ types are `NRG::SP2K::SP2KImpurity` and
`NRG::SP2K::SP2KSeedBuilder` in `c++/sp2k-impurity.hpp`. In C++, sector
indices start at zero and `Weight` stores the orthogonal coordinates $w_i$
defined below. The size of `Sector::h` gives the number of copies. `write`
emits the seed through its ground-state energy; `instantiate` appends the
Wilson coefficients and reads the complete file back before publishing it.

## Boundary terms

```text
spin_exchange total Jz [Jperp]
spin_exchange NAME Jz [Jperp]
sp_exchange Jsp
axial B D D4
contract IMPURITY SITE c
hybridize NAME V
```

`spin_exchange` couples the total impurity spin or a named Hermitian spin
vector $\mathbf A$ to the sum $\mathbf s_0$ of site-zero spins:
$J_z A_z s_{0z}+J_\perp(A_xs_{0x}+A_ys_{0y})$.
The default $J_\perp=J_z$ is required for `SP2KSU2`. For `SP2KSZ`,
`axial` adds $B S_z+D S_z^2+D_4 S_z^4$ for the total impurity spin.
With the CG normalization above, a spin generator within a multiplet has
reduced element $\sqrt{J(J+1)}$. Hermiticity of a named vector requires

$$
A_{\beta\alpha}=(-1)^{J_\beta-J_\alpha}
\sqrt{\frac{2J_\alpha+1}{2J_\beta+1}}\thinspace A_{\alpha\beta}^\dagger .
$$

`sp_exchange` couples the symplectic generators. With
$\operatorname{tr}_{\rm fund}(T^A T^B)=\delta_{AB}/2$, the shift in
total irrep $\nu$ for impurity irrep $\lambda$ and site degree $a$ is

$$
\frac{J_{\rm Sp}}{2}
\left[C_2(\nu)-C_2(\lambda)-C_2(\omega_a)\right],
\qquad C_2(\lambda)=\frac14\sum_{i=1}^k
w_i [w_i+2(k+1-i)],\quad w_i=\sum_{j=i}^k a_j .
$$

`contract` adds $c\sum_{qu} A_{qu} B_{qu}^\dagger$ **plus its Hermitian
conjugate**. Both tensors must have the same rank, irrep and grading.
Use half the desired coefficient for an already Hermitian contraction.
`hybridize d V` abbreviates `contract d f0 V/2` for a complete impurity
Nambu tensor and real $V$. The built-in site tensor `f0` has spin $1/2$,
irrep $\omega_1$ and odd grade. The impurity comes first in Fock order;
the builder includes the fermionic string. Do not put an extra string
in the reduced matrices.

The symplectic centre acts as $z_\lambda=(-1)^{\sum_i w_i}$.
A localized moment can have physical parity $p$ different from $z_\lambda$.
The solver uses the centre for the bath string, equivalent to multiplying
the product basis by $(p z_\lambda)^{\sum_n a_n}$ for site degrees $a_n$.
Consequently, a tensor of parity $p_A$ and irrep $\mu$ acquires
$(p_A z_\mu)^a$ on a spectator of degree $a$. This is unity for an ordinary
electron. Allowed Hamiltonian contractions conserve $p z_\lambda$.

### Couplings to the bath and the discretization

The coefficients in the model file are the physical constants of the model. In
the Yoshida discretization the discretized band has a density of states that is
lower by a factor $A_\Lambda$, and the initializer corrects the couplings for it:

| Record | Factor for `discretization=Y` |
| --- | --- |
| `spin_exchange`, `sp_exchange`, `jz`, `jperp`, `exchange`, `jsp` | $A_\Lambda$ |
| `hybridize`, `V` | $\sqrt{A_\Lambda}$ |
| `contract` with an impurity tensor of odd grade | $\sqrt{A_\Lambda}$ |
| `contract` with an impurity tensor of even grade | $A_\Lambda$ |
| `sector` energies, `axial` | 1 |

A `contract` record with an even impurity tensor is thus taken to be bilinear in
the site-zero electron operators, like an exchange or a potential scattering. For
a flat band $A_\Lambda=\frac{1}{2}\frac{\Lambda+1}{\Lambda-1}\ln\Lambda$ (1.155 at
$\Lambda=4$). For `band=powerlaw` the factor
[depends on the exponent](howto-multichannel.md#structured-baths).
All factors are 1 for `discretization=C` and `Z`. `T_imp` is the commutator with
the discretized Hamiltonian and contains the same factors.

## Coupled observables

In `SP2KSU2`, define an observable on the complete site-zero seed by
coupling two tensors, before any truncation:

```text
product NAME LEFT RIGHT 2L b1 ... bk copy coefficient
```

The operands can be impurity tensors, `f0`, `T_imp` (the commutator
with the seed Hamiltonian in physical units), or earlier products.
`site` records are for Hamiltonian contractions. The product has the
specified spin rank and Dynkin labels, and its parity is the product of
the operand parities. The zero-based `copy` selects the embedding of the
output irrep in the ordered product of the operand irreps. It is
independent of the embeddings used in the three reduced matrix elements.

For operands $A$ and $B$ in that order and coefficient $c$, the components are

$$
O_{qw}=c\sum_{q_A,q_B,u,v}
\langle L_A q_A;L_B q_B|Lq\rangle
C^{\mu w,{\rm copy}}_{\mu_A u,\mu_B v} A_{q_Au} B_{q_Bv}.
$$

`RIGHT` acts first. The builder sums over intermediate states coherently,
including the fermionic strings already in the matrices. There is no
implicit adjoint or normal ordering. The solver propagates the resulting
tensor; multiplying separately truncated operators would omit intermediate
states. Request just the desired outputs in `ops`.

For example, the following model with `ops=A V` reproduces the
[channel and potential probes](howto-multichannel.md#boundary-perturbations-at-isotropy)
of the five-channel spin-one Kondo model. Omit the Kondo `[extra]` section
and run `instantiate --sp2k-impurity FILE` followed by `nrg`.

```text
sp2k 1 5
sector i 2 1 0 0 0 0 0 1 0
spin_exchange total 0.4
tensor S 2 1 0 0 0 0 0
block S i i 0 1.4142135623730951
product triplet f0 f0 2 0 1 0 0 0 0 1
product A S triplet 0 0 1 0 0 0 0 -0.8660254037844386
product V f0 f0 0 2 0 0 0 0 0 0.5
```

## Other examples

Use the same commands with the corresponding filename. For spectra replace
`ops`, `specd` and `spect` in the example `param` by the indicated requests.

1. [Hund pair](examples/sp2k/hund.sp): two spin-$1/2$ moments with
   $-0.24\thinspace\mathbf S_1\cdot\mathbf S_2$ and exchange to $\mathbf S_1$.
   The isolated triplet lies $0.24$ below the singlet. `ops=S1` and
   `spect=S1-S1` include the singlet–triplet transitions.
2. [Three-spin cluster](examples/sp2k/trimer.sp): two doublets and one
   quartet with exchange to $\mathbf S_3$. The phase $i$ on the second
   doublet makes the Hamiltonian and spin blocks complex. Use
   `options=COMPLEX`, `diag=zheevd`, `ops=S3` and `spect=S3-S3`.
3. [Symplectic Kondo impurity](examples/sp2k/sp4.sp): a spin singlet in the
   fundamental of $\mathrm{Sp}(4)$, with $J_{\rm Sp}=0.2$.
   The fundamental has $C_2=5/4$; the site-zero symplectic singlet has
   energy $-0.25\thinspace A_\Lambda$. Use `ops=G` and `spect=G-G` for a generator response.

See [operator selection](parameter-reference.md) and
[reduced matrices and spectral normalization](operator-conventions.md#general-symplectic-tensors).
