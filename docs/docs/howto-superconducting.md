# Superconducting Baths

A quantum dot or a magnetic impurity coupled to a superconductor has subgap (Yu-Shiba-Rusinov) states, and a
dot between two superconductors carries a Josephson current. In both cases the BCS mean field of the bath adds
onsite pairing to every site of the Wilson chain,

$$
H_{\text{pair}} = \sum_{n,\alpha} \left( \Delta_{n\alpha} f^\dagger_{n\alpha\uparrow} f^\dagger_{n\alpha\downarrow}
+\Delta_{n\alpha}^* f_{n\alpha\downarrow} f_{n\alpha\uparrow} \right),
$$

where $n$ is the site and $\alpha$ the channel. The phase convention is described in
[Conventions shared by all symmetry types](symmetry-framework.md#conventions-shared-by-all-symmetry-types).

## Symmetry Type

The charge is not conserved. Choose the symmetry type from the other terms of the Hamiltonian:

| Additional terms | Symmetry type |
| --- | --- |
| none (spin-rotation invariant) | `SPSU2` |
| magnetic field along $z$, spin-polarized bath, axial anisotropy | `SPU1` |
| rhombic anisotropy $E(S_x^2-S_y^2)$ | `SPZ4` |
| arbitrary spin terms | `P`, or `NONE` |
| two channels with mirror symmetry | `SPSU2LR`, `SPU1LR` |
| two channels, fermion parity of each conserved | `PP` |

## Constant Gap

`bcsgap` sets a constant pairing amplitude $\Delta$ on all sites, in units of the half-bandwidth.
This example is an Anderson impurity
in a superconductor with a field on the impurity, as in `test/c++sym_conventions/conv_spinresolved_sc_1ch_SPU1`:

```ini
[extra]
U=0.5
delta=0.1
Gamma=0.1
B=0.03

[param]
symtype=SPU1
model=SIAM
variant=MAGFIELD
bcsgap=0.1
Lambda=3.0
Nmax=2
T=0.05
ops=A_d n_d SZd
specd=A_d-A_d-u A_d-A_d-d
fdm=true
fdmexpv=true
```

```sh
nrginit++ && nrg
```

At $T=0.05$ `customfdm` contains $\langle n_d\rangle=0.8686$ and $\langle S_z\rangle=-0.0691$, and `spec_FDM_dens_A_d-A_d-u.dat` and
`spec_FDM_dens_A_d-A_d-d.dat` contain the spectral functions of the two spins. `Nmax=2` tests the input;
for a study of the subgap states increase `Nmax` until the last temperatures are far below $\Delta$.

The spectral function shows the Yu-Shiba-Rusinov subgap states as $\delta$ peaks inside the gap $|\omega|<\Delta$,
resolved by spin. The logarithmic Gaussian broadening gives such a peak a width proportional to its energy, and it also smears the edge of
the gap. The exact positions and weights are in the unbroadened bins (`savebins=true`). For bins of constant width inside the gap set
`accumulation` to $\Delta$ and `linstep` to the required resolution, e.g. $\Delta/100$, see
[accumulation and linear mesh](parameter-reference.md#accumulation-and-linear-mesh).

For different gaps in the channels set `bcsgap1`, ..., `bcsgapK`, one for each
**physical channel**, in place of `bcsgap`. The pairing couples the two spins of a channel, so with `polarized=true` a
one-channel bath also takes only `bcsgap1` (or `bcsgap`); nonzero `bcsgap2` is an error. Both initializers refuse
`bcsgap` together with numbered gaps and an incomplete set. `SPSU2` and `SPU1` require these parameters, also if
the gap is zero; in `SPZ4`, `NONE`, `P` and `PP` **the pairing is zero without them.**
The gap of a channel has the same sign on every site, including site zero
(`test/pairing/check_pairing.py` compares NRG without truncation with exact diagonalization of the finite chain).

## Complex Gap And Phase Differences

To set a complex gap, use a Wolfram Language expression after `!` and set `options=COMPLEX`.

```ini
options=COMPLEX
bcsgap1=!0.05
bcsgap2=!0.05*Exp[I*Pi/2]
```

A common phase of all pairing amplitudes does not change gauge-invariant observables.
Anomalous Green functions and the induced pair amplitude contain this phase, so use the same
gauge when comparing their real and imaginary parts. The phase difference between channels is
physical: two channels with $\Delta_2 = \Delta_1 e^{i\varphi}$ describe a quantum dot in a Josephson
junction with phase difference $\varphi$. A minimal model of the junction (`model=model.m`) is

```mathematica
def2ch[1];
snegrealconstants[eps, U, V];
Himp = H1 = eps number[d[]] + U hubbard[d[]];
Hhyb = Hc = V (hop[f[0], d[]] + hop[f[1], d[]]);
H = Expand[H0 + Himp + Hc];
```

Use `symtype=SPSU2`, or `SPU1` or `P` with a field. `test/c++sym_conventions/conv_pairing_2ch_*` checks complex,
channel-dependent gaps for `SPSU2`, `SPU1`, `SPZ4`, `P`, `NONE`, and `PP` against each other.

## SDS Junction In Even And Odd Channels

`model=ONE` with `variant=SDS` describes a dot between two superconductors with gaps $\Delta e^{\pm i\varphi/2}$
and equal hybridization, in the even/odd construction of M.-S. Choi et al. (2004). A gauge transformation moves the
phases into the hybridizations, $V e^{\mp i\varphi/4}$, and the even and odd lead combinations couple to the dot with
$\sqrt{2}V\cos(\varphi/4)$ and $-i\sqrt{2}V\sin(\varphi/4)$. Making the odd coupling real
($f_{\text{odd}}\to i f_{\text{odd}}$) reverses the odd channel's gap on every site. The model is therefore the
junction only with opposite real gaps on every site, including site zero.
For a short test of the input, save this `param` in a new directory:

```ini
[extra]
U=0
delta=0
Gamma=0.03847
phi=!0.5 Pi

[param]
symtype=SPSU2
model=ONE
variant=SDS
band=flat
bcsgap1=0.0008877
bcsgap2=-0.0008877
Nmax=4
keep=200
ops=jc2
```

Run `nrginit++` followed by `nrg`. In the last line of `custom`, at $T=0.26$, `jc2` is $8.8\times10^{-6}$. This temperature
is far above the gap, so the current is still small; the [calculation below](#low-temperature-current) reaches $T\ll\Delta$.

Both initializers refuse `variant=SDS` (and, in `nrginit`, `SDSMAGFIELD`) with a superconducting symmetry unless
`bcsgap2=-bcsgap1`: with equal nonzero gaps the dot couples to one combination of the channels and $\varphi$ drops out.
For the normal limit, set both gaps to zero. `variant=COMPLEXSDS` (`nrginit`) keeps the lead basis, with a common `bcsgap` and the phase in one
hybridization; for equal couplings its spectrum equals that of `SDS` with opposite gaps.
`jc2` is the operator $2\partial H/\partial\varphi$. Its
expectation value in units of energy, multiplied by $e/\hbar$, is the current.

For a local `model.m`, see the [tested model and operator definitions](https://github.com/rokzitko/nrgljubljana/tree/master/test/test_long/supercurrent_SDS_physical).
The model calls `sdsgapcheck[]` after `def2ch[1]`.
See [Karrasch, Oguri and Meden, Appendix A, Eqs. (42), (44), (46) and (48)](https://arxiv.org/html/0711.0671v2#A1)
for the transformation, gap signs, hopping and current, and
[Choi et al., Eqs. (5) and (6)](https://doi.org/10.1103/PhysRevB.70.020502) for the Wilson chain and its initial site.

### Low-temperature current

The current of a noninteracting level is known exactly. To compare with it, use two new directories, one for each
phase. Copy the input above, set `phi=!0.3 Pi` or `phi=!0.5 Pi` in `[extra]`,
and **replace** `Nmax=4` and `keep=200` in `[param]` with:

```ini
discretization=Z
z=1
Lambda=8
Tmin=1e-10
keep=2000
keepenergy=6
keepmin=200
strategy=kept
safeguard=1e-5
grouptol=1e-6
fixeps=1e-10
diag=dsyevd
```

Run these commands in each directory. The second column of
`custom` is the expectation value of `jc2`. Its last value divided by the
positive gap is the current in units of $e\Delta/\hbar$:

```sh
nrginit++ && nrg > nrg.log
awk 'END {print $2 / 0.0008877}' custom
```

| Phase $\varphi$ | NRG, $\Lambda=8$ | Continuum, $D=1$ | Wide-band limit |
| --- | --- | --- | --- |
| $0.3\pi$ | 0.42510 | 0.41596 | 0.41610 |
| $0.5\pi$ | 0.67023 | 0.65537 | 0.65555 |

Compare NRG with the continuum at the same half-bandwidth $D=1$.
The difference is mainly the discretization error: at $\varphi=\pi/2$, $\Lambda=4$ gives 0.65520. Test
the truncation separately by increasing the number of kept states.

The continuum values are the derivative of the ground-state energy at zero temperature
after integrating out the leads. Use the **total** normal-state width
$\Gamma=\Gamma_L+\Gamma_R=0.03847$ and $\Delta=0.0008877$. With imaginary
frequency $i\Delta x$, define $s=\Delta\sqrt{1+x^2}$ and
$a(x)=[2\Gamma/(\pi s)]\arctan(D/s)$. Then

$$
\frac{I(\varphi)}{e\Delta/\hbar}
=\frac{\sin\varphi}{\pi}\int_0^\infty
\frac{dx}{x^2[1+1/a(x)]^2+\cos^2(\varphi/2)}.
$$

For the wide-band column take $D\to\infty$ at fixed $\Gamma$ and $\Delta$,
so $a(x)=\Gamma/s$.

## Energy-Dependent Pairing

If $\Delta$ depends on the energy, the pairing varies along the chain and the coefficients must be calculated
with another program. Set `band=manual` and
`tri=manual_nambu_new` and omit `bcsgap` and the numbered gaps. `nrginit++` accepts pairing tables with
`SPSU2` and `SPU1`, `nrginit` also with `SPZ4`.

Supply `theta.dat` (one nonnegative hybridization weight) and four tables in
the energy units of the calculation (they are not multiplied by `bandrescale`), one entry per index from zero through `Nmax`: `zeta.dat`
and `scdelta.dat` for normal and pairing terms on site $n$, `xi.dat` and
`sckappa.dat` for normal and anomalous hopping from $n$ to $n+1$.
For several coefficient sets, number all five files starting at one,
e.g. `scdelta1.dat`. See [manual scalar chains](nrginit-workflow.md#manual-scalar-chains)
for spin ordering and complex values. If `theta.dat` already includes the
hybridization strength, set `Gamma=-1` to avoid multiplying by `Gamma`
again. For `model=SIAM` in `nrginit++` with `discretization=Z` and `bandrescale=1`,
this gives an impurity hopping of $\sqrt{\theta/\pi}$.

In `nrginit`, `tri=manual_nambu` sets the anomalous hopping to zero and
uses [separate onsite pairing rules](initializer-parameters.md#imported-coefficient-tables).

For a real coefficient $\kappa_{n\alpha}$ the link term on channel $\alpha$ is

$$
\kappa_{n\alpha}
\left(f^\dagger_{n\alpha\uparrow} f^\dagger_{n+1,\alpha\downarrow}
-f^\dagger_{n\alpha\downarrow} f^\dagger_{n+1,\alpha\uparrow}\right)
+\text{H.c.}
$$

The two creation terms have opposite signs and the coefficient multiplies
their full difference, without a factor $1/\sqrt{2}$. `nrg` accepts
nonzero $\kappa$ with `SPSU2`, `SPU1`, `SPU1LR`, `SPZ4`, and `SPSU2LR`.

## Operators

Names for `ops` that are useful here, from the [complete list](native-observables.md):

- `pair_d`, `Ix_d`, `Iy_d` (and their squares): pairing $d^\dagger_\uparrow d^\dagger_\downarrow$ and isospin of
  the impurity, i.e. the induced pairing on the dot. `Iy_d` is imaginary and needs `options=COMPLEX`;
- `pair_f`, `Ix_f`, `Iy_f`, `Iz_f`: the same for the first site of the chain;
- `A_d`: the impurity spectral function; spin-resolved (`-u`, `-d`) for `SPU1`, `SPZ4`, and `SPU1LR`;
- `A_d_u`, `A_d_d`: the same for one spin, needed with `P` and `NONE`, where `A_d` is not available.

**Check the Nambu convention before comparing anomalous spectra.** In the
creation branch `Ac_d` represents $-d_\downarrow$ for a spin-up excitation
and $+d_\uparrow$ for a spin-down excitation. `nrg` conjugates the
first operator of a pair, so `Ac_d-A_d` and `A_d-Ac_d` differ in
the matrix element that is conjugated. Convert this sign and the
[operator order](output-formats.md#operator-order-and-spectral-sign)
when comparing with another Nambu basis.
