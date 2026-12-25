# Model Catalogue

`model` and `variant` in `param` select a built-in model. Set the parameters of
the model in the block `[extra]`; `U`, `delta`, `Gamma` and `t` can also be
in `[param]`. For example, a spin-1/2 Kondo impurity in a magnetic field:

```ini
[param]
symtype=QSZ
model=KONDO
band=flat
Lambda=2
discretization=Z
Nmax=40
keep=500
ops=SZ SZtot

[extra]
spin=1/2
Jkondo=0.2
B=0.01
```

For a model that is not in the tables write a
[local model file](native-models.md), for example by changing a copy of a built-in model. Most of these are files of
three to ten lines in
[`nrginit++/models`](https://github.com/rokzitko/nrgljubljana/tree/master/nrginit%2B%2B/models).

## Conventions

All models have the form

$$
H=H_{\rm band}+H_{\rm imp}+H_{\rm c}.
$$

- $d$, $a$ and $b$ are the first, second and third impurity orbital, and
  $f_{0}$, $f_{1}$, $f_{2}$ the first Wilson orbital (site zero) of the first, second and third
  channel. $n$ is the occupation of an orbital, $\mathbf S$ the spin of an
  impurity orbital or a localized spin, and $\mathbf s_{k}$ the spin of the orbital $f_{k}$.
- The **Anderson term** of an orbital is
  $h(d)=\delta\thinspace n_d+\frac{U}{2}(n_d-1)^2$, with $\delta=0$ at the particle-hole
  symmetric point and the level $\epsilon_d=\delta-U/2$.
- The **hybridization** of an orbital with channel $k$ is
  $h_{\rm c}(f_k,d)=V_0\sum_\sigma(f^\dagger_{k\sigma}d_\sigma+{\rm h.c.})$ with
  $V_0^2=2D\Gamma/\pi$ for a flat band. See
  [the meaning of `Gamma` for each band](initializer-parameters.md#meaning-of-gamma-for-each-band).
- The **exchange** $J\thinspace\mathbf S\cdot\mathbf s_k$ is antiferromagnetic for
  $J>0$. $\mathbf s_k$ is the spin of the normalized Wilson orbital. For a flat band
  its density of states is $\rho=1/2D$, so the dimensionless coupling is $\rho J=J/2D$.
- A magnetic field enters as $+B S_z$: the field includes the factor
  $g\mu_{\rm B}$, and $B>0$ favors spin down.
- For `discretization=Y` the initializer multiplies $V_0^2$ and $J$ by the
  [Yoshida correction](initializer-parameters.md#correction-factor-of-the-yoshida-discretization) $A_\Lambda$.
  Set the physical values of $\Gamma$ and $J$ in `param`.
- The symmetry type must be a symmetry of the complete Hamiltonian. The
  columns "Symmetry" name the largest one for generic parameters;
  see [Choosing a symmetry type](choosing-symmetry.md).

In the tables, the variant `—` means that `variant` is omitted, and $H_{\rm band}$ is not repeated. The column
`[extra]` lists the parameters. The defaults are 0.1 for `U`, 0 for `delta`, 0.1 for `Gamma`, and the
value of `Gamma` for `Gamma1`…`Gamma3`. All other parameters without a given default must be set, also those that are zero. If one is missing, `nrginit++` stops with
`Unresolved symbol` or `requires ... in [extra]`.

> **Warning.** Parameters that the selected variant does not use have no effect. `B=0.1` in `[extra]` does nothing with `model=SIAM` unless `variant=MAGFIELD` is set, and `eps`
> requires `variant=EPS`. `nrginit++` prints a [warning](native-models.md#parameters-of-the-model) for each of them; `nrginit` does not.

## Models of nrginit++ and nrginit

### Anderson models

| `model` | `variant` | Channels, orbitals | $H_{\rm imp}+H_{\rm c}$ | `[extra]` | Symmetry |
| --- | --- | --- | --- | --- | --- |
| `SIAM` | — | 1, 1 | $h(d)+h_{\rm c}(f_0,d)$ | `U`, `delta`, `Gamma` | `QS`; `ISO` for `delta=0`; `SPSU2` with pairing |
| | `EPS` | | $\epsilon_dn_d+Un_{d\uparrow}n_{d\downarrow}+h_{\rm c}(f_0,d)$ | `U`, `eps`, `Gamma` | the same |
| | `MAGFIELD` | | `—` $+\thinspace BS^z_d$ | `B` | `QSZ`; `ISOSZ`; `SPU1` |
| | `MAGFIELDEPS` | | `EPS` $+\thinspace BS^z_d$ | `eps`, `B` | the same |
| | `MAGFIELDXYZ` | | `—` $+\thinspace B_xS^x_d+B_yS^y_d+B_zS^z_d$ | `Bx`, `By`, `Bz`; `options=COMPLEX` for a nonzero `By` | `U1`; `P` with pairing |
| | `MAJORANAUPDO` | | `—` $+\thinspace V_0\thinspace[\alpha(f^\dagger_{0\uparrow}d^\dagger_\downarrow+f^\dagger_{0\downarrow}d^\dagger_\uparrow)+\beta_\uparrow f^\dagger_{0\uparrow}d^\dagger_\uparrow+\beta_\downarrow f^\dagger_{0\downarrow}d^\dagger_\downarrow+{\rm h.c.}]$ | $\alpha$ `anodelta`, $\beta_\uparrow$ `majdeltaup`, $\beta_\downarrow$ `majdeltado` | `P` |
| `ONE` | `SIAM` | 2, 1 | $h(d)+h_{\rm c}(f_0,d)+h_{\rm c}(f_1,d)$. `Gamma` is the hybridization with **each** channel; the total is $2\Gamma$ | `U`, `delta`, `Gamma` | `QS`, `QSLR` |
| | `SIAMFIELD` | | `SIAM` $+\thinspace BS^z_d$ | `B` | `QSZ`, `QSZLR` |
| | `SDS` | | $h(d)+\cos\frac{\phi}{4}h_{\rm c}(f_0,d)+\sin\frac{\phi}{4}h_{\rm c}(f_1,d)$: two superconductors with gaps $\Delta$ and phase difference $\phi$ in the basis of even and odd combinations. `Gamma` is the **total** hybridization. Set `bcsgap1` $=\Delta$, `bcsgap2` $=-\Delta$ in `[param]` | `phi` (radians) | `SPSU2` |
| `SIDE` | — | 1, 2 | $h(d)+h(a)+h_{\rm c}(f_0,d)+t\sum_\sigma(d^\dagger_\sigma a_\sigma+{\rm h.c.})$: orbital $a$ is coupled only to $d$; `U` and `delta` are common | `t` (default 0) | `QS`, `ISO` |
| | `MAGFIELD` | | `—` $+\thinspace B(S^z_d+S^z_a)$ | `t`, `B` | `QSZ` |
| `SU4` | — | 2, 2 | $h_{\rm c}(f_0,d)+h_{\rm c}(f_1,a)+(\delta-B_{\rm orb})n_d+(\delta+B_{\rm orb})n_a+B(S^z_d+S^z_a)+\frac{U}{2}(n_d+n_a-\phi)^2$ | `B`, `Borb`, `phi` (offset of the charge) | `QS`; `QSZ` in a field; `DBLQSZ` |
| `SL3` | — | 3, 3, no spin | $\epsilon_1n_d+\epsilon_2n_a+\epsilon_3n_b+V(n_dn_a+n_dn_b+n_an_b)+\sum_k V_k(\dots)$ with one channel per orbital | `eps1`…`eps3`, `Gamma1`…`Gamma3`, `V` | `SL3` |

### Kondo models

`Ninit=0` in all these models. The impurity is a localized spin of any
size, or an orbital $d$ restricted to one electron, i.e. a spin 1/2. Write `spin`, `spin1` and `spin2` as a fraction or a decimal number, up to 6: `1/2` or `0.5`, `1`, `3/2`.

| `model` | `variant` | Channels, spins | $H_{\rm imp}+H_{\rm c}$ | `[extra]` | Symmetry |
| --- | --- | --- | --- | --- | --- |
| `SIAM` | `KONDO` | 1, orbital $d$ | $J\thinspace\mathbf S_d\cdot\mathbf s_0$ | `Jkondo` | `QS`, `ISO` |
| `ONE` | `KONDO` (also `JKONDONEW`) | 2, orbital $d$ | $J_1\mathbf S_d\cdot\mathbf s_0+J_2\mathbf S_d\cdot\mathbf s_1$ | `Jkondo1`, `Jkondo2` | `QS`, `ISO`, `DBLSU2` |
| `3CH1` | `KONDO` | 3, orbital $d$ | $\sum_{k}J_k\mathbf S_d\cdot\mathbf s_{k-1}$ | `Jkondo1`, `Jkondo2`, `Jkondo3` | `QS`, `ISO` |
| `KONDO` | — | 1, spin $S$ | $J\thinspace\mathbf S\cdot\mathbf s_0+BS_z$ | `spin`, `Jkondo`, `B` | `QS` for `B=0`; `QSZ`, `ISOSZ` |
| | `ANISONEW` | | `—` $+\thinspace DS_z^2+E(S_x^2-S_y^2)$ | also `anD`, `anE` | `QSZ` for `anE=0`; `QSZ4` |
| | `FIELDXYZ` | | $J\thinspace\mathbf S\cdot\mathbf s_0+B_xS_x+B_yS_y+B_zS_z$ | `spin`, `Jkondo`, `Bx`, `By`, `Bz`; `options=COMPLEX` for a nonzero `By` | `U1` |
| `KONDO2CH` | — | 2, spin $S$ | $J_1\mathbf S\cdot\mathbf s_0+J_2\mathbf S\cdot\mathbf s_1+BS_z$ | `spin`, `Jkondo1`, `Jkondo2`, `B` | as `KONDO` |
| | `ANISONEW` | | the same with $DS_z^2+E(S_x^2-S_y^2)$ | also `anD`, `anE` | as `KONDO` |
| `ONEKONDO2CH` | `FULL` | 2, spin $S_1$ | $J_1\mathbf S_1\cdot\mathbf s_0+J_1'\mathbf S_1\cdot\mathbf s_1+g_1(BS_{1}^z+B_xS_{1}^x)+\sum_i A_{i}(S_1^i)^2$ | `spin1`, `Jkondo1`, `Jkondo1ch2`, `g1`, `B`, `Bx`, `an1x`, `an1y`, `an1z` | `SU2`, `U1`, `QSZ` |
| | `FULLBY` | | the same with $g_1B_yS_1^y$ | also `By` | `U1` with `COMPLEX` |
| `TWOKONDO` | — | 1, spins $S_1$, $S_2$ | $J_1\mathbf S_1\cdot\mathbf s_0+J_2\mathbf S_2\cdot\mathbf s_0+B(S_1^z+S_2^z)$ | `spin1`, `spin2`, `Jkondo1`, `Jkondo2`, `B` | `QSZ`, `ISOSZ` |
| `TWOKONDO2CH` | `FULL` | 2, spins $S_1$, $S_2$ | $\sum_{i}\mathbf S_i\cdot(J_i\mathbf s_0+J_i'\mathbf s_1)+J_{12}\mathbf S_1\cdot\mathbf S_2+\sum_i[g_i(BS_i^z+B_xS_i^x)+\sum_{\alpha}A_{i\alpha}(S_i^\alpha)^2]$ | as above for both spins, with `Jkondo2`, `Jkondo2ch2`, `g2`, `an2x`, `an2y`, `an2z`, and `J12` | `SU2`, `U1` |

The constant part of the anisotropy term is not subtracted, so
$DS_z^2$ contributes to the absolute energies.

### Bath without impurity

These models give the reference for impurity contributions, for example to the
entropy and the susceptibility.

| `model` | `variant` | Channels | Hamiltonian |
| --- | --- | --- | --- |
| `CLEAN` | — | 1 | band |
| `ZERO` | — | 2 | two bands |
| `ZERO` | `COUPLED` | 2 | two bands and $t\sum_\sigma(f^\dagger_{0\sigma}f_{1\sigma}+{\rm h.c.})$ |
| `ZERO3CH` | — | 3 | three bands |

### Symplectic models

The types of the `SP2K` family, for a particle-hole-symmetric bath with one to
six equivalent channels, are initialized with `instantiate`:

| Command | Impurity |
| --- | --- |
| `instantiate --sp2k-kondo` | [spin with exchange, anisotropy and field](howto-multichannel.md#kondo-model-with-symplectic-symmetry) |
| `instantiate --sp2k-fundamental-kondo` | [moment in the fundamental representation of Sp(2K)](sp2k-impurities.md#fundamental-symplectic-kondo-impurity) |
| `instantiate --sp2k-anderson-hund` | [degenerate orbitals with Hund's coupling](sp2k-impurities.md#multiorbital-andersonhund-impurity) |
| `instantiate --sp2k-impurity FILE` | [multiplets and reduced operators from a file](sp2k-impurities.md) |

## Models available only in legacy nrginit

The Mathematica initializer has further models and variants, defined in
[`nrginit/models.m`](https://github.com/rokzitko/nrgljubljana/blob/master/nrginit/models.m).
Many of them were written for one publication; read the definition of the
Hamiltonian in this file before using them.

| `model` | Variants only in `nrginit` |
| --- | --- |
| `SIAM` | additional exchange (`SIAMKONDO`, `KONDO2`, `TRUEKONDO`, `KONDOMAGFIELD`), isospin exchange (`ISOKONDO`, `ISOKONDO2`), ferromagnetic leads (`FM`), phase of the hopping (`MAGFIELDXYZnc`), infinite $U$ (`INFU_EPS`, `INFU_DELTA`, `INFU_GAP`), no hybridization (`DECOUPLED`), field on one spin component (`MAGFIELDDOWN`), assisted hopping (`HOPCHARGE`, `ASSISTED`), Schrieffer–Wolff form (`SW`, `SWU`), oscillators (`HOLSTEIN`, `HOLSTEIN_MAGFIELD`, `HOLSTEINSHIFT`, `SZAA`, `COM`, `COM2`, `COMn`), `MAJORANA`, `MAJORANAUPDOB`, `MAJORANANEWMODEL`, `MAJORANANEWMODELX` |
| `ONE` | mirror basis (`SIAMLR`), wave-vector dependent coupling (`SIAMk`, `SIAMkphi`), different couplings (`SIAM12`, `SIAM12FIELD`), `COM`, `JKONDO`, `SIAMKONDO`, `FLUX`, two superconductors in the lead basis with `Gamma1`, `Gamma2`, `phi` in `[extra]` (`COMPLEXSDS`), `SDSMAGFIELD` |
| `KONDO` | `POTENTIAL`, `ANISO`, `XXZANISONEW`, `FIELDX`, `GENERAL`, `DM` |
| `KONDO2CH` | `XXZ`, `ANISO`, `XXZANISONEW` |
| `TWOKONDO` | `SS`, `SSANISO`, `FULL`, `FULLBY` |
| `TWOKONDO2CH` | `FULLBY` |
| `SIDE` | `Uad`, `Jad`, `Tad`, `KAPPA`, `KAPPA1`, `DNI`, `FANO`, `FANOU1`, `FANOU1V`, `FANOU1FIELD` |
| `ZERO3CH` | `COUPLED` |
| `SU4` | `MIXING` |
| `KLM` | localized spin coupled to an impurity orbital |
| `TWOLEVELS` | two orbitals coupled to one channel, `ASYM`, `ASYMHOP` |
| `RING` | two orbitals coupled to one channel and to each other, eleven variants |
| `TWO` | two spins in series between two channels, `DQDKONDO`, `JDQDKONDO` |
| `THREE` | three orbitals in series between two channels, `NEWTQD`, `NEWTQD3` |

The exchange in the variants `SW` and `SWU` is that of the Schrieffer–Wolff transformation,
$J=2V^2\left(\frac{1}{\lvert U/2-\delta\rvert}+\frac{1}{\lvert U/2+\delta\rvert}\right)$, where $V$ is the hopping between the impurity and $f_0$, including $A_\Lambda$. For a flat band
$V^2=2DA_\Lambda\Gamma/\pi$ with $D$ = `bandrescale`. The Dzyaloshinskii–Moriya coupling `JkondoDM` of the variant `DM` is multiplied by $A_\Lambda$, like `Jkondo`.

Most of these Hamiltonians can be written as a short local model for
`nrginit++`, for example two dots in series:

```text
def2ch[2];
Hc = hybridizationTerm[1, a[]] + hybridizationTerm[2, d[]];
H = H0 + H1 + Ha + Hc + t hop[d[], a[]];
```

## Checking a model

Test a new model or an unfamiliar variant as follows:

- Without coupling to the bath (`Gamma=0` or $J=0$) the high-temperature
  impurity entropy must be the logarithm of the number of impurity states, for example
  $\ln4$ for one orbital and $\ln(2S+1)$ for a spin.
- Compare the energies: `ops=Himp Hhyb` writes the expectation values of the [impurity Hamiltonian and of its coupling to the bath](native-observables.md#impurity-and-hybridization-energy).
- `nrginit++` stops if the Hamiltonian does not conserve the selected symmetry.
  `nrginit` does not check all terms of a custom model.
