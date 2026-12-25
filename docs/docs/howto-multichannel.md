# Multi-Channel Problems

A multi-channel problem has $K$ independent baths (channels), each mapped onto its own Wilson chain $f_{n\alpha}$,
$\alpha = 0, \dots, K-1$. Examples are a quantum dot between two leads, a magnetic impurity coupled to several
conduction bands, or an impurity in a degenerate orbital.
If the hybridization function is a matrix that couples the channels, use a [matrix Wilson chain](matrix-wilson-chains.md). For a spin coupled to up to six
equivalent channels, use the [symplectic symmetry](#kondo-model-with-symplectic-symmetry).

## Model Definition

In `model.m`, declare the bath with `def1ch[nd]`, `def2ch[nd]`, `def3ch[nd]`, or `def4ch[nd]`,
where `nd` is the number of impurity orbitals
($0\leq N_{\rm imp}\leq 3$). The declaration builds `H0` for all $K$
channels from site zero through `Ninit` (0, 1 or 2). In `nrginit++` a spinful seed
must satisfy $N_{\rm imp}+K(N_{\rm init}+1)\leq 6$ ([time and memory](nrginit-workflow.md#size-of-the-seed)).
The spinless limit is eight orbitals. Individual models and symmetries can
impose tighter limits. `nrginit` also accepts `def5ch[nd]`.

For example, couple a dot to two identical flat bands with different
hopping amplitudes. Save the following as `model.m` in a new directory.
`f[0]` and `f[1]` are the first sites of the two channels.

```mathematica
def2ch[1];
snegrealconstants[eps, U, V1, V2];
Himp = H1 = eps number[d[]] + U hubbard[d[]];
Hhyb = Hc = V1 hop[f[0], d[]] + V2 hop[f[1], d[]];
H = Expand[H0 + Himp + Hc];
```

In the same directory, save `param`:

```ini
[param]
model=model.m
symtype=QS
band=flat
discretization=Z
Lambda=2
Ninit=0
Nmax=2
keep=200
ops=n_d

[extra]
eps=-0.25
U=0.5
V1=0.1
V2=0.2
```

```sh
nrginit++ && nrg
cat custom
```

`V1` and `V2` are the hopping matrix elements. For this `Z`
discretization of a flat band of half-bandwidth $D$ and density per spin
$\rho=1/(2D)$, the hybridization widths are $\Gamma_i=\pi\rho V_i^2$.
The width due to the second lead is four times that due to the first.
For identical bands, only the linear combination proportional to
$V_1 f_{n0}+V_2 f_{n1}$ couples to the dot. The orthogonal channel is free.
Since $\epsilon_d=-U/2$ and both baths are particle-hole symmetric,
`n_d` should be one at every shell.

### Different hybridization for channels or spins

With a flat band all channels and both spins have the same `Gamma`. `Gamma1` and `Gamma2` in `[extra]` act only through the symbols `gammaPolch1`, `gammaPolch2` and `gammaPolch3`, not in the built-in
models `ONE` and `SU4`; there they have no effect, and `nrginit++` prints a warning. In a local model write

```mathematica
def2ch[1];
Hc = gammaPolch1 hop[f[0], d[]] + gammaPolch2 hop[f[1], d[]];
H = H0 + H1 + Hc;
```

with `Gamma1` and `Gamma2` in `[extra]`. For ferromagnetic leads give the two spins different hoppings, with `GU` and `GD` in `[extra]` (flat band with $D=1$, discretization `C` or `Z`):

```mathematica
def1ch[1];
Hc = Sqrt[2 GU/Pi] hop[f[0], d[], UP] + Sqrt[2 GD/Pi] hop[f[0], d[], DO];
H = H0 + H1 + Hc;
```

The bath can also differ between channels. With `band=dmft`, the hybridization function in the `[dmft]` block may
depend on the coefficient-set index `ch` (1-based; with `polarized=true`, sets $1..K$ are spin up and $K+1..2K$ spin
down), e.g. `gamma=If[ch<=2, 1+0.7 eps, 1-0.5 eps]`. The
[constant singlet gap](howto-superconducting.md#constant-gap) has one value per physical channel:
`bcsgap1`, ..., `bcsgapK`, regardless of polarization.

## Symmetry And Cost

By default each NRG step adds one site per channel. The Hilbert-space dimension
then grows by a factor of $4^K$ for spinful channels or $2^K$ for spinless channels before truncation.
See [Choosing a symmetry type](choosing-symmetry.md#capabilities) for supported channel counts.

Symmetries between the channels reduce the cost:

- left-right mirror symmetry of two equivalent channels: the `*LR` types;
- three equivalent orbital channels with a conserved orbital angular momentum or projection in `QST`,
  `QSTZ`, or `QSZTZ`, or conserved total angular momentum in `QJ`. See the
  [native orbital-projection models](native-models.md#native-orbital-projection-models)
  and [native QST and QJ baths](native-models.md#native-qst-and-qj-baths).

## Interleaved Diagonalization

With `substeps=true` (interleaved NRG), each step adds one site of one channel. The Hilbert space grows by a factor of 4
per step, and the number of steps is multiplied by $K$. The channels may have different Wilson-chain coefficients. The types
`QS`, `QSZ`, `SPSU2`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `NONE`, and `U1` support it, also with `polarized=true` where
[the type allows it](choosing-symmetry.md#capabilities), but
not together with `rungs` or `pol2x2`.

## Channel Mixing

Hopping between the chains of two channels (`rungs=true`) is supported by `QS` and `QSZ` (`QSZ` also with `polarized=true`).
The coefficients `xiR` (between site $n$ of one channel and site $n+1$ of the other) and `zetaR` (onsite, between
the channels) are read with `tri=manual` from the files `xiR1.dat`, `xiR2.dat`, `zetaR1.dat`, ..., next to `xi*.dat`
and `zeta*.dat`. For other symmetry types use a
[matrix Wilson chain](matrix-wilson-chains.md).

## Kondo Model With Symplectic Symmetry

For an integer or half-integer spin $S$ coupled equally to $k=1,\ldots,6$ particle-hole-symmetric channels, use
`SP2KSU2` for spin SU(2) or `SP2KSZ` for total spin projection. Both exploit the full bath symmetry
$\mathrm{Sp}(2k)$. With `SP2KSZ` the exchange and local terms are

$$
H_{\rm K}+H_{\rm imp}=J_z S_z s_0^z + \frac{J_\perp}{2}(S^+s_0^-+S^-s_0^+)
+D S_z^2 + B S_z + D_4 S_z^4.
$$

Here $\mathbf{s}_0$ is the spin density summed over the channels. Positive `B`
favors negative impurity projections. The quartic term first gives an independent
splitting at $S=2$: for $S=3/2$, for example, $S_z^4=(5/2)S_z^2-9/16$.

Put the following in `param` for a spin-2 impurity with five equivalent channels.
`Nmax` counts sites beyond site zero.

```ini
[param]
symtype=SP2KSZ
Lambda=4
z=1
Nmax=49
discretization=Y
keepenergy=8
keep=2000
dumpannotated=60

[extra]
channels=5
spin=2
jz=0.2
jperp=0.18
anisotropy=0.01
D4=0.001
```

Run `instantiate --sp2k-kondo` followed by `nrg`. The alias `--spin1-kondo`
accepts the same settings. Omitting `spin` selects $S=1$; `spin=3/2` and
`spin=1.5` select the same quartet. Regenerate `data` after changing a model parameter or `ops`.

`jz`, `jperp`, `exchange`, `B` and the anisotropies are the physical constants
of the model, in the energy units of the calculation. The Yoshida discretization
lowers the density of states of the discretized band by a factor $A_\Lambda$.
For `discretization=Y` the initializer therefore multiplies the exchange
constants, but not the local terms, by

$$
A_\Lambda=\frac{1}{2}\thinspace\frac{\Lambda+1}{\Lambda-1}\ln\Lambda ,
$$

which is 1.040 for $\Lambda=2$, 1.155 for $\Lambda=4$ and 1.297 for $\Lambda=7$. The
`KONDO` models of `nrginit++` use the same rule, so equal parameters give equal
results. `discretization=Z` needs no correction, and `C` is not available in the symplectic modes.

For multiple spin multiplets, a symplectic local moment or a fluctuating
valence, use [reduced symplectic impurities](sp2k-impurities.md).
For a fixed moment **in** the fundamental of $\mathrm{Sp}(2k)$,
use [`--sp2k-fundamental-kondo`](sp2k-impurities.md#fundamental-symplectic-kondo-impurity).

For isotropic exchange use `SP2KSU2` with `anisotropy=0`, `D4=0`, `B=0` and
`jperp=jz`. For antiferromagnetic exchange the overscreened cases have $0<2S<k$:
at $k=6$ these are $S=1/2,1,3/2,2,5/2$. Each row in
`annotated.dat` gives the spin label followed by the $k$ Dynkin labels of the bath irrep.
`keep` counts multiplets. When you compare calculations with different spin symmetries, keep the same
energy levels in both: use the same `keepenergy` and a `keep` large enough that it does not limit the number.

For impurity thermodynamics, copy `param` to a separate calculation directory, run
`instantiate --sp2k-kondo --bath-only` and `nrg`, and subtract the bath's
`S` and `Tchi_z` columns from the impurity calculation's `td` at the same shell temperatures.
Use the same chain, twist and `betabar` in both. With all exchange and local
terms set to zero, the exact differences are $\ln(2S+1)$ and $S(S+1)/3$, respectively.
For a metallic isotropic impurity, [compare the annotated flow with conformal
towers](kondo-bcft.md) or generate the double-fusion boundary operators.
For an overscreened impurity in a flat band, complementary spins $S$ and $k/2-S$ have equal
[residual entropies](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/SP2K_ENTROPY.md)
but opposite single-electron scattering amplitudes.

### Structured baths

For the conventional two-channel Kondo model with spin $S=1/2$ and a pseudogap,
use the following `param` and run `instantiate --sp2k-kondo` followed by `nrg`:

```ini
[param]
symtype=SP2KSU2
band=powerlaw
exponent=0.1
bandrescale=1
Lambda=4
discretization=Z
z=1
Nmax=95
calc0=true
betabar=1.25
keep=2000
keepenergy=10

[extra]
channels=2
spin=1/2
jz=1
```

The DOS per spin and channel integrates to one. `jz` is an energy coupling
to the normalized site-zero orbital, with `jperp=jz` by default. Change
`exponent` to a number between $-1$ and zero for a divergent bath. Run
`--bath-only` with the same exponent and truncation in a separate directory.
The [two-channel benchmark](sp2k-pseudogap.md) gives expected entropy and
susceptibility values for the pseudogap case.

For a tabulated DOS, replace `band=powerlaw` and `exponent` by
`band=asymode`, `dos=rho.dat`, `solpath=.`, and `adapt=false`.
Write two columns of physical energies and densities on a mirrored grid
(one file for all channels). In the calculation directory run `adapt P`,
`adapt N`, then `instantiate --sp2k-kondo` and `nrg`. Use identical
discretization settings when preparing the bath reference. Below the
innermost tabulated frequency, `asymode` holds the corresponding density
constant; resolve the lowest energy under study or use the analytic power
law. With `discretization=Y` the correction of the exchange constants for a
power-law bath depends on the exponent: with
$W=\int_{1/\Lambda}^{1}\omega^r\thinspace d\omega$ and
$\bar E=W^{-1}\int_{1/\Lambda}^{1}\omega^{r+1}\thinspace d\omega$ it is
$A_\Lambda(r)=\ln\Lambda\thinspace\bar E^{1+r}/W$. A tabulated DOS requires
`discretization=Z`, which needs no correction. [Table and mesh conventions](initializer-parameters.md#symplectic-kondo-and-impurity-models)

### Rhombic anisotropy and transverse fields

For arbitrary impurity terms, keep the full $\mathrm{Sp}(2k)$ bath symmetry
and set `symtype=SP2K`. Each sector is labeled only by the bath irrep;
all impurity spin projections can mix. Use the same `param` and
`instantiate --sp2k-kondo` command as above. For example, take `spin=1`,
`anisotropy=0.01`, `E=0.003`, `Bx=0.002` and `B=0.001` to add
$D S_z^2+E(S_x^2-S_y^2)+B_x S_x+B S_z$. With `By` nonzero in this
basis, set `options=COMPLEX` in `[param]`.

If a rotation $R_\alpha=\exp(-i\pi S_\alpha^{\rm tot})$ is conserved,
select `SP2KX4`, `SP2KY4` or `SP2KZ4` to diagonalize its sectors
separately. For example, remove `B` in the preceding example and select
`SP2KX4`: the surviving rotation inverts $S_z$ and $S_y$ and preserves
$B_x S_x$. Conversely `SP2KZ4` allows `B` and the rhombic term, which
changes $M_z$ by two. With no field all three choices are available.
One generator is used at a time: perpendicular $\pi$ rotations anticommute
in half-integer spin representations. The first label is
$r=2M_\alpha\bmod 4$, with eigenvalue $\exp(-i\pi r/2)$; it is not a
magnetization.

An arbitrary additional local term can be supplied as `spinmatrix`. For
$S=1$, `spinmatrix=0 0 0.003 0 0 0 0.003 0 0` in `SP2K` or `SP2KZ4`
is equivalent to `E=0.003` by itself. Use one or the other to avoid
counting the term twice. Matrix rows and columns are ordered from $-S$
to $S$ in the working frame. Its axes $(x',y',z')$ are $(x,y,z)$ for
`SP2K` and `SP2KZ4`, $(-z,y,x)$ for `SP2KX4` and $(z,x,y)$ for
`SP2KY4`. Named couplings always stay in laboratory coordinates. The
initializer rejects a Hamiltonian that connects different rotation sectors.

Use `ops=Sx_imp Sy_imp Sz_imp Qzz_imp Rhombic_imp` to select from the
Cartesian spin components, $S_z^2-S(S+1)/3$ and $S_x^2-S_y^2$. Request
only operators invariant under the selected rotation, and use complex
data for imaginary matrix elements. Their means appear in `custom`;
`specs` with `finite` or `finitemats` computes their correlators.
`td` gives the entropy and heat capacity. It gives no susceptibility, because the
rotation label is not a conserved spin.

### Groups of equivalent channels

Use `SP2KGSU2` for a spin with isotropic exchange $J_g$ to each channel
in group $g$. All channels have the same half-filled flat band. With
$\mathbf s_g$ the sum of the site-zero spin densities in group $g$,
the interaction is $H_{\rm K}=\sum_g J_g\mathbf S\cdot\mathbf s_g$.
For three channels with exchange $J_A$ and two with $J_B$, use:

```ini
[param]
symtype=SP2KGSU2
Lambda=7
z=1
discretization=Y
Nmax=46
calc0=true
betabar=1.25
keepenergy=4.5
keep=2000
safeguard=0.003
fixeps=1e-10
strategy=kept
dumpgroups=false
dumpannotated=60

[extra]
channels=5
groups=3 2
spin=1
exchange=0.404 0.394
```

Run `instantiate --sp2k-kondo` and `nrg`. For the subtraction above repeat with
`instantiate --sp2k-kondo --bath-only` in a separate directory.
The solver adds all five Wilson sites before truncation. The symmetry
is $\mathrm{SU}(2)\times\mathrm{Sp}(6)\times\mathrm{Sp}(4)$, so a spin
multiplicity in `annotated.dat` is followed by three Dynkin labels for A
and two for B. At equal exchange compare physical degeneracies with
`SP2KSU2`: the ten-dimensional fundamental splits into $(6,1)$ and $(1,4)$.
Set `keep` so that both calculations keep the same energy range.
Near equality, a cutoff through a weakly split multiplet can change the
next shell's spectrum by more than the physical splitting. Compare the numbers of kept
multiplets on the first shells for both signs of the perturbation, and vary
`keepenergy` and `safeguard`. `safeguard` keeps nearby
levels together without merging their energies; `fixeps` must remain much
smaller than the splittings being measured.

The example fixes $\bar J=(3J_A+2J_B)/5=0.4$ and $\delta J=J_A-J_B=0.01$.
To vary $\delta J$ at fixed mean, set $J_A=\bar J+2\delta J/5$ and
$J_B=\bar J-3\delta J/5$. With
$E_g=\mathbf{S}\cdot\mathbf{s}_g$ the interaction is

$$
A_{32}=\frac{2E_A-3E_B}{\sqrt{30}},\qquad
H_{\rm K}=\bar J(E_A+E_B)+\sqrt{6/5}\thinspace\delta J A_{32}.
$$

For group-resolved observables add these lines in `[param]` for the
impurity run before generation:

```ini
ops=E_A E_B Channel_imp f0_A f0_B T_imp_A T_imp_B
specs=Channel_imp-Channel_imp
finitemats=true
T=0.001
specgt=T_imp_A-T_imp_A T_imp_B-T_imp_B
gtp=0.4
```

`custom` gives the two exchange derivatives and `Channel_imp` ($A_{32}$).
Multiply `E_A` and `E_B` by the exchange constants of the discretized
Hamiltonian, $A_\Lambda J_A$ and $A_\Lambda J_B$, to obtain the interaction
energies. For two arbitrary groups `Channel_imp` is
$(k_B E_A-k_A E_B)/\sqrt{k_A k_B(k_A+k_B)}$, with $k_A,k_B$ the group sizes.
It is a scalar under the product group, so use `specs`. At equal exchange
its response has the normalization of one component of the `SP2KSU2`
channel tensor. Use `spect` for `S_imp` and `Q_imp` as below.
The [fermion outputs](operator-conventions.md#sp2kgsu2-group-resolved-operators)
are per spin and per channel. The [crossover benchmark](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/SP2K_GROUPS.md)
uses the open chain ends to estimate the low-energy scattering amplitudes.

For a single-ion anisotropy $D S_z^2$, switch to `symtype=SP2KGSZ` and
add, for example, `anisotropy=0.01` in `[extra]`, with the same `groups` and
`exchange`. Each total-spin multiplet
splits into its spin projections: raise `keep` (e.g. to `6000` for
the benchmark) before comparing at fixed `keepenergy`. `Sz_imp` and
`Qzz_imp` replace `S_imp` and `Q_imp`; request their pairs with `specs`.
`E_A`, `E_B`, `Channel_imp` and the group scattering probes remain available.

### Longitudinal impurity response

For `SP2KSZ`, add the following to `[param]` **before** running `instantiate --sp2k-kondo`:

```ini
ops=Sz_imp Qzz_imp
specs=Sz_imp-Sz_imp Qzz_imp-Qzz_imp
finite=true
T=0.001
savebins=true
broaden=false
```

`Sz_imp` measures the impurity spin projection, and `Qzz_imp` measures $Q_{zz}=S_z^2-S(S+1)/3$.
Set `B` in `[extra]` for a longitudinal field in the same energy units as `jz`.
`Qzz_imp` cannot be obtained from the truncated matrix of $S_z$, because the square
of this matrix lacks the discarded intermediate states.
The columns in `custom` give the shell expectation values. To save their reduced
matrices in `raw.h5`, use `h5raw=true`, `h5all=true`, and `h5ops=true`.
Omit `ops` and `specs` in the bath-only reference.

With `finite=true` the solver writes the two local commutator spectra
at the physical temperature `T`. With the positive absorptive convention
$\chi''=-\operatorname{Im}\chi^R$, the signed bin weights represent $\chi''/\pi$.
See [output normalization and the elastic contribution](operator-conventions.md#sp2ksz-longitudinal-response).
For the full-density-matrix (FDM) commutator spectrum, replace `finite=true`
with `fdm=true`; use `fdmmats=true` for Matsubara frequencies. `fdmgt=true`
also saves the greater correlator, whose integrated weight includes elastic
transitions. The spectra can be calculated with a field `B` and with exchange anisotropy.

### Spin and quadrupole tensors at isotropy

With `symtype=SP2KSU2`, `jz=jperp`, and `anisotropy=D4=B=0`, use

```ini
ops=S_imp Q_imp
spect=S_imp-S_imp Q_imp-Q_imp
finite=true
T=0.001
savebins=true
broaden=false
```

`S_imp` (rank 1) and `Q_imp` (rank 2) resolve transitions between total-spin
multiplets. Their longitudinal components are $S_z$ and $Q_{zz}$, so the
two spectra can be compared directly with the corresponding `SP2KSZ` results.
For $S=1/2$ the quadrupole vanishes identically.
Use `finitemats=true` for the forward Matsubara calculation. The tensor
[matrix elements](operator-conventions.md#sp2ksu2-spin-tensors) are also available
with `h5raw=true`, `h5all=true`, and `h5ops=true`.

### Boundary perturbations at isotropy

The matrix elements of a perturbation show whether it is relevant at a fixed point. Keep the Hamiltonian isotropic
and calculate the perturbations as irreducible tensors, e.g. with
this `param` for the overscreened five-channel spin-one Kondo model:

```ini
[param]
symtype=SP2KSU2
band=flat
Lambda=7
z=1
discretization=Y
Nmax=63
calc0=true
keep=2000
keepenergy=6.5
fixeps=1e-10
safeguard=1e-8
diag=dsyevd
ops=S_imp Q_imp X_imp Channel_imp Potential_0
h5raw=true
h5all=true
h5ops=true

[extra]
channels=5
spin=1
jz=0.4
```

Run `instantiate --sp2k-kondo` and `nrg`. The table gives one component
of each tensor and the continuum boundary dimensions for this fixed point.
Here $f_{0i}$ is the spinor on site zero of channel $i$,
$\mathbf s_{0i}=f_{0i}^\dagger\boldsymbol\sigma f_{0i}/2$,
$\mathbf s_0=\sum_i\mathbf s_{0i}$ and $n_0=\sum_i f_{0i}^\dagger f_{0i}$.

| Operator | Component | Spin rank | Bath irrep | $x$ |
| --- | --- | ---: | --- | ---: |
| `S_imp` | $S_z$ | 1 | singlet | $2/7$ |
| `Q_imp` | $Q=S_z^2-S(S+1)/3$ | 2 | singlet | $6/7$ |
| `X_imp` | $X=S_z s_0^z-\mathbf S\cdot\mathbf s_0/3$ | 2 | singlet | $6/7$ |
| `Channel_imp` | $A=\mathbf S\cdot(\mathbf s_{01}-\mathbf s_{02})/\sqrt{2}$ | 0 | $\omega_2$ | $5/7$ |
| `Potential_0` | $(n_0-k)/(2\sqrt{k})$ | 0 | $2\omega_1$ | $1$ |

`Channel_imp` requires $k\ge 2$. The antisymmetric product of two Nambu
fundamentals contains a symplectic singlet and a traceless part $\omega_2$.
At $k=5$ the fundamental branches into $\mathbf 5_{+1}\oplus\overline{\mathbf 5}_{-1}$
under channel SU(5) and charge U(1). Removing the singlet leaves

$$
\mathbf{44}=\mathbf{24} _{0}\oplus\mathbf{10} _{+2}\oplus\overline{\mathbf{10}} _{-2}.
$$

The neutral exchange difference $A$ and the composite pair

$$
P^\dagger=\frac12\sum_{a=x,y,z}S^a f_{01}^\dagger
\sigma^a i\sigma_y(f_{02}^\dagger)^T
$$

are equally normalized components of this one spin-singlet tensor. In an
invariant ensemble the two-point function is proportional to the identity
in component space. Thus `Channel_imp-Channel_imp` gives both the $A,A$
and $P,P^\dagger$ responses, with no factor of 44. A Hermitian pairing
source with the same normalization couples to $(P^\dagger+P)/\sqrt{2}$.
For $S=1$ the infinite-temperature weights are
$\langle A^2\rangle=\langle P P^\dagger\rangle=1/4$.
The $\mathrm{Sp}(10)_1$ primary has $x=C_2(\omega_2)/(5+2)=5/7$.
At zero temperature $\chi''(\omega)\propto\omega^{2x-1}=\omega^{3/7}$ for $\omega>0$:
the static susceptibility is infrared finite although the perturbation is relevant.

For dynamical responses, add e.g. `spect=Channel_imp-Channel_imp Q_imp-X_imp`,
`finitemats=true` and `T=0.001` to `[param]`. For the matrix-element flow
alone, use the [analysis script](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/sp2k_boundary.py)
with Python 3.10 or later, NumPy and h5py. From the repository root, for
a calculation in `run/`:

```sh
python3 -B test/scientific/sp2k_boundary.py run/raw.h5 S_imp Q_imp X_imp Channel_imp Potential_0 --out run/analysis
python3 -B test/scientific/sp2k_boundary.py run/raw.h5 Channel_imp --dimension 0.7142857142857143 --coupling 1e-6 --out run/channel
```

The first command fits the rms matrix element $M_N$ within the lowest
multiplets and resolves individual [projector transitions](operator-conventions.md#general-symplectic-tensors).
For this mesh $D_{N+2}=D_N/\Lambda$, where $D_N$ is the Wilson scale.
Once the rescaled levels are stationary, $M_N\propto D_N^x$ gives
$x_{\rm eff}(N)=-\ln(M_{N+2}/M_N)/\ln\Lambda$. Check both parities and
vary `--window` (last 16 shells by default), `--emax` (default $1.9$ in
shell units), `keepenergy` and `Lambda`. Repeated projection can shift
the fitted exponent even when the levels and slopes have converged.

The second command estimates the crossover due to $g A$, i.e. shifts
$\pm g/\sqrt{2}$ of the first two channel exchanges. For a known relevant
dimension $x$, match the fitted rms matrix element at the geometric mean
scale of each parity's fit:

$$
T^*\sim D_{\rm ref}
\left(\frac{\lvert g\rvert M_{\rm ref}}{D_{\rm ref}}\right)^{1/(1-x)}.
$$

The amplitude depends on the energy window and operator normalization.
Fit the slope without `--dimension` to test the scaling: a fitted exponent slightly below one for the
marginal potential current does not establish a crossover.
The [five-channel benchmark](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/SP2K_BOUNDARY.md)
also tests the field and single-ion estimates against `SP2KSZ` splittings
and uses the mixed $Q,X$ response to predict where single-ion and exchange
anisotropy cancel to linear order.

### Single-particle scattering

For `SP2KSU2`, the local creation operator `f0` and the composite fermion
`T_imp` on site zero transform identically. For one channel and spin up,

$$
F^\dagger_\uparrow=[H_{\rm K},f^\dagger_{0\uparrow}]
=\frac{J_0}{2}(S_z f^\dagger_{0\uparrow}+S^+ f^\dagger_{0\downarrow}).
$$

Here $J_0=A_\Lambda J$ is the exchange in the discretized Hamiltonian.
At zero field the static spin expectation vanishes. The equation of motion
then gives the electron T-matrix as the retarded Green function of $F_\uparrow$.
Add the following to `[param]` before generating `data`:

```ini
ops=f0 T_imp
specd=T_imp-T_imp
finite=true
T=0.001
savebins=true
broaden=false
specgt=f0-f0 T_imp-T_imp
gtp=0.5
```

`specd` gives the [T-matrix spectrum](operator-conventions.md#sp2ksu2-fermions)
per spin and channel. `specgt` gives the thermally averaged spectral densities
at successive shell temperatures without broadening. In the continuum,
$\mathcal S^{(1)}=1-2\pi i\rho\mathcal T^R(0)$ with $\rho$ the free local
density of states per spin and channel. At particle-hole symmetry this reduces
to $1-2\pi^2\rho A_F(0)$. With `discretization=Y` use the density of states of the
discretized band, $\rho_\Lambda=\rho/A_\Lambda$, together with this `T_imp`.

Repeated truncation can cause the directly propagated `specgt` weights to
drift even after the levels have converged. The
[scattering benchmark](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/SP2K_SCATTERING.md)
reconstructs the low-energy matrix elements from the open chain end and
checks the normalization, both shell parities, the cutoff and the discretization.
For overscreened spins its `--higher-cutoff` option also compares a
[ratio estimator](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/SP2K_NORMALIZATION.md)
using free and unitary reference chains. Check the sum of the normalized
weights alongside the ratio: a common scale error cancels in the ratio.

To study the [approach to the fixed point](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/SP2K_SCALING.md),
compare shells $N$ and $N+2$ at fixed spin to remove the parity-dependent
plateau. For complementary spins compare the rescaled levels at $N$ and $N-1$.

## Examples In The Test Suite

| Directory | Problem |
| --- | --- |
| `test/c++sym_conventions/conv_3ch_*` | three clean channels with a particle-hole asymmetric bath, several symmetry types |
| `test/c++sym_conventions/conv_spinresolved_3ch_*` | Anderson impurity coupled to one of three channels, `QSZ` and `QSZTZ` |
| `test/c++sym_conventions/conv_pairing_2ch_*` | two superconducting channels with different complex gaps |
| `test/c++sym_conventions/conv_substeps_2ch_*` | two-channel Anderson model with interleaved diagonalization, several symmetry types |
| `test/c++sym_conventions/conv_substeps_sc_2ch_*` | the same with superconducting baths |
| `test/c++sym_conventions/conv_polarized_substeps_2ch_*` | interleaved diagonalization with `polarized=true`, compared with ordinary NRG |
| `test/c++sym_conventions/conv_rungs_*` | two channels with channel-mixing terms |
