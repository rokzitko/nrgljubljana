# Boundary operators of the five-channel spin-one Kondo model

The benchmark measures the scaling dimensions of five perturbations of the
overscreened fixed point ($k=5$, $S=1$) and compares them with boundary CFT.
The [operators](../../docs/docs/howto-multichannel.md#boundary-perturbations-at-isotropy)
are the magnetic field (`S_imp`), single-ion anisotropy (`Q_imp`), exchange
anisotropy (`X_imp`), channel anisotropy or composite pairing (`Channel_imp`)
and potential scattering (`Potential_0`). Their matrix elements are calculated
in the isotropic model, without breaking spin SU(2) or $\mathrm{Sp}(10)$.

On the main grid the dimensions are 0.5–1.1% below the CFT values; with
`keepenergy` raised by one, 0.1–0.6%. The spin anisotropies approach the same
scaling field with opposite signs. The crossover scales estimated from the
matrix elements are compared with `SP2KSZ` runs at finite field and anisotropy,
which conserve only the projection of the spin.

## Scaling dimensions

Use five identical half-filled flat bands of half-width one, $J=0.4$ in the
[discretized Hamiltonian](README.md#exchange-constants-in-the-sp2k-reports),
Yoshida discretization, $z=1$ and Wilson sites 0–63. The main grid has
$\Lambda=7$ and `keepenergy=6.5`; `cut` and `high` have `keepenergy` 5.5 and
7.5, and `mesh` has $\Lambda=8$. For each shell let
$P_N$ contain the complete kept multiplets up to excitation energy
$1.9 D_N$, with $D_N=(1+\Lambda^{-1})\Lambda^{(1-N)/2}/2$.
For operators of equal spin rank $L$, symplectic irrep $\mu$ and parity,
the per-component Gram matrix is

$$
G_{AB}(N)=\frac{1}{\dim P_N}
\sum_{a,b\subset P_N}\frac{d_a}{(2L+1)\dim R_\mu}
\sum_\rho\operatorname{Tr}\left[(A^{(\rho)} _{ab})^\dagger B^{(\rho)} _{ab}\right].
$$

Here $a,b$ label projectors on the degenerate levels within irreps, $d_a$ is
the physical dimension of one bra multiplet and $\rho$ labels orthogonal
embeddings. The trace runs over repeated levels. It removes the arbitrary
choice of eigenvectors within degenerate subspaces. Fit the rms matrix element
$\sqrt{G_{AA}}=C_A D_N^{x_A}$ in log coordinates on shells 48–63,
separately for each parity. Neither the slope nor the intercept is fixed.
The table gives the mean of the two slopes.

| Grid | Field | Single ion | Exchange anisotropy | Channel / pair | Potential |
| --- | ---: | ---: | ---: | ---: | ---: |
| CFT | 2/7 | 6/7 | 6/7 | 5/7 | 1 |
| main | 0.2840547 | 0.8500739 | 0.8500739 | 0.7106232 | 0.9888471 |
| cut | 0.2838020 | 0.8458763 | 0.8458763 | 0.7061349 | 0.9850359 |
| mesh | 0.2841628 | 0.8502888 | 0.8502888 | 0.7097998 | 0.9903433 |
| high | 0.2852500 | 0.8543864 | 0.8543864 | 0.7134323 | 0.9940462 |

The spin-one double fusion allows $j=1,2$ with $x=j(j+1)/7$.
The spin singlet in $\omega_2$ has $x=5/7$; the adjoint potential is a
current in the identity tower, with $x=1$. See
[Affleck et al.](https://doi.org/10.1103/PhysRevB.45.7918) for spin
anisotropy and the symplectic symmetry, and the
[conformal embedding](https://arxiv.org/abs/2407.12093) for the primary weights;
here the impurity couples to the spin sector. The slope of the marginal
potential shows the error due to finite discretization and repeated projection:
a slope slightly below one is insufficient evidence of relevance.

The next table gives the main-grid slopes for each parity. Drift is the
maximum change of a slope when moving the fit back eight sites, and window the
change when the upper excitation energy of $P_N$ is lowered to $1.5 D_N$.
The last two columns count ordered
projector pairs (both parities) contributing over 1% of the squared norm
throughout the fit and give the largest difference between a pair's
exponent and its parity's rms exponent. The changes with `keepenergy` in the
first table exceed the drift.

| Probe | Even | Odd | Drift | Window | Pairs | Max. difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `S_imp` | 0.2840548 | 0.2840546 | 1.2e-06 | 4e-08 | 18 | 9.3e-07 |
| `Q_imp` | 0.8500743 | 0.8500735 | 4.6e-06 | 9e-07 | 15 | 2.6e-06 |
| `X_imp` | 0.8500743 | 0.8500735 | 4.6e-06 | 9e-07 | 15 | 2.6e-06 |
| `Channel_imp` | 0.7106231 | 0.7106232 | 3.6e-07 | 1.7e-09 | 21 | 3.7e-07 |
| `Potential_0` | 0.9888470 | 0.9888471 | 2.7e-07 | 3.3e-09 | 12 | 1.7e-07 |

The main-grid amplitudes $C_A$ depend on the projector window, shell
parity, `keepenergy` and operator normalization. They refer to energies in
units of the half-bandwidth.

| Probe | Even | Odd |
| --- | ---: | ---: |
| `S_imp` | 2.05324 | 1.72801 |
| `Q_imp` | 11.0278 | 7.63448 |
| `X_imp` | 7.02719 | 4.86489 |
| `Channel_imp` | 0.277358 | 0.245689 |
| `Potential_0` | 0.209935 | 0.196471 |

## Channel anisotropy and composite pairing

The traceless antisymmetric part of the Nambu product contains the
neutral exchange difference $A$ between two channels and the charged composite
pair $P^\dagger$. Under $\mathrm{SU}(5)\times\mathrm{U}(1)$ it branches as
$\mathbf{44}=\mathbf{24} _{0}\oplus\mathbf{10} _{+2}\oplus\overline{\mathbf{10}} _{-2}$.
With the normalization of the operator definitions, the two-point functions
$\langle A(\tau)A(0)\rangle$ and $\langle P(\tau)P^\dagger(0)\rangle$
are identical already at finite chain length. The mixed function of a
neutral and a charged operator vanishes. For the two-channel case see
[Tóth and Zaránd](https://doi.org/10.1103/PhysRevB.78.165130).

For positive frequency at zero temperature, boundary scaling predicts
$\chi''(\omega)\propto\omega^{2x-1}=\omega^{3/7}$. Thus the static
integral of $\chi''/\omega$ converges at the lower limit even though the
coupling grows with eigenvalue $1-x=2/7$. The test uses a discrete line, not a
fit to a broadened spectrum. Track the first transition from the ground
multiplet to $\omega_2$ at the same spin, $3/2$ on even shells and $1$ on odd
shells. Divide its one-component weight $W_N$ by
the initial spin multiplicity when averaging over the ground states.
The table gives the log-log slope of this averaged weight divided by
$\omega_N$ against the physical gap $\omega_N$ on shells 48–63, to be compared
with $3/7=0.4286$.

The table also gives the crossover scale for a perturbation $g A$ with
$g=10^{-6}$. Match the rms matrix element $M$ at the
geometric mean $D_{\rm ref}$ of each parity's fitted scales and use the
continuum exponent,
$T^*=D_{\rm ref}(\lvert g\rvert M/D_{\rm ref})^{7/2}$.
The absolute scale depends on the matching prescription; the variation
across grids shows the sensitivity to accumulated truncation errors.

| Grid | Power, even | Power, odd | $T^*$, even | $T^*$, odd |
| --- | ---: | ---: | ---: | ---: |
| main | 0.4212464 | 0.4212463 | 2.22e-23 | 1.47e-23 |
| cut | 0.4122698 | 0.4122697 | 5.137e-23 | 3.432e-23 |
| mesh | 0.4195996 | 0.4195996 | 2.559e-23 | 1.742e-23 |
| high | 0.4268646 | 0.4268645 | 1.347e-23 | 8.859e-24 |

## Mixing and compensation

Write $\delta J=J_z-J_\perp$, holding $(J_z+2J_\perp)/3=0.4$ fixed.
Then the perturbation, up to a constant, is $D Q+\delta J X$, where
$Q=S_z^2-2/3$ and $X=S_z s_0^z-\mathbf S\cdot\mathbf s_0/3$.
The overlap $r=G_{QX}/\sqrt{G_{QQ}G_{XX}}$ approaches $-1$.
The following table gives the mean and range of $b=G_{QX}/G_{QQ}$
and the largest deviation from antiparallel alignment over shells 48–63.

| Grid | $\Lambda$ | `keepenergy` | Peak kept | $b$ | Range | Max. $\lvert 1+r\rvert$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| main | 7 | 6.5 | 241 | -0.6372253 | 8.8e-11 | 2.2e-16 |
| cut | 7 | 5.5 | 132 | -0.6360733 | 8.8e-11 | 2.2e-16 |
| mesh | 8 | 6.5 | 208 | -0.6254097 | 2e-11 | 4.4e-16 |
| high | 7 | 7.5 | 359 | -0.6373850 | 6e-11 | 4.4e-16 |

The linear compensation condition is $D=-b\thinspace\delta J$. Test it
with $\delta J=10^{-4}$ in `SP2KSZ`, using the main-grid coefficient
rounded to seven decimal places. At shell 21 the signed rescaled axial
splitting changes from -0.0298748 at $D=0$ to 2.55481e-05 on the
predicted line, a suppression by a factor of 1169.
This tests the leading projection at this coupling and cutoff, not the
location of a critical line at finite anisotropy.

## Crossover estimates from the odd-shell ground triplet

For the lowest Sp-singlet states of spin projections $m=-1,0,1$, take
$(E_1-E_{-1})/2$ for the field and $(E_1+E_{-1})/2-E_0$ for the
single-ion term. Measure the onset of splitting when this difference
reaches $0.02 D_N$, within the perturbative regime. The first-order
differences are $B R_S/\sqrt{2}$ and $3D R_Q/\sqrt{10}$, respectively,
in terms of the diagonal triplet reduced elements of the symmetric run.

Fit the coefficient of $g=B,D$ to $C D_N^x$ on odd shells 49–63.
The fitted onset scale, the column "Fit", is
$(\lvert g\rvert C/0.02)^{1/(1-x)}$. The column "Shell" interpolates the
first-order splittings themselves; "Axial" interpolates explicit `SP2KSZ`
runs at finite $g$. Both interpolations are log-log between bracketing odd
shells. The last column compares the fit to the axial result.

| Parameter | $g$ | $C$ | Fit | Shell | Axial | Fit / axial − 1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `B` | 2e-07 | 2.62977 | 4.0063e-07 | 4.0646e-07 | 4.0128e-07 | -0.16% |
| `anisotropy` | 0.0001 | 24.91842 | 9.2667e-07 | 1.1493e-06 | 1.0643e-06 | -12.93% |

The prefactors of these onset scales depend on the chosen
threshold. The single-ion exponent $1/(1-x)=7$ in the continuum makes
this estimate particularly sensitive to amplitude errors. The axial runs
use sites 0–21, `fixeps=1e-13`, `safeguard=1e-4`, and the discretization and
`keepenergy` of the main grid. Truncation can keep different states in a
split multiplet, so the two procedures need not agree exactly.

## Reproduction

Use a Release build with `SYM_MORE=ON`, Python 3.10 or later, NumPy and
h5py. From the repository root:

```sh
cmake --build build --target nrg instantiate --parallel 2
python3 -B test/scientific/benchmark_sp2k_boundary.py --build build --work-root build/sp2k-boundary --higher-cutoff
```

The [script](benchmark_sp2k_boundary.py) keeps the raw runs and writes
this report, `splittings.tsv` and per-grid `flow.tsv`, `transitions.tsv`, `mixing.tsv` and
`fits.tsv`. Add `--analyze` to reuse completed runs. The
[independent exact-diagonalization test](validate_sp2k_boundary.py) checks
energy-resolved weights at site zero and two-channel Matsubara responses
through the first extension of the chain. It constructs the neutral exchange
difference and the charge-two composite pair separately in Fock space. In the
symmetric solver their common response follows from a single reduced tensor.
