# Magnetic Anisotropy

Magnetic impurities with spin $S \geq 1$ on surfaces have single-ion anisotropy, which splits the spin multiplet and competes with
the Kondo screening. The built-in Kondo model
(`model=KONDO`) couples an impurity spin $\mathbf{S}$ of size `spin` to the spin density of the first site of the
Wilson chain, $J\thinspace \mathbf{S}\cdot\mathbf{s}_0$. The parameter `variant` adds the anisotropy.

## Variants

Set `spin` in `[extra]` for every variant. `ANISONEW`, `ANISO` and `FIELDX`
add terms to the default Hamiltonian, so they also need `Jkondo` and `B`.
“Both” means `nrginit++` and `nrginit`.

| `variant` | Impurity terms | Parameters (`[extra]`) | Initializer |
| --- | --- | --- | --- |
| omitted | $J\thinspace\mathbf{S}\cdot\mathbf{s}_0 + B S_z$ | `Jkondo`, `B` | Both |
| `ANISONEW` | $+\thinspace D S_z^2 + E (S_x^2 - S_y^2)$ | `anD`, `anE` | Both |
| `ANISO` | $-\thinspace D S_z^2 - \tfrac{B_2}{2}(S_+^2+S_-^2) - \tfrac{B_4}{2}(S_+^4+S_-^4)$ | `anD`, `anB2`, `anB4` | `nrginit` |
| `XXZANISONEW` | $J_z S_z s_{0z} + \tfrac{J_\perp}{2}(S_+ s_{0-} + S_- s_{0+}) + B S_z + D S_z^2 + E(S_x^2-S_y^2)$ | `JkondoZ`, `JkondoP`, `B`, `anD`, `anE` | `nrginit` |
| `GENERAL` | $J_z$, $J_\perp$ exchange $+ D S_z^2 + E(S_x^2-S_y^2) + B_x S_x + B_y S_y + B_z S_z$ | `JkondoZ`, `JkondoP`, `anD`, `anE`, `Bx`, `By`, `Bz` | `nrginit` |
| `FIELDX` | $+\thinspace B_x S_x$ | `Bx` | `nrginit` |
| `FIELDXYZ` | $J\thinspace\mathbf{S}\cdot\mathbf{s}_0 + B_x S_x + B_y S_y + B_z S_z$ | `Jkondo`, `Bx`, `By`, `Bz` | Both |

> **Warning.** $D$ has opposite signs in `ANISO` and in the other variants. An easy axis along $z$ corresponds to $D>0$ in `ANISO` and to
> $D<0$ in the others.

With `discretization=Y` the exchange constants with the
bath are multiplied by the [correction factor](initializer-parameters.md#correction-factor-of-the-yoshida-discretization) $A_\Lambda$; `C` and `Z` need no correction. Set the physical exchange constants in all cases.

## Symmetry Type

The anisotropy determines which spin quantum number is conserved:

| Terms | Conserved | Normal bath | Superconducting bath |
| --- | --- | --- | --- |
| isotropic exchange only | $\mathbf{S}^2_{\text{tot}}$, $S_z$ | `QS` | `SPSU2` |
| $B_z$, $D$, XXZ exchange | $S_z$ | `QSZ` | `SPU1` |
| $E$ (rhombic), $B_2$, $B_4$ terms, together with the above | $2S_z \bmod 4$ | `QSZ4` | `SPZ4` |
| transverse field $B_x$, $B_y$ | none | `U1` | `P` |

The $S_\pm^2$ and $S_\pm^4$ terms change $2S_z$ by $\pm 4$ and $\pm 8$, so they conserve $2S_z$ modulo 4; see
[Z<sub>4</sub> spin symmetry](symmetry-framework.md#z4-spin-symmetry-spz4-and-qsz4). With `QSZ4` and `SPZ4` the
blocks are about half the size of those of `U1` and `P`, which makes the calculation several times faster.

## Example

Consider a spin-1 impurity with axial and rhombic anisotropy in a superconductor. The rhombic term
leaves only $2S_z \bmod 4$, so use `symtype=SPZ4`. Save this as `param` in a new
directory:

```ini
[extra]
spin=1
Jkondo=0.2
anD=0.05
anE=0.02
B=0.01

[param]
symtype=SPZ4
model=KONDO
variant=ANISONEW
bcsgap=0.1
Lambda=3.0
Nmax=2
keep=200
T=0.05
ops=SZ SZ2 SX2 SY2 SX
spect=SX-SX
fdm=true
fdmexpv=true
```

```sh
nrginit++ && nrg
cat customfdm
head spin_FDM_dens_SX-SX.dat
```

With `Nmax=2`, `keep=200` keeps all $3\times4^3=192$ states.
At $T=0.05$ `customfdm` contains 0.688, 0.845 and 0.467 for `SX2`, `SY2` and `SZ2`. Their sum must equal $S(S+1)=2$ at any
temperature. The value of `SZ2` is below the isotropic $2/3$ because $D>0$. `spin_FDM_dens_SX-SX.dat`
contains the transverse spectral density versus frequency. This short chain
tests the operators; increase `Nmax` and check convergence before
interpreting peak positions. For a normal bath, remove `bcsgap` and use `symtype=QSZ4`.

## Operators

For `model=KONDO`, the symmetry type determines how a spin **response** is requested:

- **Longitudinal:** in `QSZ` or `SPU1`, use `ops=SZ` and `specs=SZ-SZ`. Do not use `specs=SX-SX`
  here: `specs` includes only transitions at constant $S_z$, whereas $S_x$ changes $S_z$
  by one. The spectrum is then zero although the transverse response is not.
- **Transverse:** when $2S_z \bmod 4$ is conserved, use `QSZ4` (normal bath) or `SPZ4` (paired bath),
  `ops=SX`, and `spect=SX-SX` (output `spin_*`). `SX`, `SY`, `SP`, and `SM` transfer two units of
  $2S_z$ modulo four; `SZ`, `SZ2`, `SX2`, and `SY2` are singlets in these symmetries.
- **Transverse field breaking that symmetry:** use `U1` for a normal bath or `P` for a paired bath,
  with `ops=SX` and `specs=SX-SX` (output `corr_*`). Here $S_x$ preserves the conserved charge or parity.

For an isolated spin 1 with `ANISONEW`, the rhombic term mixes the
$S_z=\pm1$ states. The three energies are $0$ and $D\pm\sqrt{E^2+B^2}$,
which reduce to $0$ and $D\pm E$ at zero field. Exchange with the bath can
shift and broaden the transitions visible in $\chi_{xx}(\omega)$.

## Other Anisotropy Terms

For other local Hamiltonians, declare `MAKESPINKET` in a local model
and construct the terms with the spin matrices and `nc`, see
[spin and orbital impurity states](native-models.md#native-spin-and-orbital-impurity-states).
Use `options=COMPLEX` for a complex Hamiltonian
or an observable such as `SY`.
