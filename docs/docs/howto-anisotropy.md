# Magnetic Anisotropy

Magnetic impurities with spin $S \geq 1$ on surfaces have single-ion anisotropy. The built-in Kondo model
(`model=KONDO`) couples an impurity spin $\mathbf{S}$ of size `spin` to the spin density of the first site of the
Wilson chain, $J\thinspace \mathbf{S}\cdot\mathbf{s}_0$, and the `variant` parameter adds the anisotropy terms.

## Variants

Set `spin` in `[extra]` for every variant. `ANISONEW`, `ANISO` and `FIELDX`
add terms to the default Hamiltonian, so also supply `Jkondo` and `B` for
these variants. “Both” means native `nrginit++` and Mathematica `nrginit`.

| `variant` | Impurity terms | Parameters (`[extra]`) | Initializer |
| --- | --- | --- | --- |
| omitted | $J\thinspace\mathbf{S}\cdot\mathbf{s}_0 + B S_z$ | `Jkondo`, `B` | Both |
| `ANISONEW` | $+\thinspace D S_z^2 + E (S_x^2 - S_y^2)$ | `anD`, `anE` | Both |
| `ANISO` | $-\thinspace D S_z^2 - \tfrac{B_2}{2}(S_+^2+S_-^2) - \tfrac{B_4}{2}(S_+^4+S_-^4)$ | `anD`, `anB2`, `anB4` | `nrginit` |
| `XXZANISONEW` | $J_z S_z s_{0z} + \tfrac{J_\perp}{2}(S_+ s_{0-} + S_- s_{0+}) + B S_z + D S_z^2 + E(S_x^2-S_y^2)$ | `JkondoZ`, `JkondoP`, `B`, `anD`, `anE` | `nrginit` |
| `GENERAL` | $J_z$, $J_\perp$ exchange $+ D S_z^2 + E(S_x^2-S_y^2) + B_x S_x + B_y S_y + B_z S_z$ | `JkondoZ`, `JkondoP`, `anD`, `anE`, `Bx`, `By`, `Bz` | `nrginit` |
| `FIELDX` | $+\thinspace B_x S_x$ | `Bx` | `nrginit` |
| `FIELDXYZ` | $J\thinspace\mathbf{S}\cdot\mathbf{s}_0 + B_x S_x + B_y S_y + B_z S_z$ | `Jkondo`, `Bx`, `By`, `Bz` | Both |

Note the opposite sign of $D$ in `ANISO` and `ANISONEW`. With `discretization=Y` the exchange constants with the
bath are multiplied internally by the discretization correction $A_\Lambda$; with `C` and `Z` they are not. See the
[factor for each `Lambda`](sp2k-impurities.md#couplings-to-the-bath-and-the-discretization).

## Symmetry Type

The anisotropy terms decide which spin quantum number survives:

| Terms present | Conserved | Normal bath | Superconducting bath |
| --- | --- | --- | --- |
| isotropic exchange only | $\mathbf{S}^2_{\text{tot}}$, $S_z$ | `QS` | `SPSU2` |
| $B_z$, $D$, XXZ exchange | $S_z$ | `QSZ` | `SPU1` |
| $E$ (rhombic), $B_2$, $B_4$ terms, together with the above | $2S_z \bmod 4$ | `QSZ4` | `SPZ4` |
| transverse field $B_x$, $B_y$ | none | `U1` | `P` |

The $S_\pm^2$ and $S_\pm^4$ terms change $2S_z$ by $\pm 4$ and $\pm 8$, so they conserve $2S_z$ modulo 4; see
[Z<sub>4</sub> spin symmetry](symmetry-framework.md#z4-spin-symmetry-spz4-and-qsz4). With `QSZ4` and `SPZ4` the
blocks are about half the size of those of `U1` and `P`, which makes the calculation several times faster.

## Example

For a spin-1 impurity with axial and rhombic anisotropy in a superconductor,
use `symtype=SPZ4`. Save this as `param` in a new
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

With `Nmax=2`, `keep=200` retains all $3\times4^3=192$ states.
In `customfdm`, add the entries under `SX2`, `SY2` and `SZ2`. At any
temperature their sum must equal $S(S+1)=2$. `spin_FDM_dens_SX-SX.dat`
contains the transverse spectral density versus frequency. This short chain
checks the operators; increase the chain length and check convergence before
interpreting peak positions. For a normal bath, remove `bcsgap` and use `symtype=QSZ4`.

## Operators

For `model=KONDO`, select the symmetry and operator type for the **response** you want:

- **Longitudinal:** in `QSZ` or `SPU1`, use `ops=SZ` and `specs=SZ-SZ`. Do not use `specs=SX-SX`
  here: the singlet block keeps only transitions within the same $S_z$ sector, whereas $S_x$ changes $S_z$
  by one. A vanishing $\langle S_x\rangle$ does not imply a vanishing transverse spectrum.
- **Transverse:** when $2S_z \bmod 4$ is conserved, use `QSZ4` (normal bath) or `SPZ4` (paired bath),
  `ops=SX`, and `spect=SX-SX` (output `spin_*`). `SX`, `SY`, `SP`, and `SM` transfer two units of
  $2S_z$ modulo four; `SZ`, `SZ2`, `SX2`, and `SY2` are singlets in these symmetries.
- **Transverse field breaking that symmetry:** use `U1` for a normal bath or `P` for a paired bath,
  with `ops=SX` and `specs=SX-SX` (output `corr_*`). Here $S_x$ preserves the conserved charge or parity.

For an isolated spin 1 with `ANISONEW`, the rhombic term mixes the
$S_z=\pm1$ states. The three energies are $0$ and $D\pm\sqrt{E^2+B^2}$,
which reduce to $0$ and $D\pm E$ at zero field. Exchange with the bath can
shift and broaden the transitions visible in $\chi_{xx}(\omega)$.

## Native generation

For other local Hamiltonians, declare `MAKESPINKET` in a `.m` model
and construct anisotropy terms using the spin matrices and `nc`.
Use `options=COMPLEX` for a complex Hamiltonian
or an observable such as `SY`.
[Native spin and orbital impurity states](native-models.md#native-spin-and-orbital-impurity-states)
