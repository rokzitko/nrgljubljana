# Magnetic Anisotropy

Magnetic impurities with spin $S \geq 1$ on surfaces have single-ion anisotropy. The built-in Kondo model
(`model=KONDO`) couples an impurity spin $\mathbf{S}$ of size `spin` to the spin density of the first site of the
Wilson chain, $J\thinspace \mathbf{S}\cdot\mathbf{s}_0$, and the `variant` parameter adds the anisotropy terms.

## Variants

| `variant` | Impurity terms | Parameters (`[extra]`) |
| --- | --- | --- |
| none | $J\thinspace\mathbf{S}\cdot\mathbf{s}_0 + B S_z$ | `spin`, `Jkondo`, `B` |
| `ANISONEW` | $+\thinspace D S_z^2 + E (S_x^2 - S_y^2)$ | `anD`, `anE` |
| `ANISO` | $-\thinspace D S_z^2 - \tfrac{B_2}{2}(S_+^2+S_-^2) - \tfrac{B_4}{2}(S_+^4+S_-^4)$ | `anD`, `anB2`, `anB4` |
| `XXZANISONEW` | $J_z S_z s_{0z} + \tfrac{J_\perp}{2}(S_+ s_{0-} + S_- s_{0+}) + B S_z + D S_z^2 + E(S_x^2-S_y^2)$ (replaces the isotropic exchange) | `JkondoZ`, `JkondoP`, `anD`, `anE` |
| `GENERAL` | $J_z$, $J_\perp$ exchange $+ D S_z^2 + E(S_x^2-S_y^2) + B_x S_x + B_y S_y + B_z S_z$ | `JkondoZ`, `JkondoP`, `anD`, `anE`, `Bx`, `By`, `Bz` |
| `FIELDX` | $+\thinspace B_x S_x$ | `Bx` |
| `FIELDXYZ` | $J\thinspace\mathbf{S}\cdot\mathbf{s}_0 + B_x S_x + B_y S_y + B_z S_z$ | `Bx`, `By`, `Bz` |

Note the opposite sign of $D$ in `ANISO` and `ANISONEW`. Exchange constants are multiplied internally by the
discretization correction factor of the Wilson chain.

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

Spin-1 impurity with axial and rhombic anisotropy in a superconductor, as in
`test/c++sym_conventions/conv_aniso_sc_1ch_SPZ4`:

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
T=0.05
ops=SZ SZ2 SX2 SY2 SX
spect=SX-SX
fdm=true
fdmexpv=true
```

For a normal bath, remove `bcsgap` and use `symtype=QSZ4`. The same problem with `P` and `U1`
(`conv_aniso_sc_1ch_P`, `conv_aniso_1ch_U1`) gives the same results and serves as the reference.

## Operators

For `model=KONDO`, select the symmetry and operator type for the **response** you want:

- **Longitudinal:** in `QSZ` or `SPU1`, use `ops=SZ` and `specs=SZ-SZ`. Do not use `specs=SX-SX`
  here: the singlet block keeps only transitions within the same $S_z$ sector, whereas $S_x$ changes $S_z$
  by one. A vanishing $\langle S_x\rangle$ does not imply a vanishing transverse spectrum.
- **Transverse, with $2S_z \bmod 4$ conserved:** use `QSZ4` (normal bath) or `SPZ4` (paired bath),
  `ops=SX`, and `spect=SX-SX` (output `spin_*`). `SX`, `SY`, `SP`, and `SM` transfer two units of
  $2S_z$ modulo four; `SZ`, `SZ2`, `SX2`, and `SY2` are singlets in these symmetries.
- **Transverse field breaking that symmetry:** use `U1` for a normal bath or `P` for a paired bath,
  with `ops=SX` and `specs=SX-SX` (output `corr_*`). Here $S_x$ preserves the conserved charge or parity.

The dynamical spin susceptibility $\chi_{xx}(\omega)$ of an anisotropic spin shows the excitations between the
anisotropy-split levels (for $S=1$ and $D>0$ the levels are at $0$ and $D \pm E$), broadened and renormalized by
the exchange coupling.

## Native generation

With `nrginit++`, the built-in `KONDO` model supports the default,
`ANISONEW`, and `FIELDXYZ` variants. The spin-1 superconducting
example above uses native `SPZ4` seed generation. For other local
Hamiltonians, declare `MAKESPINKET` in a `.m` model and construct
anisotropy terms using the spin matrices and `nc`. The
`legacy_sigma_trick_kondo`, `legacy_aniso-xz`, and
`legacy_su2_aniso3` fixtures supply examples with axial, transverse,
and mixed-axis terms. Use `options=COMPLEX` for a complex Hamiltonian
or an observable such as `SY`.
[Native spin and orbital impurity states](nrginit-workflow.md#native-spin-and-orbital-impurity-states)
