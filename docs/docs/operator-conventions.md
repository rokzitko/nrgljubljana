# Operator Conventions By Symmetry

The normalization of a correlator depends on the tensor rank of its operators
in the selected symmetry type. This page gives the conventions for spin, orbital and symplectic
operators. The [operator order and the sign of the spectral weight](output-formats.md#operator-order-and-spectral-sign)
are common to all symmetry types.

## Spin operators in QS, QSZ and U1

The operator and the parameter for the same spin susceptibility depend on the symmetry type. For a Hamiltonian with spin rotation symmetry:

| Symmetry types | Operator | Parameter | Result |
| --- | --- | --- | --- |
| QS, SPSU2, ISO | triplet `sigma_d` | `spect`, `specchit` | one Cartesian component, $\chi_{zz}$ |
| QSZ, SPU1, U1, … | singlet `SZd` | `specs`, `specchit` | $\chi_{zz}$ |
| QSZ, SPU1, QSZ4, SPZ4 | triplet `SPd` | `spect`, `specchit` | response of $S_+=S_x+iS_y$, **twice** $\chi_{zz}$ |
| U1, NONE, P, SU2, DBLSU2 | singlet `SPd` | `specs`, `specchit` | the same |

Example: `specchit` for an Anderson impurity at $T=0.35$ gives $T\chi=0.1538$ for `sigma_d-sigma_d` in `QS` and for `SZd-SZd` in `QSZ` and `U1`, and 0.3076 for
`SPd-SPd`. The spectra of `spect` have the prefix `spin`, those of `specs` the prefix `corr`.

## Multiplicity factors of the responses

With total spin symmetry, `spect` and `specchit` of a triplet declared with `mtTripletOp` give the response of one Cartesian component, e.g. $\chi_{zz}$,
not the sum over three directions. The solver sums over all states of the multiplets, as in the partition function;
do not multiply the results by a further factor. The weight of each product of reduced matrix elements is

| Response | Symmetry types | Weight |
| --- | --- | --- |
| Spin triplet | `QS`, `SPSU2`, `QSLR`, `SPSU2LR`, `QSTZ` | $(2S_{\rm bra}+1)/3$ |
| Spin triplet | `QST` | $(2T+1)(2S_{\rm bra}+1)/3$ |
| Spin triplet that is an isospin singlet | `ISO`, `ISO2`, `ISOLR`, `ISO2LR` | $(2I+1)(2S_{\rm bra}+1)/3$ |
| Spin triplet that is an isospin singlet | `ISOSZ`, `ISOSZLR`, whose blocks resolve the spin projections | $2I+1$ |
| Spin triplet | `QSZ`, `QSZLR`, `SPU1`, `SPU1LR`, `QSZ4`, `SPZ4`, `QSZTZ` | $1$ |
| Orbital triplet | `QST` | $(2S+1)(2T_{\rm bra}+1)/3$ |

Mirror parity carries no multiplicity.

## QSZTZ transverse spin

`data` contains a `t` block for each requested [ladder operator](nrginit-legacy.md#transverse-spin-operators).
Within each block, bra and ket have equal `Q` and `Tz`. Their `2*Sz`
difference is `+2` for the raising operator and `-2` for the lowering operator.

`spin_FDM_dens_SpLoc-SpLoc.bin` uses the matrix elements of $S_+$ acting on
the ket. This is the spectrum of the commutator $[S_-,S_+]$: the sum of its **signed bin
weights** is $-2\langle S_z\rangle$ of the local spin (`SzLoc`) in the complete-basis limit. The sum for `SmLoc-SmLoc`
is $+2\langle S_z\rangle$. In a spin-rotation-invariant ensemble each transverse
spectrum is twice the longitudinal spectrum of one component.

## QST Orbital Triplets

The `orbspin` response is that of a single Cartesian orbital component if the
operator is [declared](nrginit-legacy.md#qst-orbital-triplet-operators) with the usual spherical components of a vector in
`mtOrbTripletOp`.

## SP2KSZ longitudinal response

`corr_FT_dens_Sz_imp-Sz_imp.bin` and `corr_FT_dens_Qzz_imp-Qzz_imp.bin` contain
the unbroadened **commutator** weights, patched from the shells, for the impurity spin and
quadrupole $Q_{zz}=S_z^2-S(S+1)/3$. A transition between states of equal energy has no commutator weight. To
check an equal-time sum rule on a complete shell, use its operator matrices:
sum $p_i|\langle j|O|i\rangle|^2$ over **all** $i,j$, including equal-energy
pairs, multiplying each reduced block by the dimension of its irreducible representation (irrep) of the bath. Here $p_i$
is the probability per physical state. At spin isotropy and zero field, write
$c=S(S+1)$. The sums are $c/3$ for $S_z$ and $c(4c-3)/45$ for $Q_{zz}$,
even for a decoupled spin whose dissipative response vanishes. For $S=1$
these weights are $2/3$ and $2/9$.

`fdm=true` writes `corr_FDM_dens_<pair>.bin` with the same commutator sign.
With `fdmgt=true`, the bin sum of `corr_FDMgt_dens_<pair>.bin` includes
elastic weight (zero frequency enters the lowest bin on the default log
mesh). For either autocorrelator it gives the full equal-time weight when
all states are kept and no bins are discarded. `fdmmats=true` writes
`corr_FDMmats_dens_<pair>.dat`; the zero-frequency value includes the
equal-energy term.

## SP2KSU2 spin tensors

`spin_FT_dens_S_imp-S_imp.bin` and `spin_FT_dens_Q_imp-Q_imp.bin` have the
normalization of **one** spin component, $S_z$ and $Q_{zz}$, respectively.
For $S=1/2$ the quadrupole spectrum is zero and there are no `Q_imp` matrix blocks.
The exchange anisotropy `X_imp` uses the same rank-2 convention as `Q_imp`.
For a tensor of rank $k$, the matrices $R_{JK}$ under `t/S_imp`,
`quint/Q_imp` or `quint/X_imp` in each shell of `raw.h5` use

$$
\langle J M|T_q^{(k)}|K M'\rangle
=\langle K M'; k q|J M\rangle R_{JK}.
$$

The bath irrep is unchanged. For fixed $q$, summing the squared physical
matrix elements over both spin projections gives
$(2J+1)|R_{JK}|^2/(2k+1)$ per bath partner. Multiply by the bath irrep
dimension for a physical transition strength, and sum over all states in
each degenerate energy level when comparing different symmetry bases.

## SP2KSU2 fermions

`f0` creates an electron at site zero. `T_imp` is the [exchange
vertex](howto-multichannel.md#single-particle-scattering) including $J_0/2$,
where $J_0=A_\Lambda J$ is the [exchange in the discretized
Hamiltonian](sp2k-impurities.md#couplings-to-the-bath-and-the-discretization).
For each operator pair, `spec_FT_dens_<pair>.bin` contains the unbroadened weights per
spin and channel, and `spec_FTmats_dens_<pair>.dat` the
fermionic Matsubara Green function. The first operator is conjugated.
For `T_imp-T_imp` the density is $A_F=-\operatorname{Im}\mathcal T^R/\pi$,
in the unit of energy. The `f0-f0` density is in the inverse unit of energy.
`gt_GT_dens_<pair>.dat` gives the kept-state integral against
the negative derivative of the Fermi function at each transport temperature.

The reduced matrices under `d/f0` and `d/T_imp` in `raw.h5` multiply the
spin-doublet and bath-fundamental Clebsch–Gordan coefficients. The trace
factor for one component is the full bra multiplet dimension divided by
$4k$, the product of the spin and Nambu tensor dimensions.

## SP2KGSU2 group-resolved operators

`params/sp_groups` in `raw.h5` stores the ordered group sizes. After the
spin multiplicity, split the sector labels into Dynkin tuples of these
lengths. The physical degeneracy is $d=(2J+1)\prod_g\dim R_g$.
`E_A`, `E_B`, … are dimensionless exchange derivatives and `Channel_imp`
is the [normalized channel imbalance](howto-multichannel.md#groups-of-equivalent-channels).
They use `custom`, `s` and the `corr` spectral prefix. `S_imp` and `Q_imp`
use the spin conventions above.

The fermions `f0_A`, `T_imp_A`, … use `tensor/<name>/0/<bra>/<ket>/matrix`.
Their `labels` contain `1 -1`, then the fundamental weight in the active
group and zeros elsewhere, padded to six coordinates. The trace factor
is $d_{\rm bra}/(4k_g)$ for a group of $k_g$ channels. The vertex includes
$A_\Lambda J_g/2$. For example, `gt_GT_dens_T_imp_B-T_imp_B.dat` gives the thermal
integral for one spin and one channel of group B. `specd` uses the
same file names and units as for `SP2KSU2`, with the group suffix on
each operator. `dump_f=true` prints one chain end per group in input
order (`i=0`, `i=1`, …, `j=0`).

`SP2KGSZ` uses the same group order. Its first sector label is $2S_z+1$
and its multiplicity is $\prod_g\dim R_g$. `Sz_imp` and `Qzz_imp` are
scalars under the axial symmetry (`s`, `corr`). Each group fermion and
chain end has $2\Delta S_z=+1$; `specd` and `specgt` give the spin-up
electron or vertex per channel, with the same file names as above.
The component trace factor is $d_{\rm bra}/(2k_g)$. With $B=0$ the two spin
responses agree by spin reversal.

## General symplectic tensors

For [reduced impurity models](sp2k-impurities.md), `ops` selects named
tensors. Hermitian scalars use `s` and contribute to `custom`. Hermitian
spin vectors and quadrupoles with trivial symplectic irrep use `t` and
`quint` in `SP2KSU2`; odd spin doublets in the fundamental use `d`.
For `SP2KSZ` the spin label is the chosen component, so an even Hermitian
longitudinal tensor with trivial symplectic irrep uses `s`.

Other operators use `tensor/<name>` in each shell of `raw.h5` with
`h5raw=true`, `h5all=true`, `h5ops=true`. `labels` stores $2L$ (or $2q$
for `SP2KSZ`), parity and the six orthogonal highest-weight coordinates
with trailing zeros. The matrices at `<copy>/<bra>/<ket>/matrix` use
zero-based outer copies. For one physical component, multiply each
reduced product $A_\rho^* B_\rho$ by
$d_{\rm bra}/[(2L+1)\dim R_\mu]$ and sum over $\rho$.
Here $d_{\rm bra}$ includes both spin and symplectic degeneracy. For
`SP2KSZ` omit the factor $2L+1$. The prefixes for `specs`, `spect` and
`specd` are `corr`, `spin` and `spec`, respectively. The `spin` prefix
also covers purely symplectic responses.

For the [fundamental Kondo moment](sp2k-impurities.md#fundamental-symplectic-kondo-impurity),
`spin_FTmats_dens_G_imp-G_imp.dat` and `spin_FTmats_dens_C_imp-C_imp.dat`
give the generator and complementary responses per component, normalized
to $\operatorname{tr}(O^\dagger O)=1/2$ on the $2k$ impurity states.
The first sector label `SS` means $2I+1$ for charge isospin here;
`<Sz^2>` and `Tchi_z` in `td` correspond to $\langle I_z^2\rangle$.
`spec_FTmats_dens_T_imp-T_imp.dat` includes the factor $(A_\Lambda J_{\rm Sp})^2$.

For the [Anderson–Hund impurity](sp2k-impurities.md#multiorbital-andersonhund-impurity),
`S2_imp` is the dimensionless mean of the squared total impurity spin in
`custom`. `spec_FTmats_dens_d-d.dat` is per spin and orbital;
`spin_FTmats_dens_Orb_imp-Orb_imp.dat` uses $(n_{d1}-n_{d2})/2$
without summing over orbital generators.

For the [isotropic Kondo probes](howto-multichannel.md#boundary-perturbations-at-isotropy),
`tensor/Channel_imp` and `tensor/Potential_0` have spin rank zero and bath
dimensions $(k-1)(2k+1)$ and $k(2k+1)$, respectively. Their `spect`
responses are per component, including the neutral channel difference
or equivalently one normalized charged pair for `Channel_imp`.

### Files of the boundary analysis

The [boundary analysis](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/sp2k_boundary.py)
reads shells 1 through `Nmax` after the seed. It divides `absenergy_zero`
by `stats/<N>/energyscale` and groups adjacent levels within $10^{-9}$
in shell units inside each invariant. The selected energy window must
lie within the kept states. Complex blocks include `matrix-imag`.
The script writes four tab-separated files to `--out`:

- `transitions.tsv`: shell, operator, bra and ket projectors, their
  excitation energies in shell units and the summed squared matrix
  element per component, including the trace factor above. A projector
  `invariant:i-j` spans zero-based rows $i$ through $j-1$.
- `flow.tsv`: physical shell scale, number of physical states selected,
  rms matrix element and local exponent from the preceding same-parity
  shell. The squared rms is the sum of all transition weights divided by
  the state count. An undefined slope is `nan`.
- `mixing.tsv`: for each pair with matching labels and parity, the real
  and imaginary parts of the projected trace $G_{AB}$ per state,
  $G_{AB}/\sqrt{G_{AA}G_{BB}}$ and $G_{AB}/G_{AA}$. The first operator
  is conjugated. Ratios with vanishing denominator are `nan`.
- `fits.tsv`: separate even and odd log-log fits to the rms and to the
  square roots of individual weights contributing over 1% of the total
  on every fitted shell. Columns include the exponent, amplitude at unit
  energy, maximum absolute log residual and maximum level drift relative
  to the last shell of that parity.

The projected trace includes elastic matrix elements. For a scalar with
an identity contribution the rms can therefore approach a constant. Use
inelastic transitions to study the fluctuating part in that case.
