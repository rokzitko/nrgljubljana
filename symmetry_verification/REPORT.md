# Independent verification of NRG symmetries against exact diagonalization

**38 of 38 registered symmetry types passed the finite-chain checks.** 156 of 156 runs passed.
These runs compared 248,832 many-body states in 18,584 shell-resolved sectors,
counting repeated energies and all multiplet components. They also compared
**1,248 Matsubara values** and **359,736 signed spectral bins**.

Maximum absolute errors: energies **1.04e-14**,
thermodynamics **5.06e-14**, local means **2.66e-15**,
Matsubara values **7.37e-13**, bin weights **3.21e-13**.

## Independently checked observables

**38/38 symmetries passed all four checks:** shell thermodynamics, a local
expectation value, a Matsubara correlator and real-frequency spectral weights. Each
requires agreement with independent ED in both real and complex arithmetic.

- **Shell moments:** in addition to the columns shown, every `td` comparison includes
  temperature, both scaled energy moments, heat capacity, free energy and entropy.
  Numbered charges refer to entire channels. $T\chi_z$ is the variance of total $S_z$.
- **Local means:** 36 direct `custom` comparisons and 2 derived from spin tensors.
  At site zero, $n_a$ counts particles in orbital $a$, $q_a=n_a-1$ for spinful orbitals,
  $Q_0=\sum_a q_a$, and $s_0^z$ sums the electron spin over channels. Brackets are implicit.
- **Both axes:** the operator shown is tested at imaginary frequencies and on the signed
  real-frequency grid. FDM denotes the full density matrix method; FT denotes finite-temperature
  NRG from the final shell. The operator is the local $O$ except for `SP2KSU2` and `SP2KGSU2`.

The last four columns come from separate calculations (15/15 CTests passed).
Only comparisons against ED or analytic results are listed. Saved-output regressions,
agreement between symmetries and convergence tests are excluded. A dash means no
additional check in this run.

| Symmetry | Extra `td` moments | Local $O$ | Both axes | Other static or operator checks | Other Matsubara | Other real $\omega$ | Quench |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `QS` | $S_z^2$, $Q$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | FDM $1,n_d,D_d$; Curie, dimer | $G_d$ | — | $n_d,D_d$; work, echo; $A_d$ |
| `QSZ` | $S_z^2$, $S_z$, $Q$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | FDM $1,n_d,D_d$; axial traces, weights | $G_{d\sigma}$ | — | $n_d,D_d,S_d^z$; $A_{d\sigma}$ |
| `ISO` | $S_z^2$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `ISO2` | $S_z^2$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `ISOSZ` | $S_z^2$, $S_z$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `SP2KSU2` | $S_z^2$, $T\chi_z$ | $S_{\rm imp}^z s_0^z$ | FT $S_{\rm imp}^z$ | ED $k=1,\ldots,6$; tensor weights | ranks 1, 2; electron, T-matrix | ranks 1, 2; electron, T-matrix | — |
| `SP2KGSU2` | $S_z^2$, $T\chi_z$ | $S_{\rm imp}^z\sum_a(J_a/J_0)s_{0a}^z$ | FT $S_{\rm imp}^z$ | ED, groups 3+2 to 1+1; transport integrals | $S,Q,E_g$; electron | — | — |
| `SP2KGSZ` | $S_z$, $S_z^2$, $T\chi_z$ | $S_{\rm imp}^z$ | FT $O$ | ED, groups 3+2 to 1+1; transport integrals | $S,Q,E_g$; electron | — | — |
| `SP2KSZ` | $S_z$, $S_z^2$, $T\chi_z$ | $S_{\rm imp}^z$ | FDM $O$ | ED $k=1,\ldots,6$; axial means, traces, weights | $S_{\rm imp}^z,Q_{zz}$ | $S_{\rm imp}^z,Q_{zz}$ | — |
| `SP2K` | — | $S_{\rm imp}^z$ | FT $O$ | ED, $S_{\rm imp}^\alpha$ | $S_{\rm imp}^\alpha$ | — | — |
| `SP2KZ4` | — | $S_{\rm imp}^z$ | FT $O$ | ED, $S_{\rm imp}^\alpha$ | $S_{\rm imp}^\alpha$ | — | — |
| `SP2KX4` | — | $S_{\rm imp}^x$ | FT $O$ | ED, $S_{\rm imp}^\alpha$ | $S_{\rm imp}^\alpha$ | — | — |
| `SP2KY4` | — | $S_{\rm imp}^y$ | FT $O$ | ED, $S_{\rm imp}^\alpha$ | $S_{\rm imp}^\alpha$ | — | — |
| `SPSU2` | $S_z^2$ | $\sum_a q_a^2$ | FDM $O$ | Curie | — | — | — |
| `SPU1` | $S_z^2$, $S_z$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `DBLQSZ` | $S_z^2$, $S_z$, $Q_1$, $Q_1^2$, $Q_2$, $Q_2^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `DBLSU2` | $Q_1^2$, $Q_2^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `DBLISOSZ` | $S_z^2$, $S_z$, $Q_1^2$, $Q_2^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `ISOLR` | $S_z^2$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `ISO2LR` | $S_z^2$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `ISOSZLR` | $S_z^2$, $S_z$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `NONE` | — | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `P` | — | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `PP` | — | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `SL` | $Q$, $Q^2$, $\mathrm{var}(Q)$ | $\sum_a n_a$ | FDM $O$ | — | — | $A_{ij}$ | — |
| `SL3` | $Q_1$, $Q_1^2$, $\mathrm{var}(Q_1)$, $Q_2$, $Q_2^2$, $\mathrm{var}(Q_2)$, $Q_3$, $Q_3^2$, $\mathrm{var}(Q_3)$ | $\sum_a n_a$ | FDM $O$ | — | — | — | — |
| `SPSU2LR` | $S_z^2$ | $\sum_a q_a^2$ | FDM $O$ | Curie | — | — | — |
| `SPU1LR` | $S_z^2$, $S_z$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `SU2` | $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `QSLR` | $S_z^2$, $Q$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | Curie | — | — | — |
| `QST` | $S_z^2$, $T_z^2$, $Q$, $Q^2$ | $Q_0^2$ | FDM $O$ | Curie, dimer | — | orbital triplet | — |
| `QSTZ` | $S_z^2$, $T_z^2$, $Q$, $Q^2$ | $Q_0^2$ | FDM $O$ | $T\chi_d$; Curie | $C_{zz}$ | — | — |
| `QSZTZ` | $S_z$, $S_z^2$, $T_z$, $T_z^2$, $Q$, $Q^2$ | $Q_0^2$ | FDM $O$ | — | — | — | — |
| `QSZLR` | $S_z^2$, $S_z$, $Q$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `QJ` | $J_z^2$, $Q$, $Q^2$ | $Q_0^2$ | FDM $O$ | — | — | $j=3/2$ fermion | — |
| `U1` | $Q$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | — | $G_{f\sigma}$ | — | $n_d,\mathbf S_d$; work, echo; $A_{d\sigma},A_{\uparrow\downarrow}$ |
| `QSZ4` | $Q$, $Q^2$ | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |
| `SPZ4` | — | $\sum_a q_a^2$ | FDM $O$ | — | — | — | — |

### What the supplementary checks measure

- **[Anderson impurity](../test/scientific/validate_siam.py):** finite-chain ED at $T=0.2$ checks
  full density matrix (FDM) thermodynamics $E,C,F,S$ in `tdfdm` and three `customfdm` means:
  the identity, occupation $n_d$ and double occupancy
  $D_d=n_{d\uparrow}n_{d\downarrow}$. The Lehmann sum gives both parts of the impurity Green
  function at 64 positive Matsubara frequencies, per spin in `QS` and for both spins in `QSZ`.
  [U1](../test/models/zero_u1/README.md) instead checks both spins of the endpoint Green function
  of a free three-site chain at five frequencies against its analytic resolvent.
- **Static spin response:** [Curie and dimer](../test/unit/core/specchit.cpp) are unit tests of
  $T\chi$ with supplied operator matrices. They check free spins $1/2$ and $1$, local and global
  scalar normalizations, and, for the dimer, a four-state Lehmann sum. [QSTZ](../test/scientific/validate_qstz_spin.py)
  also checks the solver against Wick contractions: local $T\chi_d$ at two shell temperatures
  and the FDM spin correlator $C_{zz}$ at four bosonic frequencies including zero, with
  $\chi_d=-C_{zz}(0)$ at the same temperature.
- **[Multichannel Kondo energies](../test/scientific/validate_spin1_kondo.py):** `SP2KSU2` and `SP2KSZ`
  cover $S=1$ for $k=1,\ldots,6$ and all 15 pairs with $0<2S<k\le 6$. The SU(2) runs
  use isotropic exchange, the axial runs anisotropic exchange and a local quadratic term.
  ED checks the complete seed and, after adding a site, the full spectrum for $k\le 3$
  or selected charge sectors for $k=4,5,6$. These are finite-chain checks.
- **[Grouped channels](../test/scientific/validate_sp2k_groups.py):** ED checks the spectra of five channels
  divided into groups, and for groups 1+1 the correlators of the impurity spin and quadrupole, the exchange
  terms $E_g=\mathbf S\cdot\mathbf s_g$ and the site-zero electron of each group.
- **[Rhombic anisotropy and transverse fields](../test/scientific/validate_sp2k_rotations.py):** ED in the complete
  spin–Fock basis checks the spectrum in each rotation sector, thermal means and Matsubara correlators
  of a Cartesian spin component.
- **[Kondo impurity operators](../test/scientific/validate_spin1_kondo_operators.py):** axial operators are
  $S_{\rm imp}^z$ and $Q_{zz}=(S_{\rm imp}^z)^2-S(S+1)/3$. ED checks their signed traces and transition
  weights between energy eigenspaces in `QSZ` and `SP2KSZ`, and their thermal means in `SP2KSZ`.
  For `SP2KSU2` ED checks the corresponding rank-one and rank-two tensor weights.
  The response tests compare unbroadened commutator bins and four Matsubara values per operator:
  finite-temperature NRG for both symplectic types, also FDM with equal-time and elastic weights
  for `SP2KSZ`. For `SP2KSU2`, Fock ED also checks the site-zero electron, the exchange vertex and
  their mixed correlator: signed fermionic bins, four Matsubara values and the thermal transport
  integral per spin and channel. These tests do not determine every matrix-element phase.
- **Equilibrium spectra:** [two-site analytic results](../test/scientific/validate_tensor_spectra.py)
  check FDM weights near both poles and leakage elsewhere. For hopping $t>0$, `QST` has orbital
  weights $\pm\tanh(t/(2T))$ at $\pm 2t$; `QJ` has weight $1/2$ at each of $\pm t$.
  [SL](../discretization/SL/validation/check_chain.py) diagonalises the supplied one-particle
  chain and broadens its poles independently to check the FDM spectral matrix, including
  complex off-diagonal entries, for two and three orbitals.
- **Quenches:** ED checks [local means versus time](../test/tdnrg/check_quench.py) and
  [Lorentzian-broadened impurity spectra](../test/tdnrg/check_spectral.py) $A(\omega,t)$.
  `U1` includes all three spin components and the up–down spectral element.
  The [work test](../test/tdnrg/check_work.py) compares binned work probabilities and the
  complex thermal Loschmidt amplitude with ED; the echo is its squared modulus.

## Finite-chain results

Each row combines real and complex calculations, including the seed and every subsequent shell.
The SP2K rows require all six impurity spins $S=1/2,1,3/2,2,5/2,3$ in each arithmetic mode.
The last five columns give maximum absolute errors across these runs.
Thermal and local errors include the fixed-temperature FDM checks where applicable.
The last two columns compare the complex correlator and the complex weight of every
unbroadened bin, including bins expected to be empty. Incomplete rows receive no credit.

| Symmetry | Real | Complex | States | Sectors | Energy | Thermal | Local | Mats. | Bins |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `QS` | PASS | PASS | 680 | 108 | 3.33e-15 | 7.11e-15 | 2.78e-16 | 2.66e-15 | 2.42e-15 |
| `QSZ` | PASS | PASS | 680 | 108 | 2.89e-15 | 9.33e-15 | 2.78e-16 | 3.55e-15 | 5.15e-15 |
| `ISO` | PASS | PASS | 8,736 | 166 | 5.33e-15 | 1.95e-14 | 5.55e-16 | 1.01e-13 | 6.76e-15 |
| `ISO2` | PASS | PASS | 8,736 | 166 | 6.66e-15 | 1.02e-14 | 1.44e-15 | 4.00e-14 | 3.22e-15 |
| `ISOSZ` | PASS | PASS | 680 | 108 | 2.78e-15 | 6.22e-15 | 3.33e-16 | 2.44e-15 | 1.28e-15 |
| `SP2KSU2` | PASS | PASS | 14,688 | 2,388 | 7.99e-15 | 3.73e-14 | 9.99e-16 | 7.82e-14 | 2.53e-14 |
| `SP2KGSU2` | PASS | PASS | 14,688 | 2,388 | 8.88e-15 | 5.06e-14 | 1.50e-15 | 9.59e-14 | 1.40e-14 |
| `SP2KGSZ` | PASS | PASS | 14,688 | 2,388 | 4.22e-15 | 2.75e-14 | 7.77e-16 | 6.39e-14 | 4.15e-15 |
| `SP2KSZ` | PASS | PASS | 14,688 | 2,388 | 4.44e-15 | 1.87e-14 | 6.94e-16 | 4.17e-14 | 8.47e-15 |
| `SP2K` | PASS | PASS | 14,688 | 408 | 6.22e-15 | 2.66e-14 | 5.27e-16 | 7.28e-14 | 6.31e-14 |
| `SP2KZ4` | PASS | PASS | 14,688 | 816 | 7.11e-15 | 1.95e-14 | 6.66e-16 | 3.91e-14 | 1.16e-13 |
| `SP2KX4` | PASS | PASS | 14,688 | 816 | 6.66e-15 | 3.02e-14 | 6.66e-16 | 7.28e-14 | 3.21e-13 |
| `SP2KY4` | PASS | PASS | 14,688 | 816 | 6.66e-15 | 1.51e-14 | 2.55e-15 | 2.91e-13 | 4.31e-14 |
| `SPSU2` | PASS | PASS | 680 | 48 | 2.94e-15 | 3.11e-15 | 3.33e-16 | 4.44e-15 | 3.05e-15 |
| `SPU1` | PASS | PASS | 680 | 48 | 3.33e-15 | 6.22e-15 | 4.44e-16 | 1.87e-14 | 7.77e-16 |
| `DBLQSZ` | PASS | PASS | 8,736 | 510 | 5.33e-15 | 1.78e-14 | 4.44e-16 | 3.54e-13 | 2.66e-15 |
| `DBLSU2` | PASS | PASS | 8,736 | 166 | 1.04e-14 | 1.51e-14 | 7.77e-16 | 8.53e-14 | 2.89e-15 |
| `DBLISOSZ` | PASS | PASS | 8,736 | 510 | 5.33e-15 | 1.60e-14 | 1.44e-15 | 1.05e-13 | 4.01e-15 |
| `ISOLR` | PASS | PASS | 8,736 | 308 | 6.22e-15 | 3.46e-14 | 1.11e-15 | 6.84e-14 | 4.89e-15 |
| `ISO2LR` | PASS | PASS | 8,736 | 308 | 6.66e-15 | 1.95e-14 | 8.88e-16 | 7.11e-15 | 5.43e-15 |
| `ISOSZLR` | PASS | PASS | 8,736 | 308 | 6.66e-15 | 1.69e-14 | 5.55e-16 | 9.68e-14 | 2.65e-15 |
| `NONE` | PASS | PASS | 680 | 8 | 3.55e-15 | 8.88e-15 | 8.33e-16 | 5.33e-15 | 1.97e-15 |
| `P` | PASS | PASS | 680 | 16 | 4.00e-15 | 1.11e-14 | 8.33e-16 | 7.77e-15 | 2.22e-15 |
| `PP` | PASS | PASS | 544 | 16 | 4.44e-15 | 7.11e-15 | 1.55e-15 | 2.31e-14 | 1.72e-15 |
| `SL` | PASS | PASS | 680 | 48 | 3.89e-15 | 1.42e-14 | 6.66e-16 | 1.51e-14 | 7.58e-15 |
| `SL3` | PASS | PASS | 1,168 | 198 | 4.44e-15 | 7.11e-15 | 1.55e-15 | 4.62e-14 | 4.82e-15 |
| `SPSU2LR` | PASS | PASS | 544 | 48 | 5.33e-15 | 1.15e-14 | 4.44e-16 | 1.07e-14 | 5.10e-14 |
| `SPU1LR` | PASS | PASS | 544 | 48 | 3.11e-15 | 7.99e-15 | 1.67e-15 | 1.51e-14 | 3.49e-15 |
| `SU2` | PASS | PASS | 680 | 48 | 5.33e-15 | 1.07e-14 | 6.11e-16 | 6.00e-15 | 2.44e-15 |
| `QSLR` | PASS | PASS | 8,736 | 308 | 6.22e-15 | 1.07e-14 | 6.66e-16 | 1.02e-13 | 3.57e-15 |
| `QST` | PASS | PASS | 8,320 | 642 | 4.88e-15 | 4.44e-14 | 6.66e-16 | 6.57e-14 | 1.12e-14 |
| `QSTZ` | PASS | PASS | 8,320 | 642 | 4.22e-15 | 1.42e-14 | 1.11e-15 | 2.38e-13 | 3.29e-14 |
| `QSZTZ` | PASS | PASS | 8,320 | 642 | 5.77e-15 | 1.07e-14 | 8.88e-16 | 7.37e-13 | 2.30e-14 |
| `QSZLR` | PASS | PASS | 8,736 | 308 | 5.77e-15 | 1.87e-14 | 2.44e-15 | 3.13e-13 | 2.01e-15 |
| `QJ` | PASS | PASS | 8,320 | 230 | 7.55e-15 | 3.73e-14 | 2.44e-15 | 9.59e-14 | 7.64e-14 |
| `U1` | PASS | PASS | 680 | 48 | 3.55e-15 | 2.04e-14 | 3.89e-16 | 5.11e-15 | 1.43e-15 |
| `QSZ4` | PASS | PASS | 544 | 48 | 2.66e-15 | 1.07e-14 | 7.77e-16 | 2.40e-14 | 4.05e-15 |
| `SPZ4` | PASS | PASS | 544 | 16 | 3.33e-15 | 3.33e-15 | 2.66e-15 | 3.82e-14 | 3.02e-15 |

### Finite-chain failures and missing cases

None.

## Finite-chain models

The build set comes from [the symmetry registry](../c++/symmetries.def). Size is channels ×
sites per channel, including site zero. Labels are in solver order; term keys below specify the
Hamiltonian in addition to the hopping along each chain.

| Symmetry | Set | Size | Labels | Terms |
| --- | --- | --- | --- | --- |
| `QS` | BASIC | 1 × 4 | `Q SS` | U e |
| `QSZ` | BASIC | 1 × 4 | `Q SSZ` | U e B |
| `ISO` | MORE | 2 × 3 | `II SS` | U J I |
| `ISO2` | MORE | 2 × 3 | `II SS` | U J h |
| `ISOSZ` | MORE | 1 × 4 | `II SSZ` | U B |
| `SP2KSU2` | MORE | 2 × 2 | `SS a1 a2` | K |
| `SP2KGSU2` | MORE | 2 × 2 | `SS a0_1 a1_1` | Kg |
| `SP2KGSZ` | MORE | 2 × 2 | `SSZ a0_1 a1_1` | Kga |
| `SP2KSZ` | MORE | 2 × 2 | `SSZ a1 a2` | Ka |
| `SP2K` | MORE | 2 × 2 | `a1 a2` | Kr |
| `SP2KZ4` | MORE | 2 × 2 | `R4 a1 a2` | Kr |
| `SP2KX4` | MORE | 2 × 2 | `R4 a1 a2` | Kr |
| `SP2KY4` | MORE | 2 × 2 | `R4 a1 a2` | Kr |
| `SPSU2` | MORE | 1 × 4 | `SS` | U e D |
| `SPU1` | MORE | 1 × 4 | `SSZ` | U e B D |
| `DBLQSZ` | ALL | 2 × 3 | `Q1 Q2 SSZ` | U e J B |
| `DBLSU2` | ALL | 2 × 3 | `II1 II2` | U J B X |
| `DBLISOSZ` | ALL | 2 × 3 | `II1 II2 SSZ` | U J B |
| `ISOLR` | ALL | 2 × 3 | `II SS P` | U J I |
| `ISO2LR` | ALL | 2 × 3 | `II SS P` | U J h |
| `ISOSZLR` | ALL | 2 × 3 | `II SSZ P` | U J I B |
| `NONE` | ALL | 1 × 4 | `x` | U e B X D |
| `P` | ALL | 1 × 4 | `P` | U e B X D |
| `PP` | ALL | 2 × 2 | `Pa Pb` | U e J B X D |
| `SL` | ALL | 2 × 4 | `Q` | V h |
| `SL3` | ALL | 3 × 3 | `Q1 Q2 Q3` | V |
| `SPSU2LR` | ALL | 2 × 2 | `SS P` | U e J h D |
| `SPU1LR` | ALL | 2 × 2 | `SSZ P` | U e J h B D |
| `SU2` | ALL | 1 × 4 | `II` | U B X |
| `QSLR` | ALL | 2 × 3 | `Q SS P` | U e J h |
| `QST` | ALL | 3 × 2 | `Q SS T` | C |
| `QSTZ` | ALL | 3 × 2 | `Q SS TZ` | C L |
| `QSZTZ` | ALL | 3 × 2 | `Q SSZ TZ` | C L B |
| `QSZLR` | ALL | 2 × 3 | `Q SSZ P` | U e J h B |
| `QJ` | ALL | 3 × 2 | `Q JJ` | C LS |
| `U1` | ALL | 1 × 4 | `Q` | U e B X |
| `QSZ4` | ALL | 2 × 2 | `Q SSZ` | U e J B F |
| `SPZ4` | ALL | 2 × 2 | `SSZ` | U e J B F D |

The half-bandwidth and Boltzmann constant are one. The real run uses
$\Lambda=3$ and `dsyevd`; the complex run uses $\Lambda=2.4$ and `zheevd`.
Both use a flat band, Yoshida discretization and $z=1$. With $x=1/\Lambda$,
the hopping from site $n$ to $n+1$ is

$$
t_n=\frac{(1+x)x^{n/2}(1-x^{n+1})}{2\sqrt{(1-x^{2n+1})(1-x^{2n+3})}}.
$$

All local terms act at site zero unless specified. For spinful orbital $a$,
$n_a$ is its occupation, $q_a=n_a-1$, $\boldsymbol s_a$ its spin, and
$p_a^\dagger=c_{a\uparrow}^\dagger c_{a\downarrow}^\dagger$. Channels start at zero.

- `U`: $0.19\sum_a q_a^2$. `e`: $0.07\sum_a q_a$.
- `J`: $0.17\mathbf{s}_0\cdot\mathbf{s}_1$. `I`: $0.075\mathbf{I}_0\cdot\mathbf{I}_1$
  with $I_a^z=q_a/2$ and $I_a^+=p_a^\dagger$ on the same sublattice.
- `h`: spin-conserving hopping 0.11 between channels 0 and 1, plus its adjoint.
  For `ISO2` and `ISO2LR` these orbitals have opposite isospin staggering.
- `B`: $0.13s_0^z$, summed over both channels for mirror symmetry.
  In `QSZTZ` the field acts on the orbital with projection zero.
  `X`: $0.08s_0^x$, with an additional $0.06s_0^y$ in the complex run.
- `F`: $0.09(s_0^+s_1^+ + s_0^-s_1^-)$, which changes spin projection by two.
- `D`: pair creation with amplitude 0.11 on every site (complex run: $0.11+0.07i$),
  plus 0.04 at site zero, and the Hermitian conjugate. Only `D`, `X` and `Kr` in `SP2K` introduce
  imaginary couplings; the other complex runs use complex arithmetic on real Hamiltonians.
- `V`: spinless levels $(0.07,-0.11,0.16)$ in channel order, using the first two
  for `SL`, and repulsion $0.23\sum_{a<b} n_a n_b$.
- `C`: three orbitals with projections $m=1,0,-1$ and
  $0.12Q_0^2+0.07Q_0+0.024\mathbf{T}_0^2-0.035\mathbf{S}_0^2$.
  Here $Q_0=\sum_a q_a$ and $\mathbf{T}_0,\mathbf{S}_0$ are the total site-zero
  orbital and spin moments. `L`: $0.09T_0^z$. `LS`: 0.15 times the occupation of
  the $j=1/2$ doublet. ED constructs the one-electron projector
  $(1-2\mathbf{l}\cdot\mathbf{s})/3$ in the uncoupled basis.
- `K` and `Ka`: a spin $S$ coupled to both channels.
  The longitudinal and transverse exchange, axial anisotropy and field
  $(J_z,J_\perp,D,B)$ are $(0.24,0.24,0,0)$ and $(0.24,0.18,0.05,0.07)$,
  respectively. The impurity terms are $D(S_{\rm imp}^z)^2+B S_{\rm imp}^z+D_4(S_{\rm imp}^z)^4$,
  with $D_4=0.013$ for `Ka` at $S\ne 1$ and zero otherwise.
- `Kg` and `Kga`: isotropic exchange 0.24 with channel 0 and 0.15 with channel 1, each channel
  a separate symplectic group. `Kga` adds the impurity terms of `Ka`.
- `Kr`: the exchange, $D$ and $D_4$ of `Ka` with the rhombic term $0.04[(S_{\rm imp}^x)^2-(S_{\rm imp}^y)^2]$.
  A field 0.07 acts along the axis of the conserved $\pi$ rotation. In `SP2K`, where no rotation is
  conserved, it acts along $x$ and $z$, with an additional $-0.03S_{\rm imp}^y$ in the complex run.

All exchange constants are those of the discretized Hamiltonian, $J_0=A_\Lambda J$. The input files
contain $J=J_0/A_\Lambda$, with $A_\Lambda=\frac{\Lambda+1}{2(\Lambda-1)}\ln\Lambda$ the correction
that `instantiate` applies for the Yoshida discretization. The comparison therefore also tests this factor.

## Finite-chain comparison and acceptance criteria

[The driver](verify.py) generates fresh [model inputs](models.py), runs
`nrginit++` (or `instantiate --sp2k-kondo`) and the compiled `nrg`, and requires
`DONE`. It verifies the symmetry, quantum-number labels, arithmetic, full level
counts and absence of discarded states. `keep=10000` exceeds every tested Hilbert
space dimension. No broadening, energy fitting or truncation enters the comparison.

[The ED calculation](exact.py) constructs creation matrices with fermionic signs
in the occupation basis and diagonalises the complete finite Hamiltonian anew
at each length. It uses the independent [Kondo reference](../test/scientific/validate_spin1_kondo.py)
for the spin–Fock product Hamiltonian, symplectic weights and analytical chain
formulas. For `Kr` it builds the complete spin–Fock matrix in the laboratory frame and
projects it onto the eigenspaces of $\exp(-i\pi S^\alpha_{\rm tot})$ obtained from the total
spin along the rotation axis $\alpha$. It reads no solver coefficients, seed eigenvectors
or reference outputs.

- Each reduced level is expanded into physical spin, charge, orbital or total
  angular momentum projections. Isospin contributes $Q=2I_z$. For the symplectic
  representations the Freudenthal recursion counts each channel-charge weight.
  The number of components must equal the reported multiplicity. The exact and
  expanded spectra must have identical sector keys and counts, and agree level by
  level after sorting within each sector. `NONE` has a single sector.
- For mirror symmetry ED diagonalises the signed fermionic channel exchange.
  In `ISO2LR` each isospin lowering reverses parity. `P` and `PP` use fermion
  parity, globally or by channel. The `SSZ` label is $2S_z+1$, reduced modulo four
  for `QSZ4` and `SPZ4`. The `R4` label is $2S_\alpha$ modulo four. Spinless charges count particles in the seed and subtract
  one per added orbital. For the electronic models ED checks for forbidden couplings
  before splitting the matrix. The Kondo reference builds each conserved block directly.
- The shell ending at site $N$ has scale $\omega_N=(1+x)\Lambda^{(1-N)/2}/2$
  and temperature $T=\omega_N/1.3$. The scaled excitation $e$ corresponds to
  $E=E_0+\omega_N e$. The canonical trace uses $y=(E-E_0)/T$ and
  $Z=\sum_i e^{-y_i}$. It tests the first two moments of $y$, heat capacity,
  $-\ln Z$, entropy and all symmetry-specific moments in `td`, including the
  connected spin variance for the symplectic cases.
- Local traces use ED eigenvectors and the operators listed in the overview.
- Absolute many-body energies and the accumulated ground-state energy must agree to
  `1e-11`. The absolute energies in `annotated.dat` have 17 significant digits.
  The separate reconstruction from `flow.jsonl` must agree with them to `5e-11`
  (12 significant digits in the scaled excitations).
- Every thermodynamic field and local expectation value must agree to `1e-11`
  in absolute units. The shell scale and temperature are checked to `1e-14`.
- Both frequency grids must agree to `1e-13`, and every complex value to `1e-11`
  in absolute magnitude of the difference. On each axis ED must give a signal above
  `1e-6` at a positive frequency above the lowest bin. There is no relative tolerance.

### Equilibrium response and fixed-temperature means

For the Hermitian operator $A$ in **Both axes**, ED transforms its physical matrix
into the energy basis separately in each conserved projection sector. These operators
preserve all the projections used in ED. At $T_\ast=0.17$, let $p_i$ be the normalised
Boltzmann probability of a physical state and $\Delta=E_j-E_i$. For $\Delta>0$ the
commutator weights at $\pm\Delta$ are $\pm w_{ji}$, where
$w_{ji}=(p_i-p_j)\lvert A_{ji}\rvert^2$. The full Matsubara correlator is

$$
G(i\nu_n)=-\sum_{\Delta>0}\frac{2\Delta w_{ji}}{\nu_n^2+\Delta^2}
-\frac{\delta_{n0}}{T_\ast}\sum_{E_i=E_j}p_i\lvert A_{ji}\rvert^2.
$$

The second sum includes off-diagonal pairs within degenerate eigenspaces
(energy differences at most $10^{-12}$). The comparison uses $\nu_n=2\pi n T_\ast$
for $n=0,\ldots,7$, directly from the Lehmann sum. Separately, ED distributes each
line between adjacent points in log frequency, 128 intervals per decade from
$10^{-8}$ to $10$ on each sign. Trimming and broadening are disabled.

- **FDM:** without truncation only the final shell contributes. ED also checks
  the absolute energy, heat capacity, free energy and entropy in `tdfdm` at $T_\ast$.
  For all electronic models it checks the local mean in `customfdm` at `fdmexpvn=0`.
  `SP2KSZ` supports FDM spectra but not `fdmexpv`.
- **FT (all other `SP2K` types):** the solver evaluates the correlator with the canonical
  density matrix of a shell. Without truncation the Matsubara correlator is that of the complete
  finite chain. With one site added to the seed there is a single patch, so the real-frequency bins
  also contain the full spectrum of this chain. ED uses the same formula as for FDM. For the
  spin tensors of `SP2KSU2` and `SP2KGSU2` the output refers to one Cartesian component.
  This does not test the patching of several shells.

### Local spin correlation in `SP2KSU2` and `SP2KGSU2`

ED traces $S_{\rm imp}^z\sum_a(J_a/J_0)s_{0a}^z$ directly in the spin–occupation basis at each shell
temperature, with $a$ the channel. The solver supplies a spin tensor rather than a scalar `custom` column.
With $A=S_{\rm imp}^z$ and isotropic exchange $J_a$ (equal for both channels in `SP2KSU2`), the first moment obeys

$$
\sum_{ij} p_i(E_j-E_i)\lvert A_{ji}\rvert^2
=\tfrac12\langle[A,[H,A]]\rangle
=-\sum_a J_a\langle S_{\rm imp}^z s_{0a}^z\rangle .
$$

Here $p_i$ is evaluated at the shell temperature. The double commutator gives minus
the transverse exchange, whose two components have equal means by isotropy.
The solver side uses the unpatched energies and `S_imp` matrix blocks in `raw.h5`,
with the [one-component reduction factor](../docs/docs/operator-conventions.md#sp2ksu2-spin-tensors).
The equal-time weight must also equal $S(S+1)/3$.

## Reproduction

Source checkout: `fb1ee5f562b9-dirty`. Host: Darwin arm64,
Python 3.14.10, NumPy 2.5.5, SciPy 1.18.1.

From the repository root, use the [build prerequisites](../README.md)
and Python 3.10 or later with NumPy, SciPy and h5py. For the [supplementary tests](observables.py),
use NumPy 1.26 or later (below 3) and put `h5dump` in `PATH`. No Mathematica kernel is needed.

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/nrgljubljana/" -DSYM_MORE=ON -DSYM_ALL=ON \
  -DBuild_Tests=ON -DTEST_SCIENTIFIC=ON -DTEST_CHAIN_RKPW=ON -DPython3_EXECUTABLE="$(command -v python3)"
cmake --build build --target nrg nrginit++ instantiate specchit mixchain broaden --parallel 2
python3 -B symmetry_verification/verify.py --build build --with-ctest
```

Omit `--with-ctest` for the finite-chain comparisons alone. The driver replaces
`symmetry_verification/REPORT.md` and returns nonzero if any requested comparison
fails, is skipped or is missing. Use `--report PATH` for a separate report and
`--keep-runs DIR` to retain inputs, outputs and logs in a new directory.

## Conclusion

The score is the fraction of registry names passing every required finite-chain check in both arithmetic modes,
including separately registered variants. Missing, unsupported, failed or inconclusive
cases stay in the denominator. This measures coverage of these finite-chain tests,
not a probability of correctness. The score requires one nontrivial equilibrium autocorrelator
on both frequency axes per symmetry. Supplementary tests do not enter the score.
It does not establish coverage of every operator family, anomalous Green functions,
self-energies, quenches, truncation schemes or the continuum limit.

**38 of 38 registered symmetry types passed the finite-chain checks: 100.00%.**
