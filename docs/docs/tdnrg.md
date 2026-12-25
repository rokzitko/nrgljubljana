# Time-Dependent NRG: Formalism and Conventions

Time-dependent NRG (TDNRG) computes the evolution of local observables after
a sudden change of Hamiltonian or a [local operator quench](#local-operator-quenches).
For a Hamiltonian quench the system is in equilibrium with an
initial Hamiltonian $H^i$ for $t<0$, and it evolves with a final Hamiltonian
$H^f$ for $t>0$. The quantity computed is

$$
O(t)=\mathrm{Tr}\left[\rho^i\thinspace e^{iH^ft}\thinspace O\thinspace e^{-iH^ft}\right],
\qquad
\rho^i=\frac{e^{-H^i/T}}{\mathrm{Tr}\thinspace e^{-H^i/T}},
$$

for an impurity operator $O$. The same pair of runs can also give the
[work distribution and Loschmidt echo](#work-distribution-and-loschmidt-echo).
The construction for $O(t)$ follows F. B. Anders and
A. Schiller, Phys. Rev. Lett. 95, 196801 (2005) and Phys. Rev. B 74, 245113
(2006), with the full-density-matrix initial state of H. T. M. Nghiem and
T. A. Costi, Phys. Rev. B 89, 075118 (2014) and 90, 035129 (2014).

## Local Operator Quenches

To inject a spin-up electron at the impurity, add these settings to the
`[param]` section of an Anderson model and run `nrginit++` followed by
`nrg` in the same directory:

```ini
symtype=QSZ
ops=A_d n_d_up n_d_down n_d_ud SZd
tdnrg=local
tdnrg_state=ground
tdnrg_apply=A_d-u
```

The Hamiltonian stays fixed. At $t=0$ the solver applies $A=d^\dagger_\uparrow$
to the equilibrium state $\rho$ and normalizes the result:

$$
p_A=\mathrm{Tr}(\rho A^\dagger A),\qquad
\rho_A=\frac{A\rho A^\dagger}{p_A},\qquad
O(t)=\mathrm{Tr}\left[\rho_A\thinspace e^{iHt}Oe^{-iHt}\right].
$$

Here $p_A=1-\langle n_{d\uparrow}\rangle$ is the probability that the
spin-up orbital was empty. The first row of `tdnrg_n_d_up.dat` should give
one. `tdnrg_shells.dat` reports `p_A` and the contributions to the normalized
trace. The same [output files and time mesh](output-formats.md#tdnrg_opdat)
and optional `tdnrg_spec` apply as for a Hamiltonian quench.

For a projection onto single occupancy, use instead:

```ini
ops=P1 n_d n_d_ud
tdnrg=local
tdnrg_apply=P1
```

This works with `QS` or `QSZ`. The probability of this outcome is
$p_A=\langle P_1\rangle$. At $t=0$ the occupation is one and double
occupation is zero. The following preparations use the native impurity
operators; include the name in the middle column in `ops`.

| `tdnrg_apply` | Seed operator | Preparation |
|---|---|---|
| `P0`, `P1`, `P2` | same name | Project onto zero, one or two impurity electrons. |
| `Pu`, `Pd` | same name | Project onto just the up or down singly occupied state (`QSZ`). |
| `A_d-u`, `A_d-d` | `A_d` | Inject an up or down electron (`QSZ`). |
| `adjoint:A_d-u`, `adjoint:A_d-d` | `A_d` | Remove an up or down electron (`QSZ`). |
| `SPd`, `SMd` | same name | Raise or lower the impurity spin (`QSZ`). |
| `1` | none | Leave the equilibrium state unchanged as a check. |

`tdnrg_state=ground` (default) mixes the last shell's degenerate ground
states equally, including multiplet multiplicities. `grouptol` sets the
energy window above the lowest level in the shell's eigenspectrum units.
Keep `T` positive; it does not set the ground-state weights. Use
`tdnrg_state=thermal` for the full density matrix at `T`. In either case
the solver conditions the entire mixture once. For a general operator
$p_A$ is a squared norm and can exceed one. The solver rejects zero weight,
including amplitudes at roundoff level relative to the first-shell norm of
$A$. Rescaling $A$ changes $p_A$ but leaves the normalized state unchanged.

Custom local singlets may be non-Hermitian; `adjoint:` takes the adjoint
of the selected operator or component. A non-scalar preparation must have
a single Abelian quantum-number transfer so that $\rho_A$ is block diagonal.
`QSZ` and `SPU1` support spin-resolved doublets and single-component
triplets. Use fixed-component doublet names directly for `U1`, `P`,
`NONE` or `SL`. For example, with `U1` use `A_d_u` in both `ops` and
`tdnrg_apply` for spin-up injection. A reduced `QS` doublet does not
specify a spin component.

One diagonalization suffices. The backward sweep traces the **unperturbed**
state over the environment. During the forward DM sweep the solver
recalculates $A(m)$ on all states and substitutes it for $S(m)$ in the
[projected density matrix](#the-projected-initial-density-matrix), including
the $X(m)$ term for thermal states. The ground-state case has $F(m)=0$.
Applying $A$ only on the last shell would miss excitations discarded earlier.
The full trace at the first shell gives $p_A$ before any states are dropped.
After division by this common weight, the discarded-shell traces must sum
to one and $O(0)=\langle A^\dagger O A\rangle/p_A$ for any truncation.

## Two Wilson Chains on One Basis

$H^i$ and $H^f$ are two NRG Hamiltonians with the same site Hilbert
spaces: the same symmetry, the same number of channels and the same chain
length. They may differ in the seed (the impurity together with the first chain
site, e.g. $\varepsilon_d$, $U$, $B$ or $\Gamma$) and in the
chain coefficients (a bath quench, e.g. a changed bath potential or a cut
chain). The overlaps below do not involve the chain coefficients; for a
quench of the bath alone, both chains should still be generated on the same
logarithmic grid ($\Lambda$, $z$), so that shell $m$ describes the
same energy window in both runs. Both runs iterate over
the shells $m=m_0,\dots,N$, where $m_0$ is the seed shell and $N$ the last
shell. $d$ is the dimension of the site Hilbert space added at each shell.

At shell $m$, $|r\rangle_m^f$ denotes an eigenstate of $H^f_m$ with energy
$E^f_{r}(m)$ in absolute units, i.e. the rescaled energy multiplied by the
energy scale $\omega_m$. The states of shell $m$ are split into kept
($K$) and discarded ($D$) states. At the last shell, all states count as
discarded. Environment states $|e\rangle_m$ span the sites
$m+1,\dots,N$, so $e$ takes $d^{N-m}$ values. The same notation, with
superscript $i$, is used for the initial Hamiltonian.

## Complete Basis and the Single-Shell Sum

The Anders–Schiller basis of each Hamiltonian is

$$
\sum_{m=m_0}^{N}\sum_{l\in D(m)}\sum_e |l e\rangle_m\langle l e|_m=1,
$$

and the kept states of shell $m$ are completed by the discarded states of
later shells:

$$
\sum_{k\in K(m)}\sum_e |k e\rangle_m\langle k e\rvert_m
=\sum_{m'>m}\sum_{l\in D(m')}\sum_{e'} |l e'\rangle_{m'}\langle l e'\rvert_{m'} .
$$

The NRG approximation is $H^f|l e\rangle_m\approx E^f_l(m)|l e\rangle_m$ for
the final Hamiltonian. Inserting the final-Hamiltonian basis on both sides of
$O$ and using the completeness relation to fold pairs of different shells
into the earlier of the two shells gives

$$
O(t)=\sum_{m=m_0}^{N}\mkern5mu\sum_{(r,s)\notin KK}
O_{rs}(m)\thinspace\rho^{i\to f}_{sr}(m)\thinspace e^{i[E^f_r(m)-E^f_s(m)]t}.
$$

The sum over $(r,s)$ runs over all states of shell $m$ except pairs with
both states kept. $O_{rs}(m)={}^f_m\langle r|O|s\rangle_m^f$ is the impurity
operator recalculated in the final-Hamiltonian basis. Because $O$ acts on the
impurity only, its matrix elements are diagonal in the environment, and the
environment can be traced out of the density matrix:

$$
\rho^{i\to f}_{sr}(m)=\sum_e {}^f_m\langle s e|\thinspace\rho^i\thinspace|r e\rangle^f_m .
$$

The energies enter only as differences within one shell, so the absolute
energy reference of each shell drops out.

## Overlaps Between the Two Eigenbases

Both runs build shell $m$ from their kept states of shell $m-1$ and the new
site. With $U(m)$ the matrix whose columns are the eigenvectors of shell
$m$ in this product basis,

$$
S(m)=U^f(m)^\dagger\left[S^{KK}(m-1)\otimes 1_d\right]U^i(m),
\qquad
S_{rl}(m)={}^f_m\langle r|l\rangle_m^i .
$$

$S^{KK}(m-1)$ is the block of $S(m-1)$ with both states kept. $S(m)$ has
a row for every final state and a column for every initial state of shell
$m$, and it does not depend on the chain coefficients. The recursion starts
from the seed overlap

$$
S(m_0)=V^{f\thinspace\dagger}V^{i},
$$

where the columns of $V^{i,f}$ are the eigenvectors of the two seed
Hamiltonians in a common seed basis. For real calculations the adjoints are
transposes. The eigenvectors are stored (one per row, i.e. as
$V^\dagger$) in `seed.vec`, written by `nrginit++` when
`tdnrg=initial` or `tdnrg=final`, or by `instantiate --seed-vectors` when both runs
are instantiated from one template, with different `[extra]` values. Environment states are shared, so
${}^f_m\langle r e|l e'\rangle^i_m=S_{rl}(m)\thinspace\delta_{ee'}$.

With symmetries, $S$ is block diagonal in the invariant subspaces and the
recursion has the form of the recalculation of a scalar (singlet) operator,
with the left and right unitaries taken from different runs. The reduced
matrix elements of the identity carry no multiplicity factor.

## The Projected Initial Density Matrix

The full density matrix of the initial Hamiltonian is

$$
\rho^i=\sum_{m'=m_0}^{N}\sum_{l\in D^i(m')}\sum_{e'} p_l(m')\thinspace
|l e'\rangle^i_{m'}\langle l e'|^i_{m'},
\qquad
p_l(m')=\frac{e^{-E^i_l(m')/T}}{Z},
$$

with $Z=\sum_{m'}d^{N-m'}\sum_{l\in D^i(m')}e^{-E^i_l(m')/T}$. The contributions
to $\rho^{i\to f}(m)$ fall into three groups.

**Later shells, $m'>m$.** These states lie in the kept space
$K^i(m)\otimes\lbrace e\rbrace$. Tracing the environment gives the reduced density
matrix $R^i(m)$ on $K^i(m)$, which is the backward full-density-matrix
sweep of the initial run.

**The same shell, $m'=m$.** Tracing the environment gives the diagonal
$P^i(m)=\mathrm{diag}\thinspace[d^{N-m}p_l(m)]$ on $D^i(m)$.

Together, with $\varrho^i(m)=R^i(m)\oplus P^i(m)$ on all initial states of
shell $m$,

$$
\rho^{i\to f}(m)\mkern5mu\ni\mkern5mu S(m)\thinspace\varrho^i(m)\thinspace S(m)^\dagger .
$$

**Earlier shells, $m'<m$.** A discarded state $|l e'\rangle_{m'}^i$ has its
environment $e'$ on the sites $m'+1,\dots,N$. Part of it, the sites
$m'+1,\dots,m$, belongs to the system at shell $m$. Expanding the final
states of shell $m$ in final states of shell $m'$ gives a forward
recursion. Define on $K^f(m)$

$$
X(m)=S^{K D}(m)\thinspace P^i(m)\thinspace S^{K D}(m)^\dagger,
$$

with $S^{KD}(m)$ the block of kept final rows and discarded initial columns.
Then

$$
F(m)=\frac{1}{d}\thinspace U^f(m)^\dagger\left\lbrace\left[F^{KK}(m-1)+X(m-1)\right]\otimes 1_d\right\rbrace U^f(m),
\qquad F(m_0)=0,
$$

on all final states of shell $m$. The factor $1/d$ moves one site from the
traced environment into the system: for $\rho=A\otimes 1_{\rm env}$,
$\mathrm{Tr}_ {m+1\dots N}\rho=d^{-1}\thinspace(\mathrm{Tr}_ {m\dots N}\rho)\otimes 1_d$.
The recursion has the form of a forward singlet-operator recalculation in the
final run.

In total,

$$
\rho^{i\to f}(m)=S(m)\thinspace\varrho^i(m)\thinspace S(m)^\dagger+F(m).
$$

### Single-shell initial state

The original Anders–Schiller construction uses the equilibrium density matrix
of the last shell only, $\rho^i=e^{-H^i_N/T}/Z_N$ with $T$ of the order of
$\omega_N$. This is the special case $P^i(m)=0$ for $m<N$. Then $F=0$,
and $R^i(m)$ is the DMNRG density matrix of the initial run. The full density
matrix removes the restriction on $T$ and gives the correct thermal initial
state at any temperature.

## Exact Identities

These identities follow from completeness alone. They hold for any truncation,
so they test the implementation, not the NRG approximation.

- **Trace.**
  $\sum_m\sum_{l\in D^f(m)}\rho^{i\to f}_{ll}(m)=\mathrm{Tr}\thinspace\rho^i=1$.
- **Initial value.** $O(0)=\mathrm{Tr}[\rho^iO]$, the full-density-matrix
  expectation value of the initial run (`fdmexpv` evaluated at the seed
  shell).
- **No quench.** For $H^i=H^f$ without an operator insertion, $S(m)$ is the identity, $X(m)$ and
  $F(m)$ vanish, and $\rho^{i\to f}(m)$ outside the $KK$ block is the
  diagonal $P^i(m)$. Only $r=s$ terms remain, so $O(t)$ is constant and
  equal to the equilibrium value.

The long-time limit, the sum of the terms with $E^f_r(m)=E^f_s(m)$, is
affected by the NRG approximation. Its deviation from the thermal value of
$H^f$ at the appropriate temperature is a known systematic error of TDNRG,
typically a few percent. It decreases with smaller $\Lambda$ and with
$z$-averaging (Anders and Schiller 2006; Nghiem and Costi 2014).

## Real Form and Symmetries

With the weights $w_{rs}(m)=O_{rs}(m)\rho_{sr}^{i\to f}(m)$ and
$\omega_{rs}=E^f_r(m)-E^f_s(m)$,

$$
O(t)=\sum_m\sum_{(r,s)\notin KK}\left[\mathrm{Re}\thinspace w_{rs}(m)\cos\omega_{rs}t
-\mathrm{Im}\thinspace w_{rs}(m)\sin\omega_{rs}t\right].
$$

Hermiticity of $O$ and $\rho^{i\to f}$ gives $w_{sr}=w_{rs}^*$, so the
imaginary parts of the two orders of a pair add up in the sine term. For real
Hamiltonians, real $O$, and a real symmetric $\rho^i$, the weights are real
and only the cosine terms remain. Complex calculations (`options=COMPLEX`)
have sine terms in general, e.g. for a spin that precesses about a field with a
$y$ component.

With a symmetry that both Hamiltonians share, $\rho^{i\to f}$ is block
diagonal in the invariant subspaces. Only operators that are scalars of the
symmetry (singlets) have nonzero expectation values. The traces over a
non-Abelian multiplet contribute the factor $\mathrm{mult}(I)$ of the
subspace:

$$
O(t)=\sum_m\sum_I \mathrm{mult}(I)\sum_{(r,s)\in I,\mkern5mu\notin KK}
\left[\mathrm{Re}\thinspace w_{rs}(m)\cos\omega_{rs}t-\mathrm{Im}\thinspace w_{rs}(m)\sin\omega_{rs}t\right].
$$

## Spectral Function After the Quench

The two-time retarded Green function of an impurity fermion $d$ (for
example $d_\uparrow$), with the reference time $t$ at the creation
operator, which acts first; the annihilation operator follows at $t+t'$ with $t'>0$,

$$
G(t+t',t)=-i\thinspace\theta(t')\thinspace\mathrm{Tr}\left[\rho^i\lbrace d(t+t'),d^\dagger(t)\rbrace\right],
\qquad
A(\omega,t)=-\frac{1}{\pi}\thinspace\mathrm{Im}\int_0^\infty dt'\thinspace e^{i(\omega+i\eta)t'}G(t+t',t),
$$

is evaluated for $t>0$, where both operators evolve with $H^f$. This is the
reference time $t=t_2$ of H. T. M. Nghiem and T. A. Costi, Phys. Rev. Lett.
119, 156601 (2017) and H. T. M. Nghiem, H. T. Dang and T. A. Costi,
[Phys. Rev. B 101, 115117 (2020)](https://doi.org/10.1103/PhysRevB.101.115117), Eq. (20). Writing
$d(t+t')d^\dagger(t)=e^{iH^f(t+t')}de^{-iH^ft'}d^\dagger e^{-iH^ft}$, three
copies of the final-Hamiltonian basis are inserted: before $d$, between $d$
and $d^\dagger$, and after $d^\dagger$. For each copy, the telescoping
identity of [the complete basis](#complete-basis-and-the-single-shell-sum)
gives

$$
\sum_{m_1,m_2,m_3}P^D_{m_1}\otimes P^D_{m_2}\otimes P^D_{m_3}
=\sum_m\sum_{(x_1,x_2,x_3)\neq(K,K,K)}P^{x_1}_m\otimes P^{x_2}_m\otimes P^{x_3}_m,
$$

where $P^K_m=\sum_{m'>m}P^D_{m'}$. This is exact, as for $O(t)$; the
approximation is again that every state $|le\rangle_m$, kept or discarded,
evolves with its shell energy $E^f_l(m)$. With $a,b,c$ the states of shell
$m$ in the three slots,

$$
G(\omega,t)=\sum_m\sum_{(a,b,c)\notin KKK}\rho_{ca}^{i\to f}(m)\thinspace e^{-i(E_c-E_a)t}
\left[\frac{d_{ab}\thinspace d^\dagger_{bc}}{\omega-(E_b-E_a)+i\eta}
+\frac{d^\dagger_{ab}\thinspace d_{bc}}{\omega-(E_c-E_b)+i\eta}\right],
$$

with all energies $E^f(m)$ and matrix elements recalculated on shell $m$.
$\rho^{i\to f}(m)$ is the same projected density matrix as for $O(t)$, here
on all states of the shell. The kept–kept block enters only when $b$ is
discarded. Each term is a pole at $x$ (the excitation energy, $E_b-E_a$ or
$E_c-E_b$) with a complex weight $W$, multiplied by $e^{-i\Omega t}$,
$\Omega=E_c-E_a$. It contributes

$$
A(\omega,t)\ni\mathrm{Re}\left[We^{-i\Omega t}\right]\delta(\omega-x)
-\mathrm{Im}\left[We^{-i\Omega t}\right]\frac{1}{\pi}\thinspace\mathcal{P}\frac{1}{\omega-x}.
$$

For real weights the first part is $W\cos\Omega t$, a spectral weight
that oscillates in time, and the second is $W\sin\Omega t$ times a
principal-value tail. The second part comes from the time dependence of the
state: for $t>0$, $\rho^{i\to f}$ is not diagonal in the eigenbasis of
$H^f$. With symmetries, $a,c$ lie in one invariant subspace and $b$ in a
subspace that differs by the quantum numbers of $d^\dagger$. The weight then
carries the same factor of the symmetry type as the equilibrium spectral
function (`specdens_factor`), and the spin components are selected in the same
way as for `specd`.

**Sum rule.** $\int A(\omega,t)\thinspace d\omega$ is the sum of
$\mathrm{Re}[We^{-i\Omega t}]$; the principal-value terms integrate to zero.
At $t=0$ the sum is $\mathrm{Tr}[\rho^i\lbrace d,d^\dagger\rbrace]=1$ for any
truncation, by the identity above. At $t>0$ the phases $e^{-i(E_c-E_a)t}$
of kept states differ from those of the later-shell states that they stand
for. The cross-shell cancellations of the identity then no longer hold
exactly. The sum rule, and also the absence of time dependence without a
quench, are therefore satisfied only within the TDNRG approximation. They are
exact without truncation, and with truncation only where the discarded states
are exact eigenstates. For the test parameters of
[the exact tests](tdnrg-spectral-tests.md), $\Lambda=3$ and
$E_{\rm cut}=6$, the integral deviates from 1 by up to about 8% at
$t>0$. Most of this is undamped oscillation of terms at fixed $z$. Nghiem
and Costi state that the sum rule is exact analytically and satisfied
numerically to 1% or better; the analytic statement applies before the
shell-energy approximation.

**Long-time limit.** Only the terms with $E_c=E_a$ survive time averaging:

$$
G(\omega,\infty)=\sum_m\sum_{(a,b)}{}'\thinspace\rho_{aa}^{i\to f}(m)
\left[\frac{d_{ab}d^\dagger_{ba}}{\omega-(E_b-E_a)+i\eta}
+\frac{d^\dagger_{ab}d_{ba}}{\omega-(E_a-E_b)+i\eta}\right],
$$

with $a$ and $b$ not both kept, plus the off-diagonal terms between
degenerate states. This is the spectral function of the diagonal ensemble of
$H^f$ (Nghiem and Costi 2020, Eq. (21)). It is not the thermal spectral
function of $H^f$ in general, because the quench injects energy.

**Noninteracting limit.** For $U=0$ and a quadratic $H^f$,
$\lbrace d(t+t'),d^\dagger(t)\rbrace$ is a c-number, so $A(\omega,t)$ is the
equilibrium spectral function of $H^f$ for every initial state and every
$t$. TDNRG reproduces this exactly on an untruncated chain; with truncation,
the deviation is a direct measure of the error of the method.

**Output.** With `tdnrg_spec` set to a list of correlators of doublet operators,
named as in `specd` (for example `A_d-A_d`, or `A_d-A_d-u A_d-A_d-d` for
symmetry types that resolve the spin), the final or local run writes
`tdnrg_spec_<name>.bin` ([format](output-formats.md#tdnrg_spec_namebin)).
It holds the weights binned in $x$ and $|\Omega|$, with
`tdnrg_spec_bins` bins per decade on both axes. The cost per shell is
$n_a^2n_b$ for each pair of subspaces. `tdnrg/tdnrgavg.py --spec <name>
--times ... --broaden b` averages the runs of several $z$ and broadens
$\delta(\omega-x)$ with the log-Gaussian kernel of
[the averaging section](#averaging-over-z-smoothing-and-the-long-time-limit).
It replaces $\mathcal{P}/(\omega-x)$ by the Hilbert transform of the same
kernel, so that the broadened $G$ stays analytic in the upper half-plane.
`--times` accepts `inf` for the long-time limit. Results are in
[the published comparisons](tdnrg-spectral-literature.md).

## Work Distribution and Loschmidt Echo

Set `tdnrg_work=true` in the **final** run to measure the work done on the
system by a sudden quench. The two energy measurements refer to the entire
Wilson chain. With $a,b$ labelling the complete initial and final bases,
including environment states and multiplet partners,

$$
P(W)=\sum_{a,b}p_a^i\thinspace|\langle b^f|a^i\rangle|^2
          \delta\negthinspace\left(W-(E_b^f-E_a^i)\right),\qquad
p_a^i=\frac{e^{-E_a^i/T}}{Z_i}.
$$

The initial run sets $T$. Work can have either sign. In particular, use
the **total** energies, including the seed energy origin and all subsequent
ground-state shifts. Adding a constant $C$ to $H^f$ shifts $W$ by $C$.
In units with $\hbar=1$, the thermal Loschmidt amplitude and echo are

$$
G(t)=\mathrm{Tr}\negthinspace\left[\rho^i e^{iH^it}e^{-iH^ft}\right]
     =\int dW\thinspace P(W)e^{-iWt},\qquad L(t)=|G(t)|^2 .
$$

The shift multiplies $G(t)$ by $e^{-iCt}$ and leaves $L(t)$ invariant.
For a pure initial eigenstate the echo is its return probability. At finite
temperature the thermal trace is taken **before** squaring the amplitude.

On a long chain, a shell excitation can be smaller than the rounding error
in the total ground-state energy. The solver keeps the excitation relative
to the shell ground state separate from the ground-state shifts. It sums
the shifts forward from the seed for work near zero and backward from the
last shell for work near $\Delta E_0=E_0^f-E_0^i$. For a line near the
edge, it evaluates the phase as
$e^{-i\Delta E_0 t}e^{-i(W-\Delta E_0)t}$. The first factor matters for
the complex amplitude and for interference between different twists.

### Transitions between shells

Use the NRG approximation for the energies of **discarded** states of both
Hamiltonians. The projected density matrix used for $O(t)$ has already
summed over the initial energies, so it cannot resolve $W$. Instead, for
each pair of discard shells:

1. **Same shell $m$.** An initial discarded multiplet $l$ and a final
   discarded multiplet $r$ in sector $I$ contribute
   $\mathrm{mult}(I)\thinspace P^i_{ll}(m)|S_{rl}(m)|^2$ at
   $W=E_r^f(m)-E_l^i(m)$.
2. **Initial shell $m$ earlier.** For each $l\in D^i(m)$ start with
   $A_m=v v^\dagger$ on $K^f(m)$, $v_k=S_{kl}(m)$. At each later
   shell $n$, form
   $A_n=d^{-1}U^f(n)^\dagger[A_{n-1}^{KK}\otimes 1_d]U^f(n)$.
   For $r\in D^f(n)$, record
   $\mathrm{mult}(I_r)P^i_{ll}(m)(A_n)_ {rr}$ at
   $E_r^f(n)-E_l^i(m)$. The factor $1/d$ accounts for one site already
   traced in $P^i_{ll}(m)$.
3. **Final shell $m$ earlier.** For each $r\in D^f(m)$ start on
   $K^i(m)$ with $v_k=S_{rk}(m)^*$. Propagate $v v^\dagger$ with
   $U^i(n)$ and **without** $1/d$. For $l\in D^i(n)$, record
   $\mathrm{mult}(I_l)P^i_{ll}(n)(A_n)_ {ll}$ at
   $E_r^f(m)-E_l^i(n)$. Here the thermal weight already counts the
   environment of the later shell.

Only the kept block continues to the next shell. This counts every pair once,
even when the two truncations differ. The solver processes up to 128 earlier
energies at a time and rereads later checkpoints for each batch. At fixed
state counts the number of shell pairs grows quadratically with chain length.

Completeness gives $\int P(W)\thinspace dW=G(0)=L(0)=1$ and the Jarzynski equality
$\langle e^{-W/T}\rangle=Z_f/Z_i$ for the two complete-basis Hamiltonians.
Without a quench $P(W)=\delta(W)$. On an untruncated chain the first moment
is $\mathrm{Tr}[\rho^i(H^f-H^i)]$; truncation changes both Hamiltonians.
The [output bins](output-formats.md#tdnrg_workbin-and-tdnrg_echodat)
preserve probability and mean work. Higher moments and $G(t\ne 0)$ depend
on the bin width. For a fluctuation-relation check use
fine bins and a temperature at which the negative-work tail is representable:
even tiny probabilities can matter after multiplication by $e^{-W/T}$.

### Example: Anderson level quench

From the repository root, with the executables in `build/` and NumPy installed:

```sh
PYTHONPATH=tdnrg python3 - <<'PY'
from pathlib import Path
from quench import QuenchSetup, run_quench

setup = QuenchSetup(
    param=dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0,
               band="flat", bandrescale=1.0, discretization="Z", Lambda=3,
               Nmax=10, tri="old", keep=100, keepmin=0, keepenergy=-1,
               ops="n_d", T=0.01),
    initial=dict(eps=-0.2, U=0.4, Gamma=0.05),
    final=dict(eps=0.0, U=0.4, Gamma=0.05),
    extra_final=dict(tdnrg_work="true", tdnrg_tmax=100))
run_quench("build/work-example", setup, str(Path("build").resolve()), Nz=2)
PY
python3 tdnrg/tdnrgavg.py --work build/work-example/z*/f
python3 tdnrg/tdnrgavg.py --echo build/work-example/z*/f --times 0 1 10 100
```

In the exact model the initial level is particle-hole symmetric, so
$\langle n_d\rangle_i=1$ and $\langle W\rangle=0.2\langle n_d\rangle_i=0.2$.
This short, truncated example gives about $0.203$. `--work` writes the
combined lines with weights divided by $N_z$ to `tdnrg_work-avg.dat`.
For a Python calculation, use `w, p, parts = read_work(path, split=True)`
and `loschmidt(w, p, times, parts)` from `tdnrgavg` to retain the
edge splittings recorded in the [work file](output-formats.md#tdnrg_workbin-and-tdnrg_echodat).
`--echo` writes $t,\mathrm{Re}\thinspace\bar G,\mathrm{Im}\thinspace\bar G,|\bar G|^2,\bar L$
to `tdnrg_echo-avg.dat`. The fourth column is the echo from the averaged
distribution; the fifth averages the echoes of the individual chains.
The two differ when the complex amplitudes vary with $z$.

For the [illustrated examples and checks](tdnrg-work.md), compare the
resonant-level echo with an exact one-particle determinant, follow an
interacting quench from the Kondo regime to mixed valence, and test the
Crooks and Jarzynski relations on a truncated chain.

## Correspondence With the Code

| Symbol | Code |
|---|---|
| $U(m)$, $K(m)$, $D(m)$ | `DiagInfo<S>(m, P)`, `Eigen::Krange()`, `Eigen::Drange()` |
| $R^i(m)$ (full density matrix) | `rhoFDM` of shell $m$, from `calc_fulldensitymatrix` |
| $R^i(m)$ (single shell) | `rho` of shell $m$, from `calc_densitymatrix` |
| $A(m)$, $\rho_A$ | `TDNRGLocalOp::for_each_block`, `TDNRG::projected_density` with `rhogs` or `rhofdm` |
| $P^i(m)$ | `init_rho_FDM_diagonal(m, ...)`, normalized so that $\sum_I\mathrm{mult}(I)\thinspace\mathrm{tr}\thinspace P^i_I(m)=w_m$ |
| $d$ | the dimension of the site space; $d^{N-m}$ enters `wnfactor` |
| $O_{rs}(m)$ | singlet operators (`ops`) recalculated with all states (`do_recalc_all`) |
| $d_{ab}(m)$, spectral weights | doublet operators (`opd`, requested by `tdnrg_spec`); `TDNRG::accumulate_spectral`, `TDNRGSpectral` |
| $P(W),G(t),L(t)$ | `TDNRGWork`, `WorkDistribution` in `c++/tdnrg_work.hpp`; `Eigen::values.abs_zero` and the ground-state shifts of both runs |

## Running a Quench

For a [local operator quench](#local-operator-quenches), run `nrginit++`
and `nrg` once with `tdnrg=local` and `tdnrg_apply` in `param`.

For a Hamiltonian quench, prepare the two runs directly with `nrginit++`,
which writes `seed.vec` beside `data` for `tdnrg=initial` and `tdnrg=final`:

```sh
(cd initial && nrginit++ && nrg --checkpoint-dir ckpt)
(cd final && nrginit++ && nrg)
```

This works for every symmetry type and model that `nrginit++` supports, real
or complex (`options=COMPLEX`). Both runs must use the same model, so that the
seed bases agree; the parameters in `[extra]` and the `variant` may differ.
The basis fingerprint in `seed.vec` contains the `model` setting, the symmetry
type and the seed basis states, so runs prepared with different models are
rejected. The Python driver
[`tdnrg/quench.py`](https://github.com/rokzitko/nrgljubljana/blob/master/tdnrg/quench.py)
prepares and runs both calculations for several $z$. Alternatively, both
Hamiltonians can come from one `nrginit++` template, instantiated twice with
different `[extra]` values (real; see
[reusable templates](nrginit-workflow.md#reusable-templates)):

```sh
(cd bundle && nrginit++)            # param with options=GENERATE_TEMPLATE
(cd initial && instantiate --template-dir ../bundle --seed-vectors && nrg --checkpoint-dir ckpt)
(cd final && instantiate --template-dir ../bundle --seed-vectors && nrg)
```

The two runs of a quench must be prepared the same way: the basis fingerprints
of `seed.vec` from `nrginit++` and from `instantiate` differ.

`initial/param` sets `tdnrg=initial`, `resume=true` and the temperature `T` of
the initial state. `final/param` sets `tdnrg=final` and
`tdnrg_initial=../initial/ckpt`. `Nmax` and the symmetry must agree; the
model parameters (`U`, the level, `Gamma`, `B`) and the chain coefficients
may differ. For a quench of the chain itself, use `band=manual` and
`tri=manual` (for a template, already when generating it), and supply different coefficient tables
(`xi.dat`, `zeta.dat`, `theta.dat`, see
[manual scalar chains](nrginit-workflow.md#manual-scalar-chains)) in the two
run directories; the site-zero onsite energy must be zero. The final run writes `tdnrg_<op>.dat` for each singlet operator
in `ops` ([format](output-formats.md#tdnrg_opdat)). The initial run computes
the full density matrix (`rhofdm<N>`) and the discarded-state weights
(`rhodd<N>`), and copies `seed.vec`, into its checkpoint directory.

The final run checks that both `seed.vec` files use the same seed basis, that
the energy scales $\omega_m$ of all shells agree with those recorded by the
initial run (`tdnrg_scales`: same $\Lambda$, $z$, discretization and
`bandrescale`), that
its own `seed.vec` matches its `data`, and that all files read from the
checkpoint directory belong to one calculation.
The `tdnrg_scales` header identifies the original seed data and the
checkpoint calculation. Older scalar-chain checkpoints can be checked
against the data fingerprint in the checkpoint itself. For older checkpoints
with a combined data and sidecar fingerprint, replay the initial calculation
with its existing resumable checkpoints to export the seed data identity.

For work calculations, `tdnrg_scales` also supplies the initial seed energy
at `Ninit` and the physical ground-state increment at each subsequent
iteration (third column). If this column is missing, rerun `tdnrg=initial`
with its existing resumable checkpoints to export the increments. Other
TDNRG observables need only the shell indices and energy scales.

## Averaging Over z, Smoothing and the Long-Time Limit

A single Wilson chain represents the bath by a discrete set of energies, so
$O(t)$ of one run contains undamped oscillations at the frequencies
$E_r-E_s$ of each shell. Averaging over the twist $z$ of the logarithmic
discretization reduces them. `tdnrg/tdnrgavg.py` evaluates

$$
O(t)=\frac{1}{N_z}\sum_z\sum_{\rm bins} W\cos\omega t
$$

from the binned weights `tdnrg_<op>.bin` of the final or local runs for $N_z$ values of
$z$. With `--broaden b`, each frequency is in addition replaced by the
normalized log-Gaussian distribution of NRG spectral functions,

$$
P(\omega';\omega)=\frac{e^{-b^2/4}}{b\sqrt{\pi}\thinspace\omega}
\exp\left[-\left(\frac{\ln(\omega'/\omega)}{b}\right)^2\right],
$$

which damps the oscillation of a frequency $\omega$ for
$t\gtrsim1/(b\omega)$ and leaves $O(0)$ and the static part unchanged. The
smoothing is an approximation: it also distorts the dynamics on the time scale
$1/\omega$ at the level of $b$.

Anders and Schiller [PRB 74, 245113 (2006), Eq. (42)] instead damp the
oscillating terms of shell $m$,

$$
\cos[(E_r-E_s)t]\to\cos[(E_r-E_s)t]\thinspace e^{-\alpha\thinspace\omega_m t},
$$

with $\omega_m$ the energy scale of the shell and $\alpha$ of order one
(`tdnrg_alpha`, or `tdnrgavg.py --alpha` on the binned weights). The damping
imitates the continuum of the bath, which a Wilson chain lacks. It also damps
physical oscillations, such as a precession, and must then be zero. Like the
smoothing, it changes neither $O(0)$ nor the static part. In both rescaled
and `absolute=true` calculations, $\omega_m$ is the physical Wilson scale.
The zero-frequency bins for observables and spectra include frequencies
of magnitude at most $10^{-10}\omega_m$.

The $t\to\infty$ limit of TDNRG, the static part, is given by the diagonal
weights of the discarded states. It differs from the thermodynamic value
$O_f$ of the final Hamiltonian at the same $T$ by a few percent (Anders and
Schiller 2006; Nghiem and Costi 2014). This is a property of the Wilson chain:
it decreases as $\Lambda\to1$, and neither averaging over $z$ nor smoothing
removes it. `tdnrg/diagnostics/check_run.py` reports it, as
$100(O(\infty)-O_f)/O_f$, together with the exact identities of
[the previous section](#exact-identities), for any set of runs computed with
`fdmexpv=true` in both runs.

## Exact References

`test/scientific/ed_siam.py` (`quench`) evaluates $O(t)$ by dense exact
diagonalization of a short Anderson chain, with the thermal initial state of
$H^i$. When no states are discarded before the last shell, the NRG
approximation is exact and TDNRG must reproduce it to rounding error. The same
holds with truncation if the chain is cut (zero hopping) beyond the truncated
shells, because the discarded states are then exact eigenstates. `test/scientific/quench_free.py` gives the exact
noninteracting ($U=0$) result on chains of arbitrary length, for comparison
with long Wilson chains. `rlm_wide_band` in the same file is the exact
continuum result for a resonant level in the wide-band limit at any $T$
[Anders and Schiller, PRB 74, 245113 (2006), Eqs. (49)-(51)].
