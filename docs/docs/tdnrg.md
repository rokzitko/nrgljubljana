# Time-Dependent NRG: Formalism and Conventions

This page fixes the equations that the time-dependent NRG (TDNRG) implementation
follows. It describes a sudden quench: the system is in equilibrium with an
initial Hamiltonian \(H^i\) for \(t<0\), and it evolves with a final Hamiltonian
\(H^f\) for \(t>0\). The quantity computed is

\[
O(t)=\mathrm{Tr}\left[\rho^i\, e^{iH^ft}\,O\,e^{-iH^ft}\right],
\qquad
\rho^i=\frac{e^{-H^i/T}}{\mathrm{Tr}\,e^{-H^i/T}},
\]

for an impurity operator \(O\). The construction follows F. B. Anders and
A. Schiller, Phys. Rev. Lett. 95, 196801 (2005) and Phys. Rev. B 74, 245113
(2006), with the full-density-matrix initial state of H. T. M. Nghiem and
T. A. Costi, Phys. Rev. B 89, 075118 (2014) and 90, 035129 (2014).

## Two Wilson Chains on One Basis

\(H^i\) and \(H^f\) are two NRG Hamiltonians with the same site Hilbert
spaces: the same symmetry, the same number of channels and the same chain
length. They may differ in the seed (the impurity together with the first chain
site, e.g. \(\varepsilon_d\), \(U\), \(B\) or \(\Gamma\)) and in the
chain coefficients (a bath quench, e.g. a changed bath potential or a cut
chain). The overlaps below do not involve the chain coefficients; for a
quench of the bath alone, both chains should still be generated on the same
logarithmic grid (\(\Lambda\), \(z\)), so that shell \(m\) describes the
same energy window in both runs. Both runs iterate over
the shells \(m=m_0,\dots,N\), where \(m_0\) is the seed shell and \(N\) the last
shell. \(d\) is the dimension of the site Hilbert space added at each shell.

At shell \(m\), \(|r\rangle_m^f\) denotes an eigenstate of \(H^f_m\) with energy
\(E^f_{r}(m)\) in absolute units, i.e. the rescaled energy multiplied by the
energy scale \(\omega_m\). The states of shell \(m\) are split into kept
(\(K\)) and discarded (\(D\)) states. At the last shell, all states count as
discarded. Environment states \(|e\rangle_m\) span the sites
\(m+1,\dots,N\), so \(e\) takes \(d^{N-m}\) values. The same notation, with
superscript \(i\), is used for the initial Hamiltonian.

## Complete Basis and the Single-Shell Sum

The Anders–Schiller basis of each Hamiltonian is

\[
\sum_{m=m_0}^{N}\sum_{l\in D(m)}\sum_e |l e\rangle_m\langle l e|_m=1,
\]

and the kept states of shell \(m\) are completed by the discarded states of
later shells:

\[
\sum_{k\in K(m)}\sum_e |k e\rangle_m\langle k e|_m
=\sum_{m'>m}\sum_{l\in D(m')}\sum_{e'} |l e'\rangle_{m'}\langle l e'|_{m'} .
\]

The NRG approximation is \(H^f|l e\rangle_m\approx E^f_l(m)|l e\rangle_m\) for
the final Hamiltonian. Inserting the final-Hamiltonian basis on both sides of
\(O\) and using the completeness relation to fold pairs of different shells
into the earlier of the two shells gives

\[
O(t)=\sum_{m=m_0}^{N}\;\sum_{(r,s)\notin KK}
O_{rs}(m)\,\rho^{i\to f}_{sr}(m)\,e^{i[E^f_r(m)-E^f_s(m)]t}.
\]

The sum over \((r,s)\) runs over all states of shell \(m\) except pairs with
both states kept. \(O_{rs}(m)={}^f_m\langle r|O|s\rangle_m^f\) is the impurity
operator recalculated in the final-Hamiltonian basis. Because \(O\) acts on the
impurity only, its matrix elements are diagonal in the environment, and the
environment can be traced out of the density matrix:

\[
\rho^{i\to f}_{sr}(m)=\sum_e {}^f_m\langle s e|\,\rho^i\,|r e\rangle^f_m .
\]

The energies enter only as differences within one shell, so the absolute
energy reference of each shell drops out.

## Overlaps Between the Two Eigenbases

Both runs build shell \(m\) from their kept states of shell \(m-1\) and the new
site. With \(U(m)\) the matrix whose columns are the eigenvectors of shell
\(m\) in this product basis,

\[
S(m)=U^f(m)^\dagger\left[S^{KK}(m-1)\otimes 1_d\right]U^i(m),
\qquad
S_{rl}(m)={}^f_m\langle r|l\rangle_m^i .
\]

\(S^{KK}(m-1)\) is the block of \(S(m-1)\) with both states kept. \(S(m)\) has
a row for every final state and a column for every initial state of shell
\(m\), and it does not depend on the chain coefficients. The recursion starts
from the seed overlap

\[
S(m_0)=V^{f\,\dagger}V^{i},
\]

where the columns of \(V^{i,f}\) are the eigenvectors of the two seed
Hamiltonians in a common seed basis. For real calculations the adjoints are
transposes. The eigenvectors are stored (one per row, i.e. as
\(V^\dagger\)) in `seed.vec`, written by `nrginit++` when
`tdnrg` is set in `[param]`, or by `instantiate --seed-vectors` when both runs
are instantiated from one template, with different `[extra]` values. Environment states are shared, so
\({}^f_m\langle r e|l e'\rangle^i_m=S_{rl}(m)\,\delta_{ee'}\).

With symmetries, \(S\) is block diagonal in the invariant subspaces and the
recursion has the form of the recalculation of a scalar (singlet) operator,
with the left and right unitaries taken from different runs. The reduced
matrix elements of the identity carry no multiplicity factor.

## The Projected Initial Density Matrix

The full density matrix of the initial Hamiltonian is

\[
\rho^i=\sum_{m'=m_0}^{N}\sum_{l\in D^i(m')}\sum_{e'} p_l(m')\,
|l e'\rangle^i_{m'}\langle l e'|^i_{m'},
\qquad
p_l(m')=\frac{e^{-E^i_l(m')/T}}{Z},
\]

with \(Z=\sum_{m'}d^{N-m'}\sum_{l\in D^i(m')}e^{-E^i_l(m')/T}\). The contributions
to \(\rho^{i\to f}(m)\) fall into three groups.

**Later shells, \(m'>m\).** These states lie in the kept space
\(K^i(m)\otimes\{e\}\). Tracing the environment gives the reduced density
matrix \(R^i(m)\) on \(K^i(m)\), which is the backward full-density-matrix
sweep of the initial run.

**The same shell, \(m'=m\).** Tracing the environment gives the diagonal
\(P^i(m)=\mathrm{diag}\,[d^{N-m}p_l(m)]\) on \(D^i(m)\).

Together, with \(\varrho^i(m)=R^i(m)\oplus P^i(m)\) on all initial states of
shell \(m\),

\[
\rho^{i\to f}(m)\;\ni\;S(m)\,\varrho^i(m)\,S(m)^\dagger .
\]

**Earlier shells, \(m'<m\).** A discarded state \(|l e'\rangle_{m'}^i\) has its
environment \(e'\) on the sites \(m'+1,\dots,N\). Part of it, the sites
\(m'+1,\dots,m\), belongs to the system at shell \(m\). Expanding the final
states of shell \(m\) in final states of shell \(m'\) gives a forward
recursion. Define on \(K^f(m)\)

\[
X(m)=S^{K D}(m)\,P^i(m)\,S^{K D}(m)^\dagger,
\]

with \(S^{KD}(m)\) the block of kept final rows and discarded initial columns.
Then

\[
F(m)=\frac{1}{d}\,U^f(m)^\dagger\left\{\left[F^{KK}(m-1)+X(m-1)\right]\otimes 1_d\right\}U^f(m),
\qquad F(m_0)=0,
\]

on all final states of shell \(m\). The factor \(1/d\) moves one site from the
traced environment into the system: for \(\rho=A\otimes 1_{\rm env}\),
\(\mathrm{Tr}_{m+1\dots N}\rho=d^{-1}\,(\mathrm{Tr}_{m\dots N}\rho)\otimes 1_d\).
The recursion has the form of a forward singlet-operator recalculation in the
final run.

In total,

\[
\rho^{i\to f}(m)=S(m)\,\varrho^i(m)\,S(m)^\dagger+F(m).
\]

### Single-shell initial state

The original Anders–Schiller construction uses the equilibrium density matrix
of the last shell only, \(\rho^i=e^{-H^i_N/T}/Z_N\) with \(T\) of the order of
\(\omega_N\). This is the special case \(P^i(m)=0\) for \(m<N\). Then \(F=0\),
and \(R^i(m)\) is the DMNRG density matrix of the initial run. The full density
matrix removes the restriction on \(T\) and gives the correct thermal initial
state at any temperature.

## Exact Identities

These identities follow from completeness alone. They hold for any truncation,
so they test the implementation, not the NRG approximation.

- **Trace.**
  \(\sum_m\sum_{l\in D^f(m)}\rho^{i\to f}_{ll}(m)=\mathrm{Tr}\,\rho^i=1\).
- **Initial value.** \(O(0)=\mathrm{Tr}[\rho^iO]\), the full-density-matrix
  expectation value of the initial run (`fdmexpv` evaluated at the seed
  shell).
- **No quench.** For \(H^i=H^f\), \(S(m)\) is the identity, \(X(m)\) and
  \(F(m)\) vanish, and \(\rho^{i\to f}(m)\) outside the \(KK\) block is the
  diagonal \(P^i(m)\). Only \(r=s\) terms remain, so \(O(t)\) is constant and
  equal to the equilibrium value.

The long-time limit, the sum of the terms with \(E^f_r(m)=E^f_s(m)\), is
affected by the NRG approximation. Its deviation from the thermal value of
\(H^f\) at the appropriate temperature is a known systematic error of TDNRG,
typically a few percent. It decreases with smaller \(\Lambda\) and with
\(z\)-averaging (Anders and Schiller 2006; Nghiem and Costi 2014).

## Real Form and Symmetries

With the weights \(w_{rs}(m)=O_{rs}(m)\rho^{i\to f}_{sr}(m)\) and
\(\omega_{rs}=E^f_r(m)-E^f_s(m)\),

\[
O(t)=\sum_m\sum_{(r,s)\notin KK}\left[\mathrm{Re}\,w_{rs}(m)\cos\omega_{rs}t
-\mathrm{Im}\,w_{rs}(m)\sin\omega_{rs}t\right].
\]

Hermiticity of \(O\) and \(\rho^{i\to f}\) gives \(w_{sr}=w_{rs}^*\), so the
imaginary parts of the two orders of a pair add up in the sine term. For real
Hamiltonians, real \(O\), and a real symmetric \(\rho^i\), the weights are real
and only the cosine terms remain. Complex calculations (`options=COMPLEX`)
have sine terms in general, e.g. for a spin that precesses about a field with a
\(y\) component.

With a symmetry that both Hamiltonians share, \(\rho^{i\to f}\) is block
diagonal in the invariant subspaces. Only operators that are scalars of the
symmetry (singlets) have nonzero expectation values. The traces over a
non-Abelian multiplet contribute the factor \(\mathrm{mult}(I)\) of the
subspace:

\[
O(t)=\sum_m\sum_I \mathrm{mult}(I)\sum_{(r,s)\in I,\;\notin KK}
\left[\mathrm{Re}\,w_{rs}(m)\cos\omega_{rs}t-\mathrm{Im}\,w_{rs}(m)\sin\omega_{rs}t\right].
\]

## Correspondence With the Code

| Symbol | Code |
|---|---|
| \(U(m)\), \(K(m)\), \(D(m)\) | `DiagInfo<S>(m, P)`, `Eigen::Krange()`, `Eigen::Drange()` |
| \(R^i(m)\) (full density matrix) | `rhoFDM` of shell \(m\), from `calc_fulldensitymatrix` |
| \(R^i(m)\) (single shell) | `rho` of shell \(m\), from `calc_densitymatrix` |
| \(P^i(m)\) | `init_rho_FDM_diagonal(m, ...)`, normalized so that \(\sum_I\mathrm{mult}(I)\,\mathrm{tr}\,P^i_I(m)=w_m\) |
| \(d\) | the dimension of the site space; \(d^{N-m}\) enters `wnfactor` |
| \(O_{rs}(m)\) | singlet operators (`ops`) recalculated with all states (`do_recalc_all`) |

## Running a Quench

Prepare the two runs directly with `nrginit++`, which writes `seed.vec` beside
`data` when `tdnrg` is set in `[param]`:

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
prepares and runs both calculations for several \(z\). Alternatively, both
Hamiltonians can come from one `nrginit++` template, instantiated twice with
different `[extra]` values (QS and QSZ, real; see
[reusable QS and QSZ Anderson templates](nrginit-workflow.md#reusable-qs-and-qsz-anderson-templates)):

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
the energy scales \(\omega_m\) of all shells agree with those recorded by the
initial run (`tdnrg_scales`: same \(\Lambda\), \(z\), discretization and
`bandrescale`), that
its own `seed.vec` matches its `data`, and that all files read from the
checkpoint directory belong to one calculation.

## Averaging Over z, Smoothing and the Long-Time Limit

A single Wilson chain represents the bath by a discrete set of energies, so
\(O(t)\) of one run contains undamped oscillations at the frequencies
\(E_r-E_s\) of each shell. Averaging over the twist \(z\) of the logarithmic
discretization reduces them. `tdnrg/tdnrgavg.py` evaluates

\[
O(t)=\frac{1}{N_z}\sum_z\sum_{\rm bins} W\cos\omega t
\]

from the binned weights `tdnrg_<op>.bin` of the final runs for \(N_z\) values of
\(z\). With `--broaden b`, each frequency is in addition replaced by the
normalized log-Gaussian distribution of NRG spectral functions,

\[
P(\omega';\omega)=\frac{e^{-b^2/4}}{b\sqrt{\pi}\,\omega}
\exp\left[-\left(\frac{\ln(\omega'/\omega)}{b}\right)^2\right],
\]

which damps the oscillation of a frequency \(\omega\) for
\(t\gtrsim1/(b\omega)\) and leaves \(O(0)\) and the static part unchanged. The
smoothing is an approximation: it also distorts the dynamics on the time scale
\(1/\omega\) at the level of \(b\).

Anders and Schiller [PRB 74, 245113 (2006), Eq. (42)] instead damp the
oscillating terms of shell \(m\),

\[
\cos[(E_r-E_s)t]\to\cos[(E_r-E_s)t]\,e^{-\alpha\,\omega_m t},
\]

with \(\omega_m\) the energy scale of the shell and \(\alpha\) of order one
(`tdnrg_alpha`, or `tdnrgavg.py --alpha` on the binned weights). The damping
imitates the continuum of the bath, which a Wilson chain lacks. It also damps
physical oscillations, such as a precession, and must then be zero. Like the
smoothing, it changes neither \(O(0)\) nor the static part.

The \(t\to\infty\) limit of TDNRG, the static part, is given by the diagonal
weights of the discarded states. It differs from the thermodynamic value
\(O_f\) of the final Hamiltonian at the same \(T\) by a few percent (Anders and
Schiller 2006; Nghiem and Costi 2014). This is a property of the Wilson chain:
it decreases as \(\Lambda\to1\), and neither averaging over \(z\) nor smoothing
removes it. `tdnrg/diagnostics/check_run.py` reports it, as
\(100(O(\infty)-O_f)/O_f\), together with the exact identities of
[the previous section](#exact-identities), for any set of runs computed with
`fdmexpv=true` in both runs.

## Exact References

`test/scientific/ed_siam.py` (`quench`) evaluates \(O(t)\) by dense exact
diagonalization of a short Anderson chain, with the thermal initial state of
\(H^i\). When no states are discarded before the last shell, the NRG
approximation is exact and TDNRG must reproduce it to rounding error. The same
holds with truncation if the chain is cut (zero hopping) beyond the truncated
shells, because the discarded states are then exact eigenstates. `test/scientific/quench_free.py` gives the exact
noninteracting (\(U=0\)) result on chains of arbitrary length, for comparison
with long Wilson chains. `rlm_wide_band` in the same file is the exact
continuum result for a resonant level in the wide-band limit at any \(T\)
[Anders and Schiller, PRB 74, 245113 (2006), Eqs. (49)-(51)].
