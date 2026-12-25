# Spectral Function After a Quench: Exact Tests

Without truncation, the [nonequilibrium spectral function](tdnrg.md#spectral-function-after-the-quench)
$A(\omega,t)$ of TDNRG agrees with exact diagonalization to $2\times10^{-10}$. With truncation, the sum rule at $t>0$ is violated
by 4–8% for the interacting models tested here and by up to 17% for $U=0$. Two scripts produce these results:

- `test/tdnrg/check_spectral.py`, the test `tdnrg_spectral` (label `tdnrg`,
  10–30 s), with fixed tolerances;
- `tdnrg/diagnostics/spectral_exact/run.py`, which repeats two of the exact
  comparisons on a dense $\omega$ mesh, adds $z$-averaged truncated runs,
  and writes `summary.dat` and the figure below (1–3 minutes with 8 parallel
  runs).

The post-processing in `tdnrg/tdnrgavg.py` (log-Gaussian broadening, the
Hilbert transform of the principal-value part, Lorentzians of width
$\eta_0|x|$) is tested separately in `tdnrg_avg`
(`test/tdnrg/check_tdnrgavg.py`) against direct numerical integration of the
kernel, to a relative accuracy of $10^{-3}$, including a weight at
$|x|=10^{-18}$.

## Model and Exact Reference

All tests use the Anderson model with a flat band of half-width $D=1$ and
$\Gamma=0.08$. Unless a table gives other parameters, the quench is

$$
\varepsilon_d=-0.17,\mkern5mu U=0.7\quad\longrightarrow\quad\varepsilon_d=0.05,\mkern5mu U=0.3
$$

at $t=0$, and $U=0$ in both Hamiltonians in the noninteracting cases. The initial state is the thermal (FDM) density matrix of $H^i$.
The exact reference (`dense_quench_spectral` in
`test/scientific/ed_siam.py`) diagonalizes $H^i$ and $H^f$ of the same
finite Wilson chain in the full Fock space and evaluates

$$
A(\omega,t)=-\frac{1}{\pi}\mathrm{Im}\sum_{a,b,c}\rho_{ca}\thinspace e^{-i(E_c-E_a)t}
\left[\frac{d_{ab}d^\dagger_{bc}}{\omega-(E_b-E_a)+i\eta}
+\frac{d^\dagger_{ab}d_{bc}}{\omega-(E_c-E_b)+i\eta}\right],
$$

with $\rho=e^{-\beta H^i}/Z$ in the eigenbasis $\lbrace|a\rangle\rbrace$ of $H^f$.
This is the exact two-time Green function of the finite chain at the reference
time $t=t_2$. Without truncation the TDNRG expression with
$(a,b,c)\notin KKK$ and shell energies is an exact rewriting of it, so the
two agree to rounding. At $t=\infty$ only the terms with
$E_c=E_a$ (degenerate within $10^{-9}$) remain. Both sides are broadened with the
same Lorentzian of width $\eta=0.05$.

## Tests Without Truncation

| Case | Setup | Quantity | Tolerance | Result |
|---|---|---|---|---|
| exact | QS, $\Lambda=2$, 3 bath sites, all states kept, $T=0.05$ | $A(\omega,t)$ for $t=0,1,7.3,50,\infty$ | $10^{-8}$ | $5.5\times10^{-11}$ |
| cut chain | QS, chain cut after site 2 (hoppings $\xi_n=0$ for $n\ge2$), $N_{\max}=7$, `keep=120` | $A(\omega,t)$ | $10^{-8}$ | $5.5\times10^{-11}$ |
| field quench | QSZ, as above, with $B=0.05$ switched off, both spin components | $A_\uparrow$, $A_\downarrow$ | $10^{-8}$ | $5.8\times10^{-11}$ |
| complex | U1, `COMPLEX`, $\varepsilon_d=-0.3$, $U=0.7$, field rotated from $x$ to the $yz$ plane, 2 bath sites | $A_\uparrow$, $A_\downarrow$, cross correlator $\langle\lbrace d_\uparrow,d^\dagger_\downarrow\rbrace\rangle$ | $10^{-8}$ | $9.3\times10^{-11}$ |
| $U=0$ | QS, $U=0$ in $H^i$ and $H^f$ | $A(\omega,t)$, and its change with $t$ | $10^{-8}$ | $1.8\times10^{-10}$; $4\times10^{-15}$ |
| sum rule | all of the above | $\int A\thinspace d\omega-1$ at all $t$ | $10^{-12}$ | $\le 3.3\times10^{-15}$ |

The cut chain tests the parts of the method that the untruncated chain does
not reach: the kept–discarded and forward contributions of
$\rho^{i\to f}(m)$, the exclusion of $KKK$, and the decomposition over
shells. States are discarded only beyond the cut, where the sites are decoupled. The discarded states are therefore
exact eigenstates of $H^f$, the shell-energy
approximation is exact, and TDNRG must reproduce the exact result.

The complex case has complex weights $W$, so both the
$\mathrm{Re}[We^{-i\Omega t}]\delta(\omega-x)$ and the principal-value parts
have contributions at $t=0$. The integral of the cross correlator is zero.

## Tests With Truncation

Three relations are exact for any truncation. The test uses $\Lambda=3$, $T=10^{-4}$ and the energy cutoff `keepenergy` =
$E_{\rm cut}=6$ (with `keep=100000`, so that QS and QSZ truncate identically):

| Relation | Tolerance | Result |
|---|---|---|
| sum rule at $t=0$, $\int A(\omega,0)\thinspace d\omega=1$, from the completeness of the Anders–Schiller basis | $10^{-10}$ | about $10^{-15}$ |
| no quench ($H^i=H^f$), $t=0$: $A(\omega,0)$ is the equilibrium FDM spectral function of $H^f$ | $3\times10^{-4}$ | $1.1\times10^{-4}$, the bin resolution |
| QS and QSZ give the same $A(\omega,t)$ | $10^{-8}$ | $1.3\times10^{-14}$ |

At $t>0$, the sum rule and the time independence without a quench hold only
within the TDNRG approximation (see
[the formalism](tdnrg.md#spectral-function-after-the-quench)). The test prints
these deviations without a tolerance.

## Size of the Approximation at $t>0$

From `tdnrg/diagnostics/spectral_exact/summary.dat` ($N_z=8$,
log-Gaussian $b=0.4$; deviations of spectra measured over
$|\omega|\ge10^{-3}$ relative to the maximum):

| Run | $\max_{t>0}\lvert\int A-1\rvert$, $z=1$ | same, $N_z=8$ | $\int A-1$ at $t\to\infty$ |
|---|---|---|---|
| quench, $E_{\rm cut}=6$ | 0.077 | 0.053 | +0.028 |
| quench, $E_{\rm cut}=10$ | 0.069 | 0.044 | +0.026 |
| no quench, $E_{\rm cut}=6$ | 0.037 | 0.038 | −0.026 |
| $U=0$, $E_{\rm cut}=6$ | 0.174 | 0.114 | +0.091 |
| $U=0$, $E_{\rm cut}=10$ | 0.097 | 0.083 | +0.055 |

For the interacting quench the deviation of the sum rule
decreases only slowly with $E_{\rm cut}$. Averaging over $z$ reduces the
oscillating part, but not the offset of about +3% at long times.

**No quench.** $A(\omega,t)$ stays equal to the equilibrium FDM spectral
function at $t=0$ (deviation 0.000) and deviates by about 1% at
$t=100$, $10^4$ and $\infty$. The time dependence comes from the
kept–kept off-diagonal elements of $\rho^{i\to f}(m)$ between shells, which
oscillate with shell energies instead of cancelling.

**Noninteracting final Hamiltonian.** For $U=0$ the exact $A(\omega,t)$
is the equilibrium spectral function of $H^f$ at every $t$. With
truncation the TDNRG result deviates from it by 20–32% (relative to the
maximum) at $t=0$, $100$, $10^4$ and $\infty$, for $E_{\rm cut}=6$ and 10. The
deviation is concentrated at $|\omega|\lesssim 10^{-2}$, the energy scale
of the quench. The same size of deviation appears in a purely equilibrium
calculation: the FDM spectral function of the same $U=0$ Hamiltonian at
$T=0.01$ and $0.03$, which in the continuum is independent of $T$,
deviates from the $T=10^{-4}$ result by 0.25 and 0.28 (panel f). The
quench puts the system into a state of high effective temperature $T_{\rm eff}$, and NRG
resolves spectral features at $|\omega|\lesssim T_{\rm eff}$ poorly at any
truncation. The equal size of the two deviations indicates a resolution limit of NRG spectra of excited states, not
an error of the quench formalism.

![TDNRG spectral function: exact tests](images/tdnrg/spectral_exact.png)

(a) QS without truncation: $A_\uparrow(\omega,t)$ of TDNRG (lines) and
exact diagonalization (circles), Lorentzian $\eta=0.05$. (b) The same for
the complex U1 calculation. (c) The sum rule $\int A\thinspace d\omega-1$ against
$t$ with truncation, $z=1$ (thin) and $N_z=8$ (thick). (d) No quench:
$A(\omega,t)$ and the equilibrium FDM spectral function. (e) $U=0$:
$A(\omega,t)$ and the equilibrium spectral function of $H^f$, which it
equals exactly in the continuum. (f) Equilibrium FDM spectral functions of
the same $U=0$ Hamiltonian at three temperatures.

## Running the Tests

```
ctest --test-dir build -R 'tdnrg_(spectral|avg)'
python3 tdnrg/diagnostics/spectral_exact/run.py build 8
```

CMake configures the [test suite](testing.md) only with `h5dump` on the `PATH`. The
weight files are large: before
binning, they have about $n_a^2n_b$ cells per pair of subspaces with $n_a$ and $n_b$ multiplets. `tdnrg_spectral` uses short chains so that its scratch directory stays
below 200 MB.
