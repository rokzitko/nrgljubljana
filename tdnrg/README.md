# Time-dependent NRG

TDNRG computes the time evolution of impurity observables after a
[local operator quench](../docs/docs/tdnrg.md#local-operator-quenches)
or a sudden change of Hamiltonian. For $H_i\to H_f$ at $t=0$, starting
from thermal equilibrium of $H_i$ at temperature $T$:

$$O(t)=\mathrm{Tr}\left[\rho_i\thinspace e^{iH_ft}\thinspace O\thinspace e^{-iH_ft}\right].$$

The implementation follows Anders and Schiller (PRL 95, 196801 (2005); PRB 74,
245113 (2006)) with the full-density-matrix initial state of Nghiem and Costi
(PRB 89, 075118 (2014)). The equations, conventions and workflow are in
[`docs/docs/tdnrg.md`](../docs/docs/tdnrg.md). The parameters (`tdnrg`,
`tdnrg_initial`, `tdnrg_state`, `tdnrg_apply`, `tdnrg_tmin`, `tdnrg_tmax`,
`tdnrg_ppd`, `tdnrg_bins`) are
in the [parameter reference](../docs/docs/parameter-reference.md), and the
output files in [output formats](../docs/docs/output-formats.md#tdnrg_opdat).

Scope:
- a single run with `tdnrg=local` applies `tdnrg_apply` to the ground
  state or thermal state (`tdnrg_state`) and evolves with the same Hamiltonian;
- two runs prepared by `nrginit++` (any symmetry type, real or complex), or
  from one `nrginit++` template instantiated
  with `--seed-vectors`;
- quenches of the impurity parameters, of the hybridization $\Gamma$, and of
  the Wilson-chain coefficients, that preserve the symmetry and the chain length;
- singlet observables (`ops`);
- the two-measurement work distribution $P(W)$, Loschmidt amplitude and echo
  (`tdnrg_work=true` in the final run;
  [formalism and worked example](../docs/docs/tdnrg.md#work-distribution-and-loschmidt-echo));
- the nonequilibrium spectral function $A(\omega,t)$ of doublet operators
  (`tdnrg_spec`), at the reference time $t>0$ of Nghiem and Costi
  ([docs](../docs/docs/tdnrg.md#spectral-function-after-the-quench)).

| Path | Contents |
|---|---|
| [`examples/`](examples) | Worked examples with run scripts, summary tables and figures |
| [`diagnostics/`](diagnostics) | Checks of a calculation and of the TDNRG error |
| [`use-cases/`](use-cases) | Reproductions of published results |
| [`tdnrgavg.py`](tdnrgavg.py) | Average over $z$ with optional smoothing for singlets; spectral functions (`--spec`), work (`--work`) and Loschmidt echo (`--echo`) |
| [`quench.py`](quench.py) | Python driver for the initial and final runs (prepared by `nrginit++`, or from a template), for $N_z$ values of $z$ |

Every `run.py` takes the build directory (or finds the programs on `PATH`).
Scripts with parallel runs also take the number of jobs. Each writes `summary.dat` and `figure.png`
next to itself; the solver outputs in `run*/` are not kept in git. A finished
pair of runs is reused when the script is run again with the same parameters.
Run times with 8 parallel runs on an Apple M-series machine: example 01 about
1 minute, example 02 about 1.5 minutes, the long-time-error scan about
10 minutes, and the two use cases about 15 and 25 minutes. The spectral
function scripts take about 2 minutes (exact tests), 40 minutes
(Nghiem–Costi 2017) and 30 minutes (Weymann et al. 2015).

### Averaging over $z$ and smoothing

```sh
tdnrgavg.py --op n_d run/z*/f                      # average over z, writes tdnrg_n_d-avg.dat
tdnrgavg.py --op n_d --broaden 0.4 --spread run/z*/f
tdnrgavg.py --op n_d --alpha 1 run/z*/f            # damping exp(-alpha omega_m t) of shell m
```

The z-average is computed from the binned weights `tdnrg_<op>.bin` of the
final or local runs. `--broaden b` replaces each frequency by a normalized
log-Gaussian of width $b$, as for NRG spectral functions: oscillations at
times $t\gtrsim1/(b\omega)$ are damped, $O(0)$ and the $t\to\infty$ limit are
unchanged, and the dynamics on the scale $1/\omega$ is distorted at the level
of $b$. `--alpha` applies the damping $e^{-\alpha\omega_m t}$ of Anders and
Schiller to the terms of shell $m$ (energy scale $\omega_m$). It also damps
physical oscillations, so it should be used only where there are none. The
same damping is available in the solver as `tdnrg_alpha`. `--spread` adds the
standard deviation over the runs.

### Work distribution and Loschmidt echo

```sh
tdnrgavg.py --work run/z*/f                         # tdnrg_work-avg.dat
tdnrgavg.py --echo run/z*/f --times 0 1 10 100     # tdnrg_echo-avg.dat
```

`tdnrg_work.bin` contains signed work $W=E_f-E_i$ and probability mass $p$
as text. `tdnrg_echo.dat` gives $t$, the real and imaginary parts of
$G(t)=\sum_j p_j e^{-iW_jt}$ and the echo $L(t)=|G(t)|^2$. Both use the
temperature of the initial calculation. `--work` combines all lines with
equal weight per run. `--echo` reports the complex mean amplitude, its
squared modulus and the mean of the individual echoes, in that order.
Omit `--times` to use the logarithmic grid of `tdnrgavg.py`. Neither
smoothing nor shell damping is applied.

### Spectral functions

```sh
tdnrgavg.py --spec A_d-A_d --times 0 10 1000 inf --broaden 0.3 run/z*/f   # writes tdnrg_spec_A_d-A_d-avg.dat
tdnrgavg.py --spec A_d-A_d --times inf --broaden 0.03 --lorentz run/z*/f  # Lorentzians of width 0.03|x|
```

With `tdnrg_spec=A_d-A_d` the final or local run writes the weights of $A(\omega,t)$,
binned in the excitation energy $x$ and in the frequency $\Omega$ of their
time dependence, to `tdnrg_spec_A_d-A_d.bin`. `--spec` evaluates
$A(\omega,t)$ at the times `--times` (`inf` for the long-time limit) on a
logarithmic $\omega$ mesh (`--wmin`, `--wmax`, `--ppd`). The delta-function
part is broadened with the log-Gaussian kernel of width `--broaden`, and the
principal-value part with its Hilbert transform. These files are large (up
to a few hundred MB per $z$). The use-case scripts reduce each $z$ to the
spectra they need and delete the weights; this is exact because the average
over $z$ is linear.

Each `tdnrg_<op>.dat` also contains the parts $O_{KD}(t)$ and $O_{DD}(t)$ from
pairs with one kept and one discarded state, and from two discarded states.
Their sum is $O(t)$.

## Examples

### 01: Resonant-level quench

[`examples/01_rlm_quench/run.py`](examples/01_rlm_quench/run.py) switches
the level of a noninteracting resonant level from $\varepsilon_d=-\Gamma$ to
$+\Gamma$ ($\Gamma=0.02$, $T=10^{-5}$, $\Lambda=2$, $N=40$). For
$U=0$ the exact time evolution on the same Wilson chain follows from the
one-body Hamiltonian
([`test/scientific/quench_free.py`](../test/scientific/quench_free.py)). The
comparison therefore isolates the errors of TDNRG itself: the truncation
(`keepenergy` $=E_K$) and the NRG approximation for $H_f$.

```sh
cd tdnrg/examples/01_rlm_quench
python3 run.py [bindir]       # nrg, nrginit++ and instantiate from bindir or PATH; about 1 minute
```

![RLM quench](examples/01_rlm_quench/figure.png)

| $E_K$ | max $\vert n_d-n_d^{\rm exact}\vert$, $\Gamma t\le2$ | $\langle n_d\rangle$, $10\le\Gamma t\le1000$ | exact, same chain | continuum |
|---|---|---|---|---|
| 5 | $3.4\times10^{-2}$ | 0.610 | 0.620 | 0.500 |
| 7 | $1.7\times10^{-2}$ | 0.599 | 0.620 | 0.500 |
| 9 | $1.2\times10^{-2}$ | 0.608 | 0.620 | 0.500 |
| 11 | $8.7\times10^{-3}$ | 0.611 | 0.620 | 0.500 |

The relaxation of $n_d$ over $\Gamma t\lesssim2$ is reproduced to about 1%,
and the error decreases with $E_K$. At $t=0$ the residual difference is the
truncation error of the initial-state expectation value. At longer times, the
exact result on a single Wilson chain is itself a sum of discrete frequencies
and oscillates irregularly. TDNRG follows these oscillations only roughly, so
time averages are the meaningful comparison. The TDNRG averages lie within
0.01–0.02 of the exact average on the same chain, and both lie about 0.12 above
the continuum equilibrium value. Most of the long-time error of TDNRG here is
therefore a property of the Wilson chain with $\Lambda=2$. A smaller $\Lambda$
reduces it, while averaging over $z$ only reduces the oscillations
(see [Diagnostics](#diagnostics)).

### 02: Interaction quench, averaging and smoothing

[`examples/02_siam_u_quench/run.py`](examples/02_siam_u_quench/run.py)
switches on the interaction of the symmetric Anderson model,
$U:0\to12\Gamma$ with $\varepsilon_d=-U/2$ ($\Gamma=10^{-3}$, $T=10^{-7}$, about
$T_K/200$ for the final Hamiltonian, $\Lambda=2$, keep 1000, $N_z=8$). By
particle-hole symmetry $n_d=1$ at all times; the double occupancy
$\langle n_\uparrow n_\downarrow\rangle$ falls from $1/4$ within $\Gamma t\approx0.5$.
The script runs `tdnrgavg.py` and `diagnostics/check_run.py` as a user would.

![U quench](examples/02_siam_u_quench/figure.png)

- Averaging over 8 values of $z$ reduces the long-time oscillations
  ($10\le\Gamma t\le10^4$) from $1.8\times10^{-2}$ to $6.3\times10^{-3}$, and
  smoothing with $b=0.4$ to $8\times10^{-4}$. The smoothing also shifts the
  initial decay to earlier times, by an amount of order $b$.
- The long-time value 0.0722 lies 10.6% above the thermodynamic value 0.0652 of
  the final Hamiltonian. Neither averaging nor smoothing changes it.
  Nghiem and Costi (2014, Fig. 6) find errors of this size, up to 25%, for the
  double occupancy after quenches into the strongly correlated regime, where
  it is small.

### 03: Field switched off, spin relaxation (QSZ)

[`examples/03_siam_field_switch_off/run.py`](examples/03_siam_field_switch_off/run.py)
polarizes the impurity spin of the symmetric Anderson model in the Kondo regime
by a local field $B_i S_z^d$ and switches the field off at $t=0$
($U=12\Gamma$, $\varepsilon_d=-U/2$, $\Gamma=10^{-3}$, $T_K=2.2\times10^{-5}$,
$T=0.01\thinspace T_K$, $B_i=10\thinspace T_K$ and $100\thinspace T_K$; `symtype=QSZ`,
`variant=MAGFIELDEPS`, $\Lambda=2$, keep 1500, $N_z=8$). The thermodynamic
value of $\langle S_z^d\rangle$ in the final state is zero. In this README
$T_K=\sqrt{\Gamma U/2}\thinspace\exp[\pi\varepsilon_d(\varepsilon_d+U)/2\Gamma U]$; other
[definitions](../docs/docs/tools.md#definitions-of-the-kondo-temperature) differ by constant factors.

![Field switch-off](examples/03_siam_field_switch_off/figure.png)

- $\langle S_z^d\rangle(0)$ equals the thermodynamic value of the initial
  Hamiltonian, $-0.384$ and $-0.445$.
- The spin relaxes on the Kondo time scale: it falls to half of its initial
  value at $T_Kt=0.60$ for $B_i=10\thinspace T_K$ and at $0.38$ for $B_i=100\thinspace T_K$.
- The long-time value is $-0.0145$ and $-0.0248$ instead of 0, i.e. 3.8% and
  5.6% of the initial polarization remain: the TDNRG long-time error.

### 04: Work and echo of a resonant level

[`examples/04_rlm_work_echo/run.py`](examples/04_rlm_work_echo/run.py)
switches $\varepsilon_d$ from $-\Gamma$ to $+\Gamma$ at $T=0.1\Gamma$.
The exact reference is a one-particle determinant on the same 25-site bath,
with one factor for each spin. Only the work density is Gaussian broadened.

```sh
# From the repository root, with NumPy and Matplotlib installed:
python3 tdnrg/examples/04_rlm_work_echo/run.py build
```

![Resonant-level work and echo](examples/04_rlm_work_echo/figure.png)

The mean work is 0.06514 with `keep=240`, compared with 0.06003 exactly.
The largest absolute error in $G(t)$ through $\Gamma t=6$ is 0.083;
the [bound on the binning error](../docs/docs/tdnrg-work.md) is only
$2.1\times10^{-5}$.

### 05: Work and echo from the Kondo regime to mixed valence

[`examples/05_siam_work_echo/run.py`](examples/05_siam_work_echo/run.py)
raises $\varepsilon_d$ from $-U/2$ to zero at $U=10\Gamma$, for two
initial temperatures and four twists. The cumulative probability shows
the thermal tail below the zero-temperature threshold without broadening.

```sh
python3 tdnrg/examples/05_siam_work_echo/run.py build 2
```

![Anderson-model work and echo](examples/05_siam_work_echo/figure.png)

The dissipated work falls from 0.04215 at $T=0.01\Gamma$ to 0.03115 at
$T=\Gamma$. The solid and dashed curves give the echo of the mean
amplitude and the mean of the individual echoes, respectively.

## Diagnostics

[`diagnostics/check_run.py`](diagnostics/check_run.py)` FINAL_DIR ...`
checks the final runs of a calculation. For every operator it prints:
- the deviation of the trace of the projected density matrix from 1;
- $O(0)$ minus the full-density-matrix value of the initial run;
- the $t\to\infty$ limit, the thermodynamic value $O_f$ of the final run, and
  the long-time error $100\thinspace[O(\infty)-O_f]/O_f$.

The first two are exact identities. The script exits with status 1 if they
are violated beyond $10^{-8}$, which indicates an inconsistent pair of runs.
$O(0)$ and $O_f$ need `fdmexpv=true` in the initial and final runs, which
`quench.py` sets. With `tdnrg_work=true` the script also checks that the
probabilities are nonnegative, sum to one and give $G(0)=L(0)=1$.

### Work: Crooks and Jarzynski relations

[`diagnostics/work_fluctuation/run.py`](diagnostics/work_fluctuation/run.py)
runs an Anderson quench in both directions. The free-energy difference
comes from the equilibrium FDM calculations. See the
[definitions and numerical checks](../docs/docs/tdnrg-work.md#diagnostic-crooks-and-jarzynski).

```sh
python3 tdnrg/diagnostics/work_fluctuation/run.py build 2
```

![Fluctuation relations and the negative-work tail](diagnostics/work_fluctuation/figure.png)

At $T=0.01$, omitting negative work would lose 14% of the Jarzynski sum
even though those events carry only $3.8\times10^{-8}$ of the probability.

### Spectral function: exact tests and truncation

[`diagnostics/spectral_exact/run.py`](diagnostics/spectral_exact/run.py)
compares $A(\omega,t)$ with exact diagonalization on untruncated chains (QS
and complex U1, agreement to $10^{-10}$). With truncation it reports the
sum rule against $t$, the time dependence without a quench, and the $U=0$
case. Details are in
[`docs/docs/tdnrg-spectral-tests.md`](../docs/docs/tdnrg-spectral-tests.md).

![Spectral function, exact tests](diagnostics/spectral_exact/figure.png)

### Long-time error against $\Lambda$, $N_z$ and the truncation

[`diagnostics/long_time_error/run.py`](diagnostics/long_time_error/run.py):
resonant level, $E_d:0\to-2\Gamma$, $\Gamma=0.01$, $T=0.01\Gamma$. The
thermodynamic value of the final Hamiltonian is $n_f=1.709$.

![long-time error](diagnostics/long_time_error/figure.png)

| $\Lambda$ | keep | $N_z=1$ | $N_z=4$ | $N_z=16$ |
|---|---|---|---|---|
| 1.5 | 1000 | −2.93% | −2.93% | −2.92% |
| 2 | 500 | −4.44% | −4.46% | −4.46% |
| 2 | 1000 | −4.42% | −4.44% | −4.44% |
| 2 | 2000 | −4.41% | −4.44% | −4.44% |
| 3 | 1000 | −6.05% | −6.19% | −6.19% |
| 4 | 1000 | −7.46% | −7.22% | −7.22% |

The long-time error is set by $\Lambda$ alone. It is roughly proportional to
$\ln\Lambda$ (between $-0.072\ln\Lambda$ and $-0.052\ln\Lambda$ over this
range), and so tends to zero as $\Lambda\to1$. It does not depend on the
truncation (500 to 2000 states change it by 0.03%) and changes by at most 0.2%
with $N_z$. Averaging over $z$ therefore removes oscillations but not this
systematic error. These are the same conclusions as Nghiem and Costi (2014,
Fig. 7) for the Anderson model.

## Use Cases

### Anders and Schiller, PRB 74, 245113 (2006), Fig. 3

[`use-cases/anders_schiller_2006_rlm/run.py`](use-cases/anders_schiller_2006_rlm/run.py):
charge relaxation of the resonant-level model after $E_d:0\to-2\Gamma$ with
$\Gamma$ unchanged, $D/\Gamma=500$. As in the paper:
$\Lambda=1.3^k$ ($k=1\ldots4$) with $N=96,48,36,24$ sites,
$T=0.0018\thinspace\Gamma$, $N_z=16$, no damping, and one curve at $\Lambda=1.3^4$
without averaging. The exact curve is the continuum result of their
Eqs. (49)–(51) in the wide-band limit (`rlm_wide_band` in
`test/scientific/quench_free.py`). The finite band $D=1$ of the NRG
calculation changes it by about $5\times10^{-4}$.

Differences from the paper:
- The SIAM template with $U=0$ is used. Its two spin species are independent,
  and $n_d/2$ is the spinless occupation.
- `keep` = 2000 states of the spinful chain is a much coarser truncation per
  spin species than their 1000 states of a spinless chain.
- The initial state is the full density matrix at $T$, not the density
  matrix of the last shell.

![Anders-Schiller Fig. 3](use-cases/anders_schiller_2006_rlm/figure.png)

| $\Lambda$ | $N$ | $N_z$ | max error, $\Gamma t\le2$ | $\langle n\rangle$, $10\le\Gamma t\le1000$ | $n(\infty)$ | exact $n(\infty)$ |
|---|---|---|---|---|---|---|
| 1.3 | 96 | 16 | $3.3\times10^{-2}$ | 0.835 | 0.835 | 0.852 |
| $1.3^2$ | 48 | 16 | $5.2\times10^{-3}$ | 0.823 | 0.823 | 0.852 |
| $1.3^3$ | 36 | 16 | $1.3\times10^{-3}$ | 0.812 | 0.811 | 0.852 |
| $1.3^4$ | 24 | 16 | $3.4\times10^{-3}$ | 0.803 | 0.802 | 0.852 |
| $1.3^4$ | 24 | 1 | $1.5\times10^{-2}$ | 0.799 | 0.802 | 0.852 |

Results that agree with the paper:
- For $\Lambda\ge1.3^2$, the rise of $n_d$ over $\Gamma t\lesssim2$ is
  reproduced with errors of about $(1\text{–}5)\times10^{-3}$.
- At longer times every curve oscillates about a value below the
  thermodynamic one. The deficit shrinks as $\Lambda\to1$: 2.0% of $n(\infty)$
  at $\Lambda=1.3$ and 5.9% at $1.3^4$.
- Without $z$-averaging, the $\Lambda=1.3^4$ curve has much larger
  oscillations, and the averaging removes most of them.

Difference from the paper: at $\Lambda=1.3$ the short-time error is the
largest here, while the paper finds good agreement at all times. It comes
from the truncation. For $z=1$ alone it drops from $3.2\times10^{-2}$ with
keep 2000 to $2.5\times10^{-2}$ with keep 4000, and a calculation that matches
their truncation per spin species is out of reach with a spinful chain.

### Nghiem and Costi, PRB 89, 075118 (2014), Fig. 2

[`use-cases/nghiem_costi_2014_siam/run.py`](use-cases/nghiem_costi_2014_siam/run.py):
Anderson model with $U=12\Gamma$, $\Gamma=10^{-3}$, $D=1$, and $\varepsilon_d$
switched from the mixed-valence point $0$ to the symmetric point $-6\Gamma$
($T_K=2.2\times10^{-5}$). Parameters as in the paper: $\Lambda=2$, 660 kept
states, $T=0.1\thinspace T_K$, $100\thinspace T_K$ and $10^5\thinspace T_K$, without averaging and with
$N_z=32$. How states are counted for the 660 is not stated in the paper; here
`keep` counts states, not multiplets.

![Nghiem-Costi Fig. 2](use-cases/nghiem_costi_2014_siam/figure.png)

| $T/T_K$ | $N_z$ | $n_d(0)$ | $n_i$ (thermodynamic) | $n_d(\infty)$ | $\delta n_d$ |
|---|---|---|---|---|---|
| 0.1 | 1 | 0.444262 | 0.444262 | 0.9799 | −2.01% |
| 0.1 | 32 | 0.444206 | 0.444206 | 0.9816 | −1.84% |
| 100 | 1 | 0.646549 | 0.646549 | 0.9756 | −2.44% |
| 100 | 32 | 0.646507 | 0.646507 | 0.9755 | −2.45% |
| $10^5$ | 1 | 0.998580 | 0.998580 | 0.9995 | −0.05% |
| $10^5$ | 32 | 0.998520 | 0.998520 | 0.9995 | −0.05% |

Here $\delta n_d=100\thinspace(n_d(\infty)-1)/1$, their Eq. (34); $n_f=1$ by
particle-hole symmetry. As in the paper:
- $n_d(0)$ equals the initial thermodynamic value at every $T$ (to $10^{-10}$,
  their Fig. 4);
- the long-time error is 2–3% at the two lower temperatures and negligible
  at $10^5\thinspace T_K\approx W$;
- averaging over $z$ removes most of the noise at $\Gamma t\gtrsim1$ but not the
  long-time error.

### Nghiem and Costi, PRL 119, 156601 (2017): spectral function

[`use-cases/nghiem_costi_2017_spectral/run.py`](use-cases/nghiem_costi_2017_spectral/run.py):
$A(\omega,t)$ after quenches into the Kondo regime ($\Gamma=10^{-3}$,
$\Lambda=4$, $N_z=32$ and 64). It shows the Hubbard satellites, the formation
of the Kondo resonance for $t\gtrsim1/T_K$, and the long-time height
$\pi\Gamma A\approx 0.81$ to $0.86$, below the equilibrium value. Details and the
comparison with the paper are in
[`docs/docs/tdnrg-spectral-literature.md`](../docs/docs/tdnrg-spectral-literature.md).

![Nghiem-Costi 2017](use-cases/nghiem_costi_2017_spectral/figure.png)

### Weymann, von Delft and Weichselbaum, PRB 92, 155435 (2015)

[`use-cases/weymann_2015_gamma_quench/run.py`](use-cases/weymann_2015_gamma_quench/run.py):
the hybridization switched on, $\Gamma=0\to0.01$, with $U=0.12$ and
$\varepsilon_d=-U/3$. The long-time Kondo resonance is compared with their
height of about 0.7
([docs](../docs/docs/tdnrg-spectral-literature.md)).

![Weymann et al. 2015](use-cases/weymann_2015_gamma_quench/figure.png)

## Tests

`ctest -R tdnrg` runs:
- `tdnrg` (unit): the overlap recursion against a dense product, the
  frequency binning (including bins with cancelling weights and sine
  weights), signed work bins near zero and the ground-state threshold, and the `seed.vec` reader;
- `tdnrg_work`: the thermal Loschmidt amplitude and mean work against dense
  diagonalization, including real and complex cut chains; the Crooks and
  Jarzynski relations with truncation, no quench and a constant energy shift;
- `tdnrg_avg`: `tdnrgavg.py` against direct sums and direct numerical
  integration of the smoothing kernel, the damping per shell, and sine weights;
  for `--spec`, the Hilbert transform and the broadened spectral function
  against direct integration;
- `tdnrg_spectral`: $A(\omega,t)$ against exact diagonalization (QS, cut
  chain, QSZ, complex U1 with a cross correlator, $U=0$), and the exact
  identities under truncation (see
  [`docs/docs/tdnrg-spectral-tests.md`](../docs/docs/tdnrg-spectral-tests.md));
- `tdnrg_seed_vectors`: `instantiate --seed-vectors`, with orthonormality,
  consistency with `data`, and a common basis for two parameter sets;
- `tdnrg_local`: projection, injection, removal, spin flip and a complex
  phase change against exact diagonalization, including thermal preparation
  on a cut chain, and normalization identities with truncation;
- `tdnrg_quench`, end to end:
  - an untruncated chain against exact diagonalization to $10^{-10}$;
  - with truncation, the exact identities (trace of the projected density
    matrix, $O(0)$ equal to the initial full-density-matrix value);
  - $O=O_{KD}+O_{DD}$, and $O_{KD}=0$ without a quench;
  - the damping `tdnrg_alpha` in the solver against `tdnrgavg.py --alpha`;
  - constant $O(t)$ without a quench;
  - `diagnostics/check_run.py`, which accepts a correct run and reports a
    corrupted trace;
  - a chain cut by zero hoppings, truncated after the cut, against exact
    diagonalization to $10^{-10}$;
  - QSZ: a field switched off, against exact diagonalization and with the
    exact identities under truncation;
  - bath quenches (a change of $\Gamma$, and a Wilson chain cut in the final
    run through `band=manual` tables) against exact diagonalization;
  - runs prepared directly by `nrginit++`: real QS, and a complex U1
    calculation with a rotated field (spin precession, sine terms) against
    dense exact diagonalization, with the exact identities under truncation.

`tdnrg_driver` checks `quench.py`: direct and template preparation give the
same $O(t)$; a complex calculation with a local model file and a bath quench
through per-run chain tables satisfy the exact identities.

`templates_qsz` checks QSZ templates, with and without the local field,
against direct generation by `nrginit++`.

`scientific_unit` runs the exact-reference checks in
`test/scientific/test_quench.py`. A separate CTest,
`scientific_quench_wide_band`, compares the wide-band resonant-level
solution with two discretized bands of 4000 levels each. It can take
several minutes when NumPy uses reference BLAS and LAPACK.
