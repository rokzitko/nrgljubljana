# autotune: convergence of NRG observables

Run `autotune` in a calculation directory containing `param`. `expectation`
measures a named scalar operator in `customfdm` at the physical temperature
`T` (the real part for complex data). `splitting` measures a signed energy
difference between two symmetry multiplets. `entropy` tests a shell entropy
curve over a temperature interval, and `spectral-weight` integrates signed
unbroadened weights over a frequency window. Select one refinement axis or use
`--vary auto` to test truncation, twist averaging, discretization, and chain
length together. Both modes require two consecutive changes within an
**absolute** tolerance. Stability applies only to the tested refinements;
it is not an error bound relative to the continuum.

## Spinless resonant level

From the repository root, with a build containing `SYM_ALL` for the `SL`
symmetry (replace `build` with your configured build directory):

```sh
export PATH="$PWD/build/tools:$PWD/build/c++:$PWD/build/nrginit++:$PATH"
case_dir=$(mktemp -d)
cp tools/autotune/examples/spinless/param "$case_dir/param"
cd "$case_dir"
autotune expectation n_d --vary keep --keep-max 384 --tol 0.001 --max-runs 6
```

With installed `autotune`, `nrg`, and `nrginit++` on `PATH`, just copy the
example `param` and run the last command. Python 3 is the only additional
runtime requirement.

The example has one spinless level with $\epsilon_d=0.03$, $U=0$,
$\Gamma=0.02$, $T=0.03$, and half-bandwidth $D=1$. At particle–hole
symmetry the occupation would be pinned to $1/2$, making it a poor test
of truncation. Here, at $\Lambda=2$, $z=1$, and `Nmax=16`, the results are:

| `keep` | $\langle n_d\rangle$ | Change from previous run |
|---:|---:|---:|
| 12  | 0.31916734 | — |
| 24  | 0.32089188 | +0.00172455 |
| 48  | 0.32278785 | +0.00189596 |
| 96  | 0.32386496 | +0.00107711 |
| 192 | 0.32432178 | +0.00045683 |
| 384 | 0.32452684 | +0.00020505 |

At `keep=192` only one refinement has passed. At `keep=384` two have
passed. The exact thermal occupation of **the same finite chain** is
0.32462113. For this quadratic problem it is the impurity diagonal element
of the one-particle Fermi function $[1+\exp(h/T)]^{-1}$, with impurity–bath
hopping $\sqrt{2D\Gamma/\pi}$ and the on-site energies and hoppings from
`flow.json`. For comparison, the **continuum** flat band at the same finite
bandwidth and temperature gives 0.32449583271831. The `autotune_spinless`
CTest checks finite-chain occupations, including untruncated short chains.

### Varying $\Lambda$

```sh
autotune expectation n_d --vary Lambda --tol 0.001 --max-runs 3
```

By default each step multiplies $\log\Lambda$ by $3/4$. For specific
values, add e.g. `--values Lambda=2,1.8,1.6`. The list must start at
the input value and decrease strictly towards 1. Each $\Lambda$ gets
a newly generated seed and Wilson chain; `T`, `z`, `keep` and `keepenergy`
stay fixed.

The baseline uses the initializer's normal length selection: `Nmax`,
`Tmin`, or an effective `Tmin=T*Tmin_ratio`. For each refinement the driver
selects the shortest chain with the same final Wilson-site parity that
reaches the baseline's measured $\omega_N$ or lower. When a temperature
cutoff is active, the chain also covers every shell the input `Tmin` rule
would retain at the new $\Lambda$. Refined trial parameters contain the
resolved `Nmax`; the report records the original cutoff, actual lengths
and terminal scales. Chain-length convergence itself remains untested.

For the example above with `keep=384` in `param`, the default $\Lambda$
sequence gives:

| $\Lambda$ | `Nmax` | $\langle n_d\rangle$ | Exact value on this chain |
|---:|---:|---:|---:|
| 2.00000 | 16 | 0.324527 | 0.324621 |
| 1.68179 | 22 | 0.323611 | 0.324567 |
| 1.47683 | 30 | 0.321101 | 0.324536 |

With three runs the $10^{-3}$ test is **unconfirmed**: the first change
passes and the second does not. The exact column shows why a shift at
fixed `keep` is not a pure estimate of discretization error: here the
truncation error grows as $\Lambda$ decreases.

### Averaging over twists

```sh
autotune expectation n_d --vary Nz --values Nz=1,2,4,8 --tol 0.001 --max-runs 8 --jobs 2
```

`Nz` doubles by default, starting with the input twist $z_0$. An $m$-point
grid contains $z_0+j/m$ for $j=0,\ldots,m-1$, wrapped into $(0,1]$.
Custom sizes must be multiples of the preceding size. Each new twist needs
its own seed and chain. The driver compares **equal-weight means of complete
grids**; a partial grid uses budget but earns no pass. `report.json` lists
the twists and means at each size and the individual measurements and run
paths in `samples`, including completed runs from a partial grid.

An explicit chain length stays fixed across twists. With an active `Tmin`
or `T*Tmin_ratio`, each twist reaches the cutoff and at least the baseline
terminal energy resolution, with the same final Wilson-site parity.

### Automatic multi-axis study

Starting from the unmodified spinless example (`keep=12`):

```sh
autotune expectation n_d --vary auto --keep-max 384 --tol 0.001 --max-runs 30 --jobs 2
```

After the first authorized truncation step, auto measures one change in each
of $\Lambda$, `Nmax`, and `Nz` at the input truncation. These `pilot` shifts
show sensitivity; they earn no convergence passes. For example, with
`keep=12` the first twist grid uses just two twists, even at `--tol 1e-6`.
Auto then resolves truncation at the input mesh and restarts all three mesh
sweeps at the resulting `keep` or `keepenergy`. Each active direction gets
one turn per round. A twist turn adds at most `--jobs` samples; a shift is
reported only when the grid is complete. If an axis exhausts its schedule
without passing twice, joint stability is unconfirmed.

Starting at $\Lambda=2$, the default auto sequence is **2, 1.9, 1.8, 1.7,
1.6, 1.5, 1.4, 1.3, 1.2**. In general the decrement is
$(\Lambda_{\rm input}-1)/10$, with the last step shortened to land at 1.2.
Auto stops earlier if two successive shifts pass. For an input at or below
1.2, or to choose a different range, supply `--values Lambda=...` beginning
at the input value. Explicit `--vary Lambda` retains the logarithmic schedule
described above.

After all four axes pass twice, auto repeats the last three truncation
settings at fixed final $\Lambda$, `Nz`, and chain lengths. If necessary it
continues the authorized truncation sequence on this same mesh. This isolates
truncation shifts that could cancel a discretization shift in a joint test.
Two consecutive passes on this mesh are required before the driver combines
the last three accepted settings of each axis and compares the three twist
averages. Each combined setting matches the `Nmax` trial's terminal scale
at the new $\Lambda$ and input twist, preserving Wilson-site parity. Both
joint changes must pass; for a splitting each pass also requires adjacent
shell agreement. Only complete twist grids count.

| `keep` | `Nz` | $\Lambda$ | Matched `Nmax` | Joint $\langle n_d\rangle$ | Change |
|---:|---:|---:|---:|---:|---:|
| 96 | 1 | 2.0 | 16 | 0.32386496 | — |
| 192 | 2 | 1.9 | 20 | 0.32389300 | +0.00002804 |
| 384 | 4 | 1.8 | 24 | 0.32395526 | +0.00006226 |

This study used 30 new solver runs from an empty cache. The exact mean for
the four finite chains is 0.32450282. The final NRG occupation is
$5.41\times10^{-4}$ below the exact continuum value, a larger difference
than either joint shift. On the fixed finest mesh, the same two `keep`
increases shifted the occupation by $+0.00087238$ and $+0.00046930$.
At tolerance 0.0006 the first shift fails: `--keep-max 384` leaves the study
unconfirmed, while `--keep-max 768` permits another truncation check and
gives 0.32420698 at the same $\Lambda=1.8$. The separate `Nmax` sweep tested 16, 18, and 20
sites beyond site zero at $\Lambda=2$; the table gives the actual lengths
after scale matching. `report.json` records axis
status and shifts in `axes`, measurements in execution order in `trials`, and
the individual twist runs in `mesh_truncation_checks` and `joint_checks`.

With fixed-count truncation and no authorized increase in `keep`, the driver
reports the pilot shifts and leaves truncation untested. With a positive
`keepenergy`, the driver retries cap-limited runs only up to `--keep-max`;
`cap_limited_trials` records the rejected measurements and affected shells.

### Impurity entropy on a temperature interval

`entropy --temperature-range LOW HIGH` reads the `S` column of `td` in units
of $k_B$, at the shell temperatures $T_N=\omega_N/\bar\beta$. By itself it
measures the total shell entropy. To obtain $S_{\rm imp}=S_{\rm total}-S_{\rm bath}$,
supply a bath-only calculation directory. For the one-channel spinless example
make `bath/param` with these contents:

```ini
[param]
symtype=SL
model=CLEAN
```

```sh
autotune entropy --temperature-range 0.02 0.2 --bath bath \
  --vary keep --keep-max 384 --tol 0.001 --max-runs 12
```

The bath `param` defines the reference Hamiltonian, including the seed. Use
the same bath and symmetry with the impurity removed. The driver applies the
primary run's mesh, length selection, temperature, measurement projection, and
truncation settings to the reference. It checks the resulting scalar chain tables, channel count,
symmetry, and shell conventions before subtracting. Each new solver launch,
including the bath run, counts against the budget. A half-completed pair
cannot earn a pass; its completed run is available for verified reuse.

All curves must cover the entire closed interval. Between shell temperatures
the driver interpolates linearly in $T$, as in `tdavg`. It subtracts the bath
at each twist and averages the resulting curves pointwise for `Nz`. The
largest absolute change of two piecewise-linear curves occurs at an endpoint
or a knot of either curve. The report stores the curves, the signed change
there, and `change_temperature`; the same criterion applies to `--vary auto`.
This compares the shell estimator in `td`, not the fixed-temperature `S_fdm`.

With the example `param`, the largest shifts at `keep=192` and `384` are
$+3.10\times10^{-4}$ at $T=0.09017$ and $+1.92\times10^{-6}$ at $T=0.06376$.
Both are inside the interval. At `keep=384`, $S_{\rm imp}(0.02)=0.36636433$
and $S_{\rm imp}(0.2)=0.65900947$ in units of $k_B$.

### Signed unbroadened spectral weight

Configure the operator pair and spectral algorithm in `param`. For example,
in the spinless case use `ops=n_d A_d`, `specs=n_d-n_d`, `specd=A_d-A_d`,
and `fdm=true`. Then:

```sh
autotune spectral-weight corr_FDM_dens_n_d-n_d.bin --omega -1 0 \
  --vary keep --keep-max 384 --tol 0.001 --max-runs 6
```

The target takes the solver's exact `.bin` basename and enables `savebins`.
It sums the selected weights with their signs, including bins at either
frequency endpoint; there is no bin-width factor. Omit `--omega` to include
all saved bins. The default component is real; `--component imag` requests
`reim=true` and sums the imaginary weights. The window selects stored bin
frequencies, so binning and trimming can matter near an edge. A stable
integral does not establish convergence of the line shape.

For the density commutator above, the integral on $[-1,0]$ is $-0.13288580$
at `keep=96`; the last two shifts are $+0.00082498$ and $+0.00044962$.
For the fermionic spectrum `spec_FDM_dens_A_d-A_d.bin`, the full signed
weight instead tests the anticommutator sum rule $\langle\lbrace d,d^\dagger\rbrace\rangle=1$.

## Signed singlet–doublet splitting

For example, use the following `param` in a separate calculation directory:

```ini
[param]
symtype=SPSU2
model=SIAM
U=0.3
delta=0
Gamma=0.02
bcsgap=0.1
Lambda=2
Nmax=4
keep=96
```

```sh
autotune splitting --from 1:0 --to 2:0 --vary Nmax --tol 0.001 --max-runs 5
```

The target is $E_{\rm to}-E_{\rm from}$ in physical energy units. The label
`Q1[,Q2,...]:rank` gives the integer quantum numbers in `flow.json` storage
order and the **zero-based** energy rank within that sector. Each multiplet
counts once. In `SPSU2`, the sector is $2S+1$, so this example measures
$E_D-E_S$ and a negative result denotes a lower doublet. For a negative
first quantum number, use the form `--from=-1,1:0`. The driver requests at
least 128 low-lying multiplets per shell. If a target level is missing at the
terminal shell, the report identifies the missing label; increase `dumpflow`
in `param` if the level is outside the recorded range. `flow.jsonl` stores
level energies to 12 significant digits, which limits the resolution when
subtracting nearly degenerate excited levels.

For `Nmax=4,6,8,10,12` the terminal splittings are $-0.04857342$,
$-0.06149661$, $-0.06550877$, $-0.06584030$, and $-0.06584374$. At each
refinement the driver also evaluates the same splitting one **complete Wilson
site** earlier, multiplying each shell's rescaled energies by its own
$\omega_N$. A pass requires the terminal change **and** the terminal-minus-adjacent
shell difference to be within tolerance. A missing adjacent level cannot earn
a pass. For `Nz`, this check compares the two grid means. In the example the
last two parity shifts are $4.81\times10^{-5}$ and $1.06\times10^{-7}$;
truncation, $\Lambda$, and twist averaging remain untested.

## Choosing and limiting refinements

- `--vary keep` preserves fixed-count truncation and doubles the input
  `keep`, with a final step to `--keep-max` if necessary. Supply that
  ceiling explicitly. NRG's normal multiplet safeguards still apply.
- `--vary keepenergy` requires a positive input `keepenergy` and increases
  it by 2 per step. If `keep` binds before the requested energy is
  reached, the driver lists the affected shells. With `--keep-max` it
  retries the same cutoff at a larger `keep`; otherwise it stops as
  blocked. Cap detection currently requires `diagratio=1`.
- `--vary Nmax` starts at the initializer's resolved length and adds two
  Wilson sites per refinement. A custom sequence must preserve baseline parity.
- `--values AXIS=BASELINE,NEXT,...` supplies the whole sequence. A truncation
  step that leaves a still-truncated space unchanged does not count towards
  convergence. A binding `keep` cap under positive `keepenergy` also blocks
  a chain or twist study.
- Supply `--max-runs N`, `--max-walltime SECONDS`, or both. The baseline
  and failed solver launches count; verified cache hits are free. The
  wall-time limit also applies to the initializer and in-flight solvers.
  Runs are serial by default. `--jobs N` runs up to `N` independent twists
  concurrently; budgets apply to the entire study.

## Inputs and results

For a new flat-band calculation the default initializer is `nrginit++`.
Select `--initializer nrginit` for the Mathematica initializer, or supply an
executable path. Truncation sweeps reuse their baseline seed. Chain
refinements regenerate `data` before checking for reusable solver results.
Preparation runs in an isolated directory with local `.m` files and named local hooks copied in.
An expectation operator is added to `ops` if necessary. Use `--prepared` for an existing,
self-contained `param`/`data` pair; the operator must already be in the
seed. `--prepared` is available only for truncation sweeps. If `./data` exists, explicitly choose whether to use or regenerate
it. External chains, adaptive-broadening sidecars and checkpoint-dependent
calculations are outside this first implementation.

The driver leaves the original calculation untouched. Each study under
`.autotune/study-*/` has its original parameters and `report.json`; the
report links to the trial directories containing `param`, `data`, solver
log and physical outputs. Runs are reused only after checking SHA-256
fingerprints of the inputs, the solver executable and its shared core,
and the recorded output files, including `DONE`. Changing the tolerance
or budget does not invalidate the physical runs.

Exit status is `0` for stable under the requested refinements, `2` for an
unconfirmed result (including budget or ceiling exhaustion) or a CLI usage
error, `1` for a failed calculation or measurement, and `130` for an
interrupted study.
