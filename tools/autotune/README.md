# autotune: convergence of NRG observables

Run `autotune` in a calculation directory containing `param`. `expectation`
measures a named scalar operator in `customfdm` at the physical temperature
`T` (the real part for complex data). `splitting` measures a signed energy
difference between two symmetry multiplets. The driver varies **one numerical
parameter** and requires two consecutive changes within an **absolute**
tolerance. Stability applies only to the tested refinements; it is not an
error bound relative to the continuum.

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
executable path. Preparation runs once per truncation sweep or once per
distinct chain, in an isolated directory with local `.m` files and named local hooks copied in.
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
