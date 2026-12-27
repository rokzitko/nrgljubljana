# autotune: convergence of NRG observables

`autotune` repeats an NRG calculation with refined numerical parameters and tests whether an
observable changes by more than a given tolerance. Run it in a calculation directory containing
`param`. The observable is one of:

| Target | Observable |
| --- | --- |
| `expectation NAME` | Expectation value of a scalar operator from `customfdm`, at the physical temperature `T`, which must be set in `[param]` (the real part for complex data) |
| `splitting` | Signed energy difference between two symmetry multiplets |
| `entropy` | Shell entropy as a function of temperature on an interval |
| `spectral-weight FILE.bin` | Sum of the signed unbroadened weights in a frequency window; `T` must be set in `[param]` |

Refine one parameter with `--vary` (`keep`, `keepenergy`, `Lambda`, `Nmax` or `Nz`), or use
`--vary auto` to test truncation, twist averaging, discretization, and chain
length together. An observable is reported as stable after two consecutive changes within the
**absolute** tolerance `--tol`.

> **Warning.** Stability applies only to the tested refinements. It is not a bound on the error
> with respect to the continuum: the truncation error at fixed `keep` can hide a
> discretization error, see [below](#automatic-multi-axis-study).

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

With installed programs on `PATH`, only the last command is needed in a directory with this
`param`. `autotune` requires Python 3.

The example has one spinless level with $\epsilon_d=0.03$, $U=0$, $\Gamma=0.02$, $T=0.03$, and
half-bandwidth $D=1$. (At particle-hole symmetry the occupation is $1/2$ for any truncation.)
At $\Lambda=2$, $z=1$, and `Nmax=16`, the results are:

| `keep` | $\langle n_d\rangle$ | Change from previous run |
|---:|---:|---:|
| 12  | 0.31916734 | — |
| 24  | 0.32089188 | +0.00172455 |
| 48  | 0.32278785 | +0.00189596 |
| 96  | 0.32386496 | +0.00107711 |
| 192 | 0.32432178 | +0.00045683 |
| 384 | 0.32452684 | +0.00020505 |

The first change within the tolerance is that at `keep=192`, the second that at `keep=384`,
where the study ends. The exact thermal occupation of **the same finite chain** is
0.32462113. For this quadratic problem it is the impurity diagonal element
of the one-particle Fermi function $[1+\exp(h/T)]^{-1}$, with impurity–bath
hopping $\sqrt{2D\Gamma/\pi}$ and the onsite energies and hoppings from
`flow.json`. For comparison, the **continuum** flat band at the same finite
bandwidth and temperature gives 0.32449583271831. The `autotune_spinless`
CTest checks finite-chain occupations, including untruncated short chains.

### Varying $\Lambda$

```sh
autotune expectation n_d --vary Lambda --tol 0.001 --max-runs 3
```

By default each step multiplies $\log\Lambda$ by $3/4$. Give other
values as `--values Lambda=2,1.8,1.6`. The list must start at
the input value and decrease strictly towards 1. Each $\Lambda$ gets
a newly generated seed and Wilson chain; `T`, `z`, `keep` and `keepenergy`
stay fixed.

The first run has the chain length given by `Nmax`,
`Tmin`, or `Tmin=T*Tmin_ratio`. For each refinement `autotune`
selects the shortest chain with the same final Wilson-site parity that
reaches the $\omega_N$ of the first run or lower. If `Tmin` or `Tmin_ratio` is
set, the chain also contains every shell that this rule
keeps at the new $\Lambda$. The parameters of the refined runs contain the
resulting `Nmax`; the report records the original cutoff, the lengths
and the final scales. The convergence with the chain length is not tested.

For the example above with `keep=384` in `param`, the default $\Lambda$
sequence gives:

| $\Lambda$ | `Nmax` | $\langle n_d\rangle$ | Exact value on this chain |
|---:|---:|---:|---:|
| 2.00000 | 16 | 0.324527 | 0.324621 |
| 1.68179 | 22 | 0.323611 | 0.324567 |
| 1.47683 | 30 | 0.321101 | 0.324536 |

With three runs the $10^{-3}$ test is **unconfirmed**: the first change
passes and the second does not. A shift at
fixed `keep` is not an estimate of the discretization error alone: here the
truncation error, the difference between the last two columns, grows as $\Lambda$ decreases.

### Averaging over twists

```sh
autotune expectation n_d --vary Nz --values Nz=1,2,4,8 --tol 0.001 --max-runs 8 --jobs 2
```

`Nz` doubles by default, starting with the input twist $z_0$. An $m$-point
grid contains $z_0+j/m$ for $j=0,\ldots,m-1$, wrapped into $(0,1]$.
Custom sizes must be multiples of the preceding size. Each new twist needs
its own seed and chain. `autotune` compares **equal-weight means of complete
grids**; the runs of a partial grid count towards the limits, but not as a test. `report.json` lists
the twists and means at each size and the individual measurements and run
paths in `samples`, including completed runs from a partial grid.

An explicit chain length stays fixed across twists. With `Tmin`
or `T*Tmin_ratio`, each twist reaches the cutoff and at least the final
energy scale of the first run, with the same final Wilson-site parity.

### Automatic multi-axis study

Starting from the unmodified spinless example (`keep=12`):

```sh
autotune expectation n_d --vary auto --keep-max 384 --tol 0.001 --max-runs 30 --jobs 2
```

The study has four stages:

1. After the first truncation step, one change in each
   of $\Lambda$, `Nmax`, and `Nz` is measured at the input truncation. These `pilot` shifts
   show the sensitivity and do not count as tests. With
   `keep=12` the first twist grid has two twists, even at `--tol 1e-6`.
2. The truncation is refined at the input mesh until it passes twice.
3. $\Lambda$, `Nmax`, and `Nz` are varied separately at the resulting `keep` or `keepenergy`,
   one step of each parameter in turn. For `Nz` a step adds at most `--jobs` twists; a shift is
   reported only when the grid is complete. If a parameter reaches the end of its sequence
   without passing twice, the result is unconfirmed.
4. The last three truncation settings are repeated at the final $\Lambda$, `Nz`, and chain
   lengths, and the truncation sequence is continued if necessary. This detects
   truncation shifts that could cancel a discretization shift in the joint test.
   After two consecutive passes the last three settings of all parameters are
   combined, and the three twist averages are compared. Both joint changes must pass.

Each combined chain reaches the final scale of the corresponding `Nmax` run
at the new $\Lambda$ and input twist, with the same Wilson-site parity. For a splitting
each pass also requires agreement of the last two complete sites.

Starting at $\Lambda=2$, the default sequence of `--vary auto` is **2, 1.9, 1.8, 1.7,
1.6, 1.5, 1.4, 1.3, 1.2**. In general the decrement is
$(\Lambda_{\rm input}-1)/10$, with the last step shortened to land at 1.2.
It ends earlier if two successive shifts pass. For an input at or below
1.2, or for a different range, give `--values Lambda=...`.

The joint test of the example gives:

| `keep` | `Nz` | $\Lambda$ | Matched `Nmax` | Joint $\langle n_d\rangle$ | Change |
|---:|---:|---:|---:|---:|---:|
| 96 | 1 | 2.0 | 16 | 0.32386496 | — |
| 192 | 2 | 1.9 | 20 | 0.32389300 | +0.00002804 |
| 384 | 4 | 1.8 | 24 | 0.32395526 | +0.00006226 |

This study used 30 solver runs, starting without earlier results in `.autotune/`. The exact
mean for the four finite chains is 0.32450282. The final NRG occupation is $5.41\times10^{-4}$
below the exact continuum value, a larger difference than either joint shift. On the fixed
finest mesh, the same two `keep` increases shifted the occupation by $+0.00087238$ and
$+0.00046930$. At tolerance 0.0006 the first shift fails. With `--keep-max 384` the result is
then unconfirmed; `--keep-max 768` permits another truncation step and gives 0.32420698 at the
same $\Lambda=1.8$. The separate `Nmax` sweep tested 16, 18, and 20 sites beyond site zero at
$\Lambda=2$; the table gives the lengths of the combined runs. `report.json` records axis
status and shifts in `axes`, measurements in execution order in `trials`, and the individual
twist runs in `mesh_truncation_checks` and `joint_checks`.

At fixed `keep`, without a larger `--keep-max`, only the pilot shifts are
reported and the truncation remains untested. With a positive
`keepenergy`, runs in which `keep` limits the number of states are repeated with a larger
`keep` up to `--keep-max`; `cap_limited_trials` records the rejected measurements and the
affected shells.

## Other observables

### Impurity entropy on a temperature interval

`entropy --temperature-range LOW HIGH` reads the `S` column of `td` in units
of $k_B$, at the shell temperatures $T_N=\omega_N/\bar\beta$. This is the
total entropy of the shell. For $S_{\rm imp}=S_{\rm total}-S_{\rm bath}$
give the directory of a calculation for the bath alone. For the one-channel spinless example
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

Use the same bath and symmetry with the impurity removed. The mesh, chain length, temperature,
projection (`project`), and truncation settings are those of the main calculation. The scalar
chains, the number of channels, the symmetry, and the shell conventions of the two calculations
must agree. The runs for the bath count towards `--max-runs`. A pair with only one completed
run does not count as a test.

All curves must cover the entire closed interval. Between shell temperatures the entropy is
interpolated linearly in $T$, as in `tdavg`. The bath is subtracted at each twist, and the
resulting curves are averaged pointwise for `Nz`. The largest absolute change on the interval
is compared with the tolerance. The report stores the curves, this change with its sign, and
its temperature `change_temperature`. The entropy is that of the shells in `td`, not `S_fdm` at
a fixed temperature.

With the example `param`, the largest shifts at `keep=192` and `384` are
$+3.10\times10^{-4}$ at $T=0.09017$ and $+1.92\times10^{-6}$ at $T=0.06376$.
At `keep=384`, $S_{\rm imp}(0.02)=0.36636433$ and $S_{\rm imp}(0.2)=0.65900947$ in units of $k_B$.

### Signed unbroadened spectral weight

Configure the operator pair and spectral algorithm in `param`. For example,
in the spinless case use `ops=n_d A_d`, `specs=n_d-n_d`, `specd=A_d-A_d`,
and `fdm=true`. Then:

```sh
autotune spectral-weight corr_FDM_dens_n_d-n_d.bin --omega -1 0 \
  --vary keep --keep-max 384 --tol 0.001 --max-runs 6
```

Give the exact name of the `.bin` file of `nrg`; `autotune` sets `savebins=true`. The selected
weights are added with their signs, including bins at the ends of the window. Without `--omega`
all saved bins are included. `--component imag` sets `reim=true` and adds the imaginary weights
instead of the real ones. The window selects the stored frequencies of the bins, so the binning
and trimming of the spectrum can matter near its ends. A stable integral does not show that the
line shape is converged.

For the density commutator above, the integral on $[-1,0]$ is $-0.13288580$
at `keep=96`; the last two shifts are $+0.00082498$ and $+0.00044962$.
For the fermionic spectrum `spec_FDM_dens_A_d-A_d.bin`, the full signed
weight instead tests the anticommutator sum rule $\langle\lbrace d,d^\dagger\rbrace\rangle=1$.

### Signed singlet–doublet splitting

Use the following `param` in a separate calculation directory:

```ini
[extra]
U=0.3
delta=0
Gamma=0.02

[param]
symtype=SPSU2
model=SIAM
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
first quantum number, use the form `--from=-1,1:0`. `autotune` sets `dumpflow` to at
least 128 multiplets for each shell. If a level is missing at the
last shell, the report names it; increase `dumpflow`
in `param` if the level is above the recorded range. `flow.jsonl` stores
energies with 12 significant digits, which limits the accuracy for
nearly degenerate excited levels.

For `Nmax=4,6,8,10,12` the splittings at the last shell are $-0.04857342$, $-0.06149661$,
$-0.06550877$, $-0.06584030$, and $-0.06584374$. At each refinement the splitting is also
evaluated one **complete Wilson site** earlier, multiplying each shell's rescaled energies by
its own $\omega_N$. For a pass both the change at the last shell **and** the difference between
the two shells must be within the tolerance. If the level is missing at the earlier shell, the
refinement does not pass. For `Nz`, this check compares the two grid means. In the example the
last two differences between the shells are $4.81\times10^{-5}$ and $1.06\times10^{-7}$;
truncation, $\Lambda$, and twist averaging remain untested.

## Options

| Option | Meaning |
| --- | --- |
| `--vary PARAMETER` | Required. Refined parameter, or `auto`. |
| `--tol TOL` | Required. Absolute tolerance in the unit of the observable. |
| `--values PARAMETER=FIRST,NEXT,...` | Complete sequence of values, beginning with the input value. For `--vary auto` it can be repeated for each parameter. |
| `--keep-max N` | Largest `keep`; required for `--vary keep`. |
| `--max-runs N`, `--max-walltime SECONDS` | Limits for the whole study; give at least one. All new runs of `nrg` count, also failed ones. The time includes the initializer; running solvers are stopped at the limit. |
| `--jobs N` | Largest number of simultaneous runs for different twists. Default: `1`. |
| `--initializer PROGRAM` | Name or path of the initializer. Default: `nrginit++`. |
| `--prepared` | Use the existing `param` and `data`, which must be self-contained. Only for `--vary keep` and `keepenergy`. |
| `--nrg PROGRAM` | Solver. Default: `nrg` on `PATH`. |

- `--vary keep` requires truncation at a fixed number of multiplets: only `keep` in `param`, or
  `keepenergy` not positive. It doubles `keep`, with a final step to `--keep-max` if necessary. `safeguard`
  still adds states at the truncation.
- `--vary keepenergy` requires a positive input `keepenergy` (`10` if `param` contains neither
  `keep` nor `keepenergy`) and increases it by 2 in each step. If `keep` limits the number of states before this energy is reached, the affected
  shells are listed, and the run is repeated with a larger `keep` up to `--keep-max`; without
  `--keep-max` the study stops. A positive `keepenergy` requires `diagratio=1`.
- `--vary Nmax` starts at the chain length of the first run and adds two Wilson sites in each
  step. A custom sequence must preserve the parity of the first value. The largest value is 998.
- A truncation step that leaves the numbers of kept multiplets unchanged, although states are
  discarded, does not count as a pass. A run in which `keep` limits the number of states at
  positive `keepenergy` also ends a chain or twist study.

## Inputs and results

The initializer runs in a separate directory, to which the `.m` files of the calculation and
the files named by `hook_*` parameters are copied. It supports flat bands only (`band=flat`).
An operator that is missing in `ops` is added. The seed is prepared once for a truncation study
and for each chain otherwise.

If `data` exists, choose explicitly between `--prepared` and `--initializer`, which prepares it
anew. With `--prepared` the operator must already be in the seed. Calculations with
`chain_file`, `tdnrg`, `adaptive_broadening`, `resume` or `floquet` are rejected.

The original calculation is not changed. Each study writes a directory
`.autotune/study-*/` with its original parameters and `report.json`. The
report gives the paths of the runs, which contain `param`, `data`, the log of the solver
and its output. A run is used again if the SHA-256 checksums
of the inputs, of the solver with its shared library,
and of the recorded output files, including `DONE`, agree. Changing the tolerance
or the limits does not require new runs. `autotune` does not delete these directories.

`param` is read more strictly than by `nrg`: a line without `=` and a second block with the
same name are errors. The program requires Linux or macOS and a solver linked to the shared
library.

The exit status is `0` for a stable result, `2` for an unconfirmed result (including a limit
that was reached) or an error on the command line, `1` for a failed calculation or measurement,
and `130` for an interrupted study.
