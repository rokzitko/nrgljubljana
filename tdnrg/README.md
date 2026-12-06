# Time-dependent NRG

TDNRG computes the time evolution of impurity observables after a sudden
quench $H_i\to H_f$ at $t=0$, starting from thermal equilibrium of $H_i$
at temperature $T$:

$$O(t)=\mathrm{Tr}\left[\rho_i\,e^{iH_ft}\,O\,e^{-iH_ft}\right].$$

The implementation follows Anders and Schiller (PRL 95, 196801 (2005); PRB 74,
245113 (2006)) with the full-density-matrix initial state of Nghiem and Costi
(PRB 89, 075118 (2014)). The equations, conventions and workflow are in
[`docs/docs/tdnrg.md`](../docs/docs/tdnrg.md). The parameters (`tdnrg`,
`tdnrg_initial`, `tdnrg_tmin`, `tdnrg_tmax`, `tdnrg_ppd`, `tdnrg_bins`) are
in the [parameter reference](../docs/docs/parameter-reference.md), and the
output files in [output formats](../docs/docs/output-formats.md#tdnrg_opdat).

Scope:
- two runs from one `nrginit++` template (currently QS), instantiated with
  `--seed-vectors`;
- quenches of the seed (impurity parameters and the coupling to the first chain
  site) that preserve the symmetry;
- singlet observables (`ops`), real calculations.

| Directory | Contents |
|---|---|
| [`examples/`](examples) | Worked examples with run scripts, summary tables and figures |
| `diagnostics/` | Accuracy checks (planned) |
| `use-cases/` | Reproductions of published results (planned) |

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
therefore a property of the single, $\Lambda=2$ Wilson chain. Averaging over
$z$ and a smaller $\Lambda$ are expected to reduce it (Anders and Schiller
2006); this is not yet shown here.

## Tests

`ctest -R tdnrg` runs:
- `tdnrg` (unit): the overlap recursion against a dense product, the
  frequency binning, and the `seed.vec` reader;
- `tdnrg_seed_vectors`: `instantiate --seed-vectors`, with orthonormality,
  consistency with `data`, and a common basis for two parameter sets;
- `tdnrg_quench`, end to end:
  - an untruncated chain against exact diagonalization to $10^{-10}$;
  - with truncation, the exact identities (trace of the projected density
    matrix, $O(0)$ equal to the initial full-density-matrix value);
  - constant $O(t)$ without a quench;
  - a chain cut by zero hoppings, truncated after the cut, against exact
    diagonalization to $10^{-10}$.

`test/scientific/test_quench.py` checks the exact references themselves.
