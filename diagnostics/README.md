# Diagnostics: is the NRG result converged?

An NRG result carries several independent approximations: the discretization
of the bath ($\Lambda$, $z$), the representation of the bath by a finite
Wilson chain, the truncation of the Hilbert space at every shell
(`keep`/`keepenergy`), and, for spectra, the broadening. This directory
collects the checks for each of them: the diagnostics in subdirectories have
their own README with worked examples and tests (`ctest -L diagnostics`); the
others are built into `nrg` or the tools and are documented elsewhere.

## By source of error

| Source | Check | How to enable | Output | Documentation |
|---|---|---|---|---|
| Truncation (density-matrix quantities: FDM/DM-NRG spectra and expectation values, fixed points) | discarded weight $\varepsilon_D$ (Weichselbaum 2011) | `discarded_weight=true` | `discarded_weight.dat`, summary on stdout | [`discarded_weight/`](discarded_weight/README.md) |
| Truncation (shell thermodynamics `td`) | restored-state estimate of $\Delta S$, $\Delta C$ | `td_truncation=true` | `td_truncation.dat`, summary on stdout | [`td_truncation/`](td_truncation/README.md) |
| Truncation, structure of the kept space | entanglement spectra $-\ln\rho_r$ of the reduced density matrices | `entanglement_flow=N` | `entanglement/flow.json(l)`, shown by the flow viewer | [`discarded_weight/`](discarded_weight/README.md#05-entanglement-flow) |
| Discretization, $z$-averaging | spread over $z$; split estimate of the error of the average | `tdavg -e` | `td-avg-std.dat`, `td-avg-split.dat` | [`z_spread/`](z_spread/README.md) |
| Bath input and Wilson chain | reconstruction of $\Gamma(\omega)$ from the chains | `chaincheck.py` | `chaincheck.dat`, optional plot | [`chain_quality/`](chain_quality/README.md) |
| Tridiagonalization backends (developer) | comparison with a high-precision Lanczos oracle | `ctest -L chain-qualification` | TSV reports | [`test/CHAIN_QUALIFICATION.md`](../test/CHAIN_QUALIFICATION.md) |
| Spectral functions | sums `pos`, `neg`, `sum` and moments `mu1`–`mu4` of the raw spectral weight | always, on stdout for each spectrum | log | [output formats, sum-rule self-checks](../docs/docs/output-formats.md) |
| Spectral functions, operator normalization | norms of doublet, quadruplet and Wilson-chain operators | `checksumrules=true` | `norm[...]=` on stdout | [parameter reference](../docs/docs/parameter-reference.md) |
| Spectral moments of saved data | moments of the raw (unbroadened) spectral data | `specmoments` | stdout | [tools](../docs/docs/tools.md) |
| Density matrices | $\mathrm{Tr}\thinspace\rho = 1$ at every shell (stops the run otherwise) | `checkrho=true` (default in debug builds) | error message | [parameter reference](../docs/docs/parameter-reference.md) |
| RG flow, fixed points | flow diagrams; fixed-point labelling; Fermi-liquid parameters from the chain and the levels | `dumpflow=N`, then `nrgflow` | `flow.json(l)`, viewer | [`tools/flowviewer`](../tools/flowviewer/README.md) |
| Low-lying states | energies and diagonal matrix elements of singlet operators | `reportdiagonal=N` | `report.nrg` | [output formats](../docs/docs/output-formats.md) |

## A convergence workflow

The checks are cheap compared with a production calculation. A typical
sequence for a new model:

1. **Bath.** For a tabulated hybridization, run `nrginit++` for the planned
   $z$ values and check the stars with `chaincheck.py --dos Delta.dat`. This
   catches unit and normalization errors before any NRG run. After a short
   `nrg` run with `dumpflow`, check the runtime chains from `flow.json`.
2. **Truncation.** Make one inexpensive run with `discarded_weight=true` and
   `td_truncation=true` at a moderate `keepenergy`. $\varepsilon_D$ shows
   whether density-matrix quantities are converged; $\varepsilon_D\lesssim10^{-12}$
   is the empirical criterion for the SIAM, while multichannel models need
   larger cutoffs at the same $\varepsilon_D$. `td_truncation.dat` shows
   whether the shell thermodynamics are. The two can differ by orders of
   magnitude: at $\varepsilon_D\approx2\times10^{-12}$ the SIAM entropy from
   `td` is still uncertain by about 0.05.
3. **Fixed points.** Look at the energy flow (`dumpflow`, `nrgflow`), and if
   needed the entanglement flow, to see which fixed points are reached and
   whether the flow is complete at the end of the chain (`Nmax`).
4. **Discretization.** Average over $z$ with `tdavg -e` (even $N_z$, blocks in
   order of $z$). Use the split as the error bar of the average. The $\Lambda$
   dependence is not removed by $z$-averaging; repeat at a second $\Lambda$.
5. **Spectra.** Compare the printed `sum` with the sum rule of the operator
   pair before broadening, and check the operator norms with
   `checksumrules=true` when the operators are new.
