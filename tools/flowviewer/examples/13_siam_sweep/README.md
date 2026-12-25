# 13 — Anderson model, sweep of the level energy

Anderson model with $U=0.01D$, $\Gamma=0.0008D$ ($U/\pi\Gamma=4$), $\Lambda=2$,
for 15 values of the asymmetry parameter `delta` (file `sweep`), i.e. of the
level energy $\epsilon_d=\delta-U/2$ from $-1.7U$ to $0.7U$: through the
doubly-occupied, mixed-valence, Kondo ($-U<\epsilon_d<0$), mixed-valence, and
empty-orbital regimes.

```sh
../run.sh 13_siam_sweep       # delta<value>/ for every value, about 30 s
../figures.sh 13_siam_sweep   # figure.png (sweep) and figure-compare.png
```

## Sweep figure

![Sweep of the level energy](figure.png)

*Parameter sweep* with runs `13_siam_sweep/*`, $x$ =
`(p.delta-p.U/2)/p.U` ($\epsilon_d/U$), and five panels: the plateau values of
the Fermi-liquid fit for each run — $\delta/\pi$, the Friedel occupancy
$n=2\delta/\pi$, $T_K$ ([Wilson's definition](../../README.md#fermi-liquid-parameters)), the Wilson ratio $R$ — and the lowest levels of each
sector at $N=30$.

- $\delta(\epsilon_d)$ is antisymmetric about $\epsilon_d=-U/2$,
  $\delta(-U-\epsilon_d)=\pi-\delta(\epsilon_d)$, to $10^{-4}$ in these runs.
  In the Kondo regime $n$ stays close to 1.
- $T_K$ is smallest at particle-hole symmetry, $6.9\times10^{-6}D$, and grows
  exponentially towards the mixed-valence points $\epsilon_d=0,-U$.
- $R\to2$ in the Kondo regime (spin fluctuations only) and $R\to1$ in the
  empty and doubly occupied regimes (weakly interacting quasiparticles).
- The levels at fixed $N=30$ ($\omega_N=3.1\times10^{-5}D$) show which
  runs have reached strong coupling at this scale ($T_K>\omega_N$: the
  spectrum of `01` with the phase shift $\delta$) and which are still in the
  local-moment regime (near $\epsilon_d=-U/2$).

## Comparison of three runs

![Flows of three runs compared](figure-compare.png)

*Compare runs*: the run `delta0` (solid) with `delta0.004` (dashed) and
`delta0.008` (dotted), sectors $Q=0,1$ only (filter `Q>=0 && Q<=1`), with the
Fermi-liquid panels. The legend labels are the parameter that differs
(`delta`). The further the level is from particle-hole symmetry, the earlier
the flow reaches its Fermi-liquid fixed point and the smaller the phase
shift: $\delta/\pi=0.5$, $0.333$, $0.073$. In the $\tilde\Delta$ panel the
compared runs end where their fits become ill-conditioned.

## CSV

The *CSV* button of the *Parameter sweep* section writes the table of the
plotted values, one row per run; the same table is in `figure.json` under
`analysis.sweep`.
