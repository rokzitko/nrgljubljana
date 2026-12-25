# 05 — Anderson model away from particle-hole symmetry

$U=0.01D$, $\Gamma=0.0008D$, $\epsilon_d=\delta-U/2=-0.002D$ (`delta=0.003`),
$\Lambda=2$, `symtype=QS`.

```sh
../run.sh 05_siam_asym
../figures.sh 05_siam_asym
```

![Asymmetric Anderson model](figure.png)

The level is closer to the Fermi level than in `04`, so the local-moment
regime is replaced by a direct crossover from the free orbital (FO, $N\le7$)
to a Fermi liquid with $\delta=0.42\pi$ (from $N=34$). Without particle-hole
symmetry the charge sectors $Q$ and $-Q$ are no longer degenerate.

The panels show the phase shift, the occupancy from the Friedel sum rule
$n=2\delta/\pi$, and the Wilson ratio. Plateau values (even $N$ from 48 to 56):
$\delta/\pi=0.4174$, $n=0.8348$, $\tilde\epsilon_d=3.03\times10^{-5}D$,
$\tilde\Delta=1.141\times10^{-4}D$, $R=1.977$, $T_K=4.01\times10^{-5}D$
([Wilson's definition](../../README.md#fermi-liquid-parameters)).
The Friedel sum rule can be checked against $\langle n_d\rangle$ from the
expectation values (`ops=n_d`); the test `flowviewer_analysis` does this to
$3\times10^{-3}$.
