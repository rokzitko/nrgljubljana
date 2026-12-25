# 04: Anderson model at particle-hole symmetry, small $\Lambda$

Single-impurity Anderson model, $U=0.01D$, $\Gamma=\pi\rho V^2=0.0008D$
($U/\pi\Gamma=4$), $\epsilon_d=-U/2$ (`delta=0`), $\Lambda=1.8$, 80 iterations,
`symtype=QS`. The small $\Lambda$ makes the crossovers smooth.

```sh
../run.sh 04_siam_ph_lowlambda
../figures.sh 04_siam_ph_lowlambda
```

![Anderson model flow through three fixed points](figure.png)

The three fixed points of Krishna-murthy, Wilkins and Wilson [Phys. Rev. B
**21**, 1003 (1980)]:

- free orbital (`~FO`, $N\lesssim11$): $\omega_N\gg U$, and the four impurity states are
  effectively degenerate;
- local moment (`~LM`, $23\le N\le 28$): only the singly occupied states remain,
  a free spin 1/2;
- strong coupling (FL with $\delta=\pi/2$, from $N=44$): the moment is
  screened.

The panels show $\tilde\Delta$ and $\tilde U/\pi\tilde\Delta$ of the
quasiparticle fit. At strong coupling, $\tilde\Delta=2.126\times10^{-5}D$,
$\tilde U/\pi\tilde\Delta=0.9990$ (the Kondo limit is 1), $R=1.9990$,
$T_K=6.90\times10^{-6}D$ ([Wilson's definition](../../README.md#fermi-liquid-parameters)), and
$z=\tilde\Delta/\Gamma=0.0266$. At high energy the
fit approaches the bare parameters: $\tilde\Delta=7.9\times10^{-4}D\approx\Gamma$
and $\tilde U/\pi\tilde\Delta=4.6$ at $N=2$ ($U/\pi\Gamma=4$). The peak at $N\approx18$ is in the
crossover, where the quasiparticle description does not apply.
