# 10: Resonant level (spinless, $U=0$)

Spinless level $\epsilon_d=\Gamma=10^{-3}D$ hybridized with the band
(`model=SIAM`, `U=0`, `symtype=SL`), $\Lambda=2$.

```sh
../run.sh 10_resonant_level
../figures.sh 10_resonant_level
```

![Resonant level](figure.png)

The noninteracting problem is solved exactly by the NRG up to the truncation,
and the low-energy spectrum is the band with the phase shift
$\delta=\pi/2-\arctan(\epsilon_d/\Gamma)=\pi/4$ (FL $\delta=\pi/4$ from $N=26$).
At high energy the level is decoupled (FO).

At $U=0$ the quasiparticle fit must return the bare parameters at every
$N$. The panels show $\delta/\pi=0.25$ to within $2\times10^{-9}$ and
$\tilde\epsilon_d/\tilde\Delta=1$ to within $10^{-8}$. The test
`flowviewer_analysis` uses this exact result.
