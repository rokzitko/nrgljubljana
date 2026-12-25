# 02: Spin-1/2 Kondo model

$H=H_{\rm band}+J\thinspace\mathbf S\cdot\mathbf s(0)$ with $S=1/2$, $J=0.3$, flat band
of half-width $D=1$ (density of states $\rho=1/2D$, so $\rho J=0.15$),
$\Lambda=2$, $z=1$, `symtype=QS`.

```sh
../run.sh 02_kondo_s12
../figures.sh 02_kondo_s12
```

![Kondo flow with the Fermi-liquid analysis](figure.png)

At high energies the impurity spin is nearly free: the levels are those of the
band (`01`) combined with a decoupled spin 1/2, which the fixed-point analysis
labels `~LM` (approximate, because the coupling flows logarithmically). Below
the Kondo scale the spectrum becomes that of the band with a phase shift
$\delta=\pi/2$. This is the strong-coupling fixed point of Wilson [Rev. Mod. Phys.
**47**, 773 (1975)], where the impurity spin is screened.

The panels show the quasiparticle phase shift and the Wilson ratio from the fit of Hewson,
Oguri and Meyer [Eur. Phys. J. B **40**, 177 (2004)] (see
[Fermi-liquid parameters](../../README.md#fermi-liquid-parameters)). Open symbols mark
ill-conditioned fits deep in the Fermi-liquid regime. Plateau values (even $N$ from 42 to 50):

| Quantity | Value |
| --- | --- |
| $\delta/\pi$ | 0.5 |
| $\tilde\Delta$ | $1.293\times10^{-3}D$ |
| $\tilde U/\pi\tilde\Delta$ | 0.9994 |
| $R$ | 1.9994 (exactly 2 for the Kondo model) |
| $T_K$ (Wilson, $\chi_{\rm imp}=w/4T_K$) | $4.19\times10^{-4}D$ |

The fixed points are `~LM` for $4\le N\le 7$ and FL $\delta=\pi/2$ from $N=27$.
