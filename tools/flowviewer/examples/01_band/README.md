# 01: Free conduction band

Wilson chain without an impurity (`model=CLEAN`, `symtype=QS`), flat band of
half-width $D=1$, $\Lambda=2$, $z=1$.

```sh
../run.sh 01_band          # a few seconds
../figures.sh 01_band      # figure.png from figure-settings.json
```

![Flow of the free conduction band](figure.png)

The figure shows the levels at even (blue) and odd (red) $N$; the markers give the spin. After a few
iterations the spectrum does not depend on $N$: this is the free-electron fixed point.
Even and odd $N$ differ, because a chain with an odd number of sites
($f_0\dots f_N$ with $N$ even) has
a single-particle level at zero energy and one with an even number does not. For odd $N$
the ground state is a
nondegenerate singlet, and the lowest excitations are a particle and a hole
at $0.6555\thinspace\omega_N$ ($N=29$). For even $N$ the zero mode makes the
ground state fourfold degenerate ($Q=\pm1$, $S=0$ and $Q=0$, $S=1/2$), and the
next levels are at $1.2964\thinspace\omega_N$ ($N=30$).

*Label fixed points* gives FL with phase shift $\delta=0$ over the whole flow.
If an impurity is screened at low temperature, the spectrum is that of
this chain with a phase shift $\delta$ (see `02`, `05`, `10`).
