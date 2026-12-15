# 01 — Free conduction band

Wilson chain without an impurity (`model=CLEAN`, `symtype=QS`), flat band of
half-width $D=1$, $\Lambda=2$, $z=1$.

```sh
../run.sh 01_band          # a few seconds
../figures.sh 01_band      # figure.png from figure-settings.json
```

![Flow of the free conduction band](figure.png)

Levels of even (blue) and odd (red) $N$; markers show the spin. After a few
iterations the spectrum is $N$-independent: the free-electron fixed point.
It is the spectrum of the chain itself, with even and odd $N$ alternating
because a chain with an odd number of sites ($f_0\dots f_N$ with $N$ even) has
a level at zero energy and one with an even number does not. In the odd shells
of this figure ($N$ odd, even number of sites) the ground state is a
nondegenerate singlet, and the lowest excitations are a particle and a hole
at $0.6555\thinspace\omega_N$ ($N=29$). In the even shells the zero mode makes the
ground state fourfold degenerate ($Q=\pm1$, $S=0$ and $Q=0$, $S=1/2$), and the
next levels are at $1.2964\thinspace\omega_N$ ($N=30$).

*Label fixed points* gives FL with phase shift $\delta=0$ over the whole flow.
This is the reference spectrum of all other examples: an impurity that is
screened or decoupled at low temperature leaves this spectrum with a phase
shift $\delta$ (see `02`, `05`, `10`).
