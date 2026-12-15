# 03 — Spin-1 Kondo model, one channel (underscreened)

$S=1$ impurity, $J=0.3$ ($\rho J=0.15$), one conduction channel, $\Lambda=2$,
`symtype=QS`.

```sh
../run.sh 03_kondo_s1
../figures.sh 03_kondo_s1
```

![Underscreened Kondo flow](figure.png)

One channel screens only half of the spin [Nozières and Blandin, J. Phys.
(Paris) **41**, 193 (1980)]. At low energy the spectrum is the strong-coupling
spectrum ($\delta=\pi/2$) combined with a free spin 1/2. The residual spin
couples ferromagnetically to the band, so the approach to this fixed point is
logarithmic and the levels drift slowly even at $N=50$ (compare the flat
spectra of `02`). The analysis therefore labels the regime `~LM δ=π/2`
(approximate match, rms deviation up to $0.25\thinspace\omega_N$), from $N=22$.

At high energies the spectrum is close to the band with a free spin 1, but
with $\rho J=0.15$ the deviations exceed the threshold for an approximate
match, and the regime is not labelled. The Fermi-liquid fit does not apply:
the ground state is a doublet.
