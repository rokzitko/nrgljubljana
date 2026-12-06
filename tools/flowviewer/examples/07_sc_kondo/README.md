# 07 — Kondo impurity in a superconductor, $T_K>\Delta$

Spin-1/2 Kondo impurity, $\rho J=0.15$ as in `02` ($T_K\approx4\times10^{-4}D$),
in a BCS superconductor with gap $\Delta=10^{-4}D$ (`bcsgap`). `symtype=SPSU2`:
the pairing breaks charge conservation, and the sectors are labelled by the
spin $S$ only.

```sh
../run.sh 07_sc_kondo
../figures.sh 07_sc_kondo
```

![Kondo impurity in a superconductor](figure.png)

The levels are plotted in units of the gap, $E/\Delta$ (*y*: `E / E_ref` with
the default reference $\Delta$), so that the low-energy spectrum, which is
set by $\Delta$ and not by $\omega_N$, is constant. For $N\gtrsim35$ the
spectrum is that of a gapped system: the continuum starts at $E=\Delta$, and
the Kondo-screened singlet ground state has one subgap doublet, the
Yu–Shiba–Rusinov state, at $E=0.907\Delta$. For $T_K\gg\Delta$ the ground state
is the screened singlet [Satori *et al.*, J. Phys. Soc. Jpn. **61**, 3239
(1992)]; compare `08`.

Fixed-point candidates exist only for `QS`, `QSZ`, and `SL`; here the analysis
reports stationary spectra as FP.
