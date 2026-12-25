# 08 — Anderson impurity in a superconductor, $\Delta\gg T_K$

Anderson model as `12` ($U=0.01D$, $\Gamma=0.0008D$, particle-hole symmetric,
$T_K\approx7\times10^{-6}D$ in [Wilson's definition](../../README.md#fermi-liquid-parameters))
in a BCS superconductor with
$\Delta=10^{-3}D\gg T_K$. `symtype=SPSU2`.

```sh
../run.sh 08_sc_siam
../figures.sh 08_sc_siam
```

![Anderson impurity in a superconductor](figure.png)

The gap opens before the Kondo screening sets in, so the impurity keeps its
spin: the ground state is a doublet, and the subgap Yu–Shiba–Rusinov state is
a singlet at $E=0.640\Delta$ (levels in units of $\Delta$, as in `07`). With
$T_K\ll\Delta$ the doublet ground state is the unscreened side of the
singlet–doublet transition; `07` is on the other side.
