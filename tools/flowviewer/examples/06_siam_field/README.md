# 06 — Anderson model in a local magnetic field

Particle-hole symmetric Anderson model as `12` ($U=0.01D$, $\Gamma=0.0008D$,
$T_K\approx7\times10^{-6}D$ in [Wilson's definition](../../README.md#fermi-liquid-parameters))
with a field $B=10^{-4}D$ on the impurity
($H_B=B\thinspace S_z$, `variant=MAGFIELD`), so $B\approx15\thinspace T_K$. `symtype=QSZ`.

```sh
../run.sh 06_siam_field
../figures.sh 06_siam_field
```

![Anderson model in a field](figure.png)

The field splits the local moment before it can be screened, and the flow goes
from the free orbital directly to a polarized Fermi liquid with
spin-dependent phase shifts. The fixed-point analysis fits $\delta_\uparrow$
and $\delta_\downarrow$ separately and finds $\delta_\uparrow=0.13\pi$,
$\delta_\downarrow=0.87\pi$ (from $N=31$). The spin-resolved quasiparticle fit
(panels) gives $\delta_\uparrow/\pi=0.1350$, $\delta_\downarrow/\pi=0.8650$:
particle-hole symmetry makes $\delta_\uparrow+\delta_\downarrow=\pi$, the
impurity holds one electron, and its magnetization is
$(\delta_\uparrow-\delta_\downarrow)/2\pi=-0.365$ (the field favours spin
down).
