# 09: Two-channel Kondo model

Spin-1/2 impurity coupled with equal exchange constants
$\rho J_1=\rho J_2=0.15$ to two conduction channels, $\Lambda=3$, `symtype=QSLR` (charge,
spin, and the parity exchanging the channels).

```sh
../run.sh 09_kondo_2ch
../figures.sh 09_kondo_2ch
```

![Two-channel Kondo flow, E/E1](figure.png)

The two channels overscreen the spin, and the low-energy fixed point is not a
Fermi liquid [Nozières and Blandin (1980); Cragg, Lloyd and Nozières, J. Phys.
C **13**, 803 (1980)]. The levels are plotted as $E/E_1$, in units of the lowest
excitation. At the fixed point the ratios are $1:4:5:8$ (conformal-field-theory
energies $1/8,1/2,5/8,1$; Affleck and Ludwig, Nucl. Phys. B **360**, 641
(1991)); at $N=40$, $E_2/E_1=4.01$. The analysis recognizes the pattern (2CK,
from $N=23$). With different couplings of the two channels the flow leaves this fixed point
towards a Fermi liquid.
