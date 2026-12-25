# 12: Thermodynamics of the Anderson model, averaged over $z$

Anderson model at particle-hole symmetry, $U=0.01D$, $U/\pi\Gamma=4$,
$\Lambda=2$, calculated for the twist parameters $z=1/4,1/2,3/4,1$ (file
`zvalues`), together with the conduction band alone (`ref.param`) for the
same $z$.

```sh
../run.sh 12_siam_thermo     # z<value>/, ref/z<value>/, then tdavg -c -j
../figures.sh 12_siam_thermo
```

![Flow with T chi_imp and S_imp](figure.png)

The thermodynamics panels show the impurity contributions, i.e. the
`td` of the impurity run minus that of the band run at the same $z$, averaged over $z$:
$T\chi_{\rm imp}/(g\mu_B)^2$ and $S_{\rm imp}/k_B\ln2$. They pass through the
plateaus of the three fixed points of `04`: free orbital ($1/8$, $\ln4$),
local moment ($1/4$, $\ln2$), and strong coupling (0, 0). The individual
$z$ curves (thin) coincide with the average on this scale. The $x$ axis is
the iteration $N$ of the run `z1`, with $N(T)$ interpolated.

The Fermi-liquid fit of `z1` gives $\chi_{\rm imp}(0)=1.4963\times10^4$; the
averaged $\langle S_z^2\rangle_{\rm imp}/T$ at
$T\approx(2\text{–}3)\times 10^{-4}T_K$ is $(1.4973\text{–}1.4983)\times10^4$ (0.1%).

`td-avg.dat` and `td-avg.json` written by `tdavg -c -j` contain the same
average; the viewer can also show them (*Thermodynamics*, data: `tdavg
output`).
