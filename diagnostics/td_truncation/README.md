# Truncation error of the shell thermodynamics

The conventional NRG thermodynamics (`td`) evaluates, at each shell $N$, the
partition function of the spectrum of $H_N$ at the shell temperature
$T_N=\omega_N/\bar\beta$:

$$Z_N=\sum_{s} m_s\thinspace e^{-\bar\beta E_s},\qquad E_s \text{ in units of } \omega_N .$$

$H_N$ is built from the states kept at shell $N-1$. The states that would have
been built from the multiplets discarded at $N-1$ are missing from $Z_N$. Their
Boltzmann factors are small, about $e^{-\bar\beta\sqrt\Lambda E_K}$, but they
are many. This is why `td` converges slowly with the cutoff $E_K$
(`keepenergy`), even when the discarded weight $\varepsilon_D$ of the density
matrices is tiny ([`../discarded_weight`](../discarded_weight/README.md),
example 01c).

`td_truncation=true` estimates this error from a single run. Each discarded
multiplet of shell $N-1$, with energy $E$ (units of $\omega_{N-1}$) and
multiplicity $m$, is restored in shell $N$ as $d\thinspace m$ states at energy

$$E' = E\thinspace\frac{\omega_{N-1}}{\omega_N}\qquad(\text{units of } \omega_N),$$

where $d$ is the dimension of the added site (4 for one channel). This is the
energy the states would have if the coupling to the new site were neglected.
The coupling shifts and splits them, in both directions, by amounts of order
one in units of $\omega_N$. $Z$, $S/k_B=\bar\beta\langle H\rangle+\ln Z$, and
$C/k_B=\bar\beta^2(\langle H^2\rangle-\langle H\rangle^2)$ are then evaluated
with and without the restored states. `td_truncation.dat` holds, for every row
of `td`:

| Column | Meaning |
| --- | --- |
| `w` | Weight of the restored states in the completed partition function |
| `dS` | $S_{\rm completed}-S_{\rm computed}$ |
| `dC` | $C_{\rm completed}-C_{\rm computed}$ |

The [format](../../docs/docs/output-formats.md#td_truncationdat) also has
`N`, `ndx`, `T`, and a `truncated` flag. A summary line on standard output
gives the largest values:

```text
td truncation estimate: max w=1.123e-02 at T=1.946e-06, max |dS|=9.288e-02 at T=1.946e-06, max |dC|=5.619e-01 at T=1.946e-06
```

The estimate is an approximation, not a bound. The restored states are placed
at their unperturbed energies, and the states built from them are not
followed further down the chain. In the SIAM tests below it exceeds the actual
error by a factor of 1.5 to 2 at every cutoff and almost every temperature. It
costs one pass over the eigenvalues per shell. It needs neither the unitary
checkpoints nor a second sweep.

## Example: SIAM, `keepenergy` sweep

The Kondo-regime SIAM of the discarded-weight examples ($U=0.2$,
$\varepsilon_d=-U/2$, $\Gamma=0.01$, $\Lambda=2$, $N=60$, $\bar\beta=1$), with
$E_K=4\dots10$. The actual error is the difference of the total $S$ and $C$
of `td` from a run with $E_K=12$, whose own estimated error is
$\max\vert dS\vert = 2\times10^{-4}$.

```sh
cd diagnostics/td_truncation/examples
../../discarded_weight/examples/run.sh 01_keepenergy_sweep [bindir]
python3 plot.py
```

![td truncation](examples/01_keepenergy_sweep/figure.png)

| $E_K$ | $\varepsilon_D(\chi)$ | max $\vert\Delta S\vert$ actual | estimate | max $\vert\Delta C\vert$ actual | estimate |
|---|---|---|---|---|---|
| 4 | $3.5\times10^{-8}$ | $3.2\times10^{-1}$ | $5.0\times10^{-1}$ | $1.1$ | $1.5$ |
| 5 | $3.7\times10^{-10}$ | $1.5\times10^{-1}$ | $2.4\times10^{-1}$ | $7.0\times10^{-1}$ | $1.1$ |
| 6 | $1.9\times10^{-12}$ | $5.8\times10^{-2}$ | $9.3\times10^{-2}$ | $3.5\times10^{-1}$ | $5.6\times10^{-1}$ |
| 7 | $1.5\times10^{-14}$ | $2.6\times10^{-2}$ | $4.3\times10^{-2}$ | $1.8\times10^{-1}$ | $3.1\times10^{-1}$ |
| 8 | $1.4\times10^{-15}$ | $9.0\times10^{-3}$ | $1.6\times10^{-2}$ | $7.6\times10^{-2}$ | $1.4\times10^{-1}$ |
| 9 | $4.2\times10^{-17}$ | $3.5\times10^{-3}$ | $5.2\times10^{-3}$ | $3.3\times10^{-2}$ | $5.3\times10^{-2}$ |
| 10 | $7.3\times10^{-20}$ | $1.0\times10^{-3}$ | $1.9\times10^{-3}$ | $1.1\times10^{-2}$ | $2.3\times10^{-2}$ |

(a) The estimate follows the actual entropy error shell by shell, including
its even/odd alternation, from the first truncated shell down to the end of
the chain.
(b) The single-shell errors fall by about a factor of 2.5 per unit of $E_K$.
The discarded weight falls by two decades per unit over the same range.
$\varepsilon_D \lesssim 10^{-12}$ ($E_K\approx6$) suffices for density-matrix
quantities (`../discarded_weight`, example 01), but `td` still has errors of
$5\times10^{-2}$ in $S$ and $0.35$ in $C$ there. Three-digit `td` needs
$E_K\approx10$ at $\bar\beta=1$.

To reduce the error at a given $E_K$, increase `betabar`: this lowers $T_N$ and
suppresses the cutoff states as $e^{-\bar\beta E}$, at the price of a coarser
temperature resolution of each shell. Alternatively, use FDM thermodynamics
(`fdm=true`, `tdfdm`), which uses the discarded states of all shells and is
controlled by $\varepsilon_D$.

## Tests

- `test/unit/td_truncation/`: two-level system against the closed form, empty
  input, multiplet splitting, and exponentially small contributions of distant
  states.
- `test/check_td_truncation.py`, registered with `ctest -L diagnostics`:
  small SIAM ($N=30$). Rows aligned with `td`; zero estimates without
  truncation; a stored reference value; for $E_K=5,6,7$ the estimates bound
  the actual errors of $S$ and $C$ (reference $E_K=11$) from above within a
  factor of 5, and they decrease with $E_K$. It also checks that `QS` and
  `QSZ` agree, and that no file is written without the parameter.

## Limitations

- Only $S$ and $C$ (and the weight $w$) are estimated. Symmetry-specific `td`
  columns (spin and charge susceptibilities) are not.
- With `project`, the projected-out states are not restored, so the estimate
  is not meaningful.
- Not validated for `substeps=true`, matrix chains, or the symplectic
  symmetry types. The restored states use $d=$ `combs` states per step.
- Tested on the SIAM. Systems with large level shifts from the new site, such
  as the first shells of a strongly coupled impurity, can deviate more from
  the unperturbed-energy picture.
