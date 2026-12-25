# Wilson-chain quality: reconstructing the hybridization from the chain

Does the Wilson chain represent the hybridization function $\Gamma(\omega)$ of the input? `nrg` uses only the
onsite energies $\zeta_n$ and hoppings $\xi_n$, obtained
by discretizing $\Gamma(\omega)$ (`adapt`, `nrginit++`) and tridiagonalizing
the resulting star. Its output does not reveal a tabulation
that misses a feature, loss of precision in the tridiagonalization, or a chain
that is too short. `chaincheck.py` reconstructs the bath from the chains and
compares it with the input:

```sh
python3 diagnostics/chain_quality/chaincheck.py --flat z1 z2 z3 z4               # flat band of half-width 1
python3 diagnostics/chain_quality/chaincheck.py --dos Delta.dat --plot cc.png z*/  # tabulated bath
```

It compares the **shape** of $\Gamma(\omega)$, normalized to unit area. A wrong total
hybridization, e.g. a wrong factor $\pi$ in `Delta.dat` or a wrong `Gamma`, is not detected; compare
`theta` in the output of the initializer with $\int\Gamma(\omega)\thinspace d\omega$, see
[meaning of `Gamma`](../../docs/docs/initializer-parameters.md#meaning-of-gamma-for-each-band). For this comparison
the script prints the integral of `Delta.dat`.

Each argument is a calculation directory or file for one $z$:

| Input | Contains | What is checked |
| --- | --- | --- |
| `data` with a `z` block (default `tri`) | Wilson chain from `nrginit++` | discretization, tridiagonalization, chain length |
| `data` with a `T` block (`tri=cpp`) | star representation; the chain is built inside `nrg` | discretization and tabulation only |
| `flow.json` (`dumpflow>0`) | the chain actually used by `nrg` | everything above, at run time |

A directory stands for its `flow.json` if present, otherwise for `data`. Only real, single-orbital chains are
supported. Pick the table (channel, then spin block) with `--table`. For a flat band with another half-width $D$, add `--bandrescale D`.

## How to read the result

- **The number** is the largest relative deviation between the broadened chain density and the broadened input density in the window
  $30\thinspace\omega_{\rm low}\le\vert\omega\vert\le$ half the band
  edge (`--ratio-min`, `--wmax`). Here $\omega_{\rm low}$ is the last hopping of
  a chain or the lowest star energy, below which the reconstruction has no
  resolution. Energies where the input density is less than $10^{-3}$ of its maximum are not counted. The script prints
  the number and the window. The table (`--out`, default `chaincheck.dat`) has columns $\omega$,
  broadened chain density, broadened input density, and relative deviation.
- **Acceptable value.** The
  exit code is 1 if the deviation exceeds `--tol`
  (default 0.05). With $N_z=4$, a correct chain reaches a deviation below $10^{-3}$ (example below), so `--tol 0.01` is a stricter test.
- **If the deviation is larger,** look at which $\omega$ it occurs, and compare the star (`data` with `tri=cpp`) with the
  chain (`flow.json`). If the star already deviates, check the tabulation: refine the mesh of `Delta.dat` near the
  feature. If only the chain deviates, the tridiagonalization has lost precision; the script also warns if a hopping is not positive.
  With a single $z$, a deviation of a few percent can come from the wide broadening: use more values of $z$.
- **Length of the chain.** If the window ends above the energies you need, increase `Nmax`.

The check works at resolution $b$, the broadening parameter defined below. Features of $\Gamma(\omega)$ narrower than
about $b\thinspace\vert\omega\vert$ are smoothed in both curves, as they are, at a
similar scale, in the NRG itself. Comparing at smaller $b$ (larger $N_z$)
shows how well such a feature is represented.

## Definition

For each $z$, the chain Hamiltonian truncated to the sites $0\dots N$ is
diagonalized. The weights $w_k=\vert\langle f_0\vert k\rangle\vert^2$ at the
eigenvalues $\varepsilon_k$ are the spectral function of the first chain site,
i.e. the normalized hybridization density

$$\rho(\omega)=\Gamma(\omega)\Big/\negthinspace\int\Gamma(\omega')\thinspace d\omega'
\mkern5mu\approx\mkern5mu\sum_k w_k\thinspace\delta(\omega-\varepsilon_k).$$

The discrete spectra are broadened with the log-Gaussian kernel

$$K(\omega,\varepsilon)=\theta(\omega\varepsilon)\thinspace\frac{e^{-b^2/4}}{\sqrt\pi\thinspace b\thinspace\vert\varepsilon\vert}\thinspace
\exp\negthinspace\left[-\left(\frac{\ln(\omega/\varepsilon)}{b}\right)^2\right]$$

and averaged over $z$. The input density is broadened with the same kernel.
Comparing broadened with broadened removes the systematic broadening bias,
for a flat band a factor $e^{-b^2/4}$. With the $Z$ discretization the $z$
integral of the star reproduces $\rho(\omega)$ exactly. The remaining deviation
then measures finite $N_z$, the tridiagonalization, the chain length and, for
tabulated input, the tabulation. The default width
$b=\max(0.15,\thinspace1.2\ln\Lambda/N_z)$ is about the spacing of the
$z$-averaged representative energies.

## Example: asymmetric bath with a resonance

$\Gamma(\omega)=0.05\thinspace(1+0.6\thinspace\omega)+0.05\thinspace\gamma^2/[(\omega-0.02)^2+\gamma^2]$,
$\gamma=0.005$, tabulated on a logarithmic mesh, `band=asymode`, $\Lambda=2$,
$N_z=4$, `tri=cpp`. `run.sh` prepares `FSOL.dat` and `FSOLNEG.dat` with
`adapt`, runs `nrginit++` and a short `nrg` with `dumpflow` for each $z$, and
checks the stars, the runtime chains, and a 5% particle-hole distortion of the
input.

```sh
cd diagnostics/chain_quality/examples
./run.sh [bindir]          # nrginit++, nrg and adapt from bindir or PATH; writes 01_asymmetric_bath/
```

![chain check](examples/figure.png)

| Check | Window | largest relative deviation | `--tol 0.01` |
|---|---|---|---|
| stars from `data`, $N_z=4$ | $3\times10^{-23}$ … $0.5$ | $6.3\times10^{-4}$ | pass |
| runtime chains from `flow.json`, $N_z=4$ | $5\times10^{-5}$ … $0.5$ | $4.6\times10^{-4}$ | pass |
| the same chains against the distorted `Delta.dat` | | $6.9\times10^{-2}$ | fail |
| a single chain ($z=1$, $b=0.83$) | | $3.0\times10^{-2}$ | fail |

The chains reproduce the resonance and the particle-hole asymmetry to
$5\times10^{-4}$ at the resolution $b=0.21$. The 5% distortion of the input
is detected. A single $z$ needs a broadening so wide that the edge of the
window is affected at the 3% level. This reflects finite $N_z$, not a defect
of the chain.

## Tests

`test/check_chaincheck.py`, registered with `ctest -L diagnostics`
(skipped without numpy), checks:

- unit weight of the kernel, and the broadened flat band
  $e^{-b^2/4}/2$;
- flat-band Wilson chains ($\Lambda=4$, $N_z=4$), with deviation below
  $10^{-4}$ for $\vert\omega\vert<0.1$;
- the tabulated bath above, from the stars and from `flow.json`;
- that the distorted input and a flat-band reference are detected.

## Related checks

[`test/CHAIN_QUALIFICATION.md`](../../test/CHAIN_QUALIFICATION.md) describes
the tests of the tridiagonalization methods against a
high-precision Lanczos calculation for analytic stars. They isolate the
tridiagonalization from the discretization, which `chaincheck.py` does not.
