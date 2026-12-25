# Adaptive spectral broadening

The calculation of a spectral function gives a set of transitions with frequencies and
weights, usually for several discretizations of the bath shifted by the twist $z$. Conventional broadening replaces each
transition by a log-Gaussian of the same width in $\ln\omega$. Adaptive broadening gives a narrower kernel to the transitions
whose frequency depends weakly on $z$. [Lee and Weichselbaum, Phys. Rev. B 94, 235127](https://doi.org/10.1103/PhysRevB.94.235127)

- **Use it** for sharp features at finite frequency which the fixed kernel smears out: narrow or spin-split impurity
  resonances. In the [example below](#two-off-symmetry-examples) it halves the error of a narrow resonant level.
- **It does not replace** the averaging over $z$, nor the linear broadening of width $\sim T$ that is needed at $\lvert\omega\rvert\lesssim T$.
- **It applies** to the FDM, CFS and DM-NRG spectra on the real axis. `FT` spectra (saved without sensitivities, as `.bin` files), the `.dat` files written by `nrg`, and
  [self-energy poles](solver-workflow.md#broadening) use a kernel of fixed width.

The additional input is the derivative of the Hamiltonian with respect to $z$, which the initializer calculates.

## Run a calculation

To compare the two kernels for an Anderson impurity without a magnetic field, run
from the repository root, with `nrginit++`, `nrg` and
`broaden` in `PATH`:

```sh
work=$(mktemp -d)
WORK="$work" NRGINIT=nrginit++ bash broadening/run.sh siam quick 0
head "$work/adaptive-u.dat" "$work/fixed-u.dat"
```

The script copies [the SIAM input](https://github.com/rokzitko/nrgljubljana/blob/master/broadening/siam.param)
into `1/` through `4/` under `$work`, setting `z` to 0.25, 0.5, 0.75
and 1. The input for the last twist is

```ini
[param]
model=SIAM
variant=MAGFIELDEPS
symtype=QSZ
band=flat
discretization=Z
tri=rkpw
Lambda=2.5
z=1
T=1e-5
Tmin_ratio=0.01
keep=256
bins=2000
ops=A_d n_d
specd=A_d-A_d-u A_d-A_d-d
fdm=true
fdmexpv=true
broaden=false
adaptive_broadening=true

[extra]
eps=-0.079
Gamma=0.0052
U=0.1
B=0
```

`nrg` writes the unbroadened spectra for each spin. The script broadens them
twice on `mesh.dat` and writes `adaptive-u.dat`, `adaptive-d.dat`,
`fixed-u.dat` and `fixed-d.dat` under `$work`, with the frequency in the first column and
the spectral function per spin in the second. At `B=0` the two spin components agree
within numerical accuracy for each kernel.

To repeat the adaptive step for spin up, run
this from the directory containing the numbered runs and `mesh.dat`:

```sh
broaden -L mesh.dat -x 0.3 spec_FDM_dens_A_d-A_d-u.h5 4 1.5 1e-5
```

The arguments after the file name are the number of twists, `alpha` and the temperature. `broaden` recognizes an adaptive spectrum
from the HDF5 file and writes `spec.dat`.
`-x 0.3` adds a convolution with the derivative of the Fermi function of
width $0.3T$, `-f 0.3` one with a Gaussian. At most one of them is allowed. Without them, a delta peak at exactly
$\omega=0$ is reported in `spec.elastic.dat`. `nrg` also
writes the energy slopes to `dhdz-states.dat`. [Layouts of these files](output-formats.md#unbroadened-hdf5-spectra)

### Preparing other runs

1. Set `adaptive_broadening=true` and request a real-frequency FDM, CFS, or
   DM-NRG spectrum. Set `broaden=false`, because the spectra that `nrg` broadens itself use the
   kernel of fixed width. `savebins` is `true` by default in adaptive runs. The Hamiltonian must be static and `accumulation=0`.
2. Use one uniform cycle of twists, for example $z=i/N_z$, in the directories `1` through `Nz`.
3. Prepare `data` and `dhdz.in` in each directory. For scalar chains `nrginit`, `nrginit++` and
   `instantiate` with a scalar template do this ([conditions](nrginit-workflow.md#prepare-adaptive-spectra)).
4. Run `nrg` in each directory, then `broaden` as above.

For a [matrix Wilson chain](matrix-wilson-chains.md) (`chain_file`) supply version 2 of `dhdz.in` for every twist ([format](nrginit-workflow.md#matrix-chain-derivatives)). The
derivatives of the chain and of the seed must refer to the same basis
at the neighboring twists. The script for [spinless bands](https://github.com/rokzitko/nrgljubljana/tree/master/discretization/SL) prepares these files with
`mixchain` and compares fixed and adaptive broadening of the same spectra.

### Conditions for `broaden`

- **Give a mesh** with `-L`, or its ratio with `-r 1.02`. The default mesh resolves the narrowest kernel and can have tens of thousands of points, and the time of the second convolution grows as the square of
  their number: 164 s against 6 s in a test. The values at the mesh points do not depend on the mesh.
- The temperature must be the one recorded in the files, and the runs must form a complete, uniform cycle of `z`. The ratio $\omega_0/T$ and the options `-a` and `-g`
  are not allowed. `--fixed-width` removes these restrictions and uses the ordinary bins.
- A mesh generated on both sides contains $\omega=0$. `kk` and `nrg-selfenergy --mesh` require a symmetric mesh without zero (`must contain an even number of points`); remove the
  row with `awk '$1!=0'`.
- A run with `-x` or `-f` deletes an existing `spec.elastic.dat`.

## What determines the width

The solver transforms the operator $\partial H/\partial z$ to the kept
states of each shell and evaluates the slope
$E_i'=\langle i|\partial H/\partial z|i\rangle$ of each state.
The transition at $\omega_{ij}=E_j-E_i$ has the sensitivity $s_{ij}=\lvert E_j'-E_i'\rvert/\lvert\omega_{ij}\rvert$, i.e. the shift of
$\ln\lvert\omega\rvert$ with $z$. Its weight is stored in a bin of frequency and sensitivity.
`broaden` averages these bins over $z$ and broadens each with a log-Gaussian of width
$\alpha s/N_z$. The spacing of the sensitivity bins and the smallest sensitivity are `0.01`,
the largest is $8\ln\Lambda$ (or `0.01` if that is larger).

If several states of one subspace are exactly
degenerate, their slopes depend on the choice of the
eigenvectors. The solver uses the eigenvectors from the diagonalization. [Method and degeneracy discussion](https://arxiv.org/html/1609.01248)

For matrix chains differentiated numerically, compare the results for `adaptive_dz` and
half that step. A smaller step reduces the error of the finite difference and amplifies
roundoff and the uncertainty of the chain coefficients. If the derivatives change, check the
[rank and star sensitivity](https://github.com/rokzitko/nrgljubljana/blob/master/tools/mixchain/README.md#chain-for-each-z) reported by `mixchain`.

## Explore the numerical parameters

The [scripts and parameter files](https://github.com/rokzitko/nrgljubljana/blob/master/broadening/README.md) of the examples are in `broadening/`. The
preset `quick` uses
$\Lambda=2.5$, four twists, and 256 kept states, the preset `converged`
$\Lambda=2$, 16 twists, and 768 kept states. Vary one parameter at a time.

- `Nz`: more twists reduce the remaining oscillations of the averaged spectrum. Compare at the same $\Lambda$ and `keep`.
- `Lambda` and `keep`: a lower `Lambda` makes the discretization finer. Increase
  `keep` separately until positions, widths, and weights of the features
  are stable. For a low-temperature spectrum, extend the chain until lowering
  `Tmin_ratio` leaves the result unchanged.
- `alpha`: larger values suppress oscillations, smaller values improve the resolution. Start with
  `1` for the resonant level and `1.5` for the SIAM.
- Fixed kernel for comparison: use `--fixed-width` on the same files, with
  $\alpha\ln\Lambda/N_z$ as the width.
- Linear width: start with `-x 0.3` at finite temperature and vary the factor while you inspect frequencies of order
  $T$.
- Resolution: refine the output mesh (`-r` or `-L`) and the parameter `bins` of the solver separately, until the narrowest feature
  does not change.
- Weight: check the sum of the stored weights before you interpret a line shape. The
  impurity spectral function integrates to one per spin. The mesh must cover the tails of the kernel for the
  integral of the broadened curve; add the
  weight in `spec.elastic.dat` if there is one.

## Two off-symmetry examples

The noninteracting resonant level has $\epsilon_d=-0.05$ and
$\Gamma=10^{-3}$ in units of the half-bandwidth. The fixed kernel, of width
$\ln2.5/4=0.23$ in $\ln\omega$ or about $0.011$ at $\epsilon_d$, is broader than the resonance. The table shows relative rms errors
against the exact flat-band spectrum within $6\Gamma$ of the resonance of each
spin with the preset `quick`. [Analytic spectrum](https://arxiv.org/html/1609.01248#S4.SS1)

| Field | Spin | Fixed | Adaptive |
| --- | --- | ---: | ---: |
| 0 | Up and down | 0.801 | 0.417 |
| $10^{-3}$ | Up | 0.798 | 0.348 |
| $10^{-3}$ | Down | 0.803 | 0.413 |

The interacting example uses $U=0.1$, $\epsilon_d=-0.079$, and
$\Gamma=0.0052$. With $\Lambda=2$, eight twists, and 600
kept states, the occupancy without field is $n_d=1.0912$. The impurity susceptibility
$\chi_{\rm imp}$ is the total-spin susceptibility minus that of the model `CLEAN` with the same bath. Its plateau
at temperatures from $2\times10^{-7}$ to $3\times10^{-6}$
gives $T_K=1/[4\chi_{\rm imp}(0)]\simeq1.18\times10^{-4}$.

With the preset `quick` and a linear width of $0.3T$, the
peak height at zero field within $\lvert\omega\rvert<0.003$ drops from 59.0 at $T=10^{-5}$ to
37.7 at $T=10^{-4}$. At $B=10^{-3}$, the spin-up peak is near
$+8.4\times10^{-4}$ and the spin-down peak is near $-9.8\times10^{-4}$
at both temperatures. The integrated weight is one per spin.

For a test of `Nz` or `keep` use the same temperature, field,
output mesh, and linear width.
At $B=10^{-3}$, $T=10^{-4}$, and $\Lambda=2$, increasing from 16 twists
and 768 kept states to 24 twists and 1024 kept states changes the curves
within $\lvert\omega\rvert<0.003$ by relative rms differences of 0.56% for spin up
and 0.98% for spin down.
