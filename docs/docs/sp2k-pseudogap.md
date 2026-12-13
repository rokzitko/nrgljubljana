# Two-channel pseudogap Kondo benchmark

The two-channel calculation with impurity spin $S=1/2$ resolves the local-moment and
overscreened phases and the unstable critical trajectory between them.
At $r=0.225$, three strong bare exchanges flow to the same overscreened
spectrum and thermodynamics. At $r=0.230$, all three eventually flow to
a free moment. This change agrees at the resolution of the scan with
$r_{\max}\simeq0.23$ in [Schneider et al., Phys. Rev. B **84**, 125139 (2011)](https://arxiv.org/abs/1108.2213).
It takes substantially longer chains to distinguish these outcomes than to
identify the metallic overscreened fixed point.

## Model and observables

The impurity is an ordinary spin coupled by $J\thinspace\mathbf S\cdot(\mathbf s_{01}+\mathbf s_{02})$
to two identical channels. Here $\mathbf s_{0a}=f_{0a}^\dagger\boldsymbol{\sigma}f_{0a}/2$
is the spin of the normalized site-zero orbital in channel $a$. Both exchange
components are equal and there is no potential scattering or magnetic field.
We use `instantiate --sp2k-kondo` with `spin=1/2`, `symtype=SP2KSU2`, and
the DOS per spin and channel used in the paper:

$$
\rho(\omega)=\frac{1+r}{2D}\left\lvert\frac{\omega}{D}\right\rvert^r,
\qquad -D<\omega<D,\qquad D=1.
$$

Entropies are in units of $k_B$; $T\chi$ is the **uniform** spin susceptibility
times temperature, with $g\mu_B=k_B=1$. At each shell we subtract a
`--bath-only` result with identical hoppings, temperature and truncation.
For stable phases we quote the mean over shells 280–287, counting site
zero as shell zero; this gives equal weight to the two chain parities.
The main mesh uses `discretization=Z`, $\Lambda=4$, one twist $z=1$,
`betabar=1.25`, and `keepenergy=10`; the cap of 2000 retained multiplets was
never reached. The paper normally used $\Lambda=6$ and $N_s=600$.
Its Kondo Hamiltonian couples the impurity to the Pauli matrices without
the factor $1/2$ in our spin density. With equally normalized orbitals its
bare coupling is therefore $J/2$. We compare fixed-point observables.

## Stable and critical trajectories

At $r=0$ the calculation gives $S_{\rm imp}=0.346575$ and
$T\chi_{\rm imp}=0.000035$ for $J/D=0.1,1,2,4$, compared with
$\tfrac12\ln 2=0.346574$ and zero. At positive $r$, weak exchange
($J/D=0.1$ here) gives a free moment: $S_{\rm imp}=\ln 2$ and
$T\chi_{\rm imp}=1/4$. Sufficiently strong exchange instead gives the
stable overscreened non-Fermi-liquid (NFL) phase at $r=0.10$ and $0.22$.

| $r$ | Trajectory | $J/D$ | $S_{\rm imp}$ | Published, approx. | $T\chi_{\rm imp}$ | Published, approx. |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 0.10 | NFL | 1 | 0.48228 | 0.484 | 0.01649 | 0.017 |
| 0.10 | Symmetric critical (SCR) | 0.2054631 | 0.69320 | 0.693 | 0.19790 | 0.197 |
| 0.22 | NFL | 1 | 0.64964 | 0.655 | 0.06670 | 0.070 |
| 0.22 | SCR | 0.586996 | 0.68267 | 0.684 | 0.10581 | 0.105 |

The reference entries are readings of the NFL diamonds and SCR triangles
in Figs. 3 and 4 (entropy inset), rounded from the marker positions in the
[authors' figure source](https://arxiv.org/src/1108.2213v2). They are not raw
NRG data or error bars. Both observables resolve the approach of SCR to NFL:
for example, their $T\chi_{\rm imp}$ difference falls from 0.1814 to 0.0391.
The largest difference from the figure in the table is about 0.006 in entropy,
on the $r=0.22$ NFL branch.

To isolate the **unstable** trajectory, we bisected the bare exchange using
the sign of the change in mean $T\chi_{\rm imp}$ between shells 72–79 and
96–103. The SCR entries use the earlier window. At the two quoted exchanges
the change is respectively $+2.8\times10^{-6}$ and $-4.1\times10^{-7}$.
The digits in $J/D$ specify reproducible tuning parameters at this mesh
and cutoff; they are not continuum estimates of the critical exchange.

## Where the overscreened flow disappears

| $r$ | $T\chi_{\rm imp}$, $\Lambda=4$, cutoff 10 | $\Lambda=4$, cutoff 12 | $\Lambda=6$, cutoff 10 |
| ---: | ---: | ---: | ---: |
| 0.225 | 0.07636 | 0.07636 | 0.07668 |
| 0.230 | 0.25000 | 0.25000 | 0.25000 |
| 0.235 | 0.25000 | 0.25000 | 0.25000 |

These are matched impurity/bath runs at $J/D=2$. There is an independent
spectral check: on the last even-length chain at $J/D=4$, the splitting
between the lowest spin triplet and singlet in the fundamental Sp(4)
sector is 0.6894 in shell energy units at $r=0.225$. It falls to
$2.1\times10^{-8}$ at $r=0.230$, as expected when the spin decouples.

A short plateau can be misleading here. At $r=0.230$, $J/D=4$, the
eight-shell mean of $T\chi_{\rm imp}$ is 0.0817 at shell 71, 0.0978 at
127, 0.2189 at 191 and 0.2500 at 287. Stopping at 71 could suggest
survival of the overscreened phase. The exponent interval **0.225–0.230**
locates the change for the sampled strong exchanges on these finite meshes.
It is not a continuum error bound or an extrapolation of the two RG
eigenvalues to zero. The two-loop estimate $1/(2k)=0.25$ at $k=2$ lies
above the observed interval.

## Reproduction

From the repository root, use a Release build with `SYM_MORE=ON` and
Python with NumPy. The commands below create separate run directories;
`--jobs` sets concurrency. Each run uses one BLAS thread. The grids fit
within 100 MB of solver-reported memory per process on the validation host.

```sh
cmake --build build --target instantiate nrg --parallel 2
bench() { python3 -B test/scientific/benchmark_sp2k_pseudogap.py --build build --jobs 2 "$@"; }
bench --work-root build/pg-main --exponents 0 .1 .22 .225 .23 .235 .24 --exchange .1 1 2 4 --sites 288 --cutoff 10
bench --work-root build/pg-cut --exponents .225 .23 .235 --exchange 2 --sites 288 --cutoff 12
bench --work-root build/pg-mesh --exponents .22 .225 .23 .235 .24 --exchange 2 --sites 288 --lambda 6 --cutoff 10
bench --work-root build/pg-scr1 --exponents .1 --exchange .2054631 --sites 128 --cutoff 10
bench --work-root build/pg-scr22 --exponents .22 --exchange .586996 --sites 128 --cutoff 10
```

Each directory retains `param`, `data`, logs, `td`, and `annotated.dat` for
each exchange and its bath. `shells.tsv` contains the shell-by-shell
subtractions; `summary.tsv` gives last-window means, their changes from the
preceding eight shells, and the final even-length triplet–singlet splitting.
Use `--analyze` with the same arguments to regenerate the summaries.
The separate `scientific_sp2k_bands` CTest checks the discretized bath
against independent shell integration, the short interacting chain against
Fock-space diagonalization, and the even–odd hopping modulation for
both signs of $r$.
