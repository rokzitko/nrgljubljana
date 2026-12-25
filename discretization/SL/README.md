# Spinless resonant levels with matrix hybridization

These examples compare FDM-NRG spectra of a quadratic impurity Hamiltonian with the exact Green's function in the
continuum limit. `mixchain` discretizes the matrix hybridization function, `nrg` calculates the spectra, and `broaden`
gives the final curves. A Python script with NumPy generates the seed.

## Run and plot

Use Python 3.10 or later with NumPy, and an NRG Ljubljana build with `SYM_ALL=ON` for the spinless `SL` symmetry.
Run the commands in the root of the repository. `--build-dir` selects the build tree; omit it if the installed programs are in `PATH`.

~~~sh
python3 -B discretization/SL/run.py two-orbital quick --build-dir build
python3 -B discretization/SL/run.py constant-phase quick --build-dir build
python3 -B discretization/SL/run.py three-orbital quick --build-dir build
python3 -B discretization/SL/run.py three-orbital refined --build-dir build

xmgrace runs/three-orbital/three-orbital_A33_{exact,quick,refined}.dat
xmgrace runs/three-orbital/three-orbital_A12_im_{exact,quick,refined}.dat
~~~

`quick` gives a smooth overview of the spectrum, `refined` is for comparisons of peak heights and widths. The script prints
the settings, the progress through the twists and the time of each stage.

### Numerical settings

The two-orbital cases use $T=10^{-5}$, and the three-orbital case uses $T=10^{-4}$.
All three use 1000 spectral bins per decade.

| Model | Preset | $\Lambda$ | $N_z$ | Last Wilson site | Fixed log width $\alpha$ |
| --- | --- | ---: | ---: | ---: | ---: |
| Two orbitals, including constant phase | `quick` | 2.5 | 16 | 34 | 0.20 |
| Two orbitals, including constant phase | `refined` | 1.8 | 64 | 52 | 0.05 |
| Three orbitals | `quick` | 2.5 | 16 | 22 | 0.20 |
| Three orbitals | `refined` | 1.8 | 64 | 34 | 0.05 |

Both presets keep the states up to the rescaled energy `keepenergy=10.0`, but at least 500 states
if available and at most 30,000 before the safeguard for nearly degenerate levels. In the three-orbital
case all states of the first shell are kept. `Cmax` and the numbers of kept states in each `nrg.log`
show where the upper limit reduces the energy cutoff. The scale of the last shell is
between $0.04T$ and $0.07T$ at the smallest twist.

The parameter file `<model>.param` contains the impurity levels and the bath in `[extra]`, the solver parameters in `[param]`, the
parameters of `mixchain` in `[mixchain]`, and those of the presets in `[quick]` and `[refined]`. The fixed width is `alpha_factor` times
$\log(\Lambda)/N_z$. These environment variables replace the values of the file:

| Variable | Setting |
| --- | --- |
| `LAMBDA`, `NZ`, `NMAX`, `T` | $\Lambda$, $N_z$, last Wilson site, temperature |
| `KEEP` | Largest number of kept states; choose at least `keepmin`. |
| `ALPHA` | Fixed logarithmic width. Set it when you change the number of twists, for example `NZ=128 ALPHA=0.05` with `refined`; otherwise the width changes, too. |
| `ADAPTIVE_DZ` | Step in $z$ for [adaptive broadening](#adaptive-spectral-broadening) |
| `WORK` | Directory of the results, by default `runs/<model>`. Use it for one physical model with both presets; for another model the script stops. |
| `MIXCHAIN`, `NRG`, `BROADEN` | Program, as a name in `PATH` or a path |

## Adaptive spectral broadening

Add `--adaptive` to either preset to get fixed-width and adaptive curves from the same NRG run.

~~~sh
python3 -B discretization/SL/run.py three-orbital refined --adaptive --build-dir build
xmgrace runs/three-orbital/three-orbital_A33_{exact,refined,refined_adaptive}.dat
xmgrace runs/three-orbital/three-orbital_A12_im_{exact,refined,refined_adaptive}.dat
~~~

`mixchain` calculates two additional chains for each twist, in `dz-1/` and `dz-2/`, and the script calculates the derivatives of the
coefficients with respect to $z$ from them, in the polar gauge. The derivative of the seed contains those of the site-zero matrix $E_0$ and of the physical
hybridization $V/\sqrt{\pi}$, transformed to the many-body eigenbasis of the base twist. NRG runs only for the base twist.
The step is `adaptive_dz` in `[param]` or `ADAPTIVE_DZ`, by default $10^{-4}$. To check the derivatives, repeat the calculation with half
the step. The script stops if the rank of a coefficient differs between the three chains. `mixchain.log` reports for each chain the late
sites whose coefficients are [sensitive to roundoff](../../tools/mixchain/README.md#sensitivity) in the star.

For a transition $\omega_{ij}=E_j-E_i\ne 0$, the solver saves its weight and its sensitivity
$s_{ij}=\lvert E_j'-E_i'\rvert/\lvert\omega_{ij}\rvert$ to a spectrum in `.h5` format.
The adaptive logarithmic width is $\alpha_{\mathrm{ad}}s_{ij}/N_z$, where $s_{ij}$ is limited from below and from above by the solver.
With $\alpha_{\mathrm{ad}}=\alpha N_z/\log\Lambda$ a transition with
$s_{ij}=\log\Lambda$ gets the fixed logarithmic width $\alpha$. Both curves include the convolution with the Gaussian of width
$2T$ and use the frequency mesh of the exact curve. In the adaptive curve this convolution also broadens the weight at
exactly zero. For sharp features, check the curves by running `broaden` with a finer output mesh.
See the [adaptive broadening guide](../../docs/docs/adaptive-broadening.md) and
[matrix derivative format](../../docs/docs/nrginit-workflow.md#matrix-chain-derivatives).

## Output files

The exact curves are written at the start, the broadened spectra at the end. Each plot file has two numeric columns without a header, frequency and spectral density.

| Example of a file name | Curve |
| --- | --- |
| `three-orbital_A33_exact.dat` | Exact continuum on orbital 3 |
| `three-orbital_A33_quick.dat` | `quick` run on the same mesh |
| `three-orbital_A33_refined.dat` | `refined` run on the same mesh |
| `three-orbital_A33_refined_adaptive.dat` | Adaptive curve from the same `refined` run |
| `three-orbital_A12_re_quick.dat` | Real part of the off-diagonal spectrum $A_{12}$ |
| `three-orbital_A12_im_quick.dat` | Imaginary part of $A_{12}$ |

The spectra $A_{ij}$ with $i\le j$ are written; $A_{ji}=A_{ij}^*$. Diagonal spectra and those of real baths are
real and have no `_re` or `_im` in the name.

The subdirectories `quick/` and `refined/` contain the input files of $\Gamma$, `param-mixchain`, `mesh.dat`, `settings.json`
and the logs. The directory `i/` of each twist contains `star.dat`, `chain.dat`, `data`, `param`, `nrg.log`, `DONE`, and
the FDM bins. For example, `spec_FDM_dens_d1-d2.bin` contains records of three double precision numbers
$(\omega,\operatorname{Re}w_{12},\operatorname{Im}w_{12})$ from one twist. These are integrated weights: their
sum is the total weight, whereas the broadened curve is a density per unit frequency.
Adaptive runs write `spec_FDM_dens_d1-d2.h5` with the ordinary bins and those with the sensitivities, and also
`dhdz.in` and `dhdz-states.dat` in the directory of each twist.

If you repeat a preset, the earlier run is moved to `quick-previous-*/` or `refined-previous-*/` after the new one has succeeded. If the frequency mesh of the plots changes,
the script recalculates the curves of earlier runs from the saved bins and copies the old plot files to `previous-plots-*/`.

## Custom tables

To run a tabulated real or complex bath, copy an example parameter file and set `eps` in `[extra]` to the impurity
energies, in the order of the matrix (one to nine orbitals). Set `bandrescale` in `[param]` to $D$, and supply [`Gamma_ij-re.dat` and `Gamma_ij-im.dat`](../../tools/mixchain/README.md#input)
for both signs of the frequency up to the
band edges, in the [convention](#hamiltonian-and-hybridization-conventions) $\Gamma=\pi\rho$ and the energy units of `eps`.
The script then writes only the NRG spectra; exact curves exist only for the built-in polynomial models.

~~~sh
python3 -B discretization/SL/run.py custom.param quick --build-dir build --gamma-dir /path/to/tables
~~~

## Validation

`check_chain.py` compares short chains with exact diagonalization, which tests the convention for complex couplings and the
weights of the solver. With `TEST_SCIENTIFIC=ON` and `SYM_ALL=ON` it is the test `scientific_matrix_discretization_sl`. The test
`scientific_matrix_adaptive` also compares the derivatives of the many-body energies with the direct
diagonalization of the short chains.

`check_spectra.py` compares finished runs with the continuum. It reports the integrated weights, the peak positions, the full widths at half maximum (FWHM), the relative errors of
the curves, and the depth of any dip between peaks inside the exact half-maximum interval. It stops if one of these conditions is not satisfied:

- The integrated weight of each matrix element for each twist agrees with $\delta_{ij}$ within $0.005$.
- The relative $L^2$ error of each matrix element is below $0.25$ for $5\times10^{-4}\leq\lvert\omega\rvert\leq\min(0.12,0.95D)$, i.e. away from the
  thermal crossover and the band edges.
- For diagonal elements and $\lvert\omega\rvert\le5T$ the largest deviation is below 15% of the exact maximum in this range.
- With `--preset refined`, the largest error is smaller than that of `quick`, if both exist.
- The spectra of the two-orbital and the constant-phase model, if both are given, differ by the expected phase with a relative error below 0.02.

With `--report-only`, suitable for the wider `quick` curves, the errors with respect to the continuum are only reported; the weights and the phases are still checked.
With `--adaptive` the errors of the adaptive curves are also reported. This needs
`h5dump` from HDF5, with which the script checks that the bins with the sensitivities and the elastic component add up to the ordinary
spectral weight.

~~~sh
python3 -B discretization/SL/validation/check_chain.py --build-dir build
python3 -B discretization/SL/validation/check_spectra.py --report-only runs/two-orbital runs/constant-phase runs/three-orbital
python3 -B discretization/SL/validation/check_spectra.py --preset refined runs/three-orbital
python3 -B discretization/SL/validation/check_spectra.py --preset refined --adaptive runs/three-orbital
~~~

## Hamiltonian and hybridization conventions

Let $d$ be the column of $K$ spinless impurity annihilation operators and let $c_k$ annihilate a bath eigenmode of
energy $\epsilon_k$. The coupling to bath mode $k$ is the column $v_k$, whose entry
$v_{ki}$ multiplies $d_i^\dagger c_k$. The Hamiltonian is

$$
H=d^\dagger h_d d + \sum_k\epsilon_k c_k^\dagger c_k
  +\sum_k\left(d^\dagger v_k c_k+c_k^\dagger v_k^\dagger d\right),
\qquad h_d=\operatorname{diag}(\varepsilon_1,\ldots,\varepsilon_K).
$$

For a complex frequency $w$ in the upper half-plane, eliminating the bath operators from the equations of motion
gives the hybridization matrix $\Delta(w)$ and the impurity Green's function $G(w)$:

$$
\begin{aligned}
\rho(\epsilon) &= \sum_k v_k v_k^\dagger\thinspace\delta(\epsilon-\epsilon_k),\\
\Delta(w) &= \sum_k\frac{v_k v_k^\dagger}{w-\epsilon_k}
          = \int_{-D}^{D}\frac{\rho(\epsilon)}{w-\epsilon}\thinspace d\epsilon,\\
G(w) &= \left[wI-h_d-\Delta(w)\right]^{-1}.
\end{aligned}
$$

The retarded quantities use $w=\omega+i0^+$, and $\Delta^A(\omega)=\Delta^R(\omega)^\dagger$. The input
$\Gamma$ of `mixchain` is

$$
\begin{aligned}
\Gamma(\omega)&=\frac{\Delta^A(\omega)-\Delta^R(\omega)}{2i}
               =\pi\rho(\omega),\\
\Gamma_{ij}(\omega)&=\frac{\Delta^R_{ji}(\omega)^*-\Delta^R_{ij}(\omega)}{2i},\\
\Delta^R(\omega)&=R(\omega)-i\Gamma(\omega),\qquad
R(\omega)=\frac{1}{\pi}\operatorname{PV}\int_{-D}^{D}
              \frac{\Gamma(\epsilon)}{\omega-\epsilon}\thinspace d\epsilon .
\end{aligned}
$$

The diagonal elements are the usual scalar widths
$\Gamma_{ii}=-\operatorname{Im}\Delta^R_{ii}$; the off-diagonal elements can be complex.
$\Gamma$ is Hermitian and positive semidefinite, since $u^\dagger\Gamma u$ is for any column $u$ a sum of nonnegative
weights proportional to $\lvert u^\dagger v_k\rvert^2$. $\Delta$ and $\Gamma$ have the unit of energy,
the spectral density below that of inverse energy.

### The three baths

The examples use $x=\omega/D$ and $\Gamma(\omega)=gM(x)$ with $g=0.005$ for $-1<x<1$.
Outside the band $\Gamma=0$. The two-orbital baths have $D=1$. The three-orbital bath has
$D=0.06$, so that the first few Wilson shells resolve the impurity scales before the truncation affects the spectra.

The two-orbital model has $\varepsilon=(-0.024,0.034)$ and

$$
M(x)=
\begin{pmatrix}
1-0.15x-0.5x^2 & 0.4(1-0.1x)\\
0.4(1-0.1x) & 1+0.2x-0.4x^2
\end{pmatrix}.
$$

The factor $0.4$ makes $M$ positive definite in the whole band; with the off-diagonal element $1-0.1x$ the determinant would be
$-0.95$ at $x=-1$ and $-0.53$ at $x=1$. The exact FWHM of the diagonal peaks are approximately $0.01007$ and $0.01013$.

The constant-phase model has the same impurity and the transformation $U=\operatorname{diag}(e^{i\pi/3},1)$,
$M\mapsto UMU^\dagger$. The diagonal spectra are those of the real case, and $A_{12}$ gets
the phase factor $e^{i\pi/3}$. The parameter `phase` is in radians.

The three-orbital model has $\varepsilon=(-0.012,0.002,0.015)$ and

$$
M(x)=
\begin{pmatrix}
1+0.12x-0.20x^2 & 0.25+0.20ix & 0.16-0.06x\\
0.25-0.20ix & 1-0.18x-0.25x^2 & -0.14+0.04x-0.10ix\\
0.16-0.06x & -0.14+0.04x+0.10ix & 1+0.08x-0.30x^2
\end{pmatrix}.
$$

The diagonal entries are positive and exceed the sum of the off-diagonal magnitudes in their rows throughout
the band. The phase of $M_{12}$ varies with $x$. The exact FWHM are between about $0.0103$ and $0.0109$.
This case uses the adaptive mesh with
`adapt_fixed_below=0.1`, which keeps the fixed logarithmic spacing at low frequencies.

## From the continuum to the Wilson chain

The script tabulates each $\Gamma_{ij}(\omega)$ in the [input files](../../tools/mixchain/README.md#input) of `mixchain`, for example
$\operatorname{Im}\Gamma_{12}(\omega)$ in `Gamma_12-im.dat`. The frequencies have the units of the impurity energies.

### Discrete bath levels

On a fixed positive-frequency mesh, let $s=z+m+1$ for integer $m\geq 0$ and twist $0<z\leq 1$.
Interval $m$ is $[\epsilon(s+1),\epsilon(s)]$, where

$$
\epsilon(s)=
\begin{cases}
D, & s\leq 2,\\
D\Lambda^{2-s}, & s>2 .
\end{cases}
$$

The intervals at negative frequencies are the mirror images. The boundaries of the [adaptive mesh](../../tools/mixchain/README.md#mesh) follow from the
cumulative integral of a scalar weight, by default the Frobenius norm of $\Gamma$.
The script uses $z_i=i/N_z$ with $i=1,\ldots,N_z$.

For each sign of the frequency `mixchain` follows the eigenvalue branches of $\Gamma$. For each interval and branch $a$, it takes
the integral $w_a$ of the eigenvalue $\gamma_a$ and chooses a representative energy using the cumulative branch
weight $W_a(e)=\int_0^e\gamma_a(e')\thinspace de'$:

$$
w_a = W_a(\epsilon(s))-W_a(\epsilon(s+1)),\qquad
\bar\epsilon_a = W_a^{-1}\left(\int_s^{s+1} W_a(\epsilon(s'))\thinspace ds'\right).
$$

Each interval and branch gives one bath level with the coupling column $\sqrt{w_a}\thinspace u_a$, where the eigenvector $u_a$ is evaluated at the signed
representative energy. If the eigenvector rotates within an interval, the integrated off-diagonal elements of $\Gamma$ are reproduced only approximately; the
error decreases with $\Lambda\to1$. The [log of `mixchain`](../../tools/mixchain/README.md#star-for-each-z) gives it for the worst interval and for the total weight.

In [`star.dat`](../../tools/mixchain/README.md#stardat) the energies are in units of $D$. Since the star was calculated from $\Gamma=\pi\rho$, divide its
coupling columns by $\sqrt{\pi}$ to obtain the physical couplings in the Hamiltonian.

### Chain coefficients and the seed

A unitary transformation of the bath turns the star into a block-tridiagonal chain. Let $f_n$ be the column of $K$ annihilation
operators at site $n$. $V V^\dagger$ is the sum of $vv^\dagger$ over the coupling columns $v$ **in the file** `star.dat`, so that the
physical coupling is $V/\sqrt{\pi}$.

Let $h_b$ be the diagonal matrix of bath energies in the star and $Q_n$ the block of orthonormal bath vectors
that defines site $n$. $Q_0 V$ is the matrix with the rows $v^\dagger$. The other blocks follow from the action of $h_b$ on these vectors,
which gives $E_n=Q_n^\dagger h_b Q_n$ and $T_n=Q_{n+1}^\dagger h_b Q_n$ in physical units. The resulting Hamiltonian is

$$
\begin{aligned}
H={}&d^\dagger h_d d
 +d^\dagger\frac{V}{\sqrt{\pi}} f_0
 +f_0^\dagger\frac{V^\dagger}{\sqrt{\pi}}d\\
 &+ \sum_{n=0}^{N_{\max}} f_n^\dagger E_n f_n
 +\sum_{n=0}^{N_{\max}-1}\left(f_{n+1}^\dagger T_n f_n
                             +f_n^\dagger T_n^\dagger f_{n+1}\right).
\end{aligned}
$$

[`chain.dat`](../../tools/mixchain/README.md#chaindat) contains $E_n$ and $T_n$ in the energy units of the input, and $V$ without the factor $1/\sqrt{\pi}$. The first index of $T_n$ belongs to
site $n+1$, the second to site $n$.

For each twist the script builds the seed with site zero (`Ninit=0`) by diagonalizing the one-body matrix

$$
h_{\mathrm{seed}}=
\begin{pmatrix}
h_d & V/\sqrt{\pi}\\
V^\dagger/\sqrt{\pi} & E_0
\end{pmatrix}.
$$

The many-body eigenstates of the seed are Slater determinants of these one-body modes. `data` contains their
energies relative to the ground state for each total charge, the ground-state energy, the creation operators
$f_{0j}^\dagger$ of site zero, and the impurity creation operators $d_i^\dagger$ for the spectra. The energies are
physical (`data_has_rescaled_energies=false`). The solver reads the other coefficients from `chain_file=chain.dat`: the first added shell uses $E_1$ and $T_0$, the last $E_{N_{\max}}$ and
$T_{N_{\max}-1}$. $\Lambda$, $z$ and $D$ in the header of the chain must agree with `param`.
The dimension of the seed is $2^{2K}$ before the division into charge sectors.

### From the chain to a smooth curve

Each added Wilson site has $K$ modes and multiplies the number of states by $2^K$ before the
truncation. The exact spectral function of this quadratic Hamiltonian does not depend on temperature, because the anticommutator
of the one-body operators at different times is a number.

The bins contain the integrated weights $w_{p,ij}^{(z)}$ of the delta peaks at the physical frequencies $\omega_p$ for the twist $z$. The plotted curve is

$$
A_{ij}^{\mathrm{NRG}}(\omega)=
\frac{1}{N_z}\sum_{z}\sum_p w_{p,ij}^{(z)} K_{\alpha,T}(\omega,\omega_p).
$$

`broaden -n` uses the [kernel that conserves the weight](../../tools/broaden/README.md#normalization-conserving-mode), with the fixed logarithmic width $\alpha$ and a crossover to a
Gaussian for peak energies below $T$. The final convolution, `-f 2`,
broadens the low-frequency spectrum with a Gaussian of standard deviation $2T$. This smooths the crossover, and
peaks on both sides contribute near the Fermi energy. The real and the imaginary part of
complex weights are broadened with the same kernel. To check the errors of the resolution and of the truncation, compare runs with smaller $\Lambda$, more twists,
smaller $\alpha$ and more kept states.

## Exact curves

The fermion spectral matrix for the impurity Green's function with operators $d_i$ and $d_j^\dagger$ is

$$
A(\omega)=\frac{G^A(\omega)-G^R(\omega)}{2\pi i},
\qquad
G^R(\omega)=\left[(\omega+i0^+)I-h_d-\Delta^R(\omega)\right]^{-1}.
$$

Inside the band $G^A-G^R=2i\thinspace G^R\Gamma G^A$. With $M(x)=M_0+xM_1+x^2M_2$, subtracting the value at the
pole in the principal-value integral gives

$$
\begin{aligned}
R(\omega)&=\frac{g}{\pi}
 \left[M(x)\log\left(\frac{1+x}{1-x}\right)-2(M_1+xM_2)\right],\\
A_{\mathrm{cont}}(\omega)&=\frac{1}{\pi}G^R(\omega)\Gamma(\omega)G^R(\omega)^\dagger .
\end{aligned}
$$

The exact curves are not broadened. Bound states outside the
band contribute delta peaks, which the plot files do not contain; with them
$\int d\omega\thinspace A_{ij}(\omega)=\delta_{ij}$. All curves are given on the same mesh, which extends
to $\lvert\omega\rvert=0.999D$, contains $\omega=0$ and has a fine linear spacing at low frequencies, where `broaden`
calculates the final convolution. If the `broaden` in use does not accept $\omega=0$ in the mesh, the script interpolates this
value linearly between the neighboring points of the fixed-width curve.
