# Spinless resonant levels with matrix hybridization

These examples compare full-density-matrix numerical renormalization group (FDM NRG) spectra with the continuum
Green's function of a quadratic impurity Hamiltonian. They use `mixchain` for matrix discretization, `nrg` for the
iterative many-body calculation, and `broaden` for the final curves. The seed is generated with NumPy.

## Run and plot

Use Python 3.10 or later with NumPy, and an NRG Ljubljana build with `SYM_ALL=ON` for the spinless `SL` symmetry.
From the repository root, use `--build-dir` to select the build tree. With installed tools on `PATH`, omit that option.

~~~sh
python3 -B discretization/SL/run.py two-orbital quick --build-dir build
python3 -B discretization/SL/run.py constant-phase quick --build-dir build
python3 -B discretization/SL/run.py three-orbital quick --build-dir build
python3 -B discretization/SL/run.py three-orbital refined --build-dir build

xmgrace runs/three-orbital/three-orbital_A33_{exact,quick,refined}.dat
xmgrace runs/three-orbital/three-orbital_A12_im_{exact,quick,refined}.dat
~~~

The two-orbital cases use $T=10^{-5}$, and the three-orbital case uses $T=10^{-4}$.
All three use 1000 spectral bins per decade.

| Model | Preset | $\Lambda$ | $N_z$ | Last Wilson site | Fixed log width $\alpha$ |
| --- | --- | ---: | ---: | ---: | ---: |
| Two orbitals, including constant phase | `quick` | 2.5 | 16 | 34 | 0.20 |
| Two orbitals, including constant phase | `refined` | 1.8 | 64 | 52 | 0.05 |
| Three orbitals | `quick` | 2.5 | 16 | 22 | 0.20 |
| Three orbitals | `refined` | 1.8 | 64 | 34 | 0.05 |

Both presets use the shell-rescaled energy cutoff `keepenergy=10.0`, a minimum of 500 states
when available, and a cap of 30,000 states before the near-degeneracy safeguard. The three-orbital
case retains the complete first shell. Inspect `Cmax` and the retained counts in each `nrg.log`
to see where the cap lowers the effective energy cutoff. Both presets reach a last-shell scale
between $0.04T$ and $0.07T$ at the smallest twists.

Use `LAMBDA`, `NZ`, `NMAX`, `KEEP`, `T`, and `ALPHA` to override numerical settings. The parameter file holds
impurity levels and bath parameters in `[extra]`, common solver settings in `[param]`, and discretization settings
in `[mixchain]`. The preset settings are in `[quick]` and `[refined]`. With energy truncation, choose a `KEEP`
at least as large as `keepmin`. The runner sets the fixed width to `alpha_factor` times $\log(\Lambda)/N_z$.
Set `ALPHA` explicitly to keep the width fixed when varying the number of twists, for example
`NZ=128 ALPHA=0.05` for a refined comparison. The quick width is intended for a smooth overview of the spectrum.
Use refined for comparisons of peak heights and widths.
The runner prints the resolved settings, the progress of the solver through the twists, and stage timings.
Use `WORK=/path/to/results` to choose a model directory. Run both presets in that directory for the same
physical model. The exact curves for built-in models are written at startup. When the plotting mesh changes,
the runner refreshes completed curves from their saved spectral bins and preserves the earlier plot files.
A successful repeat of a preset archives the earlier run before publishing the replacement.
Executable overrides `MIXCHAIN`, `NRG`, and `BROADEN` take a command on `PATH` or a path to the executable.

### Adaptive spectral broadening

Add `--adaptive` to either preset to get fixed-width and adaptive curves from the same NRG run.

~~~sh
python3 -B discretization/SL/run.py three-orbital refined --adaptive --build-dir build
xmgrace runs/three-orbital/three-orbital_A33_{exact,refined,refined_adaptive}.dat
xmgrace runs/three-orbital/three-orbital_A12_im_{exact,refined,refined_adaptive}.dat
~~~

`mixchain` prepares two additional chains per twist, under `dz-1/` and `dz-2/`. The runner differences their
coefficients in the polar gauge. The seed derivative includes both the site-zero matrix $E_0$ and the physical
hybridization $V/\sqrt{\pi}$, rotated into the many-body eigenbasis of the base twist. Only the base twist is
diagonalized by NRG. Use `adaptive_dz` in `[param]` or the `ADAPTIVE_DZ` override to change the step from its
default of $10^{-4}$. Compare results at this step and half the step to check stability. Rank changes across the
stencil stop preparation. The `mixchain.log` file records sensitivity diagnostics for each chain, including late
sites whose coefficients are sensitive to roundoff in the star.

For a transition $\omega_{ij}=E_j-E_i\ne 0$, the solver saves its weight and its sensitivity
$s_{ij}=\lvert E_j'-E_i'\rvert/\lvert\omega_{ij}\rvert$ to a spectrum in `.h5` format.
The adaptive logarithmic width is $\alpha_{\mathrm{ad}}s_{ij}/N_z$, with the solver's sensitivity floor and cap
applied. We choose $\alpha_{\mathrm{ad}}=\alpha N_z/\log\Lambda$, so that a transition with
$s_{ij}=\log\Lambda$ gets the fixed logarithmic width $\alpha$. Both plots include the Gaussian pass of width
$2T$ and use the same plotting mesh as the exact reference. The adaptive pass also smooths any delta weight at
exactly zero. For sharp features, check the curves by running `broaden` with a finer output mesh.
See the [adaptive broadening guide](../../docs/docs/adaptive-broadening.md) and
[matrix derivative format](../../docs/docs/nrginit-workflow.md#matrix-chain-derivatives).

## Hamiltonian and hybridization conventions

Let $d$ be the column of $K$ spinless impurity annihilation operators and let $c_k$ annihilate a bath eigenmode of
energy $\epsilon_k$. In the physical impurity basis, the coupling to bath mode $k$ is the column $v_k$. Its entry
$v_{ki}$ multiplies $d_i^\dagger c_k$. The Hamiltonian is

$$
H=d^\dagger h_d d + \sum_k\epsilon_k c_k^\dagger c_k
  +\sum_k\left(d^\dagger v_k c_k+c_k^\dagger v_k^\dagger d\right),
\qquad h_d=\operatorname{diag}(\varepsilon_1,\ldots,\varepsilon_K).
$$

For a complex frequency $w$ in the upper half-plane, eliminating the bath operators from the equations of motion
gives the hybridization matrix $\Delta(w)$ and the impurity Green's function $G(w)$.

$$
\begin{aligned}
\rho(\epsilon) &= \sum_k v_k v_k^\dagger\thinspace\delta(\epsilon-\epsilon_k),\\
\Delta(w) &= \sum_k\frac{v_k v_k^\dagger}{w-\epsilon_k}
          = \int_{-D}^{D}\frac{\rho(\epsilon)}{w-\epsilon}\thinspace d\epsilon,\\
G(w) &= \left[wI-h_d-\Delta(w)\right]^{-1}.
\end{aligned}
$$

The retarded quantities use $w=\omega+i0^+$, and $\Delta^A(\omega)=\Delta^R(\omega)^\dagger$. The input
$\Gamma$ uses the width convention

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

The dagger exchanges indices and complex-conjugates the value. The diagonal reduces to the usual scalar width
$\Gamma_{ii}=-\operatorname{Im}\Delta^R_{ii}$, and the off-diagonal entries can be complex. The spectral representation
makes $\Gamma$ Hermitian and positive semidefinite. For any column $u$, $u^\dagger\Gamma u$ is a sum of nonnegative
bath weights proportional to $\lvert u^\dagger v_k\rvert^2$. Both $\Delta$ and $\Gamma$ have units of energy.
The spectral density defined below has units of inverse energy.

### The three baths

The examples use $x=\omega/D$ and $\Gamma(\omega)=gM(x)$ with $g=0.005$ for $-1<x<1$.
The bath density vanishes outside that band. The two-orbital baths use $D=1$. The three-orbital bath uses
$D=0.06$ so the first few Wilson shells can resolve the impurity scales before strong truncation affects the spectra.

For the two-orbital model use $\varepsilon=(-0.024,0.034)$ and

$$
M(x)=
\begin{pmatrix}
1-0.15x-0.5x^2 & 0.4(1-0.1x)\\
0.4(1-0.1x) & 1+0.2x-0.4x^2
\end{pmatrix}.
$$

With the original off-diagonal $1-0.1x$, the determinants at $x=-1$ and $x=1$ are $-0.95$ and $-0.53$,
respectively. Scaling the off-diagonal by $0.4$ gives a positive-definite bath across the band. With the chosen $g$,
the exact diagonal peaks have full widths at half maximum of approximately $0.01007$ and $0.01013$.

For the constant-phase model use the same impurity and apply $U=\operatorname{diag}(e^{i\pi/3},1)$ as
$M\mapsto UMU^\dagger$. The diagonal spectra agree with the real case, and the upper off-diagonal spectrum gains
the phase $e^{i\pi/3}$. The `phase` parameter is in radians.

For the three-orbital model use $\varepsilon=(-0.012,0.002,0.015)$ and

$$
M(x)=
\begin{pmatrix}
1+0.12x-0.20x^2 & 0.25+0.20ix & 0.16-0.06x\\
0.25-0.20ix & 1-0.18x-0.25x^2 & -0.14+0.04x-0.10ix\\
0.16-0.06x & -0.14+0.04x+0.10ix & 1+0.08x-0.30x^2
\end{pmatrix}.
$$

The diagonal entries are positive and exceed the sum of the off-diagonal magnitudes in their rows throughout
the band. The phase of $M_{12}$ varies with $x$. The exact peak widths range from about $0.0103$ to $0.0109$.
This case uses an adaptive discretization mesh with
`adapt_fixed_below=0.1`, which preserves fixed logarithmic spacing at low frequencies.

## From the continuum to the Wilson chain

The runner tabulates each $\Gamma_{ij}$ in a two-column input file on a common strictly increasing grid.
Indices in `Gamma_ij-re.dat` and `Gamma_ij-im.dat` are one-based. For example, `Gamma_12-im.dat` contains
$\omega$ and $\operatorname{Im}\Gamma_{12}(\omega)$. Supply all real components. For complex input, supply every
off-diagonal imaginary component, including those that vanish identically. Diagonal imaginary values are zero.
The tabulated frequencies use the same units as the impurity energies.

### Discrete bath levels in `star.dat`

On a fixed positive-frequency mesh, let $s=z+m+1$ for integer $m\geq 0$ and twist $0<z\leq 1$.
Interval $m$ is $[\epsilon(s+1),\epsilon(s)]$, where

$$
\epsilon(s)=
\begin{cases}
D, & s\leq 2,\\
D\Lambda^{2-s}, & s>2 .
\end{cases}
$$

The negative side mirrors these interval boundaries. With the adaptive mesh, the boundaries instead follow the
cumulative integral of a scalar matrix weight, by default the Frobenius norm of $\Gamma$. In both modes the
positive and negative intervals approach the Fermi energy at $\omega=0$. Changing $z$ moves the boundaries.
The runner uses $z_i=i/N_z$ with $i=1,\ldots,N_z$.

Within each sign, `mixchain` follows the eigenvalue branches of $\Gamma$. For each interval and branch $a$, it takes
the integral $w_a$ of the eigenvalue $\gamma_a$ and chooses a representative energy using the cumulative branch
weight $W_a(e)=\int_0^e\gamma_a(e')\thinspace de'$. In absolute frequency units these are

$$
w_a = W_a(\epsilon(s))-W_a(\epsilon(s+1)),\qquad
\bar\epsilon_a = W_a^{-1}\left(\int_s^{s+1} W_a(\epsilon(s'))\thinspace ds'\right).
$$

The coupling column stored in the star is $\sqrt{w_a}\thinspace u_a$ with the eigenvector $u_a$ evaluated at the signed
representative energy. One such level per interval and branch yields a finite star approximation to the bath.
A rotating eigenvector
can change within an interval, so integrated matrix entries converge with discretization resolution. The discretizer
reports this effect through its interval and total-weight diagnostics.

In `star.dat` the first columns are `m sign a E`. The branch label `a` starts at zero and labels a density branch.
The following entries are the coupling components in orbital order, with successive real/imaginary pairs for
complex stars. `E` is signed and stored in units of $D$. Since the star was formed from $\Gamma=\pi\rho$, divide its
stored coupling columns by $\sqrt{\pi}$ to obtain the physical couplings in the Hamiltonian.

### Chain coefficients and the seed

A change of bath basis turns the star into a block-tridiagonal chain. Let $f_n$ be the column of $K$ annihilation
operators at site $n$. In the polar gauge the first bath block spans the coupled directions of the star, and
$V V^\dagger$ equals the Gram matrix of the star's **stored** coupling columns. With these input conventions the
physical coupling is $V/\sqrt{\pi}$.

Let $h_b$ be the diagonal matrix of bath energies in the star and $Q_n$ the block of orthonormal bath vectors
that defines site $n$. The first block is chosen so that the matrix with rows $v_k^\dagger$ in the stored
coupling convention equals $Q_0 V$. Successive blocks are obtained from the action of $h_b$ on those vectors,
giving $E_n=Q_n^\dagger h_b Q_n$ and $T_n=Q_{n+1}^\dagger h_b Q_n$ in physical units. The resulting Hamiltonian is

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

`chain.dat` has a header with the matrix dimension `channels`, last site `Nmax`, twist `z`, `Lambda`,
`bandrescale` (the physical $D$), `complex`, and `gauge`. The block rows store one entry each. Sites and bonds
are zero-based, and matrix indices `i,j` are one-based. A real row ends in one value. A complex row ends in two values
in real, imaginary order. The coefficients $E_n$ and $T_n$ are already in physical energy units.

| Row prefix | Coefficient | Row and column |
| --- | --- | --- |
| `V 0 i j` | Impurity coupling in the file convention | Impurity orbital `i`, site-zero orbital `j` |
| `E n i j` | Onsite matrix on site `n` | Both orbitals on site `n` |
| `T n i j` | Bond starting at site `n` | Row on site `n+1`, column on site `n` |

For each twist the runner builds the seed through site zero (`Ninit=0`) by diagonalizing the one-body matrix

$$
h_{\mathrm{seed}}=
\begin{pmatrix}
h_d & V/\sqrt{\pi}\\
V^\dagger/\sqrt{\pi} & E_0
\end{pmatrix}.
$$

The seed's many-body eigenstates are Slater determinants of these one-body modes. `data` contains their
ground-state-subtracted energies by total charge, the ground-state energy, the site-zero creation operators
$f_{0j}^\dagger$, and the impurity creation operators $d_i^\dagger$ used in the spectra. The generated seed stores
physical energies and sets `data_has_rescaled_energies=false`. The solver combines this seed with the matching
`chain_file=chain.dat`. The first added shell uses $E_1$ and $T_0$, and the last uses $E_{N_{\max}}$ and
$T_{N_{\max}-1}$. The header's $\Lambda$, $z$, and $D$ agree with the solver's `param` for that twist.
The seed dimension is $2^{2K}$ before splitting into charge sectors, so the cost grows quickly with orbital count.

### From the chain to a smooth curve

Each NRG iteration adds the $K$ modes of one Wilson site, multiplying the many-body basis size by $2^K$ before
truncation. Successive sites resolve progressively lower energy scales. NRG rescales the energy at each iteration
and retains the low-energy states for the next one. The FDM calculation also uses the states discarded at each
iteration to compute thermal spectral weights. The transition frequencies in the output bins are physical energies.
The quadratic retarded spectral function itself is independent of temperature because the fermionic anticommutator
of the evolved one-body operators is a scalar matrix.

The NRG bins have the form of integrated delta weights at frequencies $\omega_p$. For a matrix element, let
$w_{p,ij}^{(z)}$ be the weight from twist $z$. The plotted result is

$$
A_{ij}^{\mathrm{NRG}}(\omega)=
\frac{1}{N_z}\sum_{z}\sum_p w_{p,ij}^{(z)} K_{\alpha,T}(\omega,\omega_p).
$$

Here `broaden -n` uses a normalized hybrid kernel with fixed logarithmic width $\alpha$ and a crossover to a
Gaussian for peak energies near zero. The crossover scale is $T$ in these examples. The final pass, `-f 2`,
convolves the low-frequency spectrum with a Gaussian of standard deviation $2T$. This smooths the crossover
and lets peaks on both sides contribute near the Fermi energy. The same real kernel acts on both components of
complex weights. Smaller $\Lambda$, more twists, narrower broadening, and more kept states allow
resolution and truncation effects to be checked by comparing runs. See the [mixchain manual](../../tools/mixchain/README.md)
and [broadening manual](../../tools/broaden/README.md) for the numerical algorithms.

## Exact curves and output files

The fermion spectral matrix for the impurity Green's function with operators $d_i$ and $d_j^\dagger$ is

$$
A(\omega)=\frac{G^A(\omega)-G^R(\omega)}{2\pi i},
\qquad
G^R(\omega)=\left[(\omega+i0^+)I-h_d-\Delta^R(\omega)\right]^{-1}.
$$

The difference of the two inverse Green's functions gives $G^A-G^R=2i\thinspace G^R\Gamma G^A$ at frequencies in
the continuous spectrum. With the polynomial convention $M(x)=M_0+xM_1+x^2M_2$, subtracting the value at the
pole in the principal-value integral gives

$$
\begin{aligned}
R(\omega)&=\frac{g}{\pi}
 \left[M(x)\log\left(\frac{1+x}{1-x}\right)-2(M_1+xM_2)\right],\\
A_{\mathrm{cont}}(\omega)&=\frac{1}{\pi}G^R(\omega)\Gamma(\omega)G^R(\omega)^\dagger .
\end{aligned}
$$

These equations give the exact continuum curves without numerical broadening. Isolated bound states outside the
continuum contribute delta weights. The plot files cover the in-band continuum, with a shared signed frequency mesh
up to $\lvert\omega\rvert=0.999D$. It includes $\omega=0$ explicitly and adds fine linear spacing where the Gaussian
pass evaluates the convolution. With older versions of `broaden`, the runner obtains the zero-frequency
value by interpolating between the nearest samples of the smoothed curve. The points stop short of the hard band edges. The separate
short-chain check uses exact discrete poles and applies the same
kernel used for the NRG bins. The total spectral weight, including any isolated poles, satisfies
$\int d\omega\thinspace A_{ij}(\omega)=\delta_{ij}$.

Each Grace file has two plain numeric columns, frequency and spectral density.

| Example filename | Curve |
| --- | --- |
| `three-orbital_A33_exact.dat` | Exact continuum on orbital 3 |
| `three-orbital_A33_quick.dat` | Broadened quick run on the same mesh |
| `three-orbital_A33_refined.dat` | Broadened refined run on the same mesh |
| `three-orbital_A33_refined_adaptive.dat` | Adaptive curve from the same refined run |
| `three-orbital_A12_re_quick.dat` | Real part of the upper cross spectrum |
| `three-orbital_A12_im_quick.dat` | Imaginary part of the upper cross spectrum |

Every upper-triangle entry has a plot file or a real/imaginary pair. Diagonals and real-bath spectra use the
unsuffixed component name `Aij`. Since $A_{ji}=A_{ij}^*$, the lower triangle has the same real part and the
opposite imaginary part. The endings `_exact`, `_quick`, and `_refined` select the calculation.
Add `_adaptive` to a preset suffix to select its adaptive curve.

The `quick/` and `refined/` subdirectories hold the staged Gamma files, `param-mixchain`, `mesh.dat`, summary settings,
and logs. Inside each, twist directory `i/` holds `star.dat`, `chain.dat`, `data`, `param`, `nrg.log`, `DONE`, and
binary FDM bins. For example, `spec_FDM_dens_d1-d2.bin` contains native double triples
$(\omega,\operatorname{Re}w_{12},\operatorname{Im}w_{12})$ from one twist. The bin values are integrated weights.
A sum of the values gives the total weight, and the broadened plot gives density per unit frequency.
Adaptive runs use `spec_FDM_dens_d1-d2.h5` with both ordinary and sensitivity bins. They also save
`dhdz.in` and `dhdz-states.dat` in each twist directory.

## Custom tables and validation

To run a tabulated real or complex bath, copy an example parameter file and set `eps` in `[extra]` to the impurity
energies in the same order as the supplied matrix. Use `bandrescale=D` in `[param]` and cover both signs up to the
band edges in your `Gamma_ij-*.dat` files. For this route the tables supply $\Gamma$ directly in the width convention.
The runner produces broadened NRG spectra, and the built-in polynomial models provide the analytic continuum curves.

~~~sh
python3 -B discretization/SL/run.py custom.param quick --build-dir build --gamma-dir /path/to/tables
~~~

Use the short-chain check to verify the complex coupling conventions and solver weights independently. It is
registered as `scientific_matrix_discretization_sl` when `TEST_SCIENTIFIC=ON` and `SYM_ALL=ON`. The continuum check
takes completed run directories and reports spectral sum rules, peak positions, FWHMs, and relative curve errors.
It also reports the depth of any dip between peaks inside the exact half-maximum interval.
It measures the curve errors over $5\times10^{-4}\leq\lvert\omega\rvert\leq\min(0.12,0.95D)$, away from the
thermal crossover and hard band edges. It checks the raw weight of every twist against the identity within
$0.005$ and requires a relative $L^2$ error below $0.25$ per matrix entry. For diagonal entries up to $5T$ from zero,
it checks the maximum pointwise deviation against 15% of the exact maximum in that window. With the two phase-related models
supplied together, it also checks the expected phase rotation.
Use `--report-only` for the wider quick curves to report continuum errors while checking the weights and phases.
Pass `--adaptive` to report the adaptive errors alongside the fixed benchmarks. This check uses
`h5dump` from HDF5 to verify that the sensitivity bins and the elastic component reproduce each ordinary
spectral weight. The `scientific_matrix_adaptive` test also compares the state slopes with direct
diagonalization of the short chains.

~~~sh
python3 -B discretization/SL/validation/check_chain.py --build-dir build
python3 -B discretization/SL/validation/check_spectra.py --report-only runs/two-orbital runs/constant-phase runs/three-orbital
python3 -B discretization/SL/validation/check_spectra.py --preset refined runs/three-orbital
python3 -B discretization/SL/validation/check_spectra.py --preset refined --adaptive runs/three-orbital
~~~
