# `mixchain`

`mixchain` maps a **matrix** hybridization function onto a Wilson chain with matrix coefficients. Use it for baths
that mix channels or spins and for superconducting baths; for a scalar hybridization function use `adapt` and
`nrgchain`. The input is an $N\times N$ Hermitian positive semidefinite $\Gamma(\omega)$, $N\le9$. Each eigenvalue
branch of $\Gamma(\omega)$ is discretized logarithmically, following Liu et al. (2016). This gives a star
Hamiltonian, which plane rotations map onto a chain in double precision.

The star stage reads the components of $\Gamma$ and writes `star.dat`. The chain stage reads `star.dat` and writes
`chain.dat`, which `nrginit++` and `nrg` read with `chain_file=chain.dat`.

## Example

Two channels with $\Gamma_{11}=\Gamma_{22}=0.1$ and $\Gamma_{12}=\Gamma_{21}=0.05\thinspace\omega$ on $[-1,1]$:

```sh
cat > param <<EOF
[param]
channels=2
Lambda=2
z=1
Nmax=20
EOF
awk 'BEGIN { n = 1000
  for (i = -n; i <= n; i++) { w = i / n
    print w, 0.1      > "Gamma_11-re.dat"
    print w, 0.1      > "Gamma_22-re.dat"
    print w, 0.05 * w > "Gamma_12-re.dat"
    print w, 0.05 * w > "Gamma_21-re.dat" } }'
mixchain
grep '^V 0' chain.dat
```

The diagonal elements of $V$ are $\sqrt{0.2}=0.4472$, because $V^2=\int\Gamma\thinspace d\omega$; the channels are mixed by the onsite
matrices $E_n$. The log warns that site 20 depends on $\lvert\omega\rvert<0.001$, where $\Gamma$ is not tabulated.

[Seeds from the chain](../../docs/docs/matrix-wilson-chains.md#seeds-from-the-chain) is a complete calculation with one
channel. The [spinless examples](../../discretization/SL/README.md) have two and three orbitals and real and complex baths.

## Input

One two-column file $(\omega, \text{value})$ per component of $\Gamma$, named `<dos_prefix>_ij-re.dat` and
`<dos_prefix>_ij-im.dat` for $i,j = 1,\ldots,$ `channels`. Each file covers both negative and positive frequencies,
as `Delta.dat` does for the scalar tools.

- All `-re` files are required, including the diagonal.
- The off-diagonal `-im` files are required either all or none. None means that $\Gamma$ is real, and the whole calculation then runs in real arithmetic. A diagonal `-im` file is optional and must vanish.
- Every line contains exactly two numbers, and the frequencies increase strictly. Blank lines and whole-line comments with `#` are allowed.
- All files must have the same frequency grid, to $10^{-12}$; the input is not interpolated to a common grid.
- $\Gamma_{ji}$ is compared with $\Gamma_{ij}^*$. A difference above `hermiticity_tolerance` times the largest element of $\Gamma$ is an error; a smaller one is removed by the replacement of $\Gamma$ by $(\Gamma+\Gamma^\dagger)/2$.
- $\Gamma$ must be positive semidefinite at every frequency. An eigenvalue below $-10^{-8}$ of the largest one at this frequency is an error; a smaller negative eigenvalue is set to zero.

**Normalization.** `mixchain` does not prescribe a normalization of $\Gamma$. An overall factor leaves every
$E_n$ and $T_n$ unchanged and scales only the hybridization weight

$$
\Theta = \int\Gamma\thinspace d\omega, \qquad V = \Theta^{1/2},
$$

so $V$ has the normalization of the input. With

$$
\Delta(z) = \sum_k \frac{V_k V_k^\dagger}{z-\epsilon_k}, \qquad
\rho(\omega) = -\frac{1}{2\pi i}\left[\Delta(\omega+i0^+) - \Delta(\omega+i0^+)^\dagger\right]
= \sum_k V_k V_k^\dagger\thinspace\delta(\omega-\epsilon_k),
$$

$\Gamma=\pi\rho$, which for $N=1$ is $-{\rm Im}\thinspace\Delta(\omega+i0^+)$, is the convention of the `dos` file of
`adapt` and `nrgchain`. Then $\Theta = \pi\sum_k V_kV_k^\dagger$ and the physical coupling is $V/\sqrt{\pi}$; the initializers
apply this factor, ${\rm hybV} = \sqrt{1/\pi}\thinspace V$. If the input is $\rho$ itself, $V$ is the physical coupling.

**Band.** The band extends from $-D$ to $D$, $D$ = `bandrescale`. The program maps $\omega\to\omega/D$ and $\Gamma\to D\thinspace\Gamma$,
which leaves $\int\Gamma\thinspace d\omega$ unchanged, and discretizes the rescaled band. The level
energies in `star.dat` are in units of $D$. In `chain.dat`, $E_n$ and
$T_n$ are multiplied by $D$ and thus in the units of the input, as `xi.dat` and `zeta.dat` of `nrgchain` and as `nrg` expects.
$\Theta$ and $V$ need no factor. Both files record `bandrescale` in their header.

Weight tabulated beyond the band edge is discarded. If the input
stops short of the edge, $\Gamma$ is continued at its last tabulated value. Both are reported for each diagonal element
when they occur.

## Output

Both files are written to the working directory, or to `i/` for $z_i$ with `--Nz`.

### `chain.dat`

This is the file `chain_file` of the [matrix Wilson chain guide](../../docs/docs/matrix-wilson-chains.md), which explains
the order of the modes, the use of $V$ in the seed Hamiltonian and the checks of the symmetry.

One row per matrix element. The second line is the header. With several [blocks](#blocks) it is followed by the same
`# blocks=` line as in `star.dat`; the next line holds the diagnostics of the whole chain.

| Header key | Meaning |
| --- | --- |
| `channels` | Dimension of every block. |
| `Nmax` | Last site. |
| `z`, `Lambda`, `bandrescale` | As in `star.dat`; $E_n$ and $T_n$ are written multiplied by `bandrescale`. |
| `complex` | `1` if the coefficients are complex, `0` if real. |
| `gauge` | `polar` or `nambu`; see [gauge](#gauge). |

| Column | Meaning |
| --- | --- |
| `block` | `V`, `E` or `T`. |
| `n` | Site: `0` for `V`, `0..Nmax` for `E` and for `T`. |
| `i`, `j` | Matrix indices, `1..channels`, as in `Gamma_ij`. |
| `value` | The element; for `complex=1` a pair `Re Im`. The numbers have 18 significant digits. |

$V_{ij}$ multiplies $d_i^\dagger f_{0j}$, $(E_n)_ {ij}$ multiplies $f_{ni}^\dagger f_{nj}$, and $(T_n)_ {ij}$
multiplies $f_{n+1,i}^\dagger f_{nj}$. $V$ is in the normalization of the input,
$V^2 = \Theta = \int\Gamma\thinspace d\omega$ in the polar gauge.

### Version 2 of `chain.dat`

With `chain_version=2` and `chain_gauge=nambu`, each pair of channels $(2k-1, 2k)$, read as (particle,
hole) with $\psi = (f_\uparrow, f_\downarrow^\dagger)$, is written as one spinful channel. The header has `version=2` and no
`gauge`, `channels` is the number of spin modes (two per pair, ordered channel 1 up, channel 1 down, ...), and the
rows carry `V`, `E`, `T`, `D` and `A` with the meaning of the
[matrix Wilson chain guide](../../docs/docs/matrix-wilson-chains.md#coefficients-and-file-syntax). With $p_i$, $h_i$ the particle and hole
channels of pair $i$:

| Spin modes | From the Nambu blocks |
| --- | --- |
| $E(i\uparrow, j\uparrow)$, $E(i\downarrow, j\downarrow)$ | $E_n(p_i, p_j)$, $-E_n(h_j, h_i)$ |
| $D(i\uparrow, j\downarrow) = -D(j\downarrow, i\uparrow)$ | $E_n(p_i, h_j)$ |
| $T(i\uparrow, j\uparrow)$, $T(i\downarrow, j\downarrow)$ | $T_n(p_i, p_j)$, $-T_n(h_i, h_j)^*$ |
| $A(i\uparrow, j\downarrow)$, $A(i\downarrow, j\uparrow)$ | $T_n(p_i, h_j)$, $-T_n(h_i, p_j)^*$ |
| $V(i\uparrow, j\uparrow)$, $V(i\downarrow, j\downarrow)$ | $V(p_i, p_j)$, $-V(h_i, h_j)^*$ |

The constant $\mathrm{tr}\thinspace E_n(h, h)$ left by normal ordering is not written.

The file cannot contain an anomalous hybridization, i.e. a particle-hole element of $V$. A particle-hole element of
$\int\Gamma d\omega$ above `nambu_tolerance` of its largest element is therefore an error. If the input has a smaller one or none,
$V$ can still have particle-hole elements, because the star reproduces $\int\Gamma d\omega$ exactly only where the eigenvectors of $\Gamma$ do
not turn within an interval (they do, for instance, for a superconducting bath in a field). These elements are omitted. The log gives both sizes,
and the line after the header records the one of $V$, relative to its largest element, as `anomalous_coupling`. If the
star stage ran separately, the criterion is applied to the $\Theta$ of the star instead of $\int\Gamma d\omega$.

### `V11.dat`, `E11.dat`, `T11.dat`, …

`discretization_files=true` writes the same chain also as one file per matrix element, in the directory of
`chain.dat`. For matrix indices $i,j$, `Vij.dat` holds one row, and `Eij.dat` and `Tij.dat` hold one row per site
from 0 through `Nmax`. The rows are plain numbers with no header: a single column for a real chain,
and the pair `Re Im` for a complex one, as `complex` in the header of `chain.dat` says. The values are those of version 1 of
`chain.dat`, in the units of the input; with `chain_version=2` they are the Nambu blocks. All $N^2$ files of each block are written, including elements that are
exactly zero between blocks.

The format is that of the coefficient tables of `nrg` and `nrginit`. You have to assign the elements to the coefficient sets of the
symmetry type yourself.

### `star.dat`

One row per bath level. Lines beginning with `#` are comments; the one carrying `channels=` is the header, which the chain stage reads
as `key=value` pairs separated by blanks.

| Header key | Meaning |
| --- | --- |
| `channels` | Dimension $N$, and the number of components of every coupling vector. |
| `mMAX` | Largest interval index; the file holds `2*channels*(mMAX+1)` rows. |
| `z`, `Lambda` | The discretization. |
| `bandrescale` | The rescaling applied to $\Gamma$; energies are in the rescaled band. |
| `complex` | `1` if the couplings are complex, `0` if real. It fixes the number of columns. |
| `untabulated` | Optional: `from,to`, the part of the band the mesh reaches where the input is not tabulated, $\mathrm{from} < \lvert\omega\rvert < \mathrm{to}$ in the rescaled band: between the accumulation point of the mesh and the innermost tabulated frequency, the widest over the frequency branches and blocks. `none` when the mesh reaches no such part, as when it accumulates at a gap edge. There the star follows the constant continuation of the input; the chain stage uses it to report from which site the chain samples it. |

| Column | Meaning |
| --- | --- |
| `m` | Interval index; a larger `m` lies closer to the Fermi level. |
| `sign` | `+` for the positive, `-` for the negative frequency branch. |
| `a` | Eigenvalue branch of $\Gamma$, `0..channels-1`. |
| `E` | Representative energy, with the sign of its frequency branch. |
| `v1 ... vN` | Coupling vector in the channel basis; for `complex=1` each component is a pair `Re_vi Im_vi`. |

`a` is a label from the branch tracking, not a channel: a branch is an eigenvector direction of $\Gamma$, which in
general points across several channels and rotates with $\omega$. With several blocks, the branches of the first
block are numbered first, then those of the next. The result of the chain stage depends on `m` and `sign` only through the
[order in which the levels are added](#rotations), i.e. through rounding errors. It uses `a` to
assign each level to its block. The star diagnostics are
written as comments and are not read back.

When $\Gamma$ was split into more than one block, the header is followed by the line `# blocks= {1,3} {2}`, with the
channels numbered from 1. Without it the star is a single block. A level that couples to channels outside
the block of its branch is an error.

## Usage

```text
mixchain [options] [s|l] [parameter_file]
```

- `parameter_file` defaults to `param`.
- `s` runs the star stage: it reads $\Gamma$ and writes `star.dat`.
- `l` runs the chain stage: it reads `star.dat` and writes `chain.dat`.
- With neither, both stages run in turn. The chain is built from `star.dat` in this case too, so the default mode and `s` followed by `l` give the same chain.
- `--Nz N` runs for $z_i = i/N$, $i = 1,\ldots,N$, with the files for $z_i$ in the directory `i/`. A `z` in the parameter file is then ignored. The part of the star stage that does not depend on $z$ is done only once. `l` reads `i/star.dat` and writes `i/chain.dat`, and checks that each star was built for $z_i$.
- `--adaptive-dz H` also writes nearby stars and chains in `dz-1/` and `dz-2/` under each base twist.
  Use the combined star-and-chain mode with the polar gauge and $0<H\leq 0.25$.
  The two twists are $z-H$ and $z+H$ when both are in $(0,1]$, or two inward points
  separated by $H$ near an endpoint. Their values are recorded in the chain headers.
  The program stops if the rank of the impurity coupling or of a used bond of any block differs between the three chains.
  You need the three chains to compute the derivatives of the seed and of the Wilson coefficients
  for [matrix derivative input](../../docs/docs/nrginit-workflow.md#matrix-chain-derivatives).
- `--epsabs VALUE`, `--epsrel VALUE`, `--workspace-limit N` and `--gsl-error-policy ignore|warn|fail` control the integration of the representative energies, with the names, defaults and meaning they have for [`adapt`](../adapt/README.md#command-line).
- `-v` writes the parameters in use to standard error. `-vv` has the same effect.
- `-V` or `--version` prints the project version and exits immediately.
- `-h` or `--help` prints the command synopsis.

Options and positional arguments may be given in either order. Input and
output paths are relative to the working directory.

```sh
mixchain                 # star and chain
mixchain s custom.param  # the star only
mixchain -v l            # the chain from an existing star.dat
mixchain --Nz 4          # stars and chains for z = 1/4, 1/2, 3/4, 1 in 1/ .. 4/
```

## Parameters

Read from the `[param]` block of the parameter file, [less strictly](../README.md#parameter-file) than by `nrg`. The names are those of `adapt` and `nrgchain` wherever the quantity
is the same.

| Parameter | Default | Stage | Meaning |
| --- | --- | --- | --- |
| `channels` | `1` | star | Dimension $N$ of $\Gamma$, from 1 to 9. |
| `dos_prefix` | `Gamma` | star | Prefix of the input files. |
| `Lambda` | `2` | star | Discretization parameter $\Lambda$. |
| `z` | `1` | star | Twist parameter. |
| `mMAX` | `max(80, 2*Nmax)`, with a hard gap `2*Nmax` | star | Largest interval index; the star has `2*channels*(mMAX+1)` levels. |
| `bandrescale` | `1` | star | Half-bandwidth $D$. |
| `adapt` | `false` | star | Adaptive mesh, see [mesh](#mesh). |
| `adapt_fixed_below` | `0` | star | In adaptive mode, use constant mesh weights below this fraction of the band edge. Range `[0, 1)`. |
| `mesh_weight` | `frobenius` | star | Weight function of the adaptive mesh: `frobenius` or `trace`. |
| `hardgap`, `boundary` | `false`; required with `hardgap=true` | star | Accumulation point of the mesh, as a fraction of the band edge: for a gap $\Delta$ in the units of the input, `boundary`$=\Delta/D$. |
| `density_interpolation` | `linear` | star | `linear` or `steffen`, as for [`adapt`](../adapt/README.md#density-interpolation). |
| `branch_ordering` | `tracked` | star | `tracked` or `sorted`; see [branches](#branches). |
| `split_blocks` | `true` | star | Discretize the [blocks](#blocks) of $\Gamma$ independently, each on a mesh of its own. |
| `allowed_error` | `1e-10` | star | Default relative tolerance of the integral method. |
| `hermiticity_tolerance` | `1e-8` | star | Allowed deviation of the input from a Hermitian matrix. |
| `Nmax` | required | chain | Last site of the chain, which has the sites `0..Nmax` and the hoppings `T_0..T_Nmax`. |
| `discretization_files` | `false` | chain | Also write the chain as one file per matrix element, beside `chain.dat`. |
| `chain_gauge` | `polar` | chain | `polar` or `nambu`; see [gauge](#gauge). |
| `nambu_tolerance` | `1e-8` | chain | How far a block may depart from the Nambu structure before `chain_gauge=nambu` refuses it. |
| `chain_version` | `1` | chain | `1` writes `chain.dat` as built; `2` (with `chain_gauge=nambu`) writes it in [spin modes](#version-2-of-chaindat), the channels read as pairs (particle, hole). |
| `rank_tolerance` | `1e-20` | chain | Square of a singular value of a hopping or of $V$, relative to that of the largest, below which the direction counts as lost. |
| `sensitivity_tolerance` | `1e-10` | chain | Relative change of the chain under a change of the star by one unit in the last place above which a site is reported as not determined by the star; see [sensitivity](#sensitivity). |

The star stage needs `Nmax` or `mMAX`. The chain stage takes $\Lambda$, $z$ and `bandrescale` from `star.dat` and stops if the parameter file sets $\Lambda$ or
`bandrescale` to a different value. The same holds for $z$: with
`--Nz` it must be $i/N$ for the star in `i/`, and otherwise it must match a `z` given in the parameter file.

## Log

Standard output carries the progress and the diagnostics, as `#` lines in the order below; warnings and errors go to
standard error. With several blocks, a star diagnostic that belongs to one block starts with it, as in
`# block {1,3}: max_cquad_error=...`. With `--Nz`, the lines of each $z$ follow a heading `# --- z=0.25 in 1/`.

### Configuration (`-v`, standard error)

`mixchain: configuration` is followed by every parameter as it is used. A derived value is shown as
`auto -> value (reason)`: `mMAX` from `Nmax`, and `z` from `--Nz`. `boundary_in_input_units`
is `boundary` times `bandrescale`, and `mesh_weight` is `inactive` without `adapt`.

### Input lines

| Line | Meaning |
| --- | --- |
| `# Gamma: channels= complex= nodes= interval [ a : b ]` | The input as read, after `bandrescale`. `complex=1` if the off-diagonal imaginary parts are tabulated. |
| `# Gamma_ii: X of Y (p%) of the weight lies beyond the band edge and is discarded` | Weight of a diagonal element at $\lvert\omega\rvert>1$, which no mesh reaches. |
| `# Gamma_ii: X of Y (p%) of the weight is added by extrapolation to the band edge` | Weight added where the input stops short of $\lvert\omega\rvert=1$ and is continued at its last value. |
| `# Gamma - POS - n nodes - interval [ lo : hi ]` | One frequency branch, in $\lvert\omega\rvert$, including the node added at $\omega=10^{-99}$. |
| `# star setup: t s` | Wall time of everything that does not depend on $z$: branches, meshes, cumulative weights. |
| `# blocks: {1,3} {2}` | The blocks found; `none (Gamma does not split)` if there is one. Absent with `split_blocks=false`. |

### Star, for each $z$

| Line | Meaning |
| --- | --- |
| `# levels= complex=` | Number of bath levels, `2*channels*(mMAX+1)`. |
| `# max_interval_deviation= at omega=` | Largest $\lVert\sum_a w_a u_a u_a^\dagger - \int\Gamma\rVert / \lVert\int\Gamma\rVert$ over the intervals, and the upper edge of that interval. Near rounding when the branches are labelled right; large for a mislabelled branch or eigenvectors that rotate too fast for the interval. |
| `# max_cquad_error=` | Largest error estimate of the integral method. |
| `# crossings: p positive, n negative` | Nodes where the tracked branches change their order by eigenvalue, per frequency branch. |
| `# POS: Gamma vanishes on this branch; fixed mesh used` | With `adapt=true`, a branch without weight to build the adaptive mesh from. Its levels have zero coupling. |
| `# POS: k representative energy levels are indistinguishable from the accumulation point b in double precision` | Levels in intervals whose bounds are the same double precision number, near an accumulation point away from zero. They carry no weight, which truncates the star there. |
| `# POS: k of M intervals contain no tabulated point of the input, carrying f of the weight of this branch, the outermost being [lo, hi]; ...` | Intervals where the star follows the interpolation rather than data. What matters is the share $f$ of the weight in them: a mesh that reaches far below the input has many such intervals and almost no weight in them. The ending says whether the input ends above them (constant continuation) or is coarser than the mesh. |
| `# tr(theta)= tr(int Gamma)= difference=` | Trace of $\Theta=\sum_k v_k v_k^\dagger$ and the integral of $\Gamma$ over the range of the mesh. They are equal up to rounding. |
| <code># &#124;&#124;theta - int Gamma&#124;&#124;/&#124;&#124;int Gamma&#124;&#124;=</code> | The same for the whole matrix. The off-diagonal elements agree only approximately, since one level per interval and branch cannot follow a rotating eigenvector. |
| `# star written to`, `# star z=: t s`, `# star stage: t s` | The file, the wall time of this $z$, and of the whole stage. |

### Chain, for each $z$

| Line | Meaning |
| --- | --- |
| `# chain: sites= channels= gauge=` | Chain length `Nmax+1`, block dimension, and the gauge the chain is written in. |
| `# the Nambu structure of the blocks holds to d of their largest element` | With `chain_gauge=nambu`, how far the chain departs from $E(2,2)=-E(1,1)$ and $T(2,2)=-T(1,1)^*$. |
| `# anomalous hybridization: int Gamma x, the particle-hole elements of V y of their largest element, left out` | The same place with [`chain_version=2`](#version-2-of-chaindat). |
| `# blocks: {1,3} {2}` | The blocks of the star, each mapped onto its own chain. Only with several blocks. |
| `# levels= coupled_levels=` | Levels of the star, and those with nonzero coupling. Only the latter enter the chain: a block of size $s$ spans at most `coupled_levels/s` full sites. |
| `theta_rank=` | Rank of $\Theta$: the number of combinations of the impurity orbitals that couple to the bath. |
| `theta_condition=` | Smallest nonzero eigenvalue of $\Theta$ over its largest, the smallest over the blocks. |
| `min_residual_condition=` | Smallest ratio of the squares of the smallest and the largest nonzero singular value of a hopping along the chain: how close a direction came to being counted as zero by `rank_tolerance`. |
| `# max_star_sensitivity= at site n` | Largest relative change of the chain when the star changes by one unit in the last place, and where; see [sensitivity](#sensitivity). Rounding, about 1e-15, for a mesh that accumulates at zero. |
| `# from site n on, the chain is determined by the star only to t or worse (...)` | The first site where that change exceeds `sensitivity_tolerance`. The coefficients from there on are not reproducible beyond that precision; a smaller `Nmax` avoids it. |
| <code># from site n on, the chain samples &#124;omega&#124; &lt; w, where Gamma is not tabulated (...)</code> | From that site on the coefficients rest on the constant continuation of the input rather than on data; extend the input grid to lower $\lvert\omega\rvert$, or lower `Nmax`. The region comes from the star (`untabulated` in its header) and is printed in the units of the input, as <code>a &lt; &#124;omega&#124; &lt; w</code> when the mesh accumulates at $a>0$. The site is the first whose hopping falls below the width of the region, so a mesh accumulating at or above the innermost tabulated frequency, at a gap edge, never reports it. |
| `# Theta has rank r of N: ...` | $\Gamma$ is rank deficient over the whole band. The chain along the decoupled combinations is zero, which is exact. |
| `# matrix files written to d` | With `discretization_files`, the directory the per-element files went to. |
| `# chain written to`, `# chain z=: t s`, `# chain stage: t s` | The file, the wall time of this $z$, and of the whole stage. |

Version 1 of `chain.dat` records the same quantities and also `min_rank`, the smallest rank of a hopping, `rank_drop_site`, the first
site where it falls below `theta_rank`, `continued_from_site`, the first site that samples the untabulated
region of the input, and `sensitive_from_site`, the first site that exceeds `sensitivity_tolerance` (each site is `none` when it does not happen). With several blocks they are merged over the blocks: ranks and levels
add up site by site, and the ratios of eigenvalues are taken within each block.

`# Elapsed t s (CPU c s)` closes the log: the wall time, which the stage times add up to, and the CPU time.

### Warnings and errors (standard error)

| Line | Meaning |
| --- | --- |
| `mixchain: warning: the rank of the hopping drops below r at site n ..., in block {..}` | The levels with nonzero coupling of that block run out before the chain ends, and the chain is zero in the lost direction from site `n+1` on. The others lie where $\Gamma$ vanishes on the mesh (a gap that a fixed or shared mesh does not follow) or collapsed onto an accumulation point, so more `mMAX` does not help; a mesh that follows the block (`adapt=true`, `split_blocks=true`) or a smaller `Nmax` does. |
| `mixchain: warning: Integral method failed at x=...` | A failed integration, reported instead of stopping with `--gsl-error-policy warn`. |
| `mixchain: error: ...` | The run stops with a nonzero exit status; files of the stages completed before it remain. |

## Star stage

### Blocks

Channels $i$ and $j$ belong to the same block if $\Gamma_{ij}$ is nonzero at some tabulated frequency, or if a chain
of such elements connects them. Only exact zeros separate blocks: a small but nonzero element is part of the input.
With `split_blocks=true`, each block is discretized as an independent problem, with its own branches, its own mesh
(adaptive per block with `adapt=true`) and its own cumulative weights. A block of a single channel is then exactly the
scalar problem, and a diagonal $\Gamma$ gives for every channel the star it would give alone. The chain stage maps
each block onto a chain of its own, with exact zeros between channels of different blocks;
`rank_tolerance` compares eigenvalues only within a block. With `split_blocks=false` the whole matrix is
discretized, and with `adapt=true` all channels share one mesh.

With `adapt=true`, a frequency branch on which the $\Gamma$ of a block vanishes has no weight to build the adaptive
mesh from, for instance a channel that does not hybridize. That branch uses the fixed mesh, which is reported; its
levels have zero coupling, so the choice does not affect the chain.

### Mesh

The interval of index $m = 0,\ldots,$`mMAX` is $[\epsilon(z+m+2),\thinspace\epsilon(z+m+1)]$, where

$$
\epsilon(x) = \Lambda^{2-x} \quad\text{for } \texttt{adapt=false}, \qquad
\epsilon(x) = W_{\rm mesh}^{-1}\negthinspace\left(\Lambda^{2-x}\right) \quad\text{for } \texttt{adapt=true},
$$

for $x>2$, and $\epsilon(x)=1$ otherwise. $W_{\rm mesh}$ is the cumulative of a scalar weight function of $\Gamma$,
normalized to its value at $\omega=1$: $\lVert\Gamma(\omega)\rVert_F$ for `mesh_weight=frobenius`, or
${\rm tr}\thinspace\Gamma(\omega)$ for `mesh_weight=trace`. Both forms are followed by the `hardgap` rescaling
$\epsilon\to(1-b)\thinspace\epsilon+b$, with $b$ = `boundary`.

With the adaptive mesh the cumulative weight below $\epsilon(x)$ decreases by the factor $\Lambda$ from one boundary to the next. Where the weight function vanishes
identically below some frequency, as it does inside a gap, $W_{\rm mesh}$ is flat there and the mesh accumulates at
the edge of that region without `hardgap`.

A positive `adapt_fixed_below=a` keeps the mesh weight constant at input nodes below `a`. The adaptive weight enters
gradually over a window of width `min(a, 1-a)`. The windowed part is normalized so that linear interpolation recovers
the fixed logarithmic spacing at low frequencies. The star levels still use the original hybridization function. `a=0`
gives the fully adaptive mesh.

### Branches

$\Gamma$ is diagonalized at the input nodes, $\Gamma(\omega) = \sum_a \rho_a(\omega)\thinspace u_a(\omega)\thinspace u_a(\omega)^\dagger$.
With `branch_ordering=tracked`, the eigenvectors at neighboring nodes are matched by overlap going outward from
$\omega=0$, so that a branch keeps its identity where two eigenvalues cross, and degenerate subspaces are rotated to
match the previous node. With `branch_ordering=sorted`, the branches are labelled by descending eigenvalue at every
node. This gives wrong results at a crossing: the weight of one channel is attached to the eigenvector
of another.

### Star levels

Each branch $\rho_a$ is treated as a scalar density: its interval weight $w_a$ is the integral of the interpolant, and
its representative energy is given by the integral method of `adapt`,

$$
E_a(x) = W_a^{-1}\negthinspace\left[\int_x^{x+1} W_a(\epsilon(x'))\thinspace dx'\right],
$$

with $W_a$ the normalized cumulative of $\rho_a$. The eigenvector $u_a$ at $E_a$ comes from $\Gamma$ interpolated
element by element and diagonalized there. Each interval, branch and frequency branch then gives one bath level with
energy $\pm E_a$ and coupling vector $v = \sqrt{w_a}\thinspace u_a$, in the normalization of the input:

$$
H = \sum_k E_k\thinspace c_k^\dagger c_k + \sum_k\sum_i \left(v_{k,i}\thinspace d_i^\dagger c_k + {\rm h.c.}\right).
$$

A branch without weight in some interval gives a level with vanishing coupling, which is kept.

## Chain stage

The star is mapped onto

$$
H = \sum_{ij}\left(V_{ij}\thinspace d_i^\dagger f_{0j} + {\rm h.c.}\right)
+\sum_n\sum_{ij}(E_n)_ {ij}\thinspace f_{ni}^\dagger f_{nj}
+\sum_n\sum_{ij}\left((T_n)_ {ij}\thinspace f_{n+1,i}^\dagger f_{nj} + {\rm h.c.}\right),
$$

with $N\times N$ blocks. Writing $H_{\rm bath}$ for the diagonal of the star energies and $A$ for the matrix with
$A_{ki} = v_{k,i}^*$, so that $A^\dagger A = \Theta$, the chain is defined by orthonormal blocks $Q_n$ of bath
states with

$$
V = \Theta^{1/2}, \qquad A = Q_0 V, \qquad
E_n = Q_n^\dagger H_{\rm bath} Q_n, \qquad T_n = Q_{n+1}^\dagger H_{\rm bath} Q_n,
$$

and $H_{\rm bath}Q_n$ contained in the span of $Q_{n-1}$, $Q_n$ and $Q_{n+1}$.

### Gauge

This fixes each site only up to a unitary rotation $U_n$ of its $N$ orbitals; $V\to VU_0^\dagger$,
$E_n\to U_n^\dagger E_nU_n$ and $T_n\to U_{n+1}^\dagger T_nU_n$ describe the same bath. `chain_gauge` chooses the
representative.

`polar`, the default, makes $V$ and every $T_n$ Hermitian positive semidefinite, the matrix
analog of choosing $\xi_n>0$. It has no preferred basis: a rotation of the channels rotates every block in the
same way. Every matrix element is written.

`nambu` is for blocks of two channels read as particle and hole. A superconducting chain is stored in NRG Ljubljana
as four numbers per site, $\xi = T(1,1)$, $\kappa = T(1,2)$, $\zeta = E(1,1)$ and $\Delta = E(1,2)$, and the rest is reconstructed
from the Nambu structure $E(2,2) = -E(1,1)$, $T(2,2) = -T(1,1)^*$. The polar gauge does not have it: making $T_n$
positive semidefinite absorbs the sign of the hole component into the orbitals of the site, which turns a constant gap into
one that alternates along the chain. Flipping the hole component at the even sites,
$U_n = {\rm diag}(1,(-1)^{n+1})$, restores it.

$U_0={\rm diag}(1,-1)$ is not the identity, because only the chain orbitals are free; the impurity index of $V$ is physical. In
Nambu space a normal hybridization $v$ enters as $V = {\rm diag}(v,-v^*)$, since the hole row is written with the
creation operator. The polar gauge gives $V = \Theta^{1/2}$, positive in both slots, which reproduces $\Theta$ but
has the hole coupling of the wrong sign. $U_0$ corrects it and does not change the relative signs along the chain,
on which the structure of $E_n$ and $T_n$ depends. This convention also fixes the overall sign of the pair $(V,\Delta)$.

$V(2,2) = -V(1,1)^*$ and the two relations above are checked against `nambu_tolerance`, and the worst deviation is
reported. A chain that is not of this form is an error.

With `chain_version=2` every element of the chain is written in spin modes, so the chain does not need this structure:
any unitary transformation of a site, also one that mixes particle and hole, is a Bogoliubov transformation of the bath. The pairs
are then fixed, channels $2k-1$ and $2k$ for the particle and the hole of pair $k$. They need not be separate blocks of the star:
the blocks of the star that share a pair are mapped onto one chain, which may hold several pairs, but never part of one. A
normal bath, where the particle and the hole do not couple, a spin-polarized one, where the hole block is not minus
the particle block, and several orbitals mixed by the bath can all be mapped. The same signs are flipped, so that a
normal $V$ is ${\rm diag}(v,-v^*)$, and only an [anomalous hybridization](#version-2-of-chaindat) is an error. `nrginit++` and `nrg` [check](../../docs/docs/matrix-wilson-chains.md#symmetry-validation) whether
the chain has the symmetry of the `symtype`, e.g. SPSU2.

### Rotations

The Lanczos recursion would give this chain in exact arithmetic, but it loses the orthogonality of the
$Q_n$ to rounding and is usable only in multiprecision arithmetic. `mixchain` instead adds the levels of the star one
at a time and restores the form of the chain with plane rotations. These are unitary transformations of the bath, so no
orthogonality is lost and double precision is enough. A block of one channel goes through the
Rutishauser-Kahan-Pal-Walker rotations of Gragg and Harrod (1984), the routine `nrgchain` uses with
`tridiag_method=rkpw`. A block of several channels is reduced to a band matrix by their generalization, Algorithm 1
of Ammar and Gragg (1991), here with complex rotations. Only the leading `Nmax+2` blocks are kept, since a later
level changes them only through the rotations that move it through these blocks. The chain is then read off the band site
by site, with one small singular value decomposition per site, which gives the polar gauge and decides the ranks.

The levels are added interval by interval from the band edge inwards, with the two frequency
branches alternating, whatever their order in `star.dat`: the result does not depend on the order, but its rounding
error does. On stars with energies that decrease as powers of $\Lambda$, two to four channels, real and complex, $\Lambda$ from 1.5 to 4 and up to 61 sites,
the chain agrees with block Lanczos at 100 digits to $1.4\times10^{-14}$ or better, relative to the largest element
of each hopping.

### Rank deficiency

A direction of the coupling of a site to the next, or of the impurity to the first site, counts
as lost when the square of its singular value is below `rank_tolerance` times the square of the largest, and all of
them do when the largest is rounding.

- If $\Gamma$ is rank deficient over the whole band, some combinations of the
  impurity orbitals do not couple to the bath. The log gives the rank of $\Theta$. The part of the chain along
  those combinations is zero, which is exact.
- If the rank of $T_n$ drops part-way down the chain, the star has no more states in some direction,
  for instance because too few levels carry weight. The chain is again zero in
  that direction from there on, but this is an error of the star, not a property of $\Gamma$. A warning names the site.

Both are recorded in the header of `chain.dat`. The star must have at least `channels*(Nmax+2)` levels.

### Sensitivity

The star is stored in double precision, so each of its numbers is known to one unit in the last
place at best. For most stars that changes the chain only by rounding errors. If the mesh accumulates at a finite energy, as at
a gap edge, the levels close to it differ in digits that double precision does not hold. The late sites of the
chain, which are built from those differences, then change by many orders of magnitude more. No method determines them
better from such a star, not even multiprecision arithmetic.

`mixchain` measures this for every chain: it maps the star again with every energy and coupling changed by one unit in the
last place, for four fixed random choices of direction, and compares the chains site by site, the hoppings relative
to their largest element and the onsite blocks on the scale of their site. `max_star_sensitivity` is the largest
change. The first site where it exceeds `sensitivity_tolerance` is reported and recorded in `chain.dat` as
`sensitive_from_site`. The comparison is made in the polar gauge whatever `chain_gauge` is. It is an estimate
from four samples, good to a factor of a few.

## Flat-band benchmark

For a flat band at $z=1$ the star has $E_m = c\thinspace\Lambda^{-m}$ with $c = (1-\Lambda^{-1})/\ln\Lambda$ and weights
$w_m\propto\Lambda^{-m}(1-\Lambda^{-1})$. Wilson's discretization has the same weights and $c_W = (1+\Lambda^{-1})/2$,
so the chain is Wilson's closed form divided by the Campo–Oliveira factor $A_\Lambda = c_W/c$:

$$
\xi_n = \frac{1-\Lambda^{-1}}{\ln\Lambda}\thinspace
\frac{(1-\Lambda^{-n-1})\thinspace\Lambda^{-n/2}}{\sqrt{(1-\Lambda^{-2n-1})(1-\Lambda^{-2n-3})}},
\qquad \zeta_n = 0.
$$

For $\Lambda=2$, `mMAX=80` and $n<20$, `mixchain` reproduces $\xi_n$ to machine precision; $\Gamma=\rho\thinspace\mathbb{1}$
gives $T_n=\xi_n\mathbb{1}$. With `mMAX=2*Nmax`, the truncation of the star shows at the end of the chain:
for `Nmax=20` the deviation starts at $2\times10^{-13}$ and doubles every two sites, reaching $1.7\times10^{-10}$ at
the last site. The unit tests are in `test/unit/mixchain`.

## References

- J.-G. Liu et al., *Physical Review B* **93**, 035102 (2016).
- W. B. Gragg and W. J. Harrod, "The numerically stable reconstruction of Jacobi matrices from spectral data", *Numerische Mathematik* **44**, 317-335 (1984).
- G. S. Ammar and W. B. Gragg, "O(n^2) reduction algorithms for the construction of a band matrix from spectral data", *SIAM Journal on Matrix Analysis and Applications* **12**, 426-431 (1991).
- K. G. Wilson, "The renormalization group: Critical phenomena and the Kondo problem", *Reviews of Modern Physics* **47**, 773 (1975).
- V. L. Campo and L. N. Oliveira, "Alternative discretization in the numerical renormalization-group method", *Physical Review B* **72**, 104432 (2005).
- Rok Zitko, "Adaptive logarithmic discretization for numerical renormalization group methods", *Computer Physics Communications* **180**, 1271-1276 (2009).
- Rok Zitko and Thomas Pruschke, "Energy resolution and discretization artefacts in the numerical renormalization group", *Physical Review B* **79**, 085106 (2009).
