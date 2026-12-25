# `broaden`

`broaden` converts raw, discrete spectral weights produced by NRG calculations
into a continuous spectrum. It can average several $z$-shifted spectra, apply
one of several primary broadening kernels, and optionally perform a final
Gaussian or Fermi-derivative convolution.

The finite-temperature hybrid kernels used here are implemented in
`c++/broadening.hpp` and shared with the main NRG executable. The default form of
the kernel is the same in both programs, but the **default crossover scale is
not**: `nrg` uses $\omega_0=T$, `broaden` uses $\omega_0=10^{-9}T$. To obtain the same
curve as `nrg` with `broaden=true`, give the last argument `omega0_ratio=1`. See
[choosing `omega0`](../../docs/docs/parameter-reference.md#choosing-omega0).
The standalone tool additionally provides the normalization-conserving `-n` mode.

## Usage

```text
broaden [options] <name> <Nz> <alpha> <T> [omega0_ratio]
```

The positional arguments are:

| Argument | Meaning |
| --- | --- |
| `name` | Basename of the `.bin` or `.h5` file containing raw delta-peak energies and weights. |
| `Nz` | Number of spectra to average. Must be at least one. |
| `alpha` | Positive width of the logarithmic broadening kernel. It is also the width of the primary Gaussian selected by `-g`. |
| `T` | Positive temperature. It sets the crossover and optional final-convolution scales. |
| `omega0_ratio` | Optional positive ratio $r=\omega_0/T$. Default: $10^{-9}$, intended for a second convolution with `-x` or `-f`. Use `1` otherwise. See [Crossover scale](#crossover-scale). |

Without `-o`, the input files are read as

```text
1/<name>, 2/<name>, ..., <Nz>/<name>.
```

With `-o` and `Nz=1`, `name` is read directly from the current working
directory. Peaks at identical frequencies are combined and their weights are
divided by `Nz`. This is $z$-averaging, not normalization to unit spectral
weight.

The primary output is always `spec.dat`, with two text columns containing the
output frequency and broadened value. Option `-c` additionally writes
`cumulative.dat`.

## Input format

`nrg` writes native `.bin` files when saving ordinary spectra. Each record
contains `frequency weight`, or `frequency real_weight imaginary_weight`
with `reim=true`. For triples select the component with `-2` or `-3`.

Adaptive spectra use `.h5`. The `/bins` dataset contains ordinary frequencies
and integrated weights, and the file supplies the column layout. Use `-3`
to select imaginary weights when present, and `-2` to select the real component
explicitly.

The `/adaptive` flag selects z-derivative broadening. In this mode `alpha` is
the multiplier in the width `alpha * sensitivity / Nz`. A finite-temperature
pass uses `-x` or `-f`. Log-only broadening reports exact-zero weight in
`spec.elastic.dat`. Use `--fixed-width` to read the ordinary bins from the
same files. [Adaptive broadening guide](../../docs/docs/adaptive-broadening.md)

## Broadening definition

Write the raw spectrum as a sum of delta peaks,

$$
A_{\mathrm{raw}}(\epsilon)
=\sum_i w_i\thinspace\delta(\epsilon-\epsilon_i).
$$

The tool evaluates the broadened spectrum on its output mesh as

$$
A(\omega)=\sum_i w_i K(\omega,\epsilon_i),
$$

where $\omega$ is an output frequency and $\epsilon_i$ is the position of an
input delta peak.

### Modified log-Gaussian

For nonzero frequencies of the same sign, the logarithmic kernel is

$$
L_\alpha(\omega,\epsilon)=
\frac{1}{\alpha |\omega|\sqrt{\pi}}
\exp\left[
-\left(
\frac{\ln|\omega/\epsilon|}{\alpha}-\frac{\alpha}{4}
\right)^2
\right].
$$

It is zero for opposite signs and when either frequency is zero. For a nonzero peak
frequency, the shift
$\gamma=\alpha/4$ makes the kernel symmetric under
$\omega\leftrightarrow\epsilon$. On the full frequency axis,

$$
\int_{-\infty}^{\infty}L_\alpha(\omega,\epsilon)\thinspace d\omega=1.
$$

### Low-energy Gaussian

The hybrid kernel uses

$$
G_{\omega_0}(\omega,\epsilon)=
\frac{1}{\omega_0\sqrt{\pi}}
\exp\left[-\left(\frac{\omega-\epsilon}{\omega_0}\right)^2\right].
$$

This Gaussian has unit area and standard deviation $\omega_0/\sqrt{2}$. Its
width convention differs from that of the optional final Gaussian convolution.

### Crossover function

The interpolation between the two kernels is controlled by

$$
h(x)=
\begin{cases}
1, & |x|\geq\omega_0,\cr
\displaystyle
\exp\left[-\left(
\frac{\ln(|x|/\omega_0)}{\alpha}
\right)^2\right], & 0<|x|<\omega_0,\cr
0, & x=0.
\end{cases}
$$

The two hybrid modes differ only in whether $x$ is the output frequency
$\omega$ or the delta-peak frequency $\epsilon$.

## Hybrid kernel modes

| Selection | Crossover argument | Kernel | Full-axis normalization |
| --- | --- | --- | --- |
| Default | Output frequency $\omega$ | $K_{\mathrm{out}}=h(\omega)L_\alpha+[1-h(\omega)]G_{\omega_0}$ | Not generally conserved |
| `-n` | Peak frequency $\epsilon$ | $K_{\mathrm{peak}}=h(\epsilon)L_\alpha+[1-h(\epsilon)]G_{\omega_0}$ | Conserved analytically for the unshifted full-axis kernel |

### Default output-frequency mode

The default kernel is

$$
K_{\mathrm{out}}(\omega,\epsilon)=
h(\omega)L_\alpha(\omega,\epsilon)
+[1-h(\omega)]G_{\omega_0}(\omega,\epsilon).
$$

Because the mixing coefficient depends on the integration variable,

$$
\int_{-\infty}^{\infty}K_{\mathrm{out}}(\omega,\epsilon)\thinspace d\omega
=1+
\int_{-\infty}^{\infty}h(\omega)
\left[L_\alpha(\omega,\epsilon)-G_{\omega_0}(\omega,\epsilon)\right]d\omega,
$$

which can differ from one. The main NRG executable and `broaden` default
to this crossover. To match the default kernel of
[`nrg-selfenergy`](../../docs/docs/solver-workflow.md#self-energy-extraction),
use `broaden -n` with `omega0_ratio=1`. For the
[Fermi-liquid curvature](../../docs/docs/siam-fermi-liquid.md),
extract the self-energy first: broadening the correlators before forming
FG or IFG adds a contribution to the measured slope.

### Normalization-conserving mode

Option `-n` selects the kernel proposed by Weichselbaum and von Delft,

$$
K_{\mathrm{peak}}(\omega,\epsilon)=
h(\epsilon)L_\alpha(\omega,\epsilon)
+[1-h(\epsilon)]G_{\omega_0}(\omega,\epsilon).
$$

Here the mixing coefficient is constant with respect to $\omega$, so

$$
\begin{aligned}
\int_{-\infty}^{\infty}K_{\mathrm{peak}}(\omega,\epsilon)\thinspace d\omega
&=h(\epsilon)\int L_\alpha\thinspace d\omega
+[1-h(\epsilon)]\int G_{\omega_0}\thinspace d\omega\cr
&=h(\epsilon)+[1-h(\epsilon)]=1.
\end{aligned}
$$

For a peak exactly at $\epsilon=0$, the implementation has $h(0)=0$ and uses
the unit-area Gaussian directly.

The `-n` option selects this formula. It does not measure `spec.dat` and divide
the result by its numerical integral. Finite meshes and subsequent operations
can therefore still change the estimated output weight.

## Crossover scale

When `omega0_ratio` is set to $r$,

$$
\omega_0=rT.
$$

When it is omitted, `broaden` uses

$$
\omega_0=10^{-9}T,
$$

which effectively disables the Gaussian crossover at ordinary nonzero mesh
frequencies. In that case both hybrid modes reduce almost everywhere to the
modified log-Gaussian.

This default differs from the main NRG executable. In the main executable,
with $r$ the value of its `omega0_ratio` parameter,

$$
\omega_0=
\begin{cases}
\mathtt{omega0}, & \mathtt{omega0}>0,\cr
rT, & \mathtt{omega0}<0,
\end{cases}
$$

An explicit `omega0=0` is rejected. The default parameters give
$\omega_0=T$. To reproduce that scale with the standalone tool, pass `1`
explicitly as `omega0_ratio`.

## Other broadening modes

### Primary Gaussian

Option `-g` bypasses the hybrid kernel and uses

$$
K_g(\omega,\epsilon)=
\frac{1}{\alpha\sqrt{\pi}}
\exp\left[-\left(\frac{\omega-\epsilon}{\alpha}\right)^2\right].
$$

In this mode `-n` has no effect because no crossover function is evaluated.

### Final Gaussian convolution

Option `-f gamma` applies a second pass after primary broadening. Its standard
deviation is $\sigma=\mathtt{gamma}\thinspace T$, and its kernel is

$$
C_G(x,y;\sigma)=
\frac{1}{\sqrt{2\pi}\sigma}
\exp\left[-\frac{(x-y)^2}{2\sigma^2}\right].
$$

Unlike $G_{\omega_0}$ and $K_g$, this kernel uses the conventional standard
deviation parameterization.

### Final Fermi-derivative convolution

Option `-x gamma` applies a convolution of width
$\sigma=\mathtt{gamma}\thinspace T$ with

$$
C_{\mathrm{FD}}(x,y;\sigma)=
\frac{1}{2\sigma[1+\cosh((x-y)/\sigma)]}
=\frac{1}{4\sigma}\mathrm{sech}^2
\left(\frac{x-y}{2\sigma}\right).
$$

If both `-f` and `-x` are given, the final Gaussian pass is applied first and
the Fermi-derivative pass second. Each pass updates only interior mesh points
with $|x|<100\sigma$; endpoints and points outside that range retain the result
of the preceding stage.

## Accumulation point

Option `-a a` shifts the logarithmic accumulation points to $\pm a$. Its
intended range is $0\leq a<\omega_{\max}$, where $\omega_{\max}$ is
`broaden_max`. In that range, for the
log-Gaussian term only, the tool replaces $(\omega,\epsilon)$ by

$$
(\widetilde\omega,\widetilde\epsilon)=
\begin{cases}
(\omega-a,\epsilon-a), & \omega>a\ \text{and}\ \epsilon>a,\cr
(\omega+a,\epsilon+a), & \omega<-a\ \text{and}\ \epsilon<-a,\cr
(\omega,\epsilon), & \text{otherwise},
\end{cases}
$$

except that for a peak with $\lvert\epsilon\rvert>a$ the log-Gaussian term
vanishes at $\lvert\omega\rvert\leq a$. In the shifted coordinates such a
peak is an ordinary log-Gaussian with unit weight on $\lvert\omega\rvert>a$,
so it adds no weight inside the gap $[-a,a]$. A peak with
$\lvert\epsilon\rvert\leq a$ keeps the unshifted kernel.

The Gaussian and crossover function continue to use the original frequencies.
For a positive accumulation point, the generated logarithmic mesh approaches
$+a$ from above and $-a$ from below rather than approaching zero. Frequencies
inside the gap occur only on a mesh loaded with `-L`.

Up to version 2026.09, `broaden` applied the unshifted kernel at
$\lvert\omega\rvert\leq a$ also to peaks with $\lvert\epsilon\rvert>a$. On a
custom mesh covering the gap, a peak just above $a$ then contributed an
additional weight of about $0.45$ inside the gap for $\alpha=0.3$ to $0.5$, and
the broadened spectrum jumped at $\lvert\omega\rvert=a$. Output on the
generated mesh is unchanged.

The current command-line parser does not reject accumulation values outside
the intended range. Their mesh and coordinate-shift behavior should not be
relied upon.

The full-axis normalization proof for `-n` extends to $a>0$: each
log-Gaussian term keeps unit area, and the crossover weight depends only on
$\epsilon$. The generated mesh represents only $\lvert\omega\rvert>a$, so the
trapezoidal estimate on that mesh omits the weight of sub-gap peaks and the
Gaussian tails inside the gap.

## Options

| Option | Meaning |
| --- | --- |
| `-h` as the only argument | Print command-line help and exit. |
| `-v` | Print the resolved configuration and input, mesh, total-weight, and kernel-area diagnostics to standard error. |
| `-vv` | Enable very verbose diagnostics. |
| `-V` or `--version` | Print the project version and exit immediately. |
| `-j N` or `--jobs N` | Use `N` workers for independent output frequencies. `N` must be positive. |
| `-m min` | Set the smallest geometric mesh scale. Default: `1e-7`. |
| `-M max` | Set the largest mesh frequency. Default: `2.0`. |
| `-r ratio` | Set the ratio between geometric mesh scales. Must exceed one. The fixed-width default is `1.01`. Adaptive broadening uses a finer ratio when needed to resolve the narrowest kernel. |
| `-o` | For `Nz=1`, read `name` directly instead of `1/name`. |
| `-2` | Broaden real weights. For `.bin` inputs, read three-double records and use the second column. |
| `-3` | Broaden imaginary weights from HDF5 or the third column of `.bin` records. |
| `--fixed-width` | Read ordinary bins from HDF5 and use the conventional kernel. |
| `-n` | Use the peak-frequency, normalization-conserving hybrid kernel. |
| `-s` | Print raw spectral sums weighted by fermionic and bosonic thermal factors. |
| `-c` | Write the cumulative raw spectral weight to `cumulative.dat`. |
| `-g` | Use the primary Gaussian kernel of width `alpha`. |
| `-f gamma` | Apply a final Gaussian convolution with $\sigma=\mathtt{gamma}\thinspace T$. |
| `-x gamma` | Apply a final Fermi-derivative convolution with $\sigma=\mathtt{gamma}\thinspace T$. |
| `-a a` | Shift logarithmic accumulation points to $\pm a$. Default: `0`. |
| `-l cutoff` | Zero input weights with $\lvert\epsilon\rvert<\mathtt{cutoff}$. |
| `-h cutoff` with other arguments | Zero input weights with $\lvert\epsilon\rvert>\mathtt{cutoff}$. |
| `-P` | Keep only nonnegative input frequencies. |
| `-N` | Keep only negative input frequencies. |
| `-A` | Generate only the positive output mesh. |
| `-B` | Generate only the negative output mesh. |
| `-L filename` | Load the output mesh from the first column of a two-column text file. |

## Parallel execution

The primary broadening calculation and each enabled final convolution evaluate
output frequencies independently. `-j N` or `--jobs N` selects the requested
worker count for those passes. If it is omitted, `broaden` uses the first value
of `OMP_NUM_THREADS`, or one worker when that variable is unset. The complete
comma-separated environment value must contain only positive integers. An
explicit option takes precedence over the environment.

The actual worker count is

```text
min(requested workers, output mesh points).
```

Work is dynamically distributed between `std::thread` workers. Results are
stored by mesh index, so parallel and serial runs retain the same numerical
reduction order at each frequency and write frequencies in the same order.
Trapezoidal integration, cumulative-spectrum calculation, and output writing
remain serial.

## Timing

After `spec.dat` and, when requested, `cumulative.dat` have been written
successfully, `broaden` reports total wall time on standard output:

```text
Time elapsed: 1.234 s
```

The interval includes command-line parsing, input and mesh loading, all
calculations, and output writing. With `-v` or `-vv`, a second `Performance:`
line reports wall and process CPU time, effective parallelism, final output
points per second, the actual worker count, the number of pointwise passes, and
the primary kernel. Unavailable process CPU time is reported as
`cpu=n/a effective_parallelism=n/a`. Help, version, failed calculations, and
failed output writes do not produce timing reports.

## Examples

Broaden one file directly with the legacy kernel and the same default crossover
scale as the main executable:

```sh
broaden -o spec.bin 1 0.3 0.01 1
```

Use the normalization-conserving kernel:

```sh
broaden -n -o spec.bin 1 0.3 0.01 1
```

Average eight files named `1/spec.bin` through `8/spec.bin`.

```sh
broaden -n spec.bin 8 0.2 0.01 0.5
```

Evaluate on a custom mesh:

```sh
broaden -n -L mesh.dat -o spec.bin 1 0.3 0.01 1
```

## Numerical normalization

The analytical statements above concern integration over the complete real
axis. The numerical integral reported by

```text
Estimated weight (trapezoidal rule)=...
```

can differ from the raw weight for several independent reasons:

- `broaden_min` and `broaden_max` truncate the output domain.
- `-A` and `-B` retain only one side of the spectrum.
- Gaussian weight can cross zero or extend beyond the mesh boundaries.
- A nonzero accumulation point changes the logarithmic coordinates and mesh domain.
- A loaded mesh may be too coarse or too narrow to resolve a kernel.
- Fixed-width final convolution uses discrete quadrature and retains the endpoints.
- Adaptive log-only output reports any elastic weight separately.
- Filtering options intentionally remove raw spectral weight.

Custom meshes must be ordered by increasing frequency for integration and
final convolution. At zero, a fixed-width hybrid kernel receives only its
Gaussian contribution. The default two-sided adaptive mesh also includes zero.
In adaptive mode the log-only continuum vanishes there, and the linear pass
evaluates the convolved continuum and elastic contribution.

Verbose mode evaluates several individual kernels on the selected mesh and
prints their trapezoidal areas. These are diagnostics only; the output is never
renormalized automatically.

## Relationship to the main NRG executable

The mathematical primitives are shared in `c++/broadening.hpp`, but the two
programs retain separate spectrum accumulation, mesh, and file-I/O code.

| Program and mode | Hybrid crossover | Accumulation passed to kernel | Default $\omega_0$ |
| --- | --- | --- | --- |
| Main NRG executable | Output frequency | Zero | $T$ |
| `broaden` default | Output frequency | Value from `-a` | $10^{-9}T$ unless the ratio is supplied |
| `broaden -n` | Peak frequency | Value from `-a` | $10^{-9}T$ unless the ratio is supplied |

Thus, for zero accumulation and equal $\alpha$ and $\omega_0$, the default
standalone kernel is the same kernel used by the main executable. The main
executable remains fixed to the historical output-frequency mode.

## Reference

- Andreas Weichselbaum and Jan von Delft, "Sum-rule Conserving Spectral
  Functions from the Numerical Renormalization Group," *Physical Review
  Letters* **99**, 076402 (2007),
  [arXiv:cond-mat/0607497](https://arxiv.org/abs/cond-mat/0607497).
