# `broaden`

`broaden` averages the unbroadened spectra of $N_z$ NRG runs over the twist $z$
and broadens the resulting delta peaks into a continuous spectral function. The
default kernel is that of `nrg` with `broaden=true`: a log-Gaussian at high
frequencies and a Gaussian of width $\omega_0$ at low frequencies. A second
convolution with a Gaussian or with the derivative of the Fermi function is
optional.

The default is $\omega_0=T$, as in `nrg`. If a second convolution is requested with `-x` or `-f`,
it is $\omega_0=10^{-9}T$, because the convolution then broadens the peaks at low frequencies. See
[choosing `omega0`](../../docs/docs/parameter-reference.md#choosing-omega0).

## Examples

Broaden one file in the working directory with the kernel and the crossover
scale of `nrg`, for $\alpha=0.3$ and $T=0.01$:

```sh
broaden -o spec.bin 1 0.3 0.01
```

The same with the kernel that conserves the weight of each peak:

```sh
broaden -n -o spec.bin 1 0.3 0.01
```

Average the eight files `1/spec.bin` through `8/spec.bin`, with
$\omega_0=0.5\thinspace T$:

```sh
broaden -n spec.bin 8 0.2 0.01 0.5
```

Calculate the spectrum on a custom mesh:

```sh
broaden -n -L mesh.dat -o spec.bin 1 0.3 0.01
```

## Usage

```text
broaden [options] <name> <Nz> <alpha> <T> [omega0_ratio]
```

The positional arguments are:

| Argument | Meaning |
| --- | --- |
| `name` | Name of the `.bin` or `.h5` file with the energies and weights of the delta peaks. |
| `Nz` | Number of spectra to average. Must be at least one. |
| `alpha` | Positive width of the logarithmic broadening kernel. It is also the width of the primary Gaussian selected by `-g`. |
| `T` | Positive temperature. It sets the crossover and optional final-convolution scales. |
| `omega0_ratio` | Optional positive ratio $r=\omega_0/T$. Default: `1`, or $10^{-9}$ with `-x` or `-f`. See [Crossover scale](#crossover-scale). |

Without `-o`, the input files are read as

```text
1/<name>, 2/<name>, ..., <Nz>/<name>.
```

With `-o` and `Nz=1`, `name` is read directly from the current working
directory. Weights at identical frequencies are added, and the sum over the
files is divided by `Nz`. The total weight is not normalized to one.

## Input format

`nrg` writes `.bin` files when saving ordinary spectra. Each record
contains `frequency weight`, or `frequency real_weight imaginary_weight`
with `reim=true`. For triples select the component with `-2` or `-3`. The file
has no header: without these options triples are read as pairs, and the program
stops only if the number of values is odd
([details](../../docs/docs/tools.md#unbroadened-spectra)).

Adaptive spectra use `.h5`. The `/bins` dataset contains ordinary frequencies
and integrated weights, and the file supplies the column layout. Use `-3`
to select imaginary weights when present, and `-2` to select the real component
explicitly.

The `/adaptive` flag selects broadening with a width determined from the $z$ derivative of each
transition energy. In this mode `alpha` is the multiplier in the width
`alpha * sensitivity / Nz`. A finite-temperature pass uses `-x` or `-f`. Without it, the weight
at exactly zero frequency is written to `spec.elastic.dat`. Use `--fixed-width` to read the
ordinary bins from the same files. The
[guide to adaptive broadening](../../docs/docs/adaptive-broadening.md#conditions-for-broaden)
lists the options and runs that this mode accepts.

## Output

`spec.dat` has two text columns, the frequency $\omega$ and $A(\omega)$, in the
energy unit of the input and its inverse. The name is fixed, and an
existing file is overwritten. Option `-c` additionally writes `cumulative.dat`.

The program prints

```text
Estimated weight (trapezoidal rule)=...
```

the integral of $A(\omega)$ on the output mesh.
[Normalization of the output](#numerical-normalization) lists the reasons for a
difference from the sum of the weights $w_i$. After writing the files, it prints the
[elapsed time](../README.md#threads-and-elapsed-time).

## Options

| Option | Meaning |
| --- | --- |
| `-h` as the only argument | Print command-line help and exit. |
| `-v` | Print to standard error the parameters in use, the total weight of the input before the cuts, the mesh, and the area of the kernel for several peak positions. |
| `-vv` | Set verbosity level 2. |
| `-V` or `--version` | Print the project version and exit. |
| `-j N` or `--jobs N` | Calculate the output frequencies with `N` threads. `N` must be positive. Default: first value of `OMP_NUM_THREADS`, or 1 ([rules](../README.md#threads-and-elapsed-time)). The result does not depend on `N`. |
| `-m min` | Set the smallest geometric mesh scale. Default: `1e-7`, or `T/10` if this is lower. An explicit value must be well below `T`; otherwise the curve lacks the thermal region, and the final convolution of `-x` or `-f` has no effect. |
| `-M max` | Set the largest mesh frequency. Default: `2.0`, or twice the highest frequency of the spectrum if this is larger. Bins at the upper end that together contain less than $10^{-6}$ of $\sum_j\lvert w_j\rvert$ do not count. **Weight above an explicit `max` is lost without a message**; compare `Estimated weight` with `Total weight` (`-v` or `-s`). |
| `-r ratio` | Set the ratio between geometric mesh scales. Must exceed one. The fixed-width default is `1.01`. Adaptive broadening uses a finer ratio when needed to resolve the narrowest kernel, which can give [very many points](../../docs/docs/adaptive-broadening.md#conditions-for-broaden). |
| `-o` | For `Nz=1`, read `name` directly instead of `1/name`. |
| `-2` | Broaden real weights. For `.bin` inputs, read records of three numbers and use the second. |
| `-3` | Broaden imaginary weights: from HDF5, or the third number of each `.bin` record. |
| `--fixed-width` | Read the ordinary bins from an adaptive HDF5 file and use the kernel of fixed width. |
| `-n` | Use the hybrid kernel with the crossover at the peak frequency, which conserves the weight. No effect with `-g` and for adaptive broadening. |
| `-s` | Print the sums of the raw weights $w_j$ after the cuts: total, $\epsilon_j>0$, $\epsilon_j<0$, $\sum w_j/(1+e^{-\epsilon_j/T})$, $\sum w_j/(1-e^{-\epsilon_j/T})$, and the last two with $\epsilon_j\to-\epsilon_j$. The bosonic sums are meaningless if the lowest bin contains elastic weight. |
| `-c` | Write the cumulative raw spectral weight to `cumulative.dat`: the sum of the weights with $\epsilon_j<\omega$, not the integral of the broadened curve. |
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
| `-L filename` | Load the output mesh from the first column of a two-column text file, in increasing order. With a single column **every second value is used**, without a message, or the program stops with `Input is corrupted`. Add a column: `awk '{print $1, 0}'`. |

## Broadening definition

The unbroadened spectrum is a sum of delta peaks,

$$
A_{\mathrm{raw}}(\epsilon)
=\sum_i w_i\thinspace\delta(\epsilon-\epsilon_i).
$$

The broadened spectrum is

$$
A(\omega)=\sum_i w_i K(\omega,\epsilon_i),
$$

where $\omega$ is an output frequency. The kernels of this section apply to
spectra broadened with a fixed width.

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

The weight of the logarithmic kernel in the hybrid kernel is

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

## Hybrid kernel modes

The two hybrid modes differ only in the argument $x$ of the crossover function: the
output frequency $\omega$ (default) or the peak frequency $\epsilon$ (`-n`).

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

which can [differ from one](#area-of-a-peak-in-the-default-mode). `nrg` always
uses this mode. The default of
[`nrg-selfenergy`](../../docs/docs/solver-workflow.md#self-energy-extraction)
is instead `broaden -n` with `omega0_ratio=1`. For the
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

A peak exactly at $\epsilon=0$ has $h(0)=0$ and is broadened by the unit-area
Gaussian. The output is not divided by its numerical integral, so a finite mesh or
a final convolution can still change the [estimated weight](#numerical-normalization).

## Crossover scale

With the argument `omega0_ratio` equal to $r$, $\omega_0=rT$. Without it, $\omega_0=T$, or, if `-x` or `-f` is given,

$$
\omega_0=10^{-9}T.
$$

This removes the Gaussian from the kernel at $\lvert\omega\rvert\geq10^{-9}T$ (default)
or for peaks at $\lvert\epsilon\rvert\geq10^{-9}T$ (`-n`). Both
hybrid modes then reduce to the modified log-Gaussian, and the discrete peaks
at $\lvert\omega\rvert<T$ are broadened by the final convolution. Without it they would remain
visible in the curve.

`nrg` uses its parameter `omega0`, or `omega0_ratio*T` if `omega0` is negative; its
default is $\omega_0=T$
([parameters](../../docs/docs/parameter-reference.md#choosing-omega0)).

## Area of a peak in the default mode

The default kernel conserves the weight of a peak only for $\lvert\epsilon\rvert\gtrsim3\omega_0$. For $\alpha=0.3$ a peak of unit weight has the area

| $\epsilon/\omega_0$ | $\ll1$ | 0.3 | 0.7 | 1 | 1.5 | 2 | 3 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Area | 0.72 | 0.68 | 0.91 | 1.24 | 1.15 | 1.04 | 1.00 |

For $\epsilon\ll\omega_0$ it is 0.80, 0.76, 0.72 and 0.64 for $\alpha=0.1$, 0.2, 0.3 and 0.5.
The largest deviations occur between $0.4\thinspace\omega_0$ and $1.1\thinspace\omega_0$: $-34$
% and $+26$ % for $\alpha=0.3$, $-40$ % and $+38$ % for $\alpha=0.1$. `nrg` uses the same
kernel. Sum rules of narrow structures near $\omega_0$, or with
[elastic weight](../../docs/docs/tools.md#broaden), are therefore violated by up to these
amounts although the bins fulfil them. Check sum rules with `specmoments`, or use `-n`.
`broaden -v` prints the area for the actual parameters.

## Other broadening modes

### Primary Gaussian

Option `-g` replaces the hybrid kernel by

$$
K_g(\omega,\epsilon)=
\frac{1}{\alpha\sqrt{\pi}}
\exp\left[-\left(\frac{\omega-\epsilon}{\alpha}\right)^2\right].
$$

It contains no crossover function, so `-n` has no effect.

### Final Gaussian convolution

Option `-f gamma` applies a second pass after primary broadening. Its standard
deviation is $\sigma=\mathtt{gamma}\thinspace T$, and its kernel is

$$
C_G(x,y;\sigma)=
\frac{1}{\sqrt{2\pi}\sigma}
\exp\left[-\frac{(x-y)^2}{2\sigma^2}\right].
$$

In $G_{\omega_0}$ and $K_g$ the width parameter is instead $\sqrt{2}$ times the
standard deviation.

### Final Fermi-derivative convolution

Option `-x gamma` applies a convolution of width
$\sigma=\mathtt{gamma}\thinspace T$ with

$$
C_{\mathrm{FD}}(x,y;\sigma)=
\frac{1}{2\sigma[1+\cosh((x-y)/\sigma)]}
=\frac{1}{4\sigma}\mathrm{sech}^2
\left(\frac{x-y}{2\sigma}\right).
$$

If both `-f` and `-x` are given, the Gaussian convolution is applied first and
the Fermi-derivative convolution second; adaptive broadening accepts only one of
them. With a fixed width, each convolution changes only the interior mesh points
with $|x|<100\sigma$. Endpoints and points outside that range keep the value of
the preceding stage.

## Accumulation point

Option `-a a` shifts the accumulation points of the logarithmic mesh and kernel to
$\pm a$, for example to the edges of a gap in the hybridization function. It is meant for
$0\leq a<\omega_{\max}$, where $\omega_{\max}$ is the value of `-M`. In the
log-Gaussian term $(\omega,\epsilon)$ is replaced by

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

The Gaussian and the crossover function use the original frequencies.
The generated mesh approaches $+a$ from above and $-a$ from below. Frequencies
inside the gap occur only on a mesh loaded with `-L`. `nrg` always broadens with
$a=0$.

Other values of `-a` are accepted without a message and give meaningless results: for
$a<0$ the positive and negative halves of the mesh overlap, and for
$a\geq\omega_{\max}$ the generated mesh lies in the interval $[-a,a]$.

The kernel of `-n` has unit area on the full axis also for $a>0$: each
log-Gaussian term keeps unit area, and the crossover weight depends only on
$\epsilon$. The generated mesh covers only $\lvert\omega\rvert>a$, so the
trapezoidal estimate on that mesh omits the weight of peaks inside the gap and the
Gaussian tails there.

Results of versions up to 2026.09 differ on a custom mesh that covers the gap:
`broaden` applied the unshifted kernel at
$\lvert\omega\rvert\leq a$ also to peaks with $\lvert\epsilon\rvert>a$. A peak just
above $a$ then had an additional weight of about $0.45$ inside the gap for
$\alpha=0.3$ to $0.5$, and the spectrum jumped at $\lvert\omega\rvert=a$. The output on
the generated mesh is the same.

## Numerical normalization

The areas given above are integrals over the complete real axis. The
trapezoidal integral of the output can differ from the sum of the weights
because:

- `-m` and `-M` truncate the output domain, and `-A` and `-B` keep only one side
  of the spectrum.
- The Gaussian kernels extend across zero and beyond the ends of the mesh.
- A nonzero accumulation point changes the logarithmic coordinates and the
  domain of the mesh.
- A loaded mesh may be too coarse or too narrow to resolve a kernel.
- The final convolution of fixed-width spectra is a sum over the mesh points and leaves the
  endpoints unchanged.
- Adaptive broadening without `-x` and `-f` reports the elastic weight separately.
- The cuts `-l`, `-h`, `-P` and `-N` remove weight from the input.

The output is never renormalized. The areas of individual kernels printed by
`-v` are integrals on the selected mesh.

The frequencies in a custom mesh must increase; the integral, the final convolution and
`cumulative.dat` are otherwise wrong. Only adaptive broadening checks this. At $\omega=0$ a
fixed-width hybrid kernel has only its Gaussian part. The default two-sided mesh of adaptive
broadening includes zero. The density from the logarithmic kernel vanishes there, and with `-x`
or `-f` the value is that of the convolved density and of the elastic weight.

## Reference

- Andreas Weichselbaum and Jan von Delft, "Sum-rule Conserving Spectral
  Functions from the Numerical Renormalization Group," *Physical Review
  Letters* **99**, 076402 (2007),
  [arXiv:cond-mat/0607497](https://arxiv.org/abs/cond-mat/0607497).
