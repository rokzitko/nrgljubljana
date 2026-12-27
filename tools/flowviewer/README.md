# RG flow viewer

`nrgflow` displays the renormalization group flow of an NRG calculation in a browser: the
many-particle levels of the Wilson chain as functions of the iteration number, resolved by
symmetry sector. It identifies the fixed points, extracts the parameters of the Fermi liquid,
and exports figures. It works without an internet connection.

## Quick start

Add `dumpflow` to `param` and run the calculation:

```ini
[param]
dumpflow=300
```

Then, in the calculation directory or a directory above several of them:

```sh
nrgflow            # serves . on 127.0.0.1 and opens the browser
nrgflow runs/ --port 8000 --no-browser
```

From the source tree, use `python3 tools/flowviewer/python/nrgflow.py`. The
[examples](#examples) are inputs for typical impurity models.

## What the figure shows

Each line is one many-particle level of the Wilson-chain Hamiltonian $H_N$: its energy
$E/\omega_N$ above the ground state of the shell, in units of the energy scale $\omega_N$ of
iteration $N$. Increasing $N$ corresponds to decreasing energy and temperature.

- **Fixed points.** Near a fixed point the lines are horizontal: the spectrum in units of
  $\omega_N$ does not depend on $N$. The levels move in the crossover between two fixed points,
  where $\omega_N$ is of the order of the corresponding energy scale, e.g. $T_K$.
- **Even and odd iterations.** Chains with an even and an odd number of sites have different spectra
  at the same fixed point. The viewer shows even $N$ only by default, and
  joins the $k$-th level of a sector at iterations of the same parity.
- **Quantum numbers.** The color and the marker give the quantum numbers of the multiplet. They
  distinguish fixed points: for a Fermi liquid with a nondegenerate singlet ground state the lowest
  excitations are a particle ($Q=1$, $S=1/2$) and a hole ($Q=-1$, $S=1/2$).
- **Superconductors.** With a gap $\Delta$ the low-energy spectrum is constant in units of
  $\Delta$ instead of $\omega_N$. Plot $E/\Delta$ (*y*: `E / E_ref`): the subgap states are
  below 1, the continuum begins at 1.

### Iteration numbering and energy scale

$N$ is the iteration number printed in the log (`Iteration N/Nmax`). With the
default `calc0=true` the first iteration in the file is the initial Hamiltonian, $N=0$ for
`Ninit=0`. Energies are measured from the ground state of each shell in units of

$$\omega_N = \mathrm{SCALE}(N) = A_\Lambda\thinspace\Lambda^{-(N-1)/2+1-z}\cdot\mathrm{bandrescale},$$

with $A_\Lambda=(1-\Lambda^{-1})/\ln\Lambda$ for discretizations `Z` and `C` and
$A_\Lambda=(1+\Lambda^{-1})/2$ for `Y`. $T_N=\omega_N/\bar\beta$ is the
temperature of the shell in the thermodynamics (`td`). With `substeps=true` the
exponent is $-N/(2N_c)+3/2-z$, where $N_c$ is the number of channels.

### Quantum numbers

Stored quantum numbers are shown as physical labels:

| Stored | Shown | Meaning |
| --- | --- | --- |
| `Q`, `Q1`, `Q2`, `Q3` | $Q$ | charge (relative to half filling in the spinful symmetries) |
| `SS`, `II`, `II1`, `II2`, `JJ` | $S$, $I$, $I_1$, $I_2$, $J$ | SU(2) multiplets, stored as $2j+1$ |
| `SSZ` | $S_z$ | stored as $2S_z$ (in `QSZ4`, `SPZ4` as $2S_z \bmod 4$) |
| `T`, `TZ` | $T$, $T_z$ | orbital angular momentum and projection |
| `P`, `Pa`, `Pb` | $\pm$ | parities |
| `a1`…`ak` | $a_i$ | Dynkin labels of the Sp(2k) bath irrep (`SP2KSU2`, `SP2KSZ`) |

The option *charges relative to ground state* replaces each charge by its difference from
the charge of the shell's ground state. This is the default for `SL` and `SL3`,
whose stored charge $Q=N_{\rm el}-K$ drifts by $-1/2$ per site. In odd shells
with a nearly degenerate ground state the reference sector can alternate.

## Input files

The viewer reads
[`flow.json` and `flow.jsonl`](../../docs/docs/output-formats.md#flowjson-and-flowjsonl).
`dumpflow=N` writes the lowest $N$ multiplets of each iteration (with complete degenerate
groups). The viewer selects the levels in each sector from these, so $N$ must be large enough
for the highest sectors of interest. A few hundred is typical; with `dumpflow=400` the files
have 0.2 to 0.6 MB for 50 iterations.

`nrgflow` lists every directory containing `flow.json` or `annotated.dat`, up to four levels
below the given one. It skips directories whose names begin with a dot, such as `.autotune`;
give such a directory explicitly. Only the files `flow.json`, `flow.jsonl`, `annotated.dat`,
`param`, `data`, `td`, `td-avg.dat`, and `td-avg.json` are accessible, read-only and only from
the same computer. `nrgflow` uses `python3`, or the interpreter in the environment variable
`PYTHON`; PDF export needs matplotlib in this interpreter, otherwise the viewer shows
`render failed`.

**Without the server**, open `web/index.html`, or a standalone page written by
`nrgflow --export-html viewer.html`, and load a directory with *Open
directory…*, or drop the files on the page. PDF export and live reload need
the server; *figure.py* needs the server or the standalone page.

**Without `flow.json`** the viewer reads `annotated.dat` with `param` and `data`. It then
calculates $\omega_N$ from `param`, assigns $N=$ `Ninit` to the first block (`Ninit+1` with
`calc0=false`), and takes `dumpscaled=false` and `dumpEscale` into account. It cannot convert
the energies of `dumpabs=true`, the numbering for `substeps=true` is not verified, the
multiplicities of `SP2K*` are unknown, and the [analysis](#analysis) is limited to stationary
spectra.

**Entanglement spectra.** With `entanglement_flow=N`, `nrg` also writes the levels
$\xi_r-\xi_0$, $\xi_r=-\ln\rho_r$, of the
[reduced density matrices](../../diagnostics/discarded_weight/README.md) to
`entanglement/flow.json` and `entanglement/flow.jsonl`. They are listed as a separate run. They
are not energies, so the analyses of fixed points and Fermi liquids are disabled.

## Viewer controls

- **Parity.** Even $N$ (default), odd $N$, or both.
- **Levels per sector.** The number of lowest multiplets in each sector and
  iteration (default 4); 0 shows all.
- **Max. y.** Levels above this value of the plotted quantity are omitted (default 3).
- **Filter.** A JavaScript expression in the physical quantum numbers (`Q`,
  `S`, `Sz`, `I`, `P`, `dQ`, ...) or the stored ones (`SS`, `SSZ`, ...), for
  example `Q==0 && S<=1` or `Math.abs(Q)==1`.
- **Sectors.** Hide individual sectors. The number in brackets is the
  multiplicity, i.e. the number of states in a multiplet.
- **x axis.** $N$, $T_N$, or $\omega_N$ (logarithmic and decreasing, so the
  flow runs left to right as with $N$). Drag horizontally on the plot to zoom.
  Double-click to reset.
- **y axis.**

  | Choice | Plotted quantity |
  | --- | --- |
  | E / ω_N | $E/\omega_N$ (default) |
  | E (absolute) | $E=(E/\omega_N)\thinspace\omega_N$, in the units of the model parameters (use with log axes) |
  | E + E_0 (total) | $E+E_0$, including the accumulated ground-state energy (needs `flow.jsonl`) |
  | E / E_1 | $E/E_1$, $E_1$ the lowest excitation of the shell; it shows ratios of levels such as $1/8:1/2:5/8:1$ in the two-channel Kondo model |
  | E / E_ref | $E/E_{\rm ref}$ |
  | (E − E_ref) / ω_N | $(E-E_{\rm ref})/\omega_N$ |

  $E_{\rm ref}$ is either the lowest level of a chosen sector in the same
  iteration, or a fixed energy in the units of the model parameters. For
  superconducting runs the default is the fixed energy
  $\Delta=|{\tt bcsgap}|\cdot{\tt bandrescale}$ (from `bcsgap` or `bcsgap1`, or for
  complex gaps from the onsite pairing coefficient of the chain).

- **Colour by** a quantum number (default: the first), the sector, or the parity
  of $N$; **Marker by** another quantum number (default: the second, if any).
  The colors can be changed.
- **Figure.** Size in cm (8.6 cm is one PRB/PRL column), font family and size in points, axis
  labels and title (TeX subset: `$...$`, `_`, `^`, `\mathrm`, `\tilde`, `\hat`, `\bar`, Greek
  letters), and explicit tick lists such as `0 0.5 1`. The plot on screen is the exported
  figure, scaled to fit the window. If the width is empty (default), the figure is as wide as
  the window allows, but at least 8.6 cm, and is exported with this width.
- **Pointing at a level** shows its sector, $N$, $E/\omega_N$, the plotted value, the rank within
  the sector, the multiplicity, and whether the level was kept.
- **live** (only with the server) follows running calculations. Every 2 s it reloads the
  changed `flow.jsonl` files of the displayed runs and searches for new runs, which also join a
  sweep whose pattern they match. Next to the checkbox it shows the last iteration of the
  active run, `(finished)` after the last one, and the time of the last update.

## Comparing runs

*Compare runs* overlays other runs on the flow and Fermi-liquid panels of the
active run. The compared runs are drawn with dashed or dotted lines (one dash
pattern per run) and open markers, in the colors of their sectors; the active
run is solid. The legend gets one line per run, labeled by the
parameters that differ between the runs (model and discretization parameters
first, for example `U=0.01, Lambda=2`; truncation and output parameters such
as `keep` only if nothing else differs), or by a label typed next to the run.
Only runs with the symmetry type and quantum numbers of the active run can be
compared; the settings of the flow view (parity, sectors, filter, scaling)
apply to all. Fixed-point labels and thermodynamics panels refer to the
active run.

## Parameter sweeps

*Parameter sweep* replaces the flow by a figure of quantities against a
parameter, one point per run. The runs are those whose paths match a pattern
(`*` and `?` within a directory name, `**` across directories, for example
`13_siam_sweep/*`). $x$ is an expression in the parameters of the `param` file
(sections `[param]` and `[extra]`, written `p.NAME`, and `pi`); by default the
first model parameter that differs between the runs. Each panel is either

- an expression in the plateau values of the Fermi-liquid fit of each run
  (the variables of the *Analysis* section, for example `TK`, `delta`, `R`,
  `n`) and the parameters, such as `TK/p.Gamma` or `delta-0.5`; runs without
  a plateau are left out of the line; or
- `levels`: the lowest levels of each sector at a fixed iteration $N$ (default:
  the last iteration of the selected parity present in all runs), with the
  selection, scaling and styles of the flow view. This shows how the
  spectrum at one energy scale changes with the parameter, for example level
  crossings at a quantum phase transition.

*CSV* writes the plotted values (one row per run, the lowest level of each
sector for `levels` panels). `figure.json` contains the same table under
`analysis.sweep` and the files of all runs under `run.sweep`. The script
`examples/run.sh` runs a sweep from a file `sweep` that contains the name of a parameter and its
values (example `13_siam_sweep`).

## Thermodynamics

*Thermodynamics → panels below the flow* adds panels with quantities from
`td`. They share the horizontal axis with the flow. With $x=N$, a temperature
is placed at the continuous $N(T)$ obtained by interpolating $\ln T_N$ of the
run, so data at other $z$ falls between the integer $N$. There are three sources of data:

| Data | Source |
| --- | --- |
| td of this run | the run's `td`, minus the `td` of one reference calculation if given |
| z-average of runs | `td` of the listed directories, one per $z$, each minus the reference at the same $z$, averaged |
| tdavg output | `td-avg.dat` with its record `td-avg.json` (`tdavg -c -j`) |

The average is calculated as in `tdavg`: linear interpolation in $T$ on the
union of the temperatures, constant beyond the ends, references subtracted $z$
by $z$. The results agree up to roundoff (test `flowviewer_tdavg`).

*suggest* fills in the sources. The z runs are the directories whose `param`
differs from the run's only in `z` and output options (`dump*`). The reference
is a calculation with `model=CLEAN` and the same `Lambda`, `discretization`,
`bandrescale`, `betabar`, and $z$ values, preferring the closest one in the
directory tree. Paths are relative to the directory given to `nrgflow`.
Without the server, load the directories with *Open directory…*. The viewer
warns when a reference does not cover the temperatures of the input (it would
be extrapolated by its end values).

Each panel plots an expression in the `td` columns, named without
punctuation (`<Sz^2>` → `Sz2`, `<Q^2>` → `Q2`, `S`, `C`, …), `T`, `ln2`,
and `pi`. Examples:

| Expression | Quantity |
| --- | --- |
| `Sz2` | $T\chi/(g\mu_B)^2$ (with $k_B=1$; default panel) |
| `S/ln2` | $S/k_B\ln 2$ (default panel) |
| `Sz2 - Sz*Sz` | $T\chi$ in a magnetic field (`QSZ`) |
| `C` | heat capacity $C/k_B$ |

With a reference, the label carries the subscript "imp". The expression is
evaluated for each $z$ run and each reference before averaging and
subtraction. A nonlinear expression such as `Sz2 - Sz*Sz` therefore gives the
impurity contribution of that quantity, not the expression of the impurity
columns. A `tdavg` output contains only the averaged columns, so the viewer
warns when the expression is not linear in them. Each panel has its own range,
logarithmic scale, ticks, label, and dashed reference lines (for example
`0.125 0.25` for the free-orbital and local-moment values of $T\chi_{\rm imp}$).
*individual z curves* also draws the separate $z$ runs.

## Analysis

The analysis uses the Wilson-chain coefficients $\xi_n,\zeta_n$ stored in `flow.json`. At
iteration $N$ the chain has the sites $f_0,\dots,f_N$. The single-particle Green's function of
$f_0$ in this finite chain is the continued fraction

$$g_{00}^N(\omega)=\cfrac{1}{\omega-\zeta_0-\cfrac{\xi_0^2}{\omega-\zeta_1-\cdots-\cfrac{\xi_{N-1}^2}{\omega-\zeta_N}}}.$$

### Fermi-liquid parameters

*Fermi-liquid parameters* adds panels with the renormalized parameters of
Hewson, Oguri, and Meyer [Eur. Phys. J. B **40**, 177 (2004)]. At each iteration
with a nondegenerate spin-singlet ground state of charge $Q_0$, take the
lowest particle and hole excitations $E_p$ (sector $Q_0+1$, $S=1/2$) and $E_h$
($Q_0-1$, $S=1/2$). They are fitted by a noninteracting resonant level
$\tilde\epsilon_d$ coupled with $\tilde V$ to the same finite chain. Its levels
solve $E-\tilde\epsilon_d-\tilde V^2 g_{00}^N(E)=0$. Requiring the roots
$E_p$ and $-E_h$ gives two linear equations for $\tilde\epsilon_d$ and
$\tilde V^2$. Then

- $\tilde\Delta=\pi\rho_0\tilde V^2$, with $\rho_0=1/(2D)$ the flat-band density
  of states ($D=$ `bandrescale`);
- $\tilde U=(E_{pp}-2E_p)/|\psi_d(E_p)|^4$, with $E_{pp}$ the lowest level in
  ($Q_0+2$, $S=0$). $|\psi_d|^2=[1-\tilde V^2 g_{00}'(E_p)]^{-1}$ is the weight
  of the resonant level in the particle state (first order in $\tilde U$).
  $\tilde U_h$ is the same from the two-hole state; at a Fermi-liquid fixed
  point $\tilde U_h=\tilde U$.

Iterations where $E_p$ or
$-E_h$ is not the lowest level of the fitted model are omitted.

Deep in the Fermi-liquid regime the fit becomes ill-conditioned. $E_p$ and
$E_h$ approach their fixed-point values, with deviations of order
$\omega_N/\tilde\Delta$ that carry the information on $\tilde\Delta$. The
condition number
$\kappa=|\partial\ln\tilde V^2/\partial\ln E_p|+|\partial\ln\tilde V^2/\partial\ln E_h|$
(variable `cond`) grows in proportion to $\tilde\Delta/\omega_N$ (about
$50\thinspace\tilde\Delta/\omega_N$ for `13_siam_sweep/delta0.008`),
and relative errors of the energies, from the truncation of the NRG
(typically $10^{-9}$ to $10^{-7}$), are amplified by $\kappa$. The panels draw
iterations with $\kappa>10^4$ as open symbols without a connecting line and leave
them out of the automatic axis range; compared runs omit them. There the
parameters can drift away from the plateau.

**The parameters are meaningful only where they do not depend on the iteration**, i.e. at the
Fermi-liquid fixed point ($\omega_N\ll T_K$). The plateau consists of the five consecutive
iterations (of the parity whose ground state is a singlet) with the smallest relative spread of
$\tilde\Delta$, optionally within a given range of $N$. Iterations with $\kappa>10^4$ are
included in this search. Dashed red lines show the averages over the plateau. Panel expressions
can use these variables:

| Variable | Quantity |
| --- | --- |
| `eps`, `Delta`, `U`, `Uh` | $\tilde\epsilon_d$, $\tilde\Delta$, $\tilde U$, $\tilde U_h$ (units of the model parameters) |
| `delta` | phase shift $\delta/\pi=1/2-\arctan(\tilde\epsilon_d/\tilde\Delta)/\pi$ |
| `n` | occupancy from the Friedel sum rule, $2\delta/\pi$ (spinful), $\delta/\pi$ (spinless) |
| `rho` | quasiparticle density of states per spin, $\tilde\rho(0)=\tilde\Delta/[\pi(\tilde\epsilon_d^2+\tilde\Delta^2)]$ |
| `u` | $\tilde U/\pi\tilde\Delta$ |
| `R` | Wilson ratio $1+\tilde U\tilde\rho(0)$ |
| `chi` | $\chi_{\rm imp}(0)/(g\mu_B)^2=\tilde\rho(0)[1+\tilde U\tilde\rho(0)]/2$ ($k_B=1$) |
| `TK` | Wilson's Kondo temperature, $\chi_{\rm imp}(0)=(g\mu_B)^2 w/4T_K$, $w=0.4128$ |
| `z` | $\tilde\Delta/\Gamma$, with `Gamma` from `param` |
| `Ep`, `Eh` | $E_p/\omega_N$, $E_h/\omega_N$ |
| `cond` | condition number $\kappa$ of the fit |
| `delta_up`, `delta_dn`, `eps_up`, …, `m` | spin-resolved quantities in `QSZ` (sectors $S_z=\pm1/2$), $m=(\delta_\uparrow-\delta_\downarrow)/2\pi$ |

The fit supports one channel in `QS`, `QSZ`, and `SL` (spinless: no
$\tilde U$). $\tilde\Delta$ assumes a flat band. For other bands $\tilde V^2$
is exact, but $\rho_0$ must be replaced by the actual density of states.
For the Kondo model the resonant level is the quasiparticle resonance that
replaces the screened spin; $\tilde\epsilon_d$ and $\tilde\Delta$ are defined as
for the Anderson model.

Results for the examples ($\Lambda=2$, $z=1$; energies in units of $D$):

| Example | $\delta/\pi$ | $\tilde\Delta$ | $R$ | $T_K$ |
| --- | --- | --- | --- | --- |
| `02_kondo_s12` ($\rho J=0.15$) | 0.5 | $1.293\times10^{-3}$ | 1.9994 | $4.19\times10^{-4}$ |
| `04_siam_ph_lowlambda` ($\Lambda=1.8$) | 0.5 | $2.126\times10^{-5}$ | 1.9990 | $6.90\times10^{-6}$ |
| `05_siam_asym` | 0.4174 | $1.141\times10^{-4}$ | 1.9770 | $4.01\times10^{-5}$ |
| `10_resonant_level` ($U=0$) | 0.25 | $1.000\times10^{-3}=\Gamma$ | – | – |

For `12_siam_thermo` the value of $\chi_{\rm imp}(0)$ from the fit agrees with the $z$-averaged
thermodynamics at $T\approx(2\text{–}3)\times10^{-4}\thinspace T_K$ to
0.1% ([values](examples/12_siam_thermo/README.md)). At lower
temperatures the subtraction of the band contribution in `td` loses precision.

### Fixed points

*Label fixed points* names the fixed point of each iteration and marks the ranges of $N$
on the flow panel. The levels below a limit (*levels below*, default
$2.5\thinspace\omega_N$) are compared with the spectra of these
candidates:

| Label | Impurity part | Bath |
| --- | --- | --- |
| FL | none (screened, or no impurity) | chain with phase shift $\delta$ |
| LM | free spin $S=1/2$ (`LM S=1`: $S=1$) | chain with phase shift $\delta$ |
| FO | free orbital: $S=1/2$ and the two charge states $Q=\pm1$, $S=0$ | chain with phase shift $\delta$ |
| VF | valence fluctuation: $S=1/2$ and one of the charge states | chain with phase shift $\delta$ |

The bath levels at phase shift $\delta$ are the solutions of
$g_{00}^N(\omega)=-\pi\rho_0\cot\delta$. For $\delta=0$ these are the eigenvalues of the chain
$f_0\dots f_N$, and for $\delta=\pi/2$ those of $f_1\dots f_N$, the strong-coupling spectrum.
The many-particle spectrum is constructed in the sectors of the symmetry type, for one channel
in `QS`, `QSZ`, and `SL`. $\delta$ is fitted, and in `QSZ` in a field $\delta_\uparrow$ and
$\delta_\downarrow$ are fitted separately. The match is the rms deviation of the $k$-th levels
of each sector, in units of $\omega_N$. Levels above the cut and missing levels count as lying
at the cut.

An iteration is labeled with the best candidate if the rms deviation is below
0.05. It is also labeled if its spectrum is stationary (rms change from
$N-2$ below 0.05), the deviation is below 0.25, and the deviation is less than
half that of the next candidate. Such approximate labels are marked `~` and
occur where the approach to the fixed point is logarithmic, for example the
local-moment regime of the Kondo model or the residual moment of the
underscreened $S=1$ Kondo model. Other stationary spectra are labeled as follows:

- 2CK: the excitation energies have the ratios $1:4:5:8$ (within 0.15, 0.2, 0.3) of the
  two-channel Kondo model, i.e. the energies $1/8,1/2,5/8,1$ of the conformal field theory in
  units of the finite-size level spacing;
- FP: there are no candidates (other symmetry types, several channels, or no `flow.json`);
- NFL: the deviation from all candidates is above 0.35, and the change from $N-2$ is below 0.02.

A fixed point is shown if at least three consecutive iterations have its label. The
phase shift is that of the best match in this range, modulo $\pi$.

The results box of the section *Analysis* lists the plateau values and the fixed points;
`figure.json` contains them under `analysis`.

## Export and reproducibility

| Button | Output |
| --- | --- |
| SVG | Vector figure, sizes in points. |
| PNG | Image with 300 dpi. |
| PDF | Vector figure made by matplotlib in the `nrgflow` server (fonts embedded as TrueType). |
| figure.json | Viewer settings (`state`), input-file names, sizes, and SHA-256 hashes (including the thermodynamics files, `run.td_files`, the compared runs, `run.compared`, and the runs of a sweep, `run.sweep`), solver version, the results of the analysis, and the plotted data with the ticks, colors, and sizes. |
| figure.py | Saves `BASE.json` and `BASE.py`. `python3 BASE.py` writes `BASE.pdf` with matplotlib; `python3 BASE.py BASE.json -o fig.svg --usetex` selects the format and LaTeX typesetting. |

*Load settings…* (or dropping a `figure.json` on the page) restores the
settings. With the server it also loads the run recorded in the file and the
compared and sweep runs, and reports whether these files have the recorded
hashes. `figure.py`
needs only matplotlib; its function `render()` returns the Figure for further changes
in a script.

## Examples

`examples/` contains inputs for calculations with characteristic fixed
points. Run one with the programs of NRG Ljubljana on `PATH`:

```sh
cd tools/flowviewer/examples
./run.sh 04_siam_ph_lowlambda    # nrginit++ (instantiate for SP2K) and nrg
nrgflow .
```

| Directory | Model | Symmetry | Shows |
| --- | --- | --- | --- |
| `01_band` | conduction band only | QS | free-electron fixed point |
| `02_kondo_s12` | Kondo, $S=1/2$, $\rho J=0.15$ | QS | local moment → strong coupling |
| `03_kondo_s1` | Kondo, $S=1$, one channel | QS | underscreened; residual $S=1/2$, logarithmic approach |
| `04_siam_ph_lowlambda` | SIAM, $U=0.01D$, $U/\pi\Gamma=4$, $\delta=0$, $\Lambda=1.8$ | QS | free orbital → local moment → strong coupling, smooth flow |
| `05_siam_asym` | SIAM, $\epsilon_d=-0.002D$, $U=0.01D$ | QS | free orbital → Fermi liquid with $\delta=0.42\pi$, no particle-hole symmetry |
| `06_siam_field` | SIAM in a local field $B=10^{-4}D>T_K$ | QSZ | polarized Fermi liquid |
| `07_sc_kondo` | Kondo in a BCS superconductor, $\Delta=10^{-4}D<T_K$ | SPSU2 | screened singlet ground state, gapped flow |
| `08_sc_siam` | SIAM in a BCS superconductor, $\Delta=10^{-3}D\gg T_K$ | SPSU2 | doublet ground state, subgap state |
| `09_kondo_2ch` | two-channel Kondo, $S=1/2$, equal couplings, $\Lambda=3$ | QSLR | non-Fermi-liquid fixed point, $E/E_1$ ratios $1:4:5:8$ |
| `10_resonant_level` | spinless resonant level, $\epsilon_d=\Gamma$ | SL | phase shift $\pi/4$ |
| `11_sp2k_spin1_3ch` | $S=1$ Kondo, three equivalent channels | SP2KSU2 | overscreened non-Fermi liquid, Sp(6) labels |
| `12_siam_thermo` | SIAM as `04`, $\Lambda=2$, $z=1/4,1/2,3/4,1$, with band reference | QS | $T\chi_{\rm imp}$ and $S_{\rm imp}$ through the three fixed points |
| `13_siam_sweep` | SIAM, $U/\pi\Gamma=4$, 15 level energies $-1.7U\le\epsilon_d\le0.7U$ | QS | parameter sweep of $\delta$, $n$, $T_K$, $R$; comparison of runs |

Each directory has a `README.md` with the physics, the results of the
analysis, and a figure (`figure.png`). The figures are made from the viewer
settings in `figure-settings.json` (the state of `figure.json`, plus `run`, the
run directory) by

```sh
./figures.sh [CASE...]    # node and python3 with matplotlib; after ./run.sh CASE
```

which runs `test/headless.js` and `python/flowfigure.py`.

`12_siam_thermo` contains `zvalues`, so `run.sh` runs `param` in `z<value>/`
and the reference `ref.param` in `ref/z<value>/` for each $z$. It then
averages with `tdavg -c -j` into `td-avg.dat` and `td-avg.json`. If you switch on the
thermodynamics panels for any of the `z` runs, the average and the
references are selected automatically. `13_siam_sweep` contains `sweep` (`delta` and its
values), so `run.sh` runs `param` in `delta<value>/` for each value.

The calculations take from seconds to a few minutes on a laptop.

## Tests

`ctest -L flowviewer` runs:

- `flowviewer_dumpflow`: runs `nrg` and checks `flow.json`/`flow.jsonl`
  against `annotated.dat`, the log, and $\mathrm{SCALE}(N)$. It also checks
  that they do not depend on the options for `annotated.dat`.
- `flowviewer_model`: the JavaScript functions (Node.js, `node test/test_model.js`),
  including the Wilson-chain routines against dense diagonalization, the comparison
  of runs, and sweeps.
- `flowviewer_analysis`: runs small calculations with `nrginit++` and `nrg`
  and checks the analysis against exact limits:
  - at $U=0$ (spinless and spinful) the fit returns the bare $\epsilon_d$ and
    $\Gamma$ to $10^{-9}$ at iterations before the first truncation, and to
    $10^{-2}$ after it, with $E_{pp}=2E_p$;
  - at particle-hole symmetry, $\delta=\pi/2$, $\tilde\epsilon_d=0$,
    $\tilde U_h=\tilde U$, and $1.9<R<2$;
  - away from it, the Friedel sum rule $2\delta/\pi=\langle n_d\rangle$ holds
    to $3\times10^{-3}$;
  - the fixed points follow in the order FO, LM (as the closest
    candidate), strong coupling.
- `flowviewer_tdavg`: runs `tdavg -c -j` on the `tdavg` regression input,
  checks the hashes and block summary in `td-avg.json`, and compares
  `td-avg.dat` with the average calculated by the viewer.
- `flowviewer_python`: the search for runs, the restriction to the files listed above, and the
  standalone page of `nrgflow`, and drawing with matplotlib of a figure made by
  `test/headless.js` (skipped without matplotlib).

`flowviewer_model`, `flowviewer_analysis` and `flowviewer_tdavg` need Node.js. They exist only
if CMake finds `node` when the build is configured, and only then does `flowviewer_python`
draw the figure. Select another Node.js with `-DNODE_EXECUTABLE=/path/to/node`. A host that
runs the tests may lack the Node.js that CMake found, for example another node of a cluster
that uses the same build directory. CTest then reports the three tests as skipped, and
`flowviewer_python` does not draw the figure.

`node test/headless.js DIR out.json [settings.json [ROOT]]` builds
`figure.json` for a run without a browser, and `python3 python/flowfigure.py
out.json` draws it. Paths in the settings (thermodynamics sources, compared
runs, the sweep pattern) are relative to `ROOT` (default: the parent of
`DIR`). With `view.sweep.show` it builds the sweep figure. An empty width means 8.6 cm.

## Code layout

| Path | Content |
| --- | --- |
| `web/js/qn.js` | meaning of the quantum numbers of the symmetry types |
| `web/js/parse.js` | parsers for `flow.jsonl`, `annotated.dat`, `param`, the `data` header, `td` |
| `web/js/model.js` | runs, $\omega_N$, scalings, level selection, colors |
| `web/js/td.js` | thermodynamics: z-averaging, reference subtraction, z groups, panel expressions |
| `web/js/analysis.js` | Wilson-chain Green's function, Fermi-liquid fit, fixed-point spectra and identification |
| `web/js/plot.js` | axes, ticks, TeX subset, SVG output |
| `web/js/sweep.js` | parameter sweeps: run parameters, expressions, sweep figure |
| `web/js/figure.js` | viewer state → figure description |
| `web/js/app.js` | user interface |
| `python/nrgflow.py` | local server, search for runs, PDF export, standalone page |
| `python/flowfigure.py` | drawing of `figure.json` with matplotlib (also the exported `figure.py`) |
