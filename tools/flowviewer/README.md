# RG flow viewer

A browser application for NRG Ljubljana energy flows: the many-particle levels
$E/\omega_N$ of the Wilson-chain Hamiltonian $H_N$ as functions of the iteration
number $N$, resolved by symmetry sector. It reads the `flow.json`/`flow.jsonl`
files written by `nrg` with `dumpflow>0`, or legacy `annotated.dat` together
with `param` and `data`. The viewer runs offline. Exported figures are
reproducible: `figure.json` records the settings and SHA-256 hashes of the input
files, and a generated matplotlib script renders it.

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

Every directory (up to four levels deep) containing `flow.json` or
`annotated.dat` appears in the run selector. Only `flow.json`, `flow.jsonl`,
`annotated.dat`, `param`, `data`, `td`, `td-avg.dat`, and `td-avg.json` are
served, read-only and only on the local interface. From the source tree, use
`python3 tools/flowviewer/python/nrgflow.py`.

Without the server, open `web/index.html` (or a standalone page written by
`nrgflow --export-html viewer.html`) and load a directory with *Open
directory…*, or drop the files on the page. PDF export and live reload need
the server. The `figure.py` download also needs the server or the standalone
page.

`dumpflow=N` writes the lowest $N$ multiplets of each iteration (complete
degeneracy groups). The viewer selects the levels per sector afterwards, so
choose $N$ large enough for the highest sectors of interest. A few hundred is
typical, giving files of about 100 kB per 50 iterations. The format is
described in `docs/docs/output-formats.md`.

With `entanglement_flow=N`, `nrg` also writes the entanglement spectra
$-\ln\rho_r$ of the reduced density matrices of the discarded-weight sweep
to `entanglement/flow.json`/`flow.jsonl`. The viewer lists this directory as
a separate run, labelled as an entanglement spectrum. The levels are
$\xi_r-\xi_0$ rather than $E/\omega_N$, so the fixed-point and Fermi-liquid
analyses are disabled for it. See `diagnostics/discarded_weight/README.md`.

## Iteration numbering and energy scale

$N$ is the iteration number printed in the log (`Iteration N/Nmax`). With the
default `calc0=true` the first record is the initial Hamiltonian, $N=0$ for
`Ninit=0`. Energies are measured from the ground state of each shell in units of

$$\omega_N = \mathrm{SCALE}(N) = A_\Lambda\thinspace\Lambda^{-(N-1)/2+1-z}\cdot\mathrm{bandrescale},$$

with $A_\Lambda=(1-\Lambda^{-1})/\ln\Lambda$ for discretizations `Z` and `C` and
$A_\Lambda=(1+\Lambda^{-1})/2$ for `Y`. $T_N=\omega_N/\bar\beta$ is the
temperature of the shell in the thermodynamics (`td`). For legacy
`annotated.dat` the viewer computes $\omega_N$ from `param`, assigns
$N=$ `Ninit` to the first block (`Ninit+1` with `calc0=false`), and undoes
`dumpscaled=false` and `dumpEscale`. It cannot undo `dumpabs=true`. Use
`dumpflow` for interleaved (`substeps`) runs.

## Quantum numbers

Stored quantum numbers are shown as physical labels:

| Stored | Shown | Meaning |
| --- | --- | --- |
| `Q`, `Q1`, `Q2`, `Q3` | $Q$ | charge (relative to half filling in the spinful symmetries) |
| `SS`, `II`, `II1`, `II2`, `JJ` | $S$, $I$, $I_1$, $I_2$, $J$ | SU(2) multiplets, stored as $2j+1$ |
| `SSZ` | $S_z$ | stored as $2S_z$ (in `QSZ4`, `SPZ4` as $2S_z \bmod 4$) |
| `T`, `TZ` | $T$, $T_z$ | orbital angular momentum and projection |
| `P`, `Pa`, `Pb` | $\pm$ | parities |
| `a1`…`ak` | $a_i$ | Dynkin labels of the Sp(2k) bath irrep (`SP2KSU2`, `SP2KSZ`) |

*Charges relative to ground state* replaces each charge by its difference from
the charge of the shell's ground state. This is the default for `SL` and `SL3`,
whose stored charge $Q=N_{\rm el}-K$ drifts by $-1/2$ per site. In odd shells
with a nearly degenerate ground state the reference sector can alternate.

The sector multiplicity (number of states in a multiplet) is taken from
`flow.jsonl`. For legacy input it is the product of the SU(2) dimensions,
times $2T+1$ in `QST`; it is unknown for `SP2K*`.

## Viewer controls

- **Parity.** Even and odd $N$ have different fixed-point spectra. The default
  shows even $N$ only.
- **Levels per sector.** The number of lowest multiplets in each sector and
  iteration; 0 shows all available.
- **Max. y.** Levels above this value of the plotted quantity are omitted.
- **Filter.** A JavaScript expression in the physical quantum numbers (`Q`,
  `S`, `Sz`, `I`, `P`, `dQ`, ...) or the stored ones (`SS`, `SSZ`, ...), for
  example `Q==0 && S<=1` or `Math.abs(Q)==1`.
- **Sectors.** Checkboxes hide individual sectors. The bracket gives the
  multiplicity.
- **x axis.** $N$, $T_N$, or $\omega_N$ (logarithmic and decreasing, so the
  flow runs left to right as with $N$). Drag horizontally on the plot to zoom.
  Double-click to reset.
- **y axis.**

  | Choice | Plotted quantity |
  | --- | --- |
  | E / ω_N | $E/\omega_N$ (default) |
  | E (absolute) | $E=(E/\omega_N)\thinspace\omega_N$, in the units of the model parameters (use with log axes) |
  | E + E_0 (total) | $E+E_0$, including the accumulated ground-state energy (needs `flow.jsonl`) |
  | E / E_1 | $E/E_1$, $E_1$ the lowest excitation of the shell; fixed-point ratios such as $1/8:1/2:5/8:1$ of the two-channel Kondo model appear directly |
  | E / E_ref | $E/E_{\rm ref}$ |
  | (E − E_ref) / ω_N | $(E-E_{\rm ref})/\omega_N$ |

  $E_{\rm ref}$ is either the lowest level of a chosen sector in the same
  iteration, or a fixed energy in the units of the model parameters. For
  superconducting runs the default is the fixed energy
  $\Delta=|{\tt bcsgap}|\cdot{\tt bandrescale}$ (from `bcsgap` or `bcsgap1`, or for
  complex gaps from the on-site pairing coefficient of the chain). $E/\Delta$
  on a logarithmic axis shows the subgap states and the continuum edge at 1.

- **Colour by** a quantum number (default: the first), the sector, or the parity
  of $N$; **marker by** another quantum number (default: the second, if any).
  Levels are drawn as lines with markers by default. Colours can be changed per
  class. Lines join the $k$-th level of a sector across iterations of the same
  parity.
- **Figure.** Size in cm (8.6 cm is one PRB/PRL column; an empty width, the
  default, makes the figure as wide as the window allows at the scale at which
  its height fits, but at least 8.6 cm; the exported figure has that width, and
  headless rendering of such settings uses 8.6 cm), font family and size
  in points, axis labels and title (TeX subset: `$...$`, `_`, `^`, `\mathrm`,
  `\tilde`, `\hat`, `\bar`, Greek letters), and explicit tick lists such as `0 0.5 1`. The plot on
  screen is the exported figure, scaled to fit the window.
- **Hover** shows sector, $N$, $E/\omega_N$, the plotted value, the rank within
  the sector, the multiplicity, and whether the level was kept.
- **live** (server mode) follows running calculations. Every 2 s it reloads the
  `flow.jsonl` files that changed (size or modification time) of the displayed
  runs: the active run, the compared runs, or the runs of a sweep. It also
  rescans the served directory, so that runs started later appear in the
  lists and join a sweep whose pattern they match. Next to the checkbox it
  shows the last iteration of the active run, `(finished)` after the last
  one, and the time of the last update. An incomplete last line of
  `flow.jsonl` is ignored.

## Comparing runs

*Compare runs* overlays other runs on the flow and Fermi-liquid panels of the
active run. The compared runs are drawn with dashed or dotted lines (one dash
pattern per run) and open markers, in the colours of their sectors; the active
run is solid on top. The legend gets one line per run, labelled by the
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
`analysis.sweep` and the files of all runs under `run.sweep`. A sweep is set up
with `examples/run.sh` from a file `sweep` that holds a parameter name and its
values (example `13_siam_sweep`).

## Thermodynamics

*Thermodynamics → panels below the flow* adds panels with quantities from
`td`. They share the horizontal axis with the flow. With $x=N$, a temperature
is placed at the continuous $N(T)$ obtained by interpolating $\ln T_N$ of the
run's records, so data at other $z$ falls between the integer $N$. The data
can come from three sources:

| Data | Source |
| --- | --- |
| td of this run | the run's `td`, minus the `td` of one reference calculation if given |
| z-average of runs | `td` of the listed directories, one per $z$, each minus the reference at the same $z$, averaged |
| tdavg output | `td-avg.dat` with its record `td-avg.json` (`tdavg -c -j`) |

The z-average is the algorithm of `tdavg`: linear interpolation in $T$ on the
union of the temperatures, constant beyond the ends, references subtracted $z$
by $z$. The two agree to rounding (test `flowviewer_tdavg`).

*suggest* fills in the sources. The z runs are the directories whose `param`
differs from the run's only in `z` and output options (`dump*`). The reference
is a calculation with `model=CLEAN` and the same `Lambda`, `discretization`,
`bandrescale`, `betabar`, and $z$ values, preferring the closest one in the
directory tree. Paths are relative to the directory served by `nrgflow`.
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
*individual z curves* draws the separate $z$ runs over the average. Switching
the panels on makes the figure taller, and switching them off restores the
height.

## Analysis

The analysis uses the Wilson-chain coefficients $\xi_n,\zeta_n$ stored in
`flow.json`, so it needs `dumpflow` output. The record of iteration $N$
contains the chain sites $f_0,\dots,f_N$. The single-particle Green's function
of $f_0$ in this finite chain is the continued fraction

$$g_{00}^N(\omega)=\cfrac{1}{\omega-\zeta_0-\cfrac{\xi_0^2}{\omega-\zeta_1-\cdots-\cfrac{\xi_{N-1}^2}{\omega-\zeta_N}}}.$$

### Fermi-liquid parameters

*Fermi-liquid parameters* adds panels with the renormalized parameters of
Hewson, Oguri, and Meyer [Eur. Phys. J. B **40**, 177 (2004)]. In each record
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

The fit is checked by recomputing the lowest roots. Records where $E_p$ or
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
records with $\kappa>10^4$ as open symbols without a connecting line and leave
them out of the automatic axis range. Compared runs omit them. In these
records the parameters may drift away from the plateau; the plateau search
uses all records and selects the flattest window. The parameters
are meaningful where they are independent of $N$, that is at the Fermi-liquid
fixed point ($\omega_N\ll T_K$). The viewer finds the plateau as the
five consecutive records (of the parity whose ground state is a singlet) with
the smallest relative spread of $\tilde\Delta$, optionally within a given
$N$ range. It draws the averages over the plateau as dashed red lines. Panel
expressions can use these variables:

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

Results for the examples ($\Lambda=2$, $z=1$):

| Example | $\delta/\pi$ | $\tilde\Delta$ | $R$ | $T_K$ |
| --- | --- | --- | --- | --- |
| `02_kondo_s12` ($\rho J=0.15$) | 0.5 | $1.293\times10^{-3}$ | 1.9994 | $4.19\times10^{-4}$ |
| `04_siam_ph_lowlambda` ($\Lambda=1.8$) | 0.5 | $2.126\times10^{-5}$ | 1.9990 | $6.90\times10^{-6}$ |
| `05_siam_asym` | 0.4174 | $1.141\times10^{-4}$ | 1.9770 | $4.01\times10^{-5}$ |
| `10_resonant_level` ($U=0$) | 0.25 | $1.000\times10^{-3}=\Gamma$ | – | – |

For the parameters of `12_siam_thermo` the fit gives
$\chi_{\rm imp}(0)=1.4963\times10^4$. The $z$-averaged thermodynamics give
$\langle S_z^2\rangle_{\rm imp}/T=1.4973\times10^4$ to $1.4983\times10^4$ at
$T\approx(2\text{–}3)\times10^{-4}\thinspace T_K$, an agreement to 0.1%. At lower
temperatures the subtraction of the band contribution in `td` loses precision.

### Fixed points

*Label fixed points* names the fixed point of each record and marks the $N$
ranges on the flow panel. The low-lying levels (below `levels below`, default
$2.5\thinspace\omega_N$) are compared with spectra built from the fixed-point
candidates:

| Label | Impurity part | Bath |
| --- | --- | --- |
| FL | none (screened, or no impurity) | chain with phase shift $\delta$ |
| LM | free spin $S=1/2$ (`LM S=1`: $S=1$) | chain with phase shift $\delta$ |
| FO | free orbital: $S=1/2$ and the two charge states $Q=\pm1$, $S=0$ | chain with phase shift $\delta$ |
| VF | valence fluctuation: $S=1/2$ and one of the charge states | chain with phase shift $\delta$ |

The bath levels at phase shift $\delta$ are the solutions of
$g_{00}^N(\omega)=-\pi\rho_0\cot\delta$. For $\delta=0$ these are the eigenvalues
of the chain $f_0\dots f_N$, and for $\delta=\pi/2$ those of $f_1\dots f_N$, the
strong-coupling spectrum. The many-particle spectrum is built in the sectors
of the symmetry type (`QS`, `QSZ`, `SL`). $\delta$ is fitted, and in `QSZ` in a
field $\delta_\uparrow$ and $\delta_\downarrow$ are fitted separately. The match is
the rms deviation of the $k$-th levels of each sector, in units of $\omega_N$.
Levels above the cut and missing levels count as lying at the cut.

A record is labelled with the best candidate when the rms deviation is below
0.05. It is also labelled when its spectrum is stationary (rms change from
$N-2$ below 0.05), the deviation is below 0.25, and the deviation is less than
half that of the next candidate. Such approximate labels are marked `~` and
occur where the approach to the fixed point is logarithmic, for example the
local-moment regime of the Kondo model or the residual moment of the
underscreened $S=1$ Kondo model. A stationary spectrum far from all candidates
is labelled NFL. The two-channel Kondo pattern of excitation energies
$1:4:5:8$ is labelled 2CK. These are the energies $1/8,1/2,5/8,1$ of the
conformal field theory, in units of the finite-size level spacing. In symmetry types without candidates, stationary spectra are
labelled FP. Only runs of at least three consecutive records are shown. The
reported phase shifts are those of the best-matching record of each run,
modulo $\pi$.

The examples give FL $\delta=0$ (`01`); ~LM → FL $\delta=\pi/2$ (`02`); ~LM
$\delta=\pi/2$ (`03`, underscreened); ~FO → ~LM → FL $\delta=\pi/2$ (`04`); FO
→ FL $\delta=0.42\pi$ (`05`); FO → FL $\delta_\uparrow=0.13\pi$,
$\delta_\downarrow=0.87\pi$ (`06`, agreeing with the spin-resolved fit); 2CK
(`09`); FO → FL $\delta=\pi/4$ (`10`).

The *Analysis* results box lists the plateau values and the fixed points.
`figure.json` records them under `analysis`.

## Export and reproducibility

| Button | Output |
| --- | --- |
| SVG | Vector figure, sizes in points. |
| PNG | 300 dpi raster. |
| PDF | Rendered by matplotlib in the `nrgflow` server (fonts embedded as TrueType). |
| figure.json | Viewer settings (`state`), input-file names, sizes, and SHA-256 hashes (including the thermodynamics files, `run.td_files`, the compared runs, `run.compared`, and the runs of a sweep, `run.sweep`), solver version, the analysis results, and the resolved figure (data coordinates, ticks, colours, sizes). |
| figure.py | Saves `BASE.json` and `BASE.py`. `python3 BASE.py` writes `BASE.pdf` with matplotlib; `python3 BASE.py BASE.json -o fig.svg --usetex` selects the format and LaTeX typesetting. |

*Load settings…* (or dropping a `figure.json` on the page) restores the
settings. In server mode it also loads the run recorded in the file and the
compared and sweep runs. It then reports whether the loaded inputs match the
recorded hashes. `figure.py`
imports only matplotlib, and `render()` returns the Figure for further editing
in a script.

## Examples

`examples/` contains inputs for calculations that show characteristic fixed
points. Run one with the solver tools on `PATH`:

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
| `05_siam_asym` | SIAM, $\epsilon_d=-0.002D$, $U=0.01D$ | QS | the same away from particle-hole symmetry |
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

which runs `test/headless.js` and `python/flowfigure.py`. The same settings
can be loaded in the viewer with *Load settings…*.

`12_siam_thermo` contains `zvalues`, so `run.sh` runs `param` in `z<value>/`
and the reference `ref.param` in `ref/z<value>/` for each $z$. It then
averages with `tdavg -c -j` into `td-avg.dat` and `td-avg.json`. Showing the
thermodynamics panels for any of the `z` runs selects the z-average and the
references automatically. `13_siam_sweep` contains `sweep` (`delta` and its
values), so `run.sh` runs `param` in `delta<value>/` for each value.

The calculations take from seconds to a few minutes on a laptop. Their solver
outputs are not tracked by git.

## Tests

`ctest -L flowviewer` runs:

- `flowviewer_dumpflow`: runs `nrg` and checks `flow.json`/`flow.jsonl`
  against `annotated.dat`, the log, and $\mathrm{SCALE}(N)$. It also checks
  that the records do not depend on the `annotated.dat` reporting options.
- `flowviewer_model`: the JavaScript model (Node.js); `node test/test_model.js`.
  Among others: the Wilson-chain routines against dense diagonalization, run
  comparison (dash patterns, labels, symmetry check), and sweeps (x
  expressions, plateau values, levels at fixed $N$, the table).
- `flowviewer_analysis`: runs small calculations with `nrginit++` and `nrg`
  and checks the analysis against exact limits:
  - at $U=0$ (spinless and spinful) the fit returns the bare $\epsilon_d$ and
    $\Gamma$ to $10^{-9}$ in records before the first truncation, and to
    $10^{-2}$ after it, with $E_{pp}=2E_p$;
  - at particle-hole symmetry, $\delta=\pi/2$, $\tilde\epsilon_d=0$,
    $\tilde U_h=\tilde U$, and $1.9<R<2$;
  - away from it, the Friedel sum rule $2\delta/\pi=\langle n_d\rangle$ holds
    to $3\times10^{-3}$;
  - the fixed points come out in the order FO, then LM as the closest
    candidate, then strong coupling.
- `flowviewer_tdavg`: runs `tdavg -c -j` on the `tdavg` regression input,
  checks the hashes and block summary in `td-avg.json`, and compares
  `td-avg.dat` with the viewer's own averaging.
- `flowviewer_python`: run discovery, file confinement, and the standalone
  page of `nrgflow`, and matplotlib rendering of a figure built by
  `test/headless.js` (skipped without matplotlib).

`node test/headless.js DIR out.json [settings.json [ROOT]]` builds
`figure.json` for a run without a browser, and `python3 python/flowfigure.py
out.json` renders it. Paths in the settings (thermodynamics sources, compared
runs, the sweep pattern) are relative to `ROOT` (default: the parent of
`DIR`). With `view.sweep.show` it builds the sweep figure.

## Code layout

| Path | Content |
| --- | --- |
| `web/js/qn.js` | quantum-number semantics of the symmetry types |
| `web/js/parse.js` | parsers for `flow.jsonl`, `annotated.dat`, `param`, the `data` header, `td` |
| `web/js/model.js` | runs, $\omega_N$, scalings, level selection, colour classes |
| `web/js/td.js` | thermodynamics: z-averaging, reference subtraction, z groups, panel expressions |
| `web/js/analysis.js` | Wilson-chain Green's function, Fermi-liquid fit, fixed-point spectra and identification |
| `web/js/plot.js` | resolved figure description, ticks, TeX subset, SVG renderer |
| `web/js/sweep.js` | parameter sweeps: run parameters, expressions, sweep figure |
| `web/js/figure.js` | viewer state → figure description |
| `web/js/app.js` | user interface |
| `python/nrgflow.py` | local server, run discovery, PDF rendering, standalone page |
| `python/flowfigure.py` | matplotlib renderer of `figure.json` (also the exported `figure.py`) |

The JavaScript files are plain scripts without a build step and also load in
Node.js for testing.
