# Boundary conformal spectra of the spin Kondo model

`nrg-bcft` predicts the symmetry-resolved strip spectrum and local boundary
operators of a spin $S$ coupled to $k$ equivalent metallic channels. It
matches Wilson spectra to the predicted multiplets, fits the approach to the
fixed point, and produces vector figures and LaTeX tables. It assumes
isotropic antiferromagnetic exchange, particle–hole symmetry and zero field.
The [pseudogap fixed points](sp2k-pseudogap.md) and an impurity coupled to the
symplectic rather than the spin current have different boundary theories.

## Installation and example

From the repository root, install the standalone Python package in a virtual
environment (Python 3.10 or later):

```sh
python3 -m venv .venv-bcft
. .venv-bcft/bin/activate
python -m pip install ./tools/bcft
nrg-bcft towers --channels 2 --spin 1/2 --parity both --grade 3
nrg-bcft operators --channels 5 --spin 1 --grade 2
```

Both commands write TSV to standard output. To compare with an actual run,
put this `param` in a fresh calculation directory:

```ini
[param]
symtype=SP2KSU2
band=flat
Lambda=2
z=1
discretization=Y
Nmax=79
keep=2000
keepenergy=6
calc0=true
dumpgroups=false
dumpannotated=120
dumpprecision=17
diag=dsyev

[extra]
channels=2
spin=1/2
jz=0.4
```

With `instantiate` and `nrg` from a build with `SYM_MORE=ON` on `PATH`, run:

```sh
instantiate --sp2k-kondo
nrg
nrg-bcft analyze . --max-gap 1.5 --output analysis
nrg-bcft report analysis --format pdf,svg,tex
```

The first excited multiplet is a spin singlet in the fundamental of Sp(4).
Its predicted gap is $1/8$ on both parities. The measured gaps in this run
were 0.12707 on shell 78 (79 sites) and 0.12565 on shell 79 (80 sites).
The fixed-power extrapolations were 0.12707 and 0.12565, respectively:
the flow is stationary to this precision, but finite discretization and
truncation still shift the two spectra differently.

## Towers, descendants and boundary operators

The spin and bath current algebras are $\mathrm{SU}(2)_k$ and
$\mathrm{Sp}(2k)_1$. The spin primary has $j=0,1/2,\ldots,k/2$; the bath
primary is $\omega_a$, $0\le a\le k$, with $\omega_0$ the identity.
Their combined conformal weight is

$$
h_{j,a}=\frac{j(j+1)}{k+2}+\frac{a(2k+2-a)}{4(k+2)}.
$$

A strip of even bath length starts with the free pairing $2j=a$; at odd
length it starts with $2j=k-a$. The shell number $n$ counts sites beyond
site zero, so the parity in the output is that of $n+1$. Single fusion
acts on the spin sector at one end. The allowed spins run in unit steps from
$\lvert j-S\rvert$ through $\min(j+S,k-j-S)$ for $2S\le k$. Exact screening
interchanges the free gluing rules. For $2S>k$, fuse with $k/2$ and tensor
the result with the unscreened spin $S-k/2$ at each impurity end.

For each factor the program evaluates the affine Weyl–Kac character through
`--grade` (default 3). The signed coroot translations in the numerator
subtract affine nulls. The denominator counts the negative current modes,
and finite Weyl alternation resolves each grade into ordinary multiplets.
For example, the would-be grade-one spin $k/2+1$ descendant of the
maximal-spin primary cancels. All grades, multiplicities and conformal
weights are computed with integer or rational arithmetic. The cost grows
with both rank and grade.

`towers --fusion free|single|double` lists strips with zero, one or two
impurity ends. `operators` uses the **double-fused, untwisted** strip:
its absolute weights $x$ are dimensions of boundary fields. Use the
**single-fused** gaps $h-h_0$ for an ordinary NRG energy flow.
`primary_2j,primary_a` label the parent; `spin2,dynkin` label the actual
finite multiplet at a given total current grade. `copies` counts repeated
multiplets; `states_per_copy` includes magnetic and bath degeneracy.

For example, at $k=5$, $S=1$, the double fusion gives:

| Perturbation | $x$ | Symmetry |
| --- | ---: | --- |
| Magnetic field | $2/7$ | Spin vector |
| Spin anisotropy | $6/7$ | Spin quadrupole |
| Channel anisotropy / pairing | $5/7$ | Spin singlet, bath $\omega_2$ |
| Potential scattering | $1$ | Component of the bath current |
| Leading invariant irrelevant field | $9/7$ | Spin and bath singlet |

Classification uses $x<1$, $x=1$ or $x>1$; the identity is listed separately.
An odd fermion field cannot appear by itself in a parity-preserving Hamiltonian.
`full_symmetry` identifies spin and bath singlets. `leading_irrelevant` marks
the lowest such fields above one, when their grade is resolved completely.
For underscreening the residual ferromagnetic exchange is marginally
irrelevant and gives logarithms before power corrections become important.
The spectrum gives allowed fields, not microscopic amplitudes or the beta
function of an arbitrary marginal perturbation. See [Affleck's BCFT
review](https://arxiv.org/abs/cond-mat/9512099) and the [boundary-operator
matrix-element checks](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/SP2K_BOUNDARY.md).

## Numerical inputs and assignments

- **Native Ljubljana:** supply the calculation directory containing `param`,
  `data` and `annotated.dat`. Both grouped and ungrouped rows are accepted.
  Use the conventional spin Kondo initializer, `Ninit=0`, `dumpabs=false`
  and complete shells. Hoppings and the seed energy unit are read from
  `data`. Supply `--spin 0` for a bath-only reference.
- **Labelled TSV:** supply `case.json` and `ljubljana.tsv`, or give the path
  of another TSV in that directory. The QSpace-Kondo columns are `shell`,
  `energy` (shell units), `degeneracy`, `2S` or `2Sz`, and `a1` through `ak`.
  The case supplies `channels`, `shells`, `lambda_`, `seed_scale`, physical
  `hoppings`, `jz`, `jperp` and `anisotropy`; `spin` defaults to 1 in the
  historical format. For isotropic projection-resolved inputs the code
  recovers spin multiplets from differences of adjacent weight counts at
  the same energy and bath irrep. `--spin-tolerance` controls clustering
  in shell units. Incomplete spin multiplets are rejected.

The strip energy unit $\gamma_n$ is determined from the corresponding free
Wilson hopping matrix, independently of the interacting gaps: the first
positive pole is $\gamma_n/2$ for an even free chain and $\gamma_n$ for an
odd one. In the underscreened convention the free reference starts at
site one. Shells without a positive pole do not enter the analysis.

Within each finite irrep, `analyze` maximizes the number of matches within
`--tolerance` (default 0.15 in strip units), then minimizes the sum of squared
residuals. A theoretical copy can be used only once. `--max-gap` sets the
comparison ceiling and must be below the first omitted ground-tower grade.
Only predictions within tolerance of the recorded energy range are compared.

`matches.tsv` distinguishes matched levels, unresolved copies at the same
weight (`shared`), competing energy assignments (`ambiguous`), measured
levels without a match, and predicted levels missing within the window.
`parents` lists `primary_2j,primary_a,grade:copies`. Exact degeneracy does
not identify eigenvectors with individual parent towers. `coverage.tsv`
records the energy scale, highest recorded excitation and number of numerical
multiplets for each shell.

## Extrapolation and figures

`--window 8` takes the last eight **consecutive shells of each parity** for
which an assignment is unambiguous. The fit must reach the final shell of
that parity. A repeated level enters as a centroid only if all its predicted
copies are present. Missing or ambiguous groups do not yield an extrapolation.

With $D_n=D_0\Lambda^{-n/2}$ the overscreened fits use
$g_n=g_\ast+A D_n^\Delta$, optionally adding $B D_n^{2\Delta}$, with
$\Delta=2/(k+2)$. The Fermi-liquid comparison uses $\Delta=1$. A separate
free-exponent fit is reported only for a resolved monotone trace and a
well-conditioned solution inside $0.005<\Delta<4$. A particular level need not couple
to the leading irrelevant field. The underscreened fit instead uses
$g_\ast+A/\ln(D_0/D_n)$ with a fixed log origin. `fits.tsv` gives the
gap intercept, the weight obtained by adding the exact ground weight,
the rms residual, and the intercept shift when moving the window back by
two same-parity points. These shifts are sensitivity checks, not statistical
error bars. A shell extrapolation at fixed $\Lambda$ retains the mesh bias.

Pass `--compare RUN2 RUN3` to analyze other meshes or cutoffs of the same
model. `comparisons.tsv` lists intercept shifts for like assignments and
fit models. The primary run supplies `flow.pdf` / `flow.svg` (parities,
matched low branches and their residuals) and `towers.pdf` / `towers.svg`
(grade multiplicities by parent). Include `levels.tex`, `operators.tex` and
`fits.tex` using the `booktabs` and `longtable` packages. `analysis.json`
contains the exact theory and all numerical results; `report` renders it
without rerunning a solver or changing any assignments.
