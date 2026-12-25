# Boundary conformal spectra of the spin Kondo model

`nrg-bcft` predicts the finite-size spectrum on a strip and the local boundary
operators for a spin $S$ coupled to $k$ equivalent metallic channels, using boundary conformal field theory (BCFT). It
compares the energy levels of an NRG calculation with the predicted multiplets, fits the approach to the
fixed point, and writes figures and LaTeX tables. Use it to identify the fixed point of a
[symplectic Kondo calculation](howto-multichannel.md#kondo-model-with-symplectic-symmetry) and to find which perturbations are relevant there.
It assumes isotropic antiferromagnetic exchange, a flat band, particle-hole symmetry and zero field.
The [pseudogap fixed points](sp2k-pseudogap.md) and an impurity coupled to the
symplectic current of the bath, instead of its spin current, have different boundary theories.

## Installation and example

From the repository root, install the Python package in a virtual
environment (Python 3.10 or later):

```sh
python3 -m venv .venv-bcft
. .venv-bcft/bin/activate
python -m pip install ./tools/bcft
nrg-bcft towers --channels 2 --spin 1/2 --parity both --grade 3
nrg-bcft operators --channels 5 --spin 1 --grade 2
```

Both commands write a tab-separated table to standard output. To compare with a calculation,
put this `param` in a new directory:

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

With `instantiate` and `nrg` on `PATH`, run:

```sh
instantiate --sp2k-kondo
nrg
nrg-bcft analyze . --max-gap 1.5 --output analysis
nrg-bcft report analysis --format pdf,svg,tex
```

The directory given with `--output` must be new or empty.

The first excited multiplet is a spin singlet in the fundamental of Sp(4).
Its predicted gap is $1/8$ on both parities. The calculated gaps
are 0.12707 on shell 78 (79 sites) and 0.12565 on shell 79 (80 sites).
The fixed-power extrapolations are 0.12707 and 0.12565, respectively:
the flow is stationary to this precision, and the remaining deviations from $1/8$, different for
the two parities, are due to discretization and truncation.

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

For each factor the program evaluates the affine Weyl–Kac character up to
`--grade` (default 3). The signed coroot translations in the numerator
subtract the null states, the denominator counts the negative current modes,
and alternation over the finite Weyl group resolves each grade into ordinary multiplets.
For example, the grade-one descendant with spin $k/2+1$ of the
maximal-spin primary cancels. Grades, multiplicities and conformal
weights are exact integers or rational numbers. The computing time grows
with $k$ and with the grade.

`towers --fusion free|single|double` lists strips with zero, one or two
impurity ends. `operators` uses the **double-fused, untwisted** strip:
its absolute weights $x$ are dimensions of boundary fields. Use the
**single-fused** gaps $h-h_0$ for an ordinary NRG energy flow.
In the tables `primary_2j,primary_a` label the primary; `spin2,dynkin` label the
multiplet of SU(2) and Sp($2k$) at the given total current grade. `copies` counts repeated
multiplets; `states_per_copy` includes the spin and bath degeneracy.

For example, at $k=5$, $S=1$, the double fusion gives:

| Perturbation | $x$ | Symmetry |
| --- | ---: | --- |
| Magnetic field | $2/7$ | Spin vector |
| Spin anisotropy | $6/7$ | Spin quadrupole |
| Channel anisotropy / pairing | $5/7$ | Spin singlet, bath $\omega_2$ |
| Potential scattering | $1$ | Component of the bath current |
| Leading invariant irrelevant field | $9/7$ | Spin and bath singlet |

`classification` is `relevant` for $x<1$, `marginal` for $x=1$ and `irrelevant` for $x>1$; the identity is listed separately.
An odd fermion field cannot appear by itself in a parity-preserving Hamiltonian.
`full_symmetry` identifies spin and bath singlets. `leading_irrelevant` marks
the lowest such fields above one, if their weight is below `--grade` plus one.
For underscreening the residual ferromagnetic exchange is marginally
irrelevant: its logarithmic corrections dominate over the power laws at the end of the flow.
The spectrum shows which fields are allowed. It contains neither their amplitudes in a microscopic model nor the beta
function of a marginal perturbation. See [Affleck's BCFT
review](https://arxiv.org/abs/cond-mat/9512099) and the [boundary-operator
matrix-element checks](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/SP2K_BOUNDARY.md).

## Numerical inputs and assignments

`analyze` reads one of two inputs:

- **Directory of a calculation** with `param`,
  `data` and `annotated.dat` from `instantiate --sp2k-kondo`, with `symtype=SP2KSU2` or `SP2KSZ`, a flat band, isotropic exchange without
  local terms or fields, `Ninit=0`, `substeps=false` and `dumpabs=false`. Other settings are errors.
  The rows can be grouped or not (`dumpgroups`). The hoppings and the energy unit of the seed are read from
  `data`. Use `--spin 0` for a bath-only calculation.
- **Table** `ljubljana.tsv`, or the path
  of another table, with `case.json` in the same directory. The columns are `shell`,
  `energy` (shell units), `degeneracy`, `2S` or `2Sz`, and `a1` through `ak`.
  `case.json` supplies `channels`, `shells`, `lambda_`, `seed_scale`, physical
  `hoppings`, `jz`, `jperp` and `anisotropy`; `spin` defaults to 1.

If the levels are labeled by $2S_z$, the program
reconstructs the spin multiplets from the differences between the numbers of states with adjacent $S_z$ at
the same energy and bath irrep. `--spin-tolerance` (default $10^{-8}$ in shell units) is the largest energy difference within a
multiplet. An incomplete multiplet is an error.

The strip energy unit $\gamma_n$ follows from the free
Wilson hopping matrix, independently of the calculated gaps: the lowest
positive single-particle energy is $\gamma_n/2$ for an even free chain and $\gamma_n$ for an
odd one. In the underscreened case the free chain starts at
site one. Shells without a positive single-particle energy are omitted.

Within each finite irrep, `analyze` maximizes the number of matches within
`--tolerance` (default 0.15 in strip units), then minimizes the sum of squared
residuals. Each predicted copy is used only once. `--max-gap` is the largest gap
compared (default: `--grade`) and must be below `--grade` plus one, the first grade that is not calculated.
Predictions above the recorded energy range plus the tolerance are not compared.

`status` in `matches.tsv` is

| `status` | Meaning |
| --- | --- |
| `matched` | one level assigned to one predicted multiplet |
| `shared` | several predicted copies at the same weight, which cannot be told apart |
| `ambiguous` | another predicted energy, or another level, within the tolerance |
| `unmatched` | measured level without a prediction |
| `missing` | predicted multiplet without a measured level |

`parents` lists `primary_2j,primary_a,grade:copies`. If several primaries give the same
energy and irrep, the levels cannot be attributed to one of them. `coverage.tsv`
gives the energy scale, the highest recorded excitation and the number of recorded
multiplets for each shell.

## Extrapolation and figures

`--window 8` (the default; at least 4) takes the last eight **consecutive shells of each parity** for
which the assignment is unambiguous. The fit must reach the last shell of
that parity. For levels with several copies the mean energy is fitted, only if all predicted
copies are present. Missing or ambiguous levels are not extrapolated.

With $D_n=D_0\Lambda^{-n/2}$ the overscreened fits use
$g_n=g_\ast+A D_n^\Delta$, without and with a term $B D_n^{2\Delta}$, and
$\Delta=2/(k+2)$. For a Fermi liquid $\Delta=1$. A
fit with free exponent is added only for a monotone sequence and a
well-conditioned solution inside $0.005<\Delta<4$. A particular level need not couple
to the leading irrelevant field. The underscreened fit uses
$g_\ast+A/\ln(D_0/D_n)$ with a fixed origin of the logarithm.

`fits.tsv` gives the extrapolated gap, the weight obtained by adding the exact ground weight,
the rms residual, and the change of the extrapolated gap when the window is moved back by
two shells of the same parity. This change measures the sensitivity to the window; it is not a statistical
error. An extrapolation in the shell number at fixed $\Lambda$ retains the discretization error.

Pass `--compare RUN2 RUN3` to analyze other meshes or cutoffs of the same
model. `comparisons.tsv` lists the differences of the extrapolated gaps for equal assignments and
fit models.

For the first calculation `report` writes `flow.pdf` and `flow.svg` (both parities,
matched low levels and their residuals), `towers.pdf` and `towers.svg`
(multiplicities by grade and primary), and `levels.tex`, `operators.tex` and
`fits.tex`, which need the packages `booktabs` and `longtable`. It uses `analysis.json`, which
contains the exact theory and all numerical results, and changes no assignments.
