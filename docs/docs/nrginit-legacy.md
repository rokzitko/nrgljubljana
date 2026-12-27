# Legacy Initializer

`nrginit` is the Mathematica program that calculates the seed `data` from `param`. Use it for older inputs with
models or extensions that [`nrginit++`](nrginit-workflow.md) does not support; for new calculations use `nrginit++`. The
[comparison of the two initializers](nrginit-differences.md) lists the settings that they treat differently and
the cases in which `nrginit` writes a wrong seed without an error.

## Legacy Mathematica initialization

### Running nrginit

Run `nrginit` in a calculation directory containing `param`:

```sh
nrginit
```

It starts the Wolfram kernel with the command `math`. If `math` is not on `PATH`, it tries the
standard macOS application bundles, `/Applications/Wolfram.app` and then
`/Applications/Mathematica.app` (`Contents/MacOS/wolfram`, then `WolframKernel`).
To select another kernel, give it as the only argument:

```sh
nrginit /path/to/WolframKernel
```

`nrginit -h` prints the usage. Model settings are read from `param`, not from the command line.

`nrginit` also loads files from [other directories](nrginit-differences.md#files-read-from-other-directories). Set
`NRG_INIT_NO_USER_MODULES=1` to exclude `~` and `~/nrg` and to start all kernels
with `-noinit`. Files in the calculation directory are still used.

Adaptive broadening starts two further kernels while the first is active, so two licenses for kernels are needed at the same time.

### Working Directory And Results

`nrginit` writes these files in the calculation directory:

| File | Contents |
| --- | --- |
| `data` | Input of `nrg`. |
| `dhdz.in` | Derivatives of the seed and of the chain for adaptive broadening. |
| `mmalog` | Messages, the Hamiltonian and the matrices, and timings. The text can vary with the Mathematica version. |
| `data.in` | Template, written instead of `data` with the template options. |

With `options=GENERATE_TEMPLATE` it also writes the files with the Hamiltonian expressions to which `data.in` refers.
Run `instantiate --template-dir .` to evaluate them and write a numerical `data`. `options=WRITE` writes the
basis, the Hamiltonian and the operators to `basis`, `ham_*`, `op.*` and `opf*`. `writedir` sets the directory of the
expressions, not of `data`, `data.in` and `mmalog`.

After changing a model, the definition of an operator or a sign convention, generate `data` in
a new directory without `READHAM` and `READOPS`, and without
`READBASIS` if the basis changed. These options find files by name and do not compare
them with the present definitions; old copies can also come from `readdir` and the parent directory.
Removing only `data` is not sufficient. For a template,
generate `data.in` and the files to which it refers together.

After a successful calculation `nrginit` prints `Success!` and exits with status zero. After an
error it normally prints `Aborting.`, exits with a nonzero status and leaves no
`data` file, because it [deletes the files of an earlier run](nrginit-workflow.md#files-of-an-earlier-run)
at the start.

Misspelled `variant` and `options` are [not reported](nrginit-differences.md#cases-in-which-nrginit-gives-a-wrong-seed-without-an-error); check the Hamiltonian in `mmalog`.
Some messages have other causes than the text suggests:

| Message | Usual cause |
| --- | --- |
| `Non-Hermitian Hamiltonian!` | A parameter of the model is missing in `[extra]`. |
| `Undefined paramters detected: ...` | A value is not a number: a comment after the value, a tab, or `1/2` without `!` (write `U=!1/2`). |
| `The Hamiltonian contains orbitals not in the basis` | The model requires a `variant`, e.g. `ONEKONDO2CH` with `FULL`. |
| `NRDOTS = -1` | Unknown `model`, or an unknown `variant` of a model that exists only with variants. |
| `Oops. Check your discretization code.` | `mMAX` is too small: the weight of the omitted intervals, about $\Lambda^{-(\mathtt{mMAX}+z)}$, exceeds $10^{-10}$. For $\Lambda=1.2$ and a short chain the default 80 is insufficient; 127 is needed. The tolerance is `discchecksum` in the block `[dmft]`, for all bands. |
| `Operator ... does not conserve the SU(2) quantum numbers` | A singlet is not a scalar of the symmetry type, e.g. [the charge with an isospin symmetry](native-observables.md#occupations-and-charge) or a spin projection with `QS`. |
| `WARNING: all matrix elements of operator ... are zero` | The operator links different quantum numbers, e.g. `SPd` in `QSZ`, or it is a triplet in [a symmetry type for which `nrginit` does not calculate triplets](nrginit-differences.md#differences-in-local-model-files). |
| `Unknown BAND type.` | Misspelled `band`, or a [band script](#custom-bands) without the suffix `.m`. |

### Own Models And Operators

| File | Contents |
| --- | --- |
| `NAME.m` | Local model, selected by `model=NAME.m`. |
| `custommodels.m` | Several models, each in a block `If[MODEL == "MYMODEL", def1ch[1]; ...; H = ...];`, selected by `model=MYMODEL`. The file is loaded in every calculation. |
| `modeloperators.m`, `customoperators.m` | Operators. Both files are loaded in every calculation. If a name is defined more than once, the last definition is used. |

These files are optional; only a line in the output reports them. They are [searched in several
directories](nrginit-differences.md#files-read-from-other-directories): a file of the same name in the home directory is used instead of that in the calculation directory.

### Custom Bands

**`band=NAME.m`** loads a script that defines the star. `LAMBDA` and `Z` are given. For each coefficient set $a=1,2,\dots$ and interval $m=0,\dots,\mathtt{mMAX}$ it must define, in units of
the half-bandwidth:

| Symbol | Meaning |
| --- | --- |
| `thetaCh[a]` | $\int_{-1}^{1}\gamma(\epsilon)\thinspace d\epsilon$ |
| `df[a, m]`, `dfminus[a, m]` | weight of $\gamma$ in the interval $[\epsilon_{m+1},\epsilon_m]$ for positive and negative energies, with $\epsilon_0=1$, $\epsilon_m=\Lambda^{1-z-m}$ |
| `de[a, m]`, `deminus[a, m]` | representative energies, both positive |

The hopping is $V_0^2=A_\Lambda D\Gamma\theta/\pi$ with $\theta$ = `thetaCh`. This script gives the same chain as `band=flat` with the discretization `C`:

```mathematica
bedge[0] = 1; bedge[m_] := LAMBDA^(1-Z-m);
thetaCh[a_] = 2;
df[a_, m_] := bedge[m] - bedge[m+1]; dfminus = df;
de[a_, m_] := (bedge[m] - bedge[m+1])/Log[bedge[m]/bedge[m+1]]; deminus = de;
```

**`band=dmft` with `run=NAME.m` in the block `[dmft]`** loads a script that sets `dmftgamma` to a list with one table for each coefficient set, `{ {{x1,y1},{x2,y2},...}, ... }`, with
$x=\omega/D$ from $-1$ to $1$. The values are multiplied by `Gamma`; set `Gamma=1` if $y$ is the physical hybridization. The table is interpolated with cubic polynomials and around zero with a
parabola, which can become negative at sharp structures (`Coefficient is negative.`). Use this route for a tabulated
hybridization with the discretizations `Y` and `C`; for `Z` use [`band=asymode`](initializer-parameters.md#tabulated-hybridization-functions).

### QSTZ Basis

Use `symtype=QSTZ` when the Hamiltonian conserves the charge, the total spin and the orbital projection
$T_z=\sum_i t_i n_i$ with integer orbital charges $t_i$. The subspaces are labelled by
`{Q, 2*S+1, Tz}`, where `Q` is relative to half filling and `Tz` is neither doubled nor shifted.
[Models with an orbital projection](native-models.md#native-orbital-projection-models) for `nrginit++` use the same declarations.

Declare the charges of the impurity orbitals and relabel the channels of `def3ch`:

```mathematica
def3ch[3];
qstzImpurityCharges = {d[] -> 1, a[] -> 0, b[] -> -1};

(* def3ch uses ordinary 0,1,2 bath labels; QSTZ uses +1,0,-1. *)
H0 = H0 /. f[ca_, ch_, spin_] :> f[ca, 1-ch, spin];
Hc = gammaPolCh[1] hop[f[1], d[]] +
     gammaPolCh[2] hop[f[0], a[]] +
     gammaPolCh[3] hop[f[-1], b[]];
(* Supply a QSTZ-invariant Himp, then H = H0 + Himp + Hc. *)
```

- Give exactly one integer charge for each impurity orbital, including its indices. A model without an impurity uses `def3ch[0]` and
  `qstzImpurityCharges={}`, and its Hamiltonian contains no coupling to an impurity.
- The Wilson orbitals must be `f[1]`, `f[0]`, `f[-1]` in the Hamiltonian; `nrginit` does not relabel it.
- Three channels of spin-1/2 fermions and `Ninit=0` are required. `spinless=true`, `READBASIS`, and spin, orbital, phonon or
  Floquet kets are refused.
- The three Wilson chains must have the same $\xi_n$ and $\zeta_n$. The couplings to the impurity may differ.
- A file `QSTZbasis.m` in one of the [searched directories](nrginit-differences.md#files-read-from-other-directories) replaces the installed one. Remove old copies.

`A_d` is defined if `d[]` has the charge -1, 0 or 1, since a doublet operator changes `Tz` by at
most 1; without a charge for `d[]` it is an error.
`mtTzDoubletOp[name, orbital]` in `modeloperators.m` defines the same operator for any impurity
orbital, e.g. `mtTzDoubletOp["A_d1", d[1]]`. In a general declaration `mtDoubletOp[name, callback]` the
function has the arguments `(creation, deltaTz, spin)`, one more than with `QS`. For an orbital of
charge +1 it is `If[#2 == 1, d[#1,#3], 0]&`.

Outside a calculation, `qstzbasisvc[orbitals, chargeRules]` in `QSTZbasis.m` returns the
basis for arbitrary integer charges. `nrg` supports only changes of `Tz` by -1, 0 and 1.

### QSZTZ Basis

Use `symtype=QSZTZ` when the Hamiltonian conserves the charge, the spin projection
$S_z$ and the orbital projection $T_z$, but not the total spin. The subspaces are
labelled by `{Q, 1+2*Sz, Tz}`. Each state counts once: the middle label is **not** a spin multiplicity.

The model file, the requirements and the restrictions are those of [`QSTZ`](#qstz-basis), with the charges in
`qsztzImpurityCharges` and the basis in `QSZTZbasis.m`:

```mathematica
qsztzImpurityCharges = {d[] -> 1, a[] -> 0, b[] -> -1};
```

A model without an impurity must set `qsztzImpurityCharges = {}`. The function
`qsztzbasisvc[orbitals, chargeRules]` corresponds to `qstzbasisvc`; `qsztzbasisvc[{}, {}]`
returns the vacuum with the labels `{0, 1, 0}`.

#### Doublet operators and spin-resolved spectra

`A_d`, `mtTzDoubletOp` and the function in `mtDoubletOp` are used as for [`QSTZ`](#qstz-basis). For orbitals other than `d[]`,
write in `modeloperators.m`:

```mathematica
Join[mtTzDoubletOp["A_a", a[]],
     mtTzDoubletOp["A_d1", d[1]]]
```

`test/nrginit/nrginit109_QSZTZ_indexed_orbital` uses an impurity orbital `d[1]`
(`impuritybasis = {d[1]}`) with charge `-1`.

Doublet spectra are spin-resolved, as for `QSZ`:

```ini
ops=A_d
specd=A_d-A_d-u A_d-A_d-d
```

The outputs are `spec_FDM_dens_A_d-A_d-u.*` and `spec_FDM_dens_A_d-A_d-d.*`;
`specd=A_d-A_d` is rejected. `test/c++sym_conventions/conv_spinresolved_3ch_*`
compares them with `QSZ`.

#### Transverse spin operators

Both initializers accept `mtQSZTZLadderOps` in
`modeloperators.m`. Give two different
names and the raising operator $S_+$; the lowering operator is its Hermitian conjugate.
For one impurity orbital `d[]`:

```mathematica
Join[mtQSZTZLadderOps["SpLoc", "SmLoc", spinplus[d[]]],
     mtSingletOp["SzLoc", spinz[d[]]]]
```

For the total spin of several orbitals, sum `spinplus` over them. The operators
conserve `Q` and `Tz` and change `2*Sz` by `+2` and `-2`.
Their matrix elements are those of $S_\pm$, without Clebsch-Gordan or spherical-tensor factors, and each of the two
names can be requested alone in `ops`, unlike the components of `mtTripletOp` in `QSTZ`.
Generate `data` again after adding the operators. For raw real-frequency spectra:

```ini
ops=SpLoc SmLoc SzLoc
spect=SpLoc-SpLoc SmLoc-SmLoc
specs=SzLoc-SzLoc
T=0.001
fdm=true
savebins=true
broaden=false
```

Write the same name twice: `nrg` takes the Hermitian conjugate of the first operator of a correlator.
The weights are defined in the [signed-weight convention](operator-conventions.md#qsztz-transverse-spin).

### QST Orbital-Triplet Operators

`mtOrbTripletOp` declares an orbital vector operator $\mathbf O$. Define its components for the argument of the operator with
`orbmomentz`, `orbmomentplus`, and `orbmomentminus`. `nrginit` uses
$O_0=O_z$ and $O_{\pm 1}=\mp O_\pm/\sqrt{2}$. The operator
`orbsigma_F` is defined with the argument `F`. Set `ops=orbsigma_F` and
`specot=orbsigma_F-orbsigma_F` to calculate the [response of one Cartesian component](operator-conventions.md#qst-orbital-triplets).

The name must be the same in `ops` and `specot`. If the line `Reading <||...||>` in the
output of `nrg` shows another name, generate `data` again.

### QJ Basis

With `symtype=QJ` the subspaces are labelled by `{Q, 2*J+1}`, where
$J = L + S$ is the total angular momentum of p-like orbital triplets with spin 1/2.
The Wilson orbitals are `f[1]`, `f[0]`, `f[-1]` with the orbital projections
$m_l = +1, 0, -1$, relabelled from `def3ch` as for [`QSTZ`](#qstz-basis).
List the impurity orbitals as triplets `{o[1], o[0], o[-1]}` in
`qjImpurityTriplets`, each orbital exactly once (`{}` for a model without an impurity). The orbital raising operator
of each triplet is
$L_+ = \sqrt{2}\sum_\sigma (o^\dagger_{1\sigma} o_{0\sigma} + o^\dagger_{0\sigma} o_{-1\sigma})$.
The creation operators of the bath are written
as the $j = 1/2$ and $j = 3/2$ tensors
$\sum \langle 1 m_l; \tfrac12 \sigma | j m\rangle f^\dagger_{m_l\sigma}$ (`fj[]`
in `initial.m`).

Three channels with spin, `Ninit=0` and equal $\xi_n$ and $\zeta_n$ in all
channels are required. `READBASIS` and spin, orbital, phonon or
Floquet kets are refused. `test/c++sym_conventions/conv_orbital_3ch_QJ` is an example without an impurity.

`nrginit` writes the two reduced tensors of the bath. Other doublets and
quadruplets must be declared. The
[example of a `QJ` quadruplet](https://github.com/rokzitko/nrgljubljana/blob/master/test/scientific/fixtures/tensor_spectra/qj/modeloperators.m)
declares a $j=3/2$ tensor with `ireducTableQJ` and the block type `q`; its spectrum is requested with `specq=A_q-A_q`.

### Bundled SNEG

`nrginit/sneg.m` is SNEG 2.2.0 with matrix-valued hopping. Matrix elements that are
exactly zero are omitted, and arbitrarily small nonzero coefficients are kept.
Composite operators may have numerical coefficients; use exact
coefficients to check symmetry identities symbolically.

<a id="wilson-chain-reconstruction"></a>

## Legacy Wilson-Chain Reconstruction

By default `nrginit` calculates the Wilson chain with the Rutishauser/Gragg-Harrod method (RKPW) in double
precision (`tri=rkpw`). The Lanczos recursion in high precision, `tri=old`, is the default for the chains that RKPW does not support:

- with pairing, other than [constant pairing given explicitly](#constant-pairing-in-superconducting-symmetries) with a flat band;
- with `pol2x2=true`, `rungs=true`, `wilsonchain=matrix` or `band=nambu`;
- with the options `CHOP` or `EPSCLIP`.

RKPW tridiagonalizes a real band with one level of the conduction electrons per energy. For a superconducting band each energy has a
matrix in Nambu space, and for spin mixing a matrix in spin space. An explicit value of `tri` is never replaced: `tri=rkpw` stops in these cases.

`nrg` can also calculate the chain from the discretized band in `data`:

```ini
tri=cpp
```

`nrginit` then calculates only the coefficients of the initial cluster, through `Ninit`, with the same
`tridiag_method`: `rkpw` by default, or `lanczos` in high precision, which is the default of `nrginit` for symmetry types with pairing. With `tri=none` it does the same and writes neither the chain nor the band.
`tridiag_method` has no effect on the seed for `tri=old` or `rkpw`, but
an unknown value is always an error. The page on parameters
[compares the methods](initializer-parameters.md#tridiagonalization).

With `tri=cpp` `nrg` does not know the onsite energies that `nrginit` adds to all sites after the
tridiagonalization. Both programs therefore refuse a nonzero `gap` and, for `polarized=true` with `SPU1`, `SPZ4`, `P`, `PP`, or `NONE`, a nonzero
`globalh`. Omit the parameter or write a number equal to zero; an expression such as
`!1-1` is refused. Use `tri=old` or `rkpw` for these terms.
`globalB` on site zero and `bulkh` can be used with `tri=cpp`: they are contained in the seed and in the band.

Generate `data` again after changing `tri`, `tridiag_method`, `prec`, `Ninit`, the chain length or the discretization. See the
[parameter reference](parameter-reference.md) for the parameters that `nrg` reads.

### Precision and support

`prec` is the number of decimal digits in the energies and weights of the discretized band. The default is 30 for
`tri=rkpw`, `tri=cpp` and `tri=none`, and 1000 for `tri=old`. Increase it if
the integration over the band requires it. RKPW itself always uses double precision.

RKPW treats the band as follows:

- The energies enter shell by shell from the band edge inward, the positive one before the negative one. Intervals with zero
  weight are omitted, and equal energies (in double precision) are combined into one.
- All amplitudes are multiplied by a common power of two, so that the largest is in the interval $[1,2)$. The chain
  therefore does not depend on a common factor of the amplitudes. No amplitude is discarded because it is small.
- If the band is exactly particle-hole symmetric (opposite energies with equal amplitudes, compared without a
  tolerance), the calculated onsite energies are set to zero. Terms such as `gap` are added later.

A chain of $N$ sites, $N$ = `DISCNMAX+1`, requires a band with at least $N$ different
energies of nonzero weight; otherwise RKPW stops. With exactly $N$ energies the
chain ends and the last hopping is zero. All energies contribute also to a short chain. For `tri=cpp` and `none`
the test is made with `DISCNMAX=Ninit`.

RKPW stops if a number is not finite, if a nonzero number becomes zero in double precision, or if the recursion breaks down.
This limits the length of the chain. It does not repeat the calculation in higher precision.
Several independent channels are supported; matrix, Nambu, rung, and `pol2x2`
chains are not.

### Constant pairing in superconducting symmetries

With `tri=rkpw`, `band=flat` and the symmetry types
`SPSU2`, `SPU1`, `SPU1LR`, `SPZ4`, `P`, `PP`, and `NONE`, `nrginit` calculates the chain of the normal
state and adds a constant pairing on every site. RKPW does not
tridiagonalize a superconducting band. Give a finite real `bcsgap` (also `bcsgap=0`), or
finite real values `bcsgap1`, ..., `bcsgapK` for all K physical channels, also with `polarized=true`.

With other superconducting symmetry types, other bands, or pairing from `hook_bcs`, RKPW stops. It
also stops for `tri=cpp` and `none` with `tridiag_method=rkpw`, because the band in `data` does not contain the pairing.

### Scaling and diagnostics

With RKPW `bandrescale` must be a finite positive number in double precision. The
coefficients multiplied by `bandrescale`, including the onsite energies from `gap` and bulk fields, must be finite, and
none that is nonzero may become zero. A very small
bandwidth can therefore cause an error although the chain in units of the half-bandwidth was calculated; use `tri=old`.
This also applies to the seed for `tri=cpp` and `none`. `tri=old` is not checked.

RKPW refuses the options `CHOP` and `EPSCLIP`, which would replace small physical coefficients of the seed, the chain or the band by zero.

If `disccheck` is present in `param`, RKPW prints for each channel the deviation of the normalization, of the
first moment and of the square root of the variance of the band from the values of the chain. It
does not check the orthogonality of the Lanczos vectors.

For `band=asymode` the table is continued to zero energy separately on the two sides:
$\Gamma(0^+)$ and $\Gamma(0^-)$ can differ.

### Bounded hard gaps

If $\Gamma(\omega)=0$ for $\lvert\omega\rvert\lt bD$, where $D$ = `bandrescale`, set `hardgap=true` and give $b$ as the value of
`boundary`, $0\le b\lt 1$. A nonzero $b$ requires
`band=asymode`, `discretization=Z`, and `adapt=false`.
This gap of the band is unrelated to the onsite energies `gap`.

Calculate `FSOL.dat` and `FSOLNEG.dat` with [`adapt`](tools.md#adapt), using the same `hardgap` and `boundary`, `adapt=false` and the integral method;
`adapt` refuses `f_method=ode` and `adapt=true` for a nonzero gap. If $f$ exceeds `max_abs`, `adapt` stops with an error and writes no table; a
table of an earlier calculation remains in the directory. Increase `max_abs` or reduce `xmax`.

The intervals of the band have the edges $\epsilon_0=1$ and
$\epsilon_m=b+(1-b)\Lambda^{1-z-m}$ for $m\ge1$. In the tables of every channel:

- The rows $(x_i,f_i)$ must cover the range from `z+1` to `z+mMAX+1`, with at least two rows, increasing $x_i$ and $f_i>0$. A larger
  `xmax` in `param` does not replace missing rows.
- The energies $E_i=f_i\Lambda^{2-x_i}$ are interpolated linearly. They already contain the gap, and they are
  not extrapolated.
- For each interval $b\lt\epsilon_{m+1}\lt\epsilon_m\le1$ must hold in the working precision, and the energy must satisfy
  $\epsilon_{m+1}\lt E\lt\epsilon_m$. Only in an interval of zero weight it may be equal to an edge.

If a condition is not satisfied, `nrginit` stops. Calculate finer tables or reduce `mMAX`.
The total weight `thetaCh` includes only the intervals above $\epsilon_{\mathtt{mMAX}+1}$. With
`hardgap=false` or `boundary=0` the band has no gap. Calculate the tables and `data` again after a change of these parameters.
`nrgchain` and `instantiate` also accept a gap with `band=flat`; the initializers do not.

### Empty normal DMFT shells

With `band=dmft` and `discretization=Y` or `C`, the hybridization can be exactly zero in an interval.
Its amplitude is then zero and its energy is set to the center of the interval, $(\epsilon_{m+1}+\epsilon_m)/2$, which has no effect on the
chain. Small nonzero weights are not changed. This applies to chains without pairing and spin mixing, for
`tri=old`, `rkpw`, `cpp`, and `none`. The band must still have the [number of energies](#precision-and-support) that RKPW requires.

### Tests

The test of the RKPW method needs only a Wolfram kernel:

```sh
sh test/nrginit/test_rkpw "$PWD" "$(command -v math)"
```

It compares an asymmetric band with a high-precision reference and a long chain of a flat band with the
analytic result, and checks the limits of double precision. It is registered as `nrginit_rkpw`. `nrginit_pipeline_rkpw` generates `data`
with `tri=rkpw` and `tri=cpp`, and compares the results of `nrg` with reference results; build `nrg` first.
`nrginit_mapping_*` checks the weights of the intervals and the first moments for `band=asymode`.
The tests of empty DMFT intervals, hard gaps and small coefficients in `data` are:

```sh
ctest --test-dir build -R '^nrginit_(dmft_empty|hardgap_mapping|serialization)_(legacy|rkpw)$' \
  --output-on-failure --no-tests=error
```

These tests require Mathematica and `SYM_ALL`. See [Testing](testing.md#independent-chain-backends)
for the options that select the methods.
