# Matrix Wilson chains

If the hybridization function $\Gamma(\omega)$ is a matrix, the coefficients of the Wilson chain are matrices too. Use
such a chain for baths that mix channels or spins, and for spin-dependent or complex pairing. The program
[`mixchain`](https://github.com/rokzitko/nrgljubljana/blob/master/tools/mixchain/README.md) calculates it from
$\Gamma(\omega)$ and writes it to `chain.dat`; you can also write the file yourself. With `chain_file=chain.dat` in `[param]`

- `nrginit++` takes the coupling and site zero of the initial Hamiltonian from the file ([seeds from the chain](#seeds-from-the-chain)),
- `nrg` takes the sites that it adds from the file.

A relative path starts from the calculation directory. `nrg` still reads the symmetry, channel count, seed energies, fermion
operators of the last site and measured operators from `data`. The seed must contain the
actual Hamiltonian through site `Ninit`, including the impurity hybridization.
The first bond taken from the file is `T Ninit`, the first onsite matrix `E Ninit+1`. Chain options such as
`polarized` and `rungs` and chain coefficients in `data`, if present, are then used only to read the file `data`.

## Seeds from the chain

For a complete example start in an empty
directory. A single spin-degenerate channel gives a $1\times1$ matrix with
$\Gamma_{11}(\omega)=0.5$ on $[-1,1]$. The two columns of `Gamma_11-re.dat`
are the energy and real part of this matrix element.

```sh
cat > param-mixchain <<'PARAM'
[param]
Lambda=2
z=1
Nmax=20
mMAX=40
channels=1
discretization_files=true
PARAM
awk 'BEGIN {for (k=-100; k<=100; k++) printf "%.17g 0.5\n", k/100}' > Gamma_11-re.dat
mixchain param-mixchain
grep '^V 0 ' chain.dat
```

Check the normalization before running the solver. The integral of
$\Gamma_{11}$ is one, so the last field of the `V 0 1 1` row should be
close to one in the polar gauge. The hopping in the seed is $1/\sqrt{\pi}$.
Use the same `Lambda`, `z` and `Nmax` for the Anderson impurity:

```sh
cat > param <<'PARAM'
[extra]
U=0.5
delta=-0.1

[param]
symtype=QS
model=SIAM
discretization=Z
Lambda=2
z=1
Nmax=20
tri=none
chain_file=chain.dat
ops=n_d
PARAM
nrginit++ && nrg
tail -1 custom
```

The last row of `custom` should give $T\simeq 0.000996$ and
$\langle n_d\rangle\simeq 1.107$. The negative `delta` shifts the
impurity level below the particle-hole-symmetric point, favoring double occupancy.
After a change of the hybridization generate both `chain.dat` and `data` again.

### Parameters

- `nrginit++` requires `tri=none`.
- `z`, `Lambda`, and `bandrescale` in the header of the file must match `param`.
- `Gamma` in `[extra]` and `band`, `bcsgap`, `globalB` and `globalh` in `[param]` are errors, because the chain holds the bath. So are `Ninit>0` and
  `adaptive_broadening=true`: `nrginit++` does not write `dhdz.in` from a chain.
- A complex `V 0`, `E 0` or `D 0` requires `options=COMPLEX`.
- Keep `discretization=Z`. The hopping `V 0` is used as it is, without the factor $\sqrt{A_\Lambda}$ of the
  [Yoshida discretization](initializer-parameters.md#correction-factor-of-the-yoshida-discretization), but the factor `gammaA` for the exchange constants
  of a Kondo model still follows `discretization`. With `Z` it is one.

### Coupling and site zero

The seed takes the hybridization from `V 0`, the onsite energies from `E 0`, and for symmetry types with pairing
the onsite pairing from `D 0`. In a model file `hybV[i, j]` is $V_{ij}/\sqrt\pi$, and
`E0[i, j]` and `D0[i, j]` are the elements of `E 0` and `D 0`, with the modes in the
[order of the file](#coefficients-and-file-syntax). $\Gamma$ is taken
as $\pi\rho\lvert v\rvert^2$, as `Gamma` in `param`. If the chain was discretized from the
density $\rho\lvert v\rvert^2$, multiply that input by $\pi$.

The band declarations (`def1ch[n]` to `def4ch[n]`) set `H0` and `Hc` to

$$
H_0=\sum_{ij} E_{ij} f_i^\dagger f_j - \tfrac12\operatorname{tr}E
+\Bigl(\tfrac12\sum_{ij} D_{ij} f_i^\dagger f_j^\dagger + \mathrm{H.c.}\Bigr),\qquad
H_{\rm c}=\sum_{ij} \frac{V_{ij}}{\sqrt\pi}\thinspace d_i^\dagger f_{0j} + \mathrm{H.c.}
$$

For spinless types the constant is $\operatorname{tr}E$. Seeds with scalar coefficients contain the same constant, as $\zeta(n-1)$. `nrg` adds the
sites $n>0$ as $f_n^\dagger E_n f_n$ without this constant, so the absolute energies exceed those of
a calculation with scalar coefficients by the sum of the onsite energies $E_n$, $n>0$
([solver workflow](solver-workflow.md#chains-for-the-solver)).

Impurity mode $i$ has the spin of mode $i$. Its orbital depends on `impuritybasis`:

| `impuritybasis` | Orbital of the modes of channel $k$ |
| --- | --- |
| absent | `d[]` for every channel |
| one orbital | this orbital for every channel |
| at least one orbital per channel | entry $k$ |

Entries past the number of channels are side-coupled: they
have no `V 0` and enter only through the Hamiltonian of the model. With
`def1ch[2]` and `impuritybasis = {d[], a[]}`, `d[]` couples to the bath and
`a[]` only to the impurity terms that contain it. If one orbital serves
several channels, `V 0` must not connect different channels: such an element above
$10^{-12}$ of the largest one is an error that points to `impuritybasis`.
`Hc` is evaluated when the model uses it, so you can set `impuritybasis` after
the band declaration.

`V 0` must respect the symmetry type. `nrginit++` projects it onto the hoppings allowed by the symmetry; an element that this
changes by more than $10^{-12}$ of the largest element of `V 0` is an error,
which names it. `E 0` and `D 0` are [checked](#symmetry-validation) like the other sites.

### Symbols for each channel

A model that writes its own coupling terms can use the symbols for each channel: `gammaPolCh[ch]` is $V_{ch,ch}/\sqrt\pi$, `thetaCh[ch]` is
$\lvert V_{ch,ch}\rvert^2$, `coefzeta[ch, 0]` the diagonal element of `E 0`, and `coefdelta[ch, 0]` is
$D(ch\uparrow, ch\downarrow)$, the gap of `pairingTerm`. With
`polarized=true` the spin-down values are `gammaPolCh[ch+CHANNELS]` and so
on. These symbols require diagonal `V 0` and `E 0`, a `D 0` that pairs only the spins of the same
channel and, without `polarized=true`, equal values for both spins (to $10^{-12}$ of the
local scale). Otherwise their use is an error.

### Tests

`mixchain_u1_chain_file` compares a `V 0` that mixes the spins with the U1
template, and `mixchain_spsu2_chain_file` tests `D 0` in version 2 of the file.
`solver_workflow_routes` and `solver_workflow_matrix_seed` (two orbitals,
off-diagonal `V 0` and `E 0`) use the [C++ library](solver-workflow.md#tests).

## Coefficients and file syntax

Let $f_n$ be the column of annihilation operators on Wilson site $n$. The
file supplies the coefficients in

$$
\begin{aligned}
H_{\rm chain}={}&\sum_n f_n^\dagger E_n f_n
  +\sum_n \left[f_{n+1}^\dagger T_n f_n + \mathrm{H.c.}\right] \cr
  &+\sum_n \left[\tfrac12 f_n^\dagger D_n (f_n^\dagger)^T
                     +f_{n+1}^\dagger A_n (f_n^\dagger)^T + \mathrm{H.c.}\right].
\end{aligned}
$$

The normal onsite matrix $E_n$ is Hermitian and the onsite pairing matrix
$D_n$ is antisymmetric. In $T_n$ and $A_n$ the row refers to site $n+1$ and the column to
site $n$. The solver adds the Hermitian conjugate terms. The coefficients
are physical energies in the input units and already contain the
factor `bandrescale`. The solver applies the usual NRG rescaling.

**Header.** The first line is `# mixchain Wilson chain`. The second line starts with
`# ` and gives whitespace-separated fields `key=value`: `channels`, `Nmax`, `z`, `Lambda`, `bandrescale`, `complex` and either

- `gauge=polar`: version 1, written by `mixchain` for normal baths, or
- `version=2`, without `gauge`: general matrices in the spin modes. `mixchain` writes a
  superconducting chain in this form with `chain_gauge=nambu` and `chain_version=2`. It reads
  channels $2k-1$ and $2k$ of its input as the particle and the hole of
  channel $k$. The bath can be normal or superconducting,
  spin-polarized, and can mix several channels.

A version 1 file with `gauge=nambu` is an error.

**Modes.** `channels` in the header is the matrix dimension. For $K$ spinful channels
use $K\times K$ normal matrices for identical up and down components, or
$2K\times2K$ matrices in the order channel 1 up, channel 1 down, channel 2
up, channel 2 down, and so on. Pairing requires dimension $2K$.
Spinless seeds have one mode per channel; their types `SL` and `SL3` conserve
charge, so they allow no pairing. For `QST`, `QSTZ`, `QSZTZ` and
`QJ`, the three channels correspond to orbital projections $+1,0,-1$.

**Rows.** A row has the fields `block n i j value`, where `n` starts at zero and the
matrix indices `i,j` start at one. With `complex=0` the value is one number, with
`complex=1` the two numbers `Re Im`. A complex chain can be used
with a real seed. Whole-line comments and blank lines are allowed.

| Block | Required for | Meaning |
| --- | --- | --- |
| `E` | sites `Ninit+1..Nmax` | normal onsite matrix |
| `T` | bonds `Ninit..Nmax-1` | normal hopping matrix |
| `D`, `A` | optional | onsite pairing, anomalous hopping; zero if absent |
| `V 0` | seeds of `nrginit++` | coupling to the impurity, $V V^\dagger=\int\Gamma(\omega)\thinspace d\omega$; not used by `nrg` |

`Nmax` is that of the header. Earlier matrices and `T Nmax` are optional, but `nrginit++` also requires `E 0`.
Supply every element of each matrix in the file, including zeros.

**Length.** `Nmax` or `Tmin` in `param` can request a shorter chain than the file contains. A longer one is an error.

## Symmetry validation

`nrginit++` and `nrg` check every matrix in the file against `symtype`, including matrices
before the first added site and beyond the requested length. The check uses the basis and
gauge of the file. The matrices are projected onto the terms allowed by the symmetry if the largest correction
is at most $10^{-12}$ of the local scale: the largest normal
or anomalous element on the bond, or for onsite matrices the largest element on the site and its neighboring
bonds. A larger correction is an error that names the file, block, site
and element. For example, `QS` requires spin-independent normal matrices,
whereas `U1` allows spin mixing. `QJ` allows different coefficients for
$j=1/2$ and $j=3/2$.

With `substeps=true` the matrices must also not connect different channels; for such terms use `substeps=false`.
With `Ninit>0` the interleaved diagonalization starts after the last complete shell of the seed.

## Spectra

Broadening with a fixed width and $z$ averaging work as with scalar chains.
For [adaptive broadening](adaptive-broadening.md), set `adaptive_broadening=true`
and supply version 2 of the [file `dhdz.in`](nrginit-workflow.md#matrix-chain-derivatives).
It works for normal and paired matrices, also with `substeps=true`.

## Example with a template of `nrginit`

The seed can also come from a [template](nrginit-workflow.md#reusable-templates) for the same
site-zero matrix and impurity hybridization. This example uses the QS template of the SIAM in the
source directory. The script `stage_QS.pl` converts `V` to the normalization of the hybridization in the template.
Run it from the repository root after building.

```sh
repo=$PWD
work=$(mktemp -d)
export PATH="$repo/build/tools:$repo/build/c++:$PATH"
example="$repo/test/mixchain+nrgrun"
cd "$work"
cp -R "$example/templates/QS/." .
cp "$example/mixchain_qs/param" "$example/mixchain_qs/param-mixchain" .
sh "$example/mixchain_qs/make_input.sh"
mixchain param-mixchain
perl "$example/stage_QS.pl"
./instantiate
printf '\nchain_file=chain.dat\n' >> param
nrg
```

The template contains the onsite term `zeta*(n_up+n_down-1)`. The
absolute energy therefore differs from that with `E=zeta*I` in the chain file by `zeta` per added site. Relative energies and expectation values agree.

## Complex superconducting example

The example uses a real spinful `NONE` seed with `Lambda=3`, `z=1`, and
`Ninit=0`. It adds site 1, with onsite pairing
$(0.03+0.02i) f_{1,\uparrow}^\dagger f_{1,\downarrow}^\dagger+\mathrm{H.c.}$
and an anomalous bond from site 0. Run from the repository root with
the build-tree executable.

```sh
repo=$PWD
work=$(mktemp -d)
cp test/c++sym_conventions/conv_doublet_1ch_NONE/data "$work/data"
cd "$work"
cat > param <<'PARAM'
[param]
symtype=NONE
Lambda=3
Nmax=1
keep=256
chain_file=chain.dat
PARAM
cat > chain.dat <<'CHAIN'
# mixchain Wilson chain
# channels=2 Nmax=1 z=1 Lambda=3 bandrescale=1 complex=1 version=2
E 1 1 1 0.05 0
E 1 1 2 0 0
E 1 2 1 0 0
E 1 2 2 0.05 0
T 0 1 1 0.40 0.05
T 0 1 2 0 0
T 0 2 1 0 0
T 0 2 2 0.40 0.05
D 1 1 1 0 0
D 1 1 2 0.03 0.02
D 1 2 1 -0.03 -0.02
D 1 2 2 0 0
A 0 1 1 0 0
A 0 1 2 0.02 0.01
A 0 2 1 -0.02 -0.01
A 0 2 2 0 0
CHAIN
"$repo/build/c++/nrg"
```
