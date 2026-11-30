# Multi-Channel Problems

A multi-channel problem has $K$ independent baths (channels), each mapped onto its own Wilson chain $f_{n\alpha}$,
$\alpha = 0, \dots, K-1$. Examples are a quantum dot between two leads, a magnetic impurity coupled to several
conduction bands, or an impurity in a degenerate orbital.

## Model Definition

In `model.m`, call `def1ch[nd]`, `def2ch[nd]`, `def3ch[nd]`, `def4ch[nd]`, or `def5ch[nd]` first. This sets the
number of channels, builds the bath Hamiltonian `H0` of all channels, and takes the first `nd` impurity orbitals
from `d[]`, `a[]`, `b[]`, `e[]`, `g[]` (or the list `impuritybasis`, if the model sets it). The first site of
channel $\alpha$ is `f[α]`. Write the coupling explicitly, for example a dot coupled to two leads with different
hybridizations:

```mathematica
def2ch[1];
snegrealconstants[eps, U, V1, V2];
Himp = H1 = eps number[d[]] + U hubbard[d[]];
Hhyb = Hc = V1 hop[f[0], d[]] + V2 hop[f[1], d[]];
H = Expand[H0 + Himp + Hc];
```

The bath can also differ between channels: with `band=dmft`, the hybridization function in the `[dmft]` block may
depend on the coefficient-set index `ch` (1-based; with `polarized=true`, sets $1..K$ are spin up and $K+1..2K$ spin
down), e.g. `gamma=If[ch<=2, 1+0.7 eps, 1-0.5 eps]`. A superconducting gap can be
set per channel with `bcsgap1`, `bcsgap2`, ... (see [Superconducting baths](howto-superconducting.md)). With
`polarized=true` the coefficient sets are doubled: sets $1, \dots, K$ for spin up, $K+1, \dots, 2K$ for spin down.

## Symmetry And Cost

Each NRG step adds one site of every channel, $4^K$ states, so the number of states before truncation is
$4^K$ times the number kept. The table in [Choosing a symmetry type](choosing-symmetry.md#capabilities) lists the
supported numbers of channels. `NONE`, `P`, `U1`, `QSZ`, `SPU1`, `QSZ4`, `SPZ4`, `QS`, `SPSU2`, `ISO`, `ISOSZ`,
`SU2`, and `SL` support any number, the other types those for which coefficient tables exist (e.g. `ISO2` up to 2).

Symmetries between the channels reduce the cost further:

- left-right mirror symmetry of two equivalent channels: the `*LR` types;
- three channels forming an orbital triplet: `QST`, `QSTZ`, `QSZTZ` (see the
  [QSTZ and QSZTZ basis](nrginit-workflow.md#qstz-basis) for the channel labels and orbital charges).

## Spin-1 Kondo Model With Symplectic Symmetry

For a spin-1 impurity coupled equally to one through five channels of a half-filled flat band, use
`SP2KSU2` for spin SU(2) or `SP2KSZ` for total spin projection. Both exploit the full bath symmetry
$\mathrm{Sp}(2k)$. With `SP2KSZ` the impurity terms are
$J_z S_z s_0^z + J_\perp(S^+s_0^-+S^-s_0^+)/2 + D S_z^2$, where $\mathbf{s}_0$
is the spin density summed over the channels.

Put the following in `param` for an example with five equivalent channels. `Nmax` counts sites beyond site zero.

```ini
[param]
symtype=SP2KSZ
Lambda=4
z=1
Nmax=49
discretization=Y
keepenergy=8
keep=2000
dumpannotated=60

[extra]
channels=5
jz=0.2
jperp=0.2
anisotropy=0.01
```

Run `instantiate --spin1-kondo` followed by `nrg`. Use `SP2KSU2` at
`anisotropy=0` and `jperp=jz` for an isotropic comparison. Each row in
`annotated.dat` gives the spin label followed by the $k$ Dynkin labels of the bath irrep.
`keep` counts multiplets. Match the retained energy projectors when comparing
calculations with different spin symmetries.

For impurity thermodynamics, copy `param` to a separate calculation directory, run
`instantiate --spin1-kondo --bath-only` and `nrg`, and subtract the bath's
`S` and `Tchi_z` columns from the impurity calculation's `td` at the same shell temperatures.
Keep the chain, twist, and temperature schedule identical. The supported measurements
are the symmetry-resolved energy flow and shell thermodynamics.

## Interleaved Diagonalization

With `substeps=true` (interleaved NRG), each step adds one site of one channel, so only 4 states per kept state are
added, and the number of steps is multiplied by $K$. The channels may have different Wilson-chain coefficients. It
is supported by `QS`, `QSZ`, `SPSU2`, `SPU1`, `QSZ4`, `SPZ4`, `P`, `NONE`, and `U1`, also with `polarized=true`, but
not together with `rungs` or `pol2x2`. `test/c++sym_conventions/conv_substeps_2ch_*` compares it across symmetry
types (`conv_substeps_sc_2ch_*` with superconducting baths), and `conv_polarized_substeps_2ch_*` against ordinary
NRG.

## Channel Mixing

Hopping between the chains of two channels (`rungs=true`) is supported by `QS` and `QSZ` (also with `polarized=true`).
The rung coefficients `xiR` (between site $n$ of one channel and site $n+1$ of the other) and `zetaR` (on-site, between
the channels) are read with `tri=manual` from the files `xiR1.dat`, `xiR2.dat`, `zetaR1.dat`, ..., next to `xi*.dat`
and `zeta*.dat`. See `test/c++sym_conventions/conv_rungs_*`.

## Examples In The Test Suite

| Directory | Problem |
| --- | --- |
| `test/c++sym_conventions/conv_3ch_*` | three clean channels with a particle-hole asymmetric bath, several symmetry types |
| `test/c++sym_conventions/conv_spinresolved_3ch_*` | Anderson impurity coupled to one of three channels, `QSZ` and `QSZTZ` |
| `test/c++sym_conventions/conv_pairing_2ch_*` | two superconducting channels with different complex gaps |
| `test/c++sym_conventions/conv_substeps_2ch_*` | two-channel Anderson model with interleaved diagonalization |
| `test/c++sym_conventions/conv_rungs_*` | two channels with channel-mixing terms |
