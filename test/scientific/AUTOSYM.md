# AutoSym model regressions

These tests start from a local Hamiltonian and operator definitions, generate
`data` with the initializer, run `nrg`, and compare the result with exact
diagonalization (ED) in occupation space. The [18 models](fixtures/autosym/),
exported from the AutoSym package, cover 12 symmetry
types and 89 responses for the seed and the first added shell. Three
[longer-chain tests](#longer-wilson-chains) use the same models to
check repeated iteration, truncation and the approach to a flat continuum.
The tests of `nrginit++` need only this repository and the
[Python packages of the scientific suite](README.md#running-tests).

## Run

With `TEST_SCIENTIFIC=ON`, run from the repository root:

```sh
cmake --build build --target nrg nrginit++ --parallel 2
# All enabled models and chain algorithms with nrginit++:
ctest --test-dir build -L '^autosym$' -L '^nrginit-cpp$' \
  --output-on-failure --no-tests=error
# Both initializers when Mathematica is available:
ctest --test-dir build -L '^autosym$' --output-on-failure --no-tests=error
# Longer chains only (add -L '^nrginit-cpp$' for nrginit++ only):
ctest --test-dir build -L '^autosym-chain$' --output-on-failure --no-tests=error
# Independent NumPy check of the symmetric Anderson references:
python3 -B -m unittest discover -s test/scientific -p test_autosym.py
```

`nrginit_cpp_scientific_autosym_<case>_<backend>` runs `nrginit++`.
`scientific_autosym_<case>_<backend>` uses the repository's `sneg.m` and
`initial.m` with a detected Mathematica kernel and `SYM_ALL=ON`. The suffix
selects the [chain algorithm](../README.md#independent-chain-backends)
independently of the initializer: `legacy` sets `tri=old` and
`tridiag_method=lanczos`; `rkpw` sets both to `rkpw`. Both use the same
references and have the label `chain-generation`.

With all options enabled there are 72 first-shell and 12 longer-chain tests.
Of the first-shell tests, 36 with `nrginit++` and 33 with Mathematica run
`nrg`. Mathematica's [RKPW
path](../../docs/docs/nrginit-legacy.md#constant-pairing-in-superconducting-symmetries)
requires real bath gaps. For `paired`, `split` and `pair_qubit`, the three
`scientific_autosym_reject_complex_gap_*_rkpw` tests require the error message
about pairing and no `data` file. The same models are compared with ED for
Mathematica with `legacy` and for `nrginit++` with both algorithms.

[`validate_autosym.py`](validate_autosym.py) copies only `param`, `model.m`,
`modeloperators.m` and `customoperators.m` into a new directory under
`build/test/scientific/runs/<config>/<test-name>/`. Its first output line
gives the path to the inputs, `initialization.log`, `data`, the `log` of `nrg`
and the output files. `nrg` must finish without error and write `DONE`.

## Models

Every build includes the seven basic cases; `SYM_MORE` adds six and `SYM_ALL`
adds five.

| Build set | Cases | Symmetries | Physics |
| --- | --- | --- | --- |
| Basic | `symmetric`, `symmetric_qsz`, `asymmetric` | `QS`, `QSZ`, `QS` | Anderson impurity at and away from particle-hole symmetry |
| Basic | `longitudinal` | `QSZ` | Field, detuning and hybridization specified by a width |
| Basic | `assisted`, `parallel`, `hund` | `QS` | Correlated hopping and a complex mixed response, parallel dots, two orbitals with ferromagnetic Hund exchange and reversed channel order |
| More | `symmetric_iso`, `isospin_z`, `opposite_signs` | `ISO`, `ISOSZ`, `ISO2` | Isospin at zero and finite field, opposite isospin signs on two channels |
| More | `paired`, `split` | `SPSU2`, `SPU1` | Complex pairing, with and without spin splitting |
| More | `spin_qubit` | `SPU1` | [Andreev spin qubit](https://arxiv.org/abs/2610.08557), real gaps and a spin-dependent direct link |
| All | `transverse`, `isospin` | `U1`, `SU2` | Transverse fields with charge or isospin reduction |
| All | `rhombic`, `rhombic_paired` | `QSZ4`, `SPZ4` | Simultaneous spin flips, with and without pairing |
| All | `pair_qubit` | `P` | [Andreev pair qubit](https://doi.org/10.21468/SciPostPhys.20.5.147), spin-orbit hopping and opposite gap phases |

## Seed and first shell

`model.m` includes the impurity and site zero. The first shell adds one
spinful site per channel, with the pairing specified by `bcsgap*`. All cases
use a flat band, `discretization=Z`, `Lambda=2` and `z=1`. For the symmetric
Anderson model the local term is `1.5 (n_d - 1)^2`, the dot hopping is 1 and
the first Wilson bond is 0.5452874708426226. The Hilbert space grows from
16 to 64 states, compared with 256 to 4096 for `hund` and 64 to 1024 for
each qubit.

`expected.json` comes from occupation-space exact diagonalization of the
original SNEG expressions, not of the initializer input. Creation
operators carry the fermion sign of preceding occupied modes, ordered up
then down on each orbital. The added shell uses analytic flat-band hoppings.
No solver output or reduced operator matrix enters these references.

- `flow.json` gives the symmetry, chain coefficients and chain algorithm.
  `flow.jsonl` must contain two complete, untruncated spectra. For `SS` and
  `II`, a multiplet of dimension `d` contributes once to every doubled
  projection from `1-d` to `d-1` in steps of two. Labels of conserved
  projections keep the offset and modulus of `nrg`, e.g. `SSZ` $=2S_z+1$.
- The test compares all excitation energies in `annotated.dat` (17 digits) by
  projection and adds the shell ground energy `E0` for the absolute spectrum.
  `td` and `custom` give entropy, heat capacity and scalar averages at the
  respective shell temperatures (`betabar=1`).
- With all states kept, the full-density-matrix (FDM) response at `T=0.25` is
  the Gibbs trace of the final finite chain. The test compares the complex
  weights in negative, elastic and positive frequency bins, and four complex
  Matsubara values including the bosonic zero mode. The elastic window is
  `abs(frequency) <= 1e-10`. Spin spectra refer to one Cartesian component.

The error limit is `1e-11 * max(1, abs(reference))`.
[`scientific_unit`](test_autosym.py) also checks the `QS`, `ISO` and `QSZ`
symmetric references against [NumPy ED](ed_siam.py), including the energy
offset, charge fluctuations and electron Green functions per spin.

## Longer Wilson chains

[`validate_autosym_chain.py`](validate_autosym_chain.py) changes the copied
`param` before initialization and calculates the references itself, without
`expected.json`. `Nmax` counts the sites added to the seed `d+f0`. All three
tests check the analytic Wilson coefficients, shell scales, unit fermion
spectral weight per spin and eight Matsubara frequencies.

| Case | `Nmax` | `Lambda` | `T` | Reference |
| --- | ---: | ---: | ---: | --- |
| `chain_ed` | 3 | 2 | 0.1 | Interacting occupation-space ED with a field |
| `chain_symmetry` | 14 | 3 | 0.07 | The same model in other symmetry types with a common energy cutoff |
| `chain_resonant` | 16 | 3, 4 | 0.04 | Exact one-particle chain and flat-band continuum |

### Finite interacting chain

`longitudinal` has $U=3$, $D=1.5$, $\Gamma=0.2$, detuning $x=1/7$ and local
field $+0.25 S_z$. In the [ED convention](ed_siam.py), $\epsilon_d=x-U/2$ and
the additive constant is $U/2-x$. The test compares all 16, 64, 256 and 1024
states by charge and spin projection, shell entropy and heat capacity, dot
occupancy, magnetization and charge fluctuations. The final FDM
thermodynamics, local averages and both spin Green functions must agree with
the Gibbs trace to the first-shell tolerance.

### Truncated interacting chain

The symmetric model with $U=3$, $V=D=1$ uses `QS`, `QSZ` and, with `SYM_MORE`,
`ISO`. A fixed number of multiplets would select different physical states.
The runs therefore use `keepenergy=5`, which keeps the first level above the
cutoff and its near-degenerate partners (`safeguard=1e-8`). The test compares
all kept and discarded levels by $(Q,2S_z)$ at every iteration, ground
energies, FDM thermodynamics, charge fluctuations and the common Matsubara
responses. The `QS` triplet response must reproduce the `QSZ` longitudinal
spin response.

Both tests with truncation, `chain_symmetry` and `chain_resonant`, also
reconstruct the FDM trace from `flow.jsonl`. A multiplet of dimension $d$
discarded at iteration $n$ represents $d\cdot 4^{N_{\max}-n}$ states,
including the free environment. All final states enter this trace. The count
must sum to $4^{N_{\max}+2}$. Using physical energies $E_0(n)+\omega_n e$, the
tests check every shell weight against `log=w` and recompute energy, heat
capacity, free energy and entropy. At least three shells must each carry more
than 1% of the thermal weight. This tests the trace over the approximate NRG
spectrum; agreement between symmetry types does not bound the truncation error
of the interacting model.

### Resonant level

Setting $U=0$, $V=0.27$ and $D=1$ in `symmetric`
gives an independent accuracy check. Diagonalizing the spin-degenerate
one-particle chain gives exact ground-state energies for all chain lengths, final
thermodynamics and the per-spin Green function. A continued fraction with
twice as many Wilson bonds checks that the finite tail is negligible on
the chosen frequency grid. For positive $\omega$ the continuum reference is
$G(i\omega)=1/[i(\omega+V^2\arctan(1/\omega))]$.

At `Lambda=3`, raising `keepenergy` from 3 to 10 must reduce the maximum
absolute Green-function error against the finite chain by at least a factor of
ten (typically 0.091 to 0.0040). At cutoff 10, reducing `Lambda` from 4 to 3
must reduce the error against the continuum by at least 25% and bring it below
0.025 (typically 0.033 to 0.019). The test also bounds the variational error
of the ground-state energy and the errors of all four thermodynamic
quantities. These convergence criteria apply to this model, temperature and
grid.

## Origin of the reference data

The inputs and ED references were exported by AutoSym `b827079` with
`Tests/NRGHandoff.wl`. To generate them again, use a separate AutoSym
checkout with SNEG, a Wolfram kernel, Python 3 and a full NRG build. From
the NRG Ljubljana root, with `AUTOSYM` set to the AutoSym source directory:

```sh
export AUTOSYM_NRG_FIXTURES="$PWD/build/autosym-candidates"
export NRGINITPP_EXECUTABLE="$PWD/build/nrginit++/nrginit++"
export NRGINIT_EXECUTABLE="$PWD/nrginit/nrginit"
export NRG_EXECUTABLE="$PWD/build/c++/nrg"
math -noinit -noprompt -script "$AUTOSYM/Tests/NRGHandoff.wl"
```

The output directory must be new. The script compares the results of both
initializers with the ED references. For each case copy the three `.m` files
from the directory of the case and `param` and `expected.json` from its
subdirectory `validation/`. Review any numerical differences and run the tests
above after updating these files.
