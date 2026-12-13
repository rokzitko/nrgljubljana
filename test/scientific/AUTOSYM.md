# AutoSym model regressions

The initializer builds a fresh `data` file from a local Hamiltonian and
operator definitions. The [18 fixtures](fixtures/autosym/) cover 12 symmetry
types and 89 responses through the first complete Wilson shell. Three
[longer-chain tests](#longer-wilson-chains) use the same model sources to
check repeated iteration, truncation and the approach to a flat continuum.
The native tests need only this checkout and the
[scientific suite dependencies](README.md#running-tests).

## Run

With `TEST_SCIENTIFIC=ON`, run from the repository root:

```sh
cmake --build build --target nrg nrginit++ --parallel 2
# All enabled models and chain algorithms with the native initializer:
ctest --test-dir build -L '^autosym$' -L '^nrginit-cpp$' \
  --output-on-failure --no-tests=error
# Both initializers when Mathematica is available:
ctest --test-dir build -L '^autosym$' --output-on-failure --no-tests=error
# Longer chains only (add -L '^nrginit-cpp$' for native runs only):
ctest --test-dir build -L '^autosym-chain$' --output-on-failure --no-tests=error
# Independent NumPy check of the symmetric Anderson references:
python3 -B -m unittest discover -s test/scientific -p test_autosym.py
```

`nrginit_cpp_scientific_autosym_<case>_<backend>` runs `nrginit++`.
`scientific_autosym_<case>_<backend>` uses the repository's `sneg.m` and
`initial.m` with a detected Mathematica kernel and `SYM_ALL=ON`. The suffix
selects the [chain algorithm](../README.md#independent-chain-backends)
independently of the initializer: `legacy` pins `tri=old` and
`tridiag_method=lanczos`; `rkpw` pins both to `rkpw`. Both use the same
physical references and carry `chain-generation` because the chain is
constructed at test time.

With all options enabled there are 72 first-shell and 12 longer-chain CTests.
Of the first-shell tests, 36 native and 33 Mathematica runs reach the solver.
Mathematica's [RKPW path](../../docs/docs/nrginit-workflow.md#constant-pairing-in-superconducting-symmetries)
requires real bath gaps. For `paired`, `split` and `pair_qubit`, the three
`scientific_autosym_reject_complex_gap_*_rkpw` tests require the pairing
diagnostic and no `data` file. The same models undergo the full ED comparison
with Mathematica's `legacy` backend and both native backends.

The [driver](validate_autosym.py) stages only `param`, `model.m`,
`modeloperators.m` and `customoperators.m` in a fresh directory under
`build/test/scientific/runs/<config>/<test-name>/`. Its first output line
gives the path to the inputs, `initialization.log`, `data`, solver `log`
and physical outputs. A successful solver exit and a fresh `DONE` are required.

## Models

The build sets below are additive. The basic build includes seven cases;
`SYM_MORE` adds six and `SYM_ALL` adds five.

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

`model.m` includes the impurity and site zero. The first extension adds one
spinful site per channel, with the pairing specified by `bcsgap*`. All cases
use a flat band, `discretization=Z`, `Lambda=2` and `z=1`. For the symmetric
Anderson model the local term is `1.5 (n_d - 1)^2`, the dot hopping is 1 and
the first Wilson bond is 0.5452874708426226. The Hilbert space grows from
16 to 64 states, compared with 256 to 4096 for `hund` and 64 to 1024 for
each qubit.

`expected.json` comes from occupation-space exact diagonalization of the
original SNEG polynomials, before rendering the initializer input. Creation
operators carry the fermion sign of preceding occupied modes, ordered up
then down on each orbital. The extension uses analytic flat-band hoppings.
No solver output or reduced operator matrix enters these references.

- `flow.json` supplies the symmetry, chain coefficients and backend selectors.
  `flow.jsonl` must contain two complete, untruncated spectra. For `SS` and
  `II`, a multiplet of dimension `d` contributes once to every doubled
  projection from `1-d` to `d-1` in steps of two. Abelian labels retain their
  solver offsets and moduli.
- The driver compares all 17-digit physical gaps from `annotated.dat` by
  projection and adds the shell ground energy `E0` for the absolute spectrum.
  `td` and `custom` give entropy, heat capacity and scalar averages at the
  respective shell temperatures (`betabar=1`).
- With all states retained, the full-density-matrix response at `T=0.25` is
  the Gibbs trace of the final finite chain. The driver compares the complex
  weights in negative, elastic and positive frequency bins, and four complex
  Matsubara values including the bosonic zero mode. The elastic window is
  `abs(frequency) <= 1e-10`. Spin spectra refer to one Cartesian component.

The error limit is `1e-11 * max(1, abs(reference))`.
[`scientific_unit`](test_autosym.py) also checks the `QS`, `ISO` and `QSZ`
symmetric references against [NumPy ED](ed_siam.py), including the energy
offset, charge fluctuations and electron Green functions per spin.

## Longer Wilson chains

The [chain driver](validate_autosym_chain.py) changes the staged `param`
before initialization. It computes the references at test time, independently
of `expected.json`. `Nmax` counts extensions beyond the seed `d+f0`. All
three tests check the analytic Wilson coefficients, shell scales, unit
fermion spectral weight per spin and eight Matsubara frequencies.

| Case | `Nmax` | `Lambda` | `T` | Reference |
| --- | ---: | ---: | ---: | --- |
| `chain_ed` | 3 | 2 | 0.1 | Interacting occupation-space ED with a field |
| `chain_symmetry` | 14 | 3 | 0.07 | Equivalent symmetry reductions at a common energy cutoff |
| `chain_resonant` | 16 | 3, 4 | 0.04 | Exact one-particle chain and flat-band continuum |

**Finite interacting chain.** `longitudinal` has $U=3$, $D=1.5$,
$\Gamma=0.2$, detuning $x=1/7$ and local field $+0.25 S_z$. In the
[ED convention](ed_siam.py), $\epsilon_d=x-U/2$ and the additive constant
is $U/2-x$. The driver compares all 16, 64, 256 and 1024 states by charge
and spin projection, shell entropy and heat capacity, dot occupancy,
magnetization and charge fluctuations. With no truncation the final
full-density-matrix (FDM) thermodynamics, local averages and both spin
Green functions must agree with the Gibbs trace to the first-shell tolerance.

**Truncated interacting chain.** The symmetric model with $U=3$, $V=D=1$
uses `QS`, `QSZ` and, with `SYM_MORE`, `ISO`. A fixed number of multiplets
would select different physical states. Instead `keepenergy=5` retains the
first level above the cutoff and its near-degenerate partners
(`safeguard=1e-8`). The driver compares all kept and discarded levels by
$(Q,2S_z)$ at every iteration, ground energies, FDM thermodynamics,
charge fluctuations and the common Matsubara responses. The `QS` triplet
response must reproduce the `QSZ` longitudinal spin response.

Both truncated tests also reconstruct the FDM trace from `flow.jsonl`.
A discarded multiplet of dimension $d$ at extension $n$ represents
$d\cdot 4^{N_{\max}-n}$ states, including the free environment. All final
states enter this trace. The count must sum to $4^{N_{\max}+2}$.
Using physical energies $E_0(n)+\omega_n e$, the driver checks every
shell weight against `log=w` and recomputes energy, heat capacity, free
energy and entropy. At least three shells must each carry more than 1% of
the thermal weight. This tests the trace over the approximate NRG spectrum;
agreement between reductions does not bound the interacting truncation error.

**Resonant level.** Setting $U=0$, $V=0.27$ and $D=1$ in `symmetric`
gives an independent accuracy check. Diagonalizing the spin-degenerate
one-particle chain gives exact ground energies for all prefixes, final
thermodynamics and the per-spin Green function. A continued fraction with
twice as many Wilson bonds checks that the finite tail is negligible on
the chosen frequency grid. For positive $\omega$ the continuum reference is
$G(i\omega)=1/[i(\omega+V^2\arctan(1/\omega))]$.

At `Lambda=3`, raising `keepenergy` from 3 to 10 must reduce the maximum
absolute Green-function error against the finite chain by at least a factor
of ten (typically 0.091 to 0.0040). At cutoff 10, reducing `Lambda` from 4
to 3 must reduce the error against the continuum by at least 25% and bring
it below 0.025 (typically 0.033 to 0.019). The driver also bounds the
variational ground-energy bias and errors in all four thermodynamic quantities.
These convergence criteria apply to this model, temperature and grid.

## Reference provenance

The inputs and ED references were exported by AutoSym `b827079` with
`Tests/NRGHandoff.wl`. To regenerate candidates, use a separate AutoSym
checkout with SNEG, a Wolfram kernel, Python 3 and a full NRG build. From
the NRG Ljubljana root, with `AUTOSYM` set to the AutoSym source directory:

```sh
export AUTOSYM_NRG_FIXTURES="$PWD/build/autosym-candidates"
export NRGINITPP_EXECUTABLE="$PWD/build/nrginit++/nrginit++"
export NRGINIT_EXECUTABLE="$PWD/nrginit/nrginit"
export NRG_EXECUTABLE="$PWD/build/c++/nrg"
math -noinit -noprompt -script "$AUTOSYM/Tests/NRGHandoff.wl"
```

The candidate directory must be new. The generator runs both initializers
against the independent references. For each case the fixture contains
the three `.m` files from the case root and `param` and `expected.json`
from its `validation/` subdirectory. Review any numerical differences and
run the regressions above when updating these files.
