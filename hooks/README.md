# Compiled observation hooks

A hook (or probe) is a C++20 function of the user that `nrg` calls in every
shell, while the eigensystem and the operator matrices are in memory. Use it for
quantities that `nrg` does not write. The module is compiled once and can be
used for a whole parameter sweep. Without `--hook`, `nrg` loads no module.

## Run an example

Put the desired installation's `bin` first on `PATH`. Copy any one of
`spectrum/`, `operator/`, or `truncation/` to a writable working directory. For
example, with a conventional installation prefix:

```sh
export PATH="$HOME/nrgljubljana/bin:$PATH"
cp -R "$HOME/nrgljubljana/share/ljubljana/hooks/operator" .
cd operator
./run.sh
./inspect.sh
```

`run.sh` creates `out/`, compiles `probe.cc`, copies `param`, generates `data`
with `nrginit++`, and runs `nrg`. It stops if the directory exists. Use
`./run.sh trial2` and `./inspect.sh trial2` for a second calculation. Inspect
`init.log` and `nrg.log` in that directory for solver diagnostics. In a
repository copy, `./check.sh [directory]` compares an existing run with `ref/`;
`check.sh` and the references are not installed.

All three cases use a single-channel, flat-band SIAM with half-bandwidth
$D=1$, $U=1$, $\Gamma=0.1$, $\epsilon_d=\delta-U/2=-0.4$, $\Lambda=2$, and
$z=1$. The symmetry is `QS` (charge and SU(2) spin). Each case has a complete
`param` and uses full diagonalization, rescaled energies, and the forward sweep.

### Spectrum: parity-resolved energy flow

`spectrum/` writes `even_Q_S.dat` and `odd_Q_S.dat`. Each line is `N E`. `N` is
the zero-based iteration index, excluding the seed; the log of `nrg` prints
`N+1`. The file name uses **physical spin** $S$, not the stored `SS=2*S+1`. For
example `even_1_0.dat` contains singlets of charge $+1$ at even iterations. $E$
is the splitting-corrected excitation energy relative to the **ground state of
the entire shell**, in units of that shell's energy scale. Each shell
contributes at most its five lowest **kept multiplets per sector**, strictly
below $E=5$. A repeated level gets a row per multiplet, not per spin projection.
A sector without such levels has no file.

With `Nmax=56` and `keep=300` the flow reaches the screened low-energy fixed
point. Compare like parity: in the reference run the sector and level counts
agree between $N$ and $N-2$ throughout shells 50–55. The largest change among
the reported energies is $3.5\times10^{-6}$ or less for the last comparison of
each parity (54 vs 52 and 55 vs 53). For example, the lowest even $Q=1,S=0$
level approaches $0.0513722$. `inspect.sh` shows the last available shell in
each file; the two-column files can be plotted directly against $N$.

### Operator: final-shell impurity occupation

`operator/` requests the scalar $n_d=n_{d\uparrow}+n_{d\downarrow}$ from the
seed (`ops=n_d`). `n_d.dat` selects the sector containing the final shell's
ground state and shows the signed matrix of $n_d$ between its four lowest
multiplets (or the available number if smaller). Rows are bras, columns are
kets, and the `E` header gives their excitation energies in order. In the
example this is the $N=7$, $Q=0$, $S=0$ sector; the diagonal ground-state
matrix element is about 0.956024.

The four energies are distinct *within this sector*. The sign of an eigenvector
can differ between diagonalizations; therefore `check.sh` compares the absolute
values of the matrix elements. If levels within a sector are exactly degenerate,
even the absolute values depend on the basis; use a quantity that is invariant
under rotations in the degenerate subspace, such as a trace or a norm.

### Truncation: clusters and the actual cut

`truncation/` writes three tables:

| File | Interpretation |
|---|---|
| `truncation.dat` | One row per shell. `multiplets` and `kept` count levels; `physical` and `kept_phys` weight each by $2S+1$. `target` is the nominal multiplet count, capped at the available number. `safeguard` is the number of ranks traversed by the solver's safeguard loop. The last three columns give the highest kept energy, lowest discarded energy, and their difference **across all sectors**. `NA` indicates that a boundary does not exist. |
| `clusters.dat` | One row per non-singleton energy cluster. `raw_min` and `raw_max` are shell-ground-state-subtracted energies before splitting correction; `width` is their difference. `corrected` is the representative. `kept` and `disc` count member multiplets. Group numbers restart each shell. |
| `members.dat` | Each cluster member's shell, group, physical $Q,S$, zero-based within-sector eigenstate index, uncorrected excitation energy, and keep flag. |

The splitting correction and the safeguard are two different operations.
`fixeps=1e-8` groups sorted energies whose distance from the **first** member is
strictly below `fixeps`. In this static SIAM the solver assigns the lowest
energy to all members, so the probe can group by the solver's corrected value.
Exactly equal levels also appear; floating-point widths can vary between
diagonalizers. At $N=3$, for example, the $(-3,3/2)$ and $(-2,2)$ sectors share
a discarded level near 4.950459.

`safeguard=0.05` examines **successive** gaps from the nominal cut, here with
`keep=40` and `safeguardmax=8`. At $N=4$ the solver extends the target by two,
retaining 42 multiplets (87 physical states); the resulting gap is
$3.2796023017-3.1749176021=0.1046846996$. The probe takes the decision from the
solver and does not reconstruct it from the gap. In general the number of kept
multiplets can also be larger because of exact degeneracies at the cutoff, or
because all states are kept in the last shell. At $N=0$ all 35 multiplets are
kept and the gap is `NA`.

## Write a probe

Compile against the installation selected by `PATH`:

```sh
nrg-hook-build probe.cc -o probe.so
nrginit++
nrg --hook ./probe.so
```

`nrg-hook-build - -o probe.so` reads the source from standard input. Compilation
requires Python 3, CMake 3.25+, Make, the solver's C++ compiler and matching
development dependencies (including MPI, Boost, HDF5, GMP and BLAS/LAPACK). Use
the same compiler and package environment as for the solver. The program
supplies the installed NRG headers and compiler definitions; it does not need
the source tree of NRG Ljubljana.

A module works only with the build of `nrg` for which it was compiled, because
C++ objects are passed directly. Compile it again after every update. `nrg`
compares an identifier of the build directory and the versions of Boost, fmt,
Eigen, HDF5 and the C++ library; a second build of the same source also rejects
the module, with
`Incompatible NRG hook: rebuild with this installation's nrg-hook-build`.

`nrg-hook-build` uses the first `nrg` in `PATH`, which must be an installed one; for `build/c++/nrg` it stops with `no hook SDK for ...`.
Only one `--hook` can be given, so register all callbacks in one module.

Here is a complete probe printing the number of kept multiplets per sector:

```cpp
#include "probe.hpp"

template<NRG::scalar S> void configure(NRG::Hooks<S> &hooks) {
  hooks.spectrum_ready = [](const NRG::SpectrumContext<S> &c) {
    for (const auto &[I, eig] : c.diag)
      std::cout << c.step.N() << " (" << I << ") " << eig.getnrkept() << '\n';
  };
}
NRG_REGISTER_HOOK(configure)
```

`NRG_REGISTER_HOOK` compiles `configure` for `double` and
`std::complex<double>`; `nrg` calls the one that it uses, once per run. Use
`if constexpr` for code that depends on the scalar type. Keep data between
shells in variables captured by the callbacks, e.g. a shared accumulator.
`hooks.finish` runs after the last sweep, before `DONE` is written; use it to
write totals or to flush files. Report failures by throwing an exception. For
file output, enable stream exceptions and close the stream before returning if
an I/O error must fail the run.

### Data available in the callbacks

Both contexts contain `step`, `params`, `symmetry`, `stats`, `diag` and
`structure` by const reference. `diag` maps `Invar` sector labels to `Eigen<S>`;
`structure` describes their ancestor blocks. The callbacks run on MPI rank 0,
once per shell in each sweep, not for each MPI process, symmetry sector, or
partial-diagonalization pass, and not for the measurement in the seed.
References (including matrix views) are valid **only during the call**; copy the
values that you need later.

* **`spectrum_ready(const SpectrumContext<S>&)`**: forward sweep, after kept
  counts, split eigenvector blocks, scale and total-energy shift are available,
  before basic measurements for this shell or truncation of the stored blocks.
  `stats` does not yet contain the thermodynamics of this shell. Use
  `eig.kept()` or `eig.discarded()` for the kept and discarded states and
  `eig.U` for transformation blocks. Dense eigenvectors need not be present.
  `values.rel_zero(i)` is uncorrected; `values.corr(i)` has the splitting
  correction. With `absolute=true` these quantities are already in physical
  energy units. The Floquet ranking criterion is `values.crit(i)`, not the
  excitation energy. In partial diagonalization `diag` has only the computed
  eigenpairs, while optional `all_values` points to the separate all-eigenvalue
  pass (no matching eigenvectors). `decision` describes the cutoff calculation
  on `diag`; it is null for a shell read from a checkpoint, which contains the
  kept counts but not the details of the safeguard.
* **`operators_recalculated(const OperatorContext<S>&)`**: forward and DM
  sweeps, after the operators have been transformed and before their
  measurement: the matrix elements belong to this shell, the expectation values
  do not yet. Test `step.nrg()`, `step.dmnrg()` or `step.last()` as needed.
  `kept_only` specifies which basis was used; `eig.getnrstored()` is its
  dimension at this call. For a scalar operator use
  `c.operators.ops.at(name).at({I,I})`; for a doublet use `opd` and the ordered
  pair `{bra,ket}`. The matrices `opch` of the chain-end fermion are
  recalculated separately and may still belong to the previous shell.
* **Resumed calculations:** `diag.loaded_from_checkpoint()` is true if the
  eigensystem was read from a checkpoint. A resumed calculation goes through
  these shells again and writes complete outputs; open files anew instead of
  appending to those of the previous run. `configure` and `hooks.finish` are
  called once.

To keep an otherwise unused operator available, put it in `ops` when generating
`data`, then register `hooks.requested.emplace("d", "A_d")`, for example. The
first argument selects the family: `s` singlet, `p` odd-parity singlet, `g`
global singlet, `d` doublet, `t` triplet, `q` quadruplet, `ot` orbital triplet,
`quint` quintet. The solver transforms it in both sweeps, also if no spectrum is
requested. If the operator is missing in the seed, the run stops with an error.
An observable that is not in the seed, or the states of a completed run, are not
available to a hook.

## Verify a solver build

From a configured repository build with tests enabled:

```sh
cmake --build build --target nrg nrginit++ --parallel 2
ctest --test-dir build -R '^installed_hooks$' --output-on-failure --no-tests=error
```

The test installs NRG Ljubljana in a temporary directory, runs a copy of each
installed example, and compares the output with the references. It also checks
partial diagonalization, resumed calculations, operator requests, a complex FDM
calculation with two MPI processes, and that no `DONE` is written after an
error.
