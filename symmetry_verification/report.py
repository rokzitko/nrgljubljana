"""Generate the Markdown record of the finite-chain comparisons."""

import platform
import subprocess
from pathlib import Path

import numpy as np
import scipy
from exact import FREQUENCIES, MESH
from models import MODELS, Case, impurity_spins
from observables import CTESTS, overview


def source_revision():
    try:
        return subprocess.check_output(["git", "describe", "--always", "--abbrev=12", "--dirty", "--match", ""],
                                       cwd=Path(__file__).parent, text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def write_report(path, entries, results, energy_tol, thermal_tol, flow_tol, response_tol, supplementary=None):
    rows = {(r.name, r.mode, r.spin): r for r in results}
    passed = [r for r in results if r.status == "PASS"]
    models, checks, failures = [], [], []
    verified = {}
    for name, group in entries.items():
        runs, status = [], []
        for mode in ("real", "complex"):
            outcome = "PASS"
            for spin in impurity_spins(name):
                r = rows.get((name, mode, spin))
                if r and r.status == "PASS":
                    runs.append(r)
                else:
                    outcome = r.status if r else "MISSING"
                    reason = " ".join(r.reason.split()).replace("`", "'") if r else "no result"
                    label = mode if spin is None else f"{mode}, S={spin}"
                    failures.append(f"- `{name}` ({label}): `{reason}`")
            status.append(outcome)
        complete = name in MODELS and status == ["PASS", "PASS"]
        if name in MODELS:
            case = Case(name, False)
            models.append(f"| `{name}` | {group} | {case.channels} × {case.sites} | "
                          f"`{' '.join(case.labels)}` | {' '.join(case.terms)} |")
        else:
            models.append(f"| `{name}` | {group} | — | — | unassigned |")
        if complete:
            verified[name] = runs[0].td_fields
            numbers = (f"{sum(r.states for r in runs):,} | {sum(r.sectors for r in runs):,} | "
                       f"{max(r.energy for r in runs):.2e} | {max(r.thermal for r in runs):.2e} | "
                       f"{max(r.local for r in runs):.2e} | {max(r.mats for r in runs):.2e} | {max(r.bins for r in runs):.2e}")
        else:
            numbers = "— | — | — | — | — | — | —"
        checks.append(f"| `{name}` | {status[0]} | {status[1]} | {numbers} |")

    count = len(verified)
    summary = f"{count} of {len(entries)} registered symmetry types passed the finite-chain checks"
    total = sum(r.states for r in passed)
    sectors = sum(r.sectors for r in passed)
    lines = [
        "# Independent verification of NRG symmetries against exact diagonalization",
        "",
        f"**{summary}.** {len(passed)} of {2*sum(len(impurity_spins(name)) for name in entries)} runs passed.",
        f"These runs compared {total:,} many-body states in {sectors:,} shell-resolved sectors,",
        "counting repeated energies and all multiplet components. They also compared",
        f"**{len(passed) * len(FREQUENCIES):,} Matsubara values** and **{len(passed) * 2 * len(MESH):,} signed spectral bins**.",
        "",
    ]
    if passed:
        lines += [
            f"Maximum absolute errors: energies **{max(r.energy for r in passed):.2e}**,",
            f"thermodynamics **{max(r.thermal for r in passed):.2e}**, local means **{max(r.local for r in passed):.2e}**,",
            f"Matsubara values **{max(r.mats for r in passed):.2e}**, bin weights **{max(r.bins for r in passed):.2e}**.",
            "",
        ]
    lines += [
        *overview(entries, verified, supplementary),
        "",
        "## Finite-chain results",
        "",
        "Each row combines real and complex calculations, including the seed and every subsequent shell.",
        r"The SP2K rows require all six impurity spins $S=1/2,1,3/2,2,5/2,3$ in each arithmetic mode.",
        "The last five columns give maximum absolute errors across these runs.",
        "Thermal and local errors include the fixed-temperature FDM checks where applicable.",
        "The last two columns compare the complex correlator and the complex weight of every",
        "unbroadened bin, including bins expected to be empty. Incomplete rows receive no credit.",
        "",
        "| Symmetry | Real | Complex | States | Sectors | Energy | Thermal | Local | Mats. | Bins |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        *checks,
        "",
        "### Finite-chain failures and missing cases",
        "",
        *(failures or ["None."]),
        "",
        "## Finite-chain models",
        "",
        "The build set comes from [the symmetry registry](../c++/symmetries.def). Size is channels ×",
        "sites per channel, including site zero. Labels are in solver order; term keys below specify the",
        "Hamiltonian in addition to the hopping along each chain.",
        "",
        "| Symmetry | Set | Size | Labels | Terms |",
        "| --- | --- | --- | --- | --- |",
        *models,
        "",
        MODEL_DESCRIPTION,
        "",
        "## Finite-chain comparison and acceptance criteria",
        "",
        METHOD,
        "- Absolute many-body energies and the accumulated ground-state energy must agree to",
        f"  `{energy_tol:.0e}`. The absolute energies in `annotated.dat` have 17 significant digits.",
        f"  The separate reconstruction from `flow.jsonl` must agree with them to `{flow_tol:.0e}`",
        "  (12 significant digits in the scaled excitations).",
        f"- Every thermodynamic field and local expectation value must agree to `{thermal_tol:.0e}`",
        "  in absolute units. The shell scale and temperature are checked to `1e-14`.",
        f"- Both frequency grids must agree to `1e-13`, and every complex value to `{response_tol:.0e}`",
        "  in absolute magnitude of the difference. On each axis ED must give a signal above",
        "  `1e-6` at a positive frequency above the lowest bin. There is no relative tolerance.",
        "",
        RESPONSE_METHOD,
        "",
        "## Reproduction",
        "",
        f"Source checkout: `{source_revision()}`. Host: {platform.system()} {platform.machine()},",
        f"Python {platform.python_version()}, NumPy {np.__version__}, SciPy {scipy.__version__}.",
        "",
        REPRODUCTION,
        "",
        "## Conclusion",
        "",
        "The score is the fraction of registry names passing every required finite-chain check in both arithmetic modes,",
        "including separately registered variants. Missing, unsupported, failed or inconclusive",
        "cases stay in the denominator. This measures coverage of these finite-chain tests,",
        "not a probability of correctness. The score requires one nontrivial equilibrium autocorrelator",
        "on both frequency axes per symmetry. Supplementary tests do not enter the score.",
        "It does not establish coverage of every operator family, anomalous Green functions,",
        "self-energies, quenches, truncation schemes or the continuum limit.",
        "",
        f"**{summary}: {100 * count / len(entries):.2f}%.**",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(lines[-1].strip("*"), path)
    return int(count != len(entries) or (supplementary is not None and supplementary != CTESTS.keys()))


MODEL_DESCRIPTION = r"""The half-bandwidth and Boltzmann constant are one. The real run uses
$\Lambda=3$ and `dsyevd`; the complex run uses $\Lambda=2.4$ and `zheevd`.
Both use a flat band, Yoshida discretization and $z=1$. With $x=1/\Lambda$,
the hopping from site $n$ to $n+1$ is

$$
t_n=\frac{(1+x)x^{n/2}(1-x^{n+1})}{2\sqrt{(1-x^{2n+1})(1-x^{2n+3})}}.
$$

All local terms act at site zero unless specified. For spinful orbital $a$,
$n_a$ is its occupation, $q_a=n_a-1$, $\boldsymbol s_a$ its spin, and
$p_a^\dagger=c_{a\uparrow}^\dagger c_{a\downarrow}^\dagger$. Channels start at zero.

- `U`: $0.19\sum_a q_a^2$. `e`: $0.07\sum_a q_a$.
- `J`: $0.17\mathbf{s}_0\cdot\mathbf{s}_1$. `I`: $0.075\mathbf{I}_0\cdot\mathbf{I}_1$
  with $I_a^z=q_a/2$ and $I_a^+=p_a^\dagger$ on the same sublattice.
- `h`: spin-conserving hopping 0.11 between channels 0 and 1, plus its adjoint.
  For `ISO2` and `ISO2LR` these orbitals have opposite isospin staggering.
- `B`: $0.13s_0^z$, summed over both channels for mirror symmetry.
  In `QSZTZ` the field acts on the orbital with projection zero.
  `X`: $0.08s_0^x$, with an additional $0.06s_0^y$ in the complex run.
- `F`: $0.09(s_0^+s_1^+ + s_0^-s_1^-)$, which changes spin projection by two.
- `D`: pair creation with amplitude 0.11 on every site (complex run: $0.11+0.07i$),
  plus 0.04 at site zero, and the Hermitian conjugate. Only `D`, `X` and `Kr` in `SP2K` introduce
  imaginary couplings; the other complex runs use complex arithmetic on real Hamiltonians.
- `V`: spinless levels $(0.07,-0.11,0.16)$ in channel order, using the first two
  for `SL`, and repulsion $0.23\sum_{a<b} n_a n_b$.
- `C`: three orbitals with projections $m=1,0,-1$ and
  $0.12Q_0^2+0.07Q_0+0.024\mathbf{T}_0^2-0.035\mathbf{S}_0^2$.
  Here $Q_0=\sum_a q_a$ and $\mathbf{T}_0,\mathbf{S}_0$ are the total site-zero
  orbital and spin moments. `L`: $0.09T_0^z$. `LS`: 0.15 times the occupation of
  the $j=1/2$ doublet. ED constructs the one-electron projector
  $(1-2\mathbf{l}\cdot\mathbf{s})/3$ in the uncoupled basis.
- `K` and `Ka`: a spin $S$ coupled to both channels.
  The longitudinal and transverse exchange, axial anisotropy and field
  $(J_z,J_\perp,D,B)$ are $(0.24,0.24,0,0)$ and $(0.24,0.18,0.05,0.07)$,
  respectively. The impurity terms are $D(S_{\rm imp}^z)^2+B S_{\rm imp}^z+D_4(S_{\rm imp}^z)^4$,
  with $D_4=0.013$ for `Ka` at $S\ne 1$ and zero otherwise.
- `Kg` and `Kga`: isotropic exchange 0.24 with channel 0 and 0.15 with channel 1, each channel
  a separate symplectic group. `Kga` adds the impurity terms of `Ka`.
- `Kr`: the exchange, $D$ and $D_4$ of `Ka` with the rhombic term $0.04[(S_{\rm imp}^x)^2-(S_{\rm imp}^y)^2]$.
  A field 0.07 acts along the axis of the conserved $\pi$ rotation. In `SP2K`, where no rotation is
  conserved, it acts along $x$ and $z$, with an additional $-0.03S_{\rm imp}^y$ in the complex run.

All exchange constants are those of the discretized Hamiltonian, $J_0=A_\Lambda J$. The input files
contain $J=J_0/A_\Lambda$, with $A_\Lambda=\frac{\Lambda+1}{2(\Lambda-1)}\ln\Lambda$ the correction
that `instantiate` applies for the Yoshida discretization. The comparison therefore also tests this factor."""


METHOD = r"""[The driver](verify.py) generates fresh [model inputs](models.py), runs
`nrginit++` (or `instantiate --sp2k-kondo`) and the compiled `nrg`, and requires
`DONE`. It verifies the symmetry, quantum-number labels, arithmetic, full level
counts and absence of discarded states. `keep=10000` exceeds every tested Hilbert
space dimension. No broadening, energy fitting or truncation enters the comparison.

[The ED calculation](exact.py) constructs creation matrices with fermionic signs
in the occupation basis and diagonalises the complete finite Hamiltonian anew
at each length. It uses the independent [Kondo reference](../test/scientific/validate_spin1_kondo.py)
for the spin–Fock product Hamiltonian, symplectic weights and analytical chain
formulas. For `Kr` it builds the complete spin–Fock matrix in the laboratory frame and
projects it onto the eigenspaces of $\exp(-i\pi S^\alpha_{\rm tot})$ obtained from the total
spin along the rotation axis $\alpha$. It reads no solver coefficients, seed eigenvectors
or reference outputs.

- Each reduced level is expanded into physical spin, charge, orbital or total
  angular momentum projections. Isospin contributes $Q=2I_z$. For the symplectic
  representations the Freudenthal recursion counts each channel-charge weight.
  The number of components must equal the reported multiplicity. The exact and
  expanded spectra must have identical sector keys and counts, and agree level by
  level after sorting within each sector. `NONE` has a single sector.
- For mirror symmetry ED diagonalises the signed fermionic channel exchange.
  In `ISO2LR` each isospin lowering reverses parity. `P` and `PP` use fermion
  parity, globally or by channel. The `SSZ` label is $2S_z+1$, reduced modulo four
  for `QSZ4` and `SPZ4`. The `R4` label is $2S_\alpha$ modulo four. Spinless charges count particles in the seed and subtract
  one per added orbital. For the electronic models ED checks for forbidden couplings
  before splitting the matrix. The Kondo reference builds each conserved block directly.
- The shell ending at site $N$ has scale $\omega_N=(1+x)\Lambda^{(1-N)/2}/2$
  and temperature $T=\omega_N/1.3$. The scaled excitation $e$ corresponds to
  $E=E_0+\omega_N e$. The canonical trace uses $y=(E-E_0)/T$ and
  $Z=\sum_i e^{-y_i}$. It tests the first two moments of $y$, heat capacity,
  $-\ln Z$, entropy and all symmetry-specific moments in `td`, including the
  connected spin variance for the symplectic cases.
- Local traces use ED eigenvectors and the operators listed in the overview."""


RESPONSE_METHOD = r"""### Equilibrium response and fixed-temperature means

For the Hermitian operator $A$ in **Both axes**, ED transforms its physical matrix
into the energy basis separately in each conserved projection sector. These operators
preserve all the projections used in ED. At $T_\ast=0.17$, let $p_i$ be the normalised
Boltzmann probability of a physical state and $\Delta=E_j-E_i$. For $\Delta>0$ the
commutator weights at $\pm\Delta$ are $\pm w_{ji}$, where
$w_{ji}=(p_i-p_j)\lvert A_{ji}\rvert^2$. The full Matsubara correlator is

$$
G(i\nu_n)=-\sum_{\Delta>0}\frac{2\Delta w_{ji}}{\nu_n^2+\Delta^2}
-\frac{\delta_{n0}}{T_\ast}\sum_{E_i=E_j}p_i\lvert A_{ji}\rvert^2.
$$

The second sum includes off-diagonal pairs within degenerate eigenspaces
(energy differences at most $10^{-12}$). The comparison uses $\nu_n=2\pi n T_\ast$
for $n=0,\ldots,7$, directly from the Lehmann sum. Separately, ED distributes each
line between adjacent points in log frequency, 128 intervals per decade from
$10^{-8}$ to $10$ on each sign. Trimming and broadening are disabled.

- **FDM:** without truncation only the final shell contributes. ED also checks
  the absolute energy, heat capacity, free energy and entropy in `tdfdm` at $T_\ast$.
  For all electronic models it checks the local mean in `customfdm` at `fdmexpvn=0`.
  `SP2KSZ` supports FDM spectra but not `fdmexpv`.
- **FT (all other `SP2K` types):** the solver evaluates the correlator with the canonical
  density matrix of a shell. Without truncation the Matsubara correlator is that of the complete
  finite chain. With one site added to the seed there is a single patch, so the real-frequency bins
  also contain the full spectrum of this chain. ED uses the same formula as for FDM. For the
  spin tensors of `SP2KSU2` and `SP2KGSU2` the output refers to one Cartesian component.
  This does not test the patching of several shells.

### Local spin correlation in `SP2KSU2` and `SP2KGSU2`

ED traces $S_{\rm imp}^z\sum_a(J_a/J_0)s_{0a}^z$ directly in the spin–occupation basis at each shell
temperature, with $a$ the channel. The solver supplies a spin tensor rather than a scalar `custom` column.
With $A=S_{\rm imp}^z$ and isotropic exchange $J_a$ (equal for both channels in `SP2KSU2`), the first moment obeys

$$
\sum_{ij} p_i(E_j-E_i)\lvert A_{ji}\rvert^2
=\tfrac12\langle[A,[H,A]]\rangle
=-\sum_a J_a\langle S_{\rm imp}^z s_{0a}^z\rangle .
$$

Here $p_i$ is evaluated at the shell temperature. The double commutator gives minus
the transverse exchange, whose two components have equal means by isotropy.
The solver side uses the unpatched energies and `S_imp` matrix blocks in `raw.h5`,
with the [one-component reduction factor](../docs/docs/operator-conventions.md#sp2ksu2-spin-tensors).
The equal-time weight must also equal $S(S+1)/3$."""


REPRODUCTION = r"""From the repository root, use the [build prerequisites](../README.md)
and Python 3.10 or later with NumPy, SciPy and h5py. For the [supplementary tests](observables.py),
use NumPy 1.26 or later (below 3) and put `h5dump` in `PATH`. No Mathematica kernel is needed.

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/nrgljubljana/" -DSYM_MORE=ON -DSYM_ALL=ON \
  -DBuild_Tests=ON -DTEST_SCIENTIFIC=ON -DTEST_CHAIN_RKPW=ON -DPython3_EXECUTABLE="$(command -v python3)"
cmake --build build --target nrg nrginit++ instantiate specchit mixchain broaden --parallel 2
python3 -B symmetry_verification/verify.py --build build --with-ctest
```

Omit `--with-ctest` for the finite-chain comparisons alone. The driver replaces
`symmetry_verification/REPORT.md` and returns nonzero if any requested comparison
fails, is skipped or is missing. Use `--report PATH` for a separate report and
`--keep-runs DIR` to retain inputs, outputs and logs in a new directory."""
