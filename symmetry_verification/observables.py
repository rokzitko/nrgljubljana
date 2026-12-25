"""Observable coverage of the shell comparisons and selected independent CTests."""

from collections import defaultdict

from models import Case

# Only the independently referenced part of each test. In particular, comparing
# two solver runs at a matched truncation cutoff does not qualify either one.
CTESTS = {
    "scientific_siam_qs_T02_rescaled": {
        "QS": {"static": "FDM $1,n_d,D_d$", "mats": "$G_d$"}},
    "scientific_siam_qsz_T02_rescaled": {
        "QSZ": {"static": "FDM $1,n_d,D_d$", "mats": r"$G_{d\sigma}$"}},
    "nrginit_cpp_zero_u1_rkpw": {
        "U1": {"mats": r"$G_{f\sigma}$"}},
    "scientific_qstz_spin_T02": {
        "QSTZ": {"static": r"$T\chi_d$", "mats": "$C_{zz}$"}},
    "scientific_qst_tensor_spectrum": {
        "QST": {"real": "orbital triplet"}},
    "scientific_qj_tensor_spectrum": {
        "QJ": {"real": "$j=3/2$ fermion"}},
    "scientific_matrix_discretization_sl": {
        "SL": {"real": "$A_{ij}$"}},
    "scientific_spin1_kondo": {
        "SP2KSU2 SP2KSZ": {"static": r"ED $k=1,\ldots,6$"}},
    "scientific_sp2k_groups": {
        "SP2KGSU2 SP2KGSZ": {"static": "ED, groups 3+2 to 1+1; transport integrals", "mats": r"$S,Q,E_g$; electron"}},
    "scientific_sp2k_rotations": {
        "SP2K SP2KZ4 SP2KX4 SP2KY4": {"static": r"ED, $S_{\rm imp}^\alpha$", "mats": r"$S_{\rm imp}^\alpha$"}},
    "scientific_spin1_kondo_operators": {
        "QSZ": {"static": "axial traces, weights"},
        "SP2KSZ": {"static": "axial means, traces, weights", "mats": r"$S_{\rm imp}^z,Q_{zz}$", "real": r"$S_{\rm imp}^z,Q_{zz}$"},
        "SP2KSU2": {"static": "tensor weights", "mats": "ranks 1, 2; electron, T-matrix", "real": "ranks 1, 2; electron, T-matrix"}},
    "specchit": {
        "QS QST": {"static": "Curie, dimer"},
        "SPSU2 QSLR SPSU2LR QSTZ": {"static": "Curie"}},
    "tdnrg_quench": {
        "QS": {"time": "$n_d,D_d$"},
        "QSZ": {"time": "$n_d,D_d,S_d^z$"},
        "U1": {"time": r"$n_d,\mathbf S_d$"}},
    "tdnrg_spectral": {
        "QS": {"transient": "$A_d$"},
        "QSZ": {"transient": r"$A_{d\sigma}$"},
        "U1": {"transient": r"$A_{d\sigma},A_{\uparrow\downarrow}$"}},
    "tdnrg_work": {
        "QS U1": {"time": "work, echo"}},
}


def moments(fields):
    """Display the extra columns actually compared with ED, in solver order."""
    symbols = {"Sz": "S_z", "Jz": "J_z", "Tz": "T_z", "Q": "Q",
               "Q1": "Q_1", "Q2": "Q_2", "Q3": "Q_3"}
    labels = []
    for field in fields:
        if field in ("T", "<E>", "<E^2>", "C", "F", "S"):
            continue
        if field == "Tchi_z":
            labels.append(r"$T\chi_z$")
            continue
        name, _, power = field.strip("<>").partition("^")
        symbol = symbols[name.removeprefix("s")]
        if name.startswith("s"):
            labels.append(r"$\mathrm{var}(" + symbol + ")$")
        else:
            labels.append("$" + symbol + ("^" + power if power else "") + "$")
    return ", ".join(labels) or "—"


def local_mean(case):
    probes = {"U": r"$\sum_a q_a^2$", "V": r"$\sum_a n_a$", "C": "$Q_0^2$",
              "K": r"$S_{\rm imp}^z s_0^z$", "Kg": r"$S_{\rm imp}^z\sum_a(J_a/J_0)s_{0a}^z$",
              "Ka": r"$S_{\rm imp}^z$", "Kga": r"$S_{\rm imp}^z$", "Kr": rf"$S_{{\rm imp}}^{case.axis or 'z'}$"}
    probe, = (probes[key] for key in case.terms if key in probes)
    return probe


def overview(entries, verified, supplementary):
    extra = {name: defaultdict(list) for name in entries}
    for test, groups in CTESTS.items():
        if test not in (supplementary or ()):
            continue
        for group, checks in groups.items():
            for name in group.split():
                if name in extra:
                    for column, label in checks.items():
                        extra[name][column].append(label)

    count = len(verified)
    tensors = sum(Case(name, False).tensor for name in verified)
    lines = [
        "## Independently checked observables",
        "",
        f"**{count}/{len(entries)} symmetries passed all four checks:** shell thermodynamics, a local",
        "expectation value, a Matsubara correlator and real-frequency spectral weights. Each",
        "requires agreement with independent ED in both real and complex arithmetic.",
        "",
        "- **Shell moments:** in addition to the columns shown, every `td` comparison includes",
        "  temperature, both scaled energy moments, heat capacity, free energy and entropy.",
        r"  Numbered charges refer to entire channels. $T\chi_z$ is the variance of total $S_z$.",
        f"- **Local means:** {count - tensors} direct `custom` comparisons and {tensors} derived from spin tensors.",
        r"  At site zero, $n_a$ counts particles in orbital $a$, $q_a=n_a-1$ for spinful orbitals,",
        r"  $Q_0=\sum_a q_a$, and $s_0^z$ sums the electron spin over channels. Brackets are implicit.",
        "- **Both axes:** the operator shown is tested at imaginary frequencies and on the signed",
        r"  real-frequency grid. FDM denotes the full density matrix method; FT denotes finite-temperature",
        r"  NRG from the final shell. The operator is the local $O$ except for `SP2KSU2` and `SP2KGSU2`.",
        "",
    ]
    headers = ["Symmetry", "Extra `td` moments", "Local $O$", "Both axes"]
    if supplementary is None:
        lines += ["Use `--with-ctest` to include the supplementary operator and spectral tests.", ""]
    else:
        lines += [
            f"The last four columns come from separate calculations ({len(supplementary)}/{len(CTESTS)} CTests passed).",
            "Only comparisons against ED or analytic results are listed. Saved-output regressions,",
            "agreement between symmetries and convergence tests are excluded. A dash means no",
            "additional check in this run.",
            "",
        ]
        missing = CTESTS.keys() - supplementary
        if missing:
            lines += ["Failed, skipped or unavailable: " + ", ".join(f"`{t}`" for t in sorted(missing)) + ".", ""]
        headers += ["Other static or operator checks", "Other Matsubara", r"Other real $\omega$", "Quench"]
    lines += ["| " + " | ".join(headers) + " |", "|" + " --- |" * len(headers)]
    for name, row in extra.items():
        cells = [f"`{name}`"]
        if name in verified:
            case = Case(name, False)
            cells += [moments(verified[name]), local_mean(case), r"FT $S_{\rm imp}^z$" if case.tensor else "FDM $O$" if case.fdm else "FT $O$"]
        else:
            cells += ["incomplete"] * 3
        if supplementary is not None:
            cells += ["; ".join(row[key]) or "—" for key in ("static", "mats", "real")]
            cells.append("; ".join(row["time"] + row["transient"]) or "—")
        lines.append("| " + " | ".join(cells) + " |")
    if supplementary is not None:
        lines += ["", REFERENCES]
    return lines


REFERENCES = r"""### What the supplementary checks measure

- **[Anderson impurity](../test/scientific/validate_siam.py):** finite-chain ED at $T=0.2$ checks
  full density matrix (FDM) thermodynamics $E,C,F,S$ in `tdfdm` and three `customfdm` means:
  the identity, occupation $n_d$ and double occupancy
  $D_d=n_{d\uparrow}n_{d\downarrow}$. The Lehmann sum gives both parts of the impurity Green
  function at 64 positive Matsubara frequencies, per spin in `QS` and for both spins in `QSZ`.
  [U1](../test/models/zero_u1/README.md) instead checks both spins of the endpoint Green function
  of a free three-site chain at five frequencies against its analytic resolvent.
- **Static spin response:** [Curie and dimer](../test/unit/core/specchit.cpp) are unit tests of
  $T\chi$ with supplied operator matrices. They check free spins $1/2$ and $1$, local and global
  scalar normalizations, and, for the dimer, a four-state Lehmann sum. [QSTZ](../test/scientific/validate_qstz_spin.py)
  also checks the solver against Wick contractions: local $T\chi_d$ at two shell temperatures
  and the FDM spin correlator $C_{zz}$ at four bosonic frequencies including zero, with
  $\chi_d=-C_{zz}(0)$ at the same temperature.
- **[Multichannel Kondo energies](../test/scientific/validate_spin1_kondo.py):** `SP2KSU2` and `SP2KSZ`
  cover $S=1$ for $k=1,\ldots,6$ and all 15 pairs with $0<2S<k\le 6$. The SU(2) runs
  use isotropic exchange, the axial runs anisotropic exchange and a local quadratic term.
  ED checks the complete seed and, after adding a site, the full spectrum for $k\le 3$
  or selected charge sectors for $k=4,5,6$. These are finite-chain checks.
- **[Grouped channels](../test/scientific/validate_sp2k_groups.py):** ED checks the spectra of five channels
  divided into groups, and for groups 1+1 the correlators of the impurity spin and quadrupole, the exchange
  terms $E_g=\mathbf S\cdot\mathbf s_g$ and the site-zero electron of each group.
- **[Rhombic anisotropy and transverse fields](../test/scientific/validate_sp2k_rotations.py):** ED in the complete
  spin–Fock basis checks the spectrum in each rotation sector, thermal means and Matsubara correlators
  of a Cartesian spin component.
- **[Kondo impurity operators](../test/scientific/validate_spin1_kondo_operators.py):** axial operators are
  $S_{\rm imp}^z$ and $Q_{zz}=(S_{\rm imp}^z)^2-S(S+1)/3$. ED checks their signed traces and transition
  weights between energy eigenspaces in `QSZ` and `SP2KSZ`, and their thermal means in `SP2KSZ`.
  For `SP2KSU2` ED checks the corresponding rank-one and rank-two tensor weights.
  The response tests compare unbroadened commutator bins and four Matsubara values per operator:
  finite-temperature NRG for both symplectic types, also FDM with equal-time and elastic weights
  for `SP2KSZ`. For `SP2KSU2`, Fock ED also checks the site-zero electron, the exchange vertex and
  their mixed correlator: signed fermionic bins, four Matsubara values and the thermal transport
  integral per spin and channel. These tests do not determine every matrix-element phase.
- **Equilibrium spectra:** [two-site analytic results](../test/scientific/validate_tensor_spectra.py)
  check FDM weights near both poles and leakage elsewhere. For hopping $t>0$, `QST` has orbital
  weights $\pm\tanh(t/(2T))$ at $\pm 2t$; `QJ` has weight $1/2$ at each of $\pm t$.
  [SL](../discretization/SL/validation/check_chain.py) diagonalises the supplied one-particle
  chain and broadens its poles independently to check the FDM spectral matrix, including
  complex off-diagonal entries, for two and three orbitals.
- **Quenches:** ED checks [local means versus time](../test/tdnrg/check_quench.py) and
  [Lorentzian-broadened impurity spectra](../test/tdnrg/check_spectral.py) $A(\omega,t)$.
  `U1` includes all three spin components and the up–down spectral element.
  The [work test](../test/tdnrg/check_work.py) compares binned work probabilities and the
  complex thermal Loschmidt amplitude with ED; the echo is its squared modulus."""
