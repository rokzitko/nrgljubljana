"""Physical-basis reference, independent of the seed, NRG iterations and output."""

import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from models import BINS, LOG_MAX, LOG_MIN, MATS, TEMPERATURE
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "test" / "scientific"))
import validate_spin1_kondo as kondo_ed

FREQUENCIES = 2 * np.pi * TEMPERATURE * np.arange(MATS)
MESH = 10. ** (LOG_MIN + np.arange((LOG_MAX - LOG_MIN) * BINS + 1) / BINS)


def create(mode, states):
    """Creation matrix with bit 0 first in the ordered product of creators."""
    bit = 1 << mode
    columns = states[(states & bit) == 0]
    signs = [(-1.) ** int(s & (bit - 1)).bit_count() for s in columns]
    return sparse.csr_matrix((signs, (columns + bit, columns)), shape=(len(states),) * 2)


def hermitian(a):
    return a + a.conj().T


def local_terms(case, cr, n):
    """Return a diagonal potential, the local probe, and off-diagonal terms."""
    k = case.channels
    terms = case.terms
    hop = 0 * cr[0]
    if "h" in terms:
        stride = 1 if case.spinless else 2
        for i in range(stride):
            hop += 0.11 * hermitian(cr[i] @ cr[stride + i].T)
    if case.spinless:
        probe = n[:k].sum(axis=0)
        potential = np.array([0.07, -0.11, 0.16])[:k] @ n[:k] + 0.23 * probe * (probe - 1) / 2
        return potential, probe, hop

    q = n[:2*k:2] + n[1:2*k:2] - 1
    sz = (n[:2*k:2] - n[1:2*k:2]) / 2
    if "C" in terms:
        total = q.sum(axis=0)
        probe = total**2
        potential = 0.12 * probe + 0.07 * total
        # A^2 = A_z^2 + (A_+ A_- + A_- A_+)/2, for A = T, S.
        orbital_plus = np.sqrt(2) * sum(cr[i] @ cr[i+2].T for i in range(4))
        spin_plus = sum(cr[i] @ cr[i+1].T for i in (0, 2, 4))
        potential += 0.024 * (q[0] - q[2])**2 - 0.035 * sz.sum(axis=0)**2
        for coefficient, plus in ((0.024, orbital_plus), (-0.035, spin_plus)):
            hop += (coefficient / 2) * (plus @ plus.T + plus.T @ plus)
        if "L" in terms:
            potential += 0.09 * (q[0] - q[2])
        if "LS" in terms:
            # P_{j=1/2} = (1 - 2 l.s)/3 for a single l=1, s=1/2 electron.
            potential += 0.05 * (total + 3 - 2 * (sz[0] - sz[2]))
            hop -= 0.05 * np.sqrt(2) * hermitian(cr[1] @ cr[2].T + cr[3] @ cr[4].T)
    else:
        probe = (q**2).sum(axis=0)
        potential = 0.19 * probe
        if "e" in terms:
            potential += 0.07 * q.sum(axis=0)
    if "B" in terms:
        potential += 0.13 * (sz.sum(axis=0) if case.mirror else sz[1 if k == 3 else 0])
    flip = cr[0] @ cr[1].T
    if "X" in terms:
        hop = hop + hermitian((0.04 - (0.03j if case.complex_data else 0)) * flip)
    if "J" in terms:
        other = cr[2] @ cr[3].T
        potential += 0.17 * sz[0] * sz[1]
        hop += 0.085 * hermitian(flip @ other.T)
        if "F" in terms:
            hop += 0.09 * hermitian(flip @ other)
        if "I" in terms:
            potential += 0.075 * q[0] * q[1] / 4
            hop += (0.075 / 2) * hermitian(cr[0] @ cr[1] @ cr[3].T @ cr[2].T)
    return potential, probe, hop


def fock_problem(case, sites):
    k = case.channels
    width = k if case.spinless else 2*k
    modes = width * sites
    states = np.arange(1 << modes)
    cr = [create(i, states) for i in range(modes)]
    n = (states[None, :] >> np.arange(modes)[:, None]) & 1
    potential, probe, h = local_terms(case, cr, n)
    h += sparse.diags(potential)
    for i in range(modes - width):
        h += kondo_ed.wilson_hopping(i // width, case.lam) * hermitian(cr[i] @ cr[i + width].T)
    if "D" in case.terms:
        gap = 0.11 + (0.07j if case.complex_data else 0.)
        for i in range(0, modes, 2):
            delta = gap + (0.04 if i < width else 0.)
            h = h + hermitian(delta * (cr[i] @ cr[i+1]))

    # Labels of physical weight spaces, not reduced multiplet labels. The
    # spinless seed counts particles; each additional orbital subtracts one.
    counts = n.reshape(sites, k, -1, len(states)).sum(axis=(0, 2))
    charge = counts - (sites - 1 if case.spinless else sites)
    total = charge.sum(axis=0)
    weights = {"Q": total, "II": total, "x": 0 * total}
    for a in range(k):
        weights[f"Q{a+1}"] = weights[f"II{a+1}"] = charge[a]
    if not case.spinless:
        spin = n[::2].sum(axis=0) - n[1::2].sum(axis=0)
        weights["SS"] = spin
        weights["SSZ"] = spin % 4 if case.name in ("QSZ4", "SPZ4") else spin
        if k == 3:
            weights["T"] = weights["TZ"] = counts[0] - counts[2]
            weights["JJ"] = spin + 2 * weights["T"]
        if case.name == "P":
            weights["P"] = (-1) ** counts[0]
        if case.name == "PP":
            weights["Pa"], weights["Pb"] = (-1) ** counts
    if case.mirror:
        transform, weights["P"] = mirror_basis(states, sites)
        h = transform.T @ h @ transform
        # All other labels and the probe are diagonal and reflection invariant.
    return h, probe, np.stack([weights[key] for key in case.labels], axis=1)


def mirror_basis(states, sites):
    """Exchange equal-spin modes between channels, including fermionic signs."""
    swapped = np.zeros_like(states)
    sign = np.ones_like(states)
    for site in range(sites):
        a = (states >> (4*site)) & 3
        b = (states >> (4*site + 2)) & 3
        swapped |= (4*a + b) << (4*site)
        # Swapping two groups of creators gives (-1)^(n_a n_b).
        sign *= np.where(np.isin(a, [1, 2]) & np.isin(b, [1, 2]), -1, 1)
    # Use the lower index of each pair for the even combination, the upper
    # for the odd one. A fixed occupation pattern can itself be odd.
    parity = np.where(states == swapped, sign, np.sign(swapped - states))
    x = sparse.csr_matrix((sign, (swapped, states)), shape=(len(states),) * 2)
    transform = (sparse.eye(len(states)) + x @ sparse.diags(parity, dtype=float)) @ sparse.diags(
        np.where(states == swapped, 0.5, 1 / np.sqrt(2)))
    return transform, parity


def bath_correction(case):
    """A_Lambda of the Yoshida discretization, by which the initializers multiply the exchange."""
    return kondo_ed.bath_correction(case.lam)


def spin_matrices(spin):
    """Sx, Sy, Sz in the basis of ascending projection."""
    m = np.arange(-spin, spin + 1)
    plus = np.diag(np.sqrt((spin - m[:-1]) * (spin + m[:-1] + 1)), -1)
    return (plus + plus.T) / 2, (plus - plus.T) / 2j, np.diag(m)


def rotation_blocks(case, sites):
    """Impurity with rhombic anisotropy and arbitrary field directions: only charge and a pi rotation are conserved."""
    k, c = case.channels, case.coupling
    modes = 2 * k * sites
    states = np.arange(1 << modes)
    cr = [create(i, states) for i in range(modes)]
    electrons = []
    for up, down in zip(cr[::2], cr[1::2]):
        plus = up @ down.T
        electrons.append((hermitian(plus) / 2, (plus - plus.T) / 2j, (up @ up.T - down @ down.T) / 2))
    s = spin_matrices(case.spin)
    unit, bath = sparse.eye(len(s[0])), sparse.eye(len(states))
    local = c["D"] * s[2]@s[2] + c["D4"] * np.linalg.matrix_power(s[2], 4) + c["E"] * (s[0]@s[0] - s[1]@s[1])
    local = local + sum(b * x for b, x in zip((c["Bx"], c["By"], c["B"]), s))
    h = sparse.kron(local, bath)
    for axis, j in enumerate((c["jperp"], c["jperp"], c["jz"])):
        h = h + sum(j[a] * sparse.kron(s[axis], electrons[a][axis]) for a in range(k))
    for i in range(modes - 2*k):
        h = h + kondo_ed.wilson_hopping(i // (2*k), case.lam) * sparse.kron(unit, hermitian(cr[i] @ cr[i + 2*k].T))
    axis = "xyz".index(case.axis or "z")
    probe = sparse.kron(s[axis], bath).tocsr()
    total = (probe + sum(sparse.kron(unit, e[axis]) for e in electrons)).tocsr()
    h = h.tocsr()
    n = (states[None, :] >> np.arange(modes)[:, None]) & 1
    charge = np.tile(n.reshape(sites, k, 2, -1).sum(axis=(0, 2)) - sites, len(s[0]))
    for q in sorted(set(map(tuple, charge.T))):
        i = np.flatnonzero((charge == np.array(q)[:, None]).all(axis=0))
        outside = np.setdiff1d(np.arange(charge.shape[1]), i)
        if abs(h[i][:, outside]).max() > 1e-14:
            raise ValueError("ED Hamiltonian mixes channel charges")
        hq, op = (matrix[i][:, i].toarray() for matrix in (h, probe))
        if case.axis is None:
            yield tuple(map(int, q)), hq, op, op
            continue
        m, vectors = np.linalg.eigh(total[i][:, i].toarray())
        residues = np.rint(2 * m).astype(int) % 4
        for r in sorted(set(residues)):
            basis = vectors[:, residues == r]
            projected = basis.conj().T @ hq @ basis
            if np.max(np.abs(hq @ basis - basis @ projected)) > 1e-13:
                raise ValueError("ED Hamiltonian breaks the pi rotation")
            local_op = basis.conj().T @ op @ basis
            yield (int(r), *map(int, q)), projected, local_op, local_op


def blocks(case, sites):
    if case.kondo and case.terms == ("Kr",):
        yield from rotation_blocks(case, sites)
        return
    if case.kondo:
        c = case.coupling
        for (q, spin), basis, h in kondo_ed.fock_hamiltonians(case.channels, sites, (c["jz"], c["jperp"], c["D"]), case.lam,
                                                             field=c["B"], spin=case.spin, d4=c["D4"]):
            impurity = np.array([m for _, m in basis])
            if case.tensor:
                # Direct trace of Sz_imp times the spin projections on site zero, weighted by J_a/J_0.
                site = np.array([sum(j / c["jz"][0] * (((s >> (2*a)) & 1) - ((s >> (2*a+1)) & 1))
                                     for a, j in enumerate(c["jz"])) / 2 for s, _ in basis])
                yield (spin, *q), h, impurity * site, impurity
            else:
                yield (spin, *q), h, impurity, impurity
        return
    h, probe, labels = fock_problem(case, sites)
    sectors = defaultdict(list)
    for i, row in enumerate(labels):
        sectors[tuple(map(int, row))].append(i)
    # Never discard a coupling merely because the assumed sectors forbid it.
    # Reflection projection can leave roundoff after cancellation of two terms.
    coo = h.tocoo()
    forbidden = np.any(labels[coo.row] != labels[coo.col], axis=1)
    if not np.all(np.abs(coo.data[forbidden]) < 1e-14):
        raise ValueError("ED Hamiltonian mixes the proposed weight sectors")
    for key, indices in sectors.items():
        local = probe[indices]
        yield key, h[indices][:, indices].toarray(), local, local


def thermal(case, spectra, probes, temperature):
    energies = np.concatenate(list(spectra.values()))
    x = (energies - energies.min()) / temperature
    w = np.exp(-x)
    log_z = np.log(w.sum())
    w /= w.sum()
    e, e2 = w @ x, w @ x**2
    td = {"T": temperature, "<E>": e, "<E^2>": e2, "C": e2 - e**2, "F": -log_z, "S": e + log_z}
    sizes = [len(v) for v in spectra.values()]
    for label, values in zip(case.labels, np.array(list(spectra)).T, strict=True):
        if label in ("SS", "SSZ") and case.name not in ("QSZ4", "SPZ4"):
            name, values = "Sz", values / 2
        elif label in ("T", "TZ"):
            name = "Tz"
        elif label == "JJ":
            name, values = "Jz", values / 2
        elif label.startswith("II"):
            name = "Q" + label[2:]
        elif label.startswith("Q"):
            name = label
        else:
            continue
        v = np.repeat(values, sizes)
        mean, square = w @ v, w @ v**2
        if label.startswith("Q") or label == "SSZ" or (label == "TZ" and case.name == "QSZTZ"):
            td[f"<{name}>"] = mean
        td[f"<{name}^2>"] = square
        if case.spinless:
            td[f"<s{name}^2>"] = square - mean**2
        if case.kondo and label in ("SS", "SSZ"):
            td["Tchi_z"] = square - mean**2
    return td, w @ np.concatenate(probes)


@dataclass
class Response:
    mats: np.ndarray
    bins: np.ndarray
    tdfdm: dict
    local: float


def lehmann(spectra, strengths):
    """Unconnected bosonic autocorrelator. Pair opposite transitions before summing."""
    ground = min(e[0] for e in spectra.values())
    boltzmann = {k: np.exp(-(e - ground) / TEMPERATURE) for k, e in spectra.items()}
    z = sum(w.sum() for w in boltzmann.values())
    mats = np.zeros_like(FREQUENCIES)
    bins = np.zeros_like(MESH)
    for key, e in spectra.items():
        delta = e[:, None] - e
        greater = strengths[key] * (boltzmann[key] / z)
        # Include all pairs within a degenerate eigenspace, not just its diagonal.
        mats[0] -= greater[np.abs(delta) <= 1e-12].sum() / TEMPERATURE
        positive = delta > 1e-12
        gap = delta[positive]
        weight = -np.expm1(-gap / TEMPERATURE) * greater[positive]
        for n, nu in enumerate(FREQUENCIES):
            mats[n] -= np.sum(2 * gap * weight / (nu**2 + gap**2))
        # Project the exact lines onto the requested log grid independently of NRG.
        x = np.interp(np.log10(gap), np.log10(MESH), np.arange(len(MESH)))
        lo, hi = np.floor(x).astype(int), np.ceil(x).astype(int)
        bins += np.bincount(lo, weight * (1 - (x - lo)), minlength=len(MESH))
        bins += np.bincount(hi, weight * (x - lo), minlength=len(MESH))
    return mats, bins


def apply(operator, vectors):
    """Operator given as a matrix or by its diagonal."""
    return operator[:, None] * vectors if operator.ndim == 1 else operator @ vectors


def diagonalize(case, sites):
    spectra, probes, strengths = {}, [], {}
    for key, h, probe, operator in blocks(case, sites):
        if not np.allclose(h, h.conj().T, atol=1e-14, rtol=0):
            raise ValueError(f"non-Hermitian ED matrix in {key}")
        values, vectors = np.linalg.eigh(h)
        spectra[key] = values
        probes.append(np.sum(vectors.conj() * apply(probe, vectors), axis=0).real)
        if sites == case.sites:
            strengths[key] = np.abs(vectors.conj().T @ apply(operator, vectors))**2
    scale = kondo_ed.shell_scale(sites - 1, case.lam)
    td, local = thermal(case, spectra, probes, scale / 1.3)
    response = None
    if strengths:
        mats, bins = lehmann(spectra, strengths)
        fixed, mean = thermal(case, spectra, probes, TEMPERATURE)
        ground = min(e[0] for e in spectra.values())
        tdfdm = {"T": TEMPERATURE, "E_fdm": ground + TEMPERATURE * fixed["<E>"], "C_fdm": fixed["C"],
                 "F_fdm": ground + TEMPERATURE * fixed["F"], "S_fdm": fixed["S"]}
        # With one extension the final shell is the only patch of an FT spectrum.
        if not case.fdm and case.sites != 2:
            raise ValueError("The FT comparison requires two sites")
        response = Response(mats, bins, tdfdm, mean)
    return spectra, scale, td, local, response
