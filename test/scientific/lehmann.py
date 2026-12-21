"""Spin-resolved reference for short, truncated Anderson chains in physical units.

The seed consists of d and f0. Each subsequent site has four occupations.
Only the multiplet cutoff uses SU(2); all traces sum individual spin states.
"""

from dataclasses import dataclass

import numpy as np

from ed_siam import creation_operator, wilson_hopping


@dataclass
class Shell:
    energy: np.ndarray
    kept: int
    vectors: np.ndarray  # columns in the previous kept space times the new site
    operators: dict[str, np.ndarray]
    selected: np.ndarray | None = None  # parity of the isolated finite chain


def scale(n, Lambda):
    """Flat band with D=z=1, Z discretization, n=0 at the seed."""
    return (1 - 1 / Lambda) / np.log(Lambda) * Lambda ** ((1 - n) / 2)


def diagonalize(h, m):
    """Preserve 2Sz even when different spin projections are degenerate."""
    energy = np.empty(len(m))
    vectors = np.zeros_like(h)
    for projection in np.unique(m):
        indices = np.flatnonzero(m == projection)
        block = np.ix_(indices, indices)
        energy[indices], vectors[block] = np.linalg.eigh(h[block])
    order = np.argsort(energy)
    return energy[order], vectors[:, order], m[order]


def multiplet_cut(energy, m, keep, safeguard):
    # Each integer (half-integer) multiplet has exactly one m=0 (m=1) state.
    levels = energy[(m == 0) | (m == 1)]
    for i in range(keep, len(levels)):
        if levels[i] - levels[i - 1] > safeguard:
            # Cut in the gap so that roundoff cannot split a multiplet.
            return np.searchsorted(energy, (levels[i] + levels[i - 1]) / 2)
    return len(energy)


def chain(U, delta, Gamma, Lambda, gaps, keep, project=None):
    """Append sites f0,...,fN with on-site singlet pairing; keep the full final shell."""
    up, down = (creation_operator(1, i) for i in range(2))
    pair = up @ down
    occupation = np.array([0, 1, 1, 2])
    spin = np.array([0, 1, -1, 0])
    m = spin
    energy = delta * occupation + U / 2 * (occupation - 1)**2
    ops = {"A_d": up, "n_d": np.diag(occupation), "sigma_d": np.diag(spin / 2)}
    boundary = (up, down)
    shells = []
    for n, gap in enumerate(gaps):
        if 4 * len(m) > 1024:
            raise ValueError("dense reference is limited to 1024 states per shell")
        parity = np.diag((-1.)**m)
        t = np.sqrt(2 * Gamma / np.pi) if n == 0 else wilson_hopping(n - 1, Lambda)
        hop = sum(np.kron(c @ parity, site.T) for c, site in zip(boundary, (up, down)))
        coupling = t * hop + np.kron(np.eye(len(m)), gap * pair)
        h = np.diag(np.repeat(energy, 4)) + coupling + coupling.conj().T
        energy, u, m = diagonalize(h, (m[:, None] + spin).ravel())
        k = len(m) if n in (0, len(gaps) - 1) else multiplet_cut(energy, m, keep, 1e-5 * scale(n, Lambda))
        rotated = {name: u.conj().T @ np.kron(op, np.eye(4)) @ u for name, op in ops.items()}
        # 2Sz and particle number have the same parity; Q counts relative
        # to one particle per orbital, including the impurity.
        selected = None
        if project:
            charge = m - (n + 2) if project.endswith("Q") else m
            selected = charge % 2 == int(project.startswith("odd"))
        shells.append(Shell(energy, k, u, rotated, selected))
        if n < len(gaps) - 1:
            v = u[:, :k]
            boundary = [v.conj().T @ np.kron(parity, site) @ v for site in (up, down)]
            ops = {name: op[:k, :k] for name, op in rotated.items()}
            energy, m = energy[:k], m[:k]
    return shells


def thermal(energy, T, selected=None):
    if selected is not None:
        energy = np.where(selected, energy, np.inf)
    p = np.exp(-(energy - energy.min()) / T)
    return p / p.sum()


def projected_ensemble(shells, T, cutoff, project):
    """Append explicit Fock configurations and count those of the target parity."""
    env = np.array([0])
    site = np.array([0, 1, 1, 2]) - int(project.endswith("Q"))
    copies, levels = [], []
    for shell in reversed(shells):
        start = 0 if shell is shells[-1] else shell.kept
        neven = np.count_nonzero(env % 2 == 0)
        copies.append(np.where(shell.selected[start:], neven, len(env) - neven))
        levels.append(shell.energy[start:])
        if shell is not shells[0]:
            env = (env[:, None] + site).ravel()
    copies.reverse()
    levels.reverse()
    if sum(c.sum() for c in copies) != 4**(len(shells) + 1) // 2:
        raise ValueError("incomplete parity sector")
    energy, counts = np.concatenate(levels), np.concatenate(copies)
    weights = thermal(energy, T, counts > 0) * counts
    populations = np.split(weights / weights.sum(), np.cumsum([len(x) for x in levels[:-1]]))
    retained = np.concatenate([w if w.sum() > cutoff else np.zeros_like(w) for w in populations])
    p = retained / retained.sum()
    use = p > 0
    entropy = -p[use] @ np.log(p[use] / counts[use])
    mean = p @ energy
    heat = p @ ((energy - mean) / T)**2
    return populations, np.array([[T, mean, heat, mean - T * entropy, entropy]])


def ensemble(shells, T, cutoff):
    """Enumerate the complete discarded basis, including every environment copy."""
    last = len(shells) - 1
    copies = [4**(last - n) for n in range(last + 1)]
    levels = [s.energy[s.kept:] for s in shells[:-1]] + [shells[-1].energy]
    blocks = [np.repeat(e, count) for e, count in zip(levels, copies)]
    energy = np.concatenate(blocks)
    if len(energy) != 4**(last + 2):
        raise ValueError("incomplete discarded basis")
    weights = np.split(thermal(energy, T), np.cumsum([len(x) for x in blocks[:-1]]))
    # Spectra use every shell. Only thermodynamics drops low-weight shells.
    populations = [w.reshape(-1, count).sum(axis=1) for w, count in zip(weights, copies)]
    retained = np.concatenate([e for e, w in zip(blocks, weights) if w.sum() > cutoff])
    p = thermal(retained, T)
    mean = p @ retained
    positive = p[p > 0]
    entropy = -positive @ np.log(positive)
    heat = p @ ((retained - mean) / T)**2
    return populations, np.array([[T, mean, heat, mean - T * entropy, entropy]])


def trace_site(vectors, rho):
    """Trace out the last Fock factor in the product basis."""
    product = vectors @ rho @ vectors.conj().T
    size = len(product) // 4
    return np.trace(product.reshape(size, 4, size, 4), axis1=1, axis2=3)


def densities(shells, T, populations):
    """Conventional DM starts at the last shell; FDM also adds earlier discards."""
    dm = np.diag(thermal(shells[-1].energy, T, shells[-1].selected))
    full = None
    for n in reversed(range(1, len(shells))):
        shell = shells[n]
        k = shell.kept
        if populations is not None:
            if full is None:
                full = np.diag(populations[n])
            else:
                block = np.zeros_like(shell.vectors)
                block[:k, :k] = full
                block[k:, k:] = np.diag(populations[n])
                full = block
        yield n, dm, full
        if n > 1:
            dm = trace_site(shell.vectors[:, :k], dm)
            if full is not None:
                full = trace_site(shell.vectors, full)
    yield 0, None, None  # only FT measures the seed


def transitions(shell, name, method, T, dm, full, final):
    """Return excitation energy and signed greater/lesser autocorrelation weights."""
    k = shell.kept
    op = shell.operators[name]
    sign = 1 if name == "A_d" else -1
    if method in ("FT", "DMNRG"):
        op = op[:k, :k]
    j, i = np.nonzero(op)  # final rows, initial columns
    if method in ("CFS", "FDM") and not final:
        # Kept-kept transitions are resolved on later shells.
        use = (j >= k) | (i >= k)
        j, i = j[use], i[use]
    delta = shell.energy[j] - shell.energy[i]
    if method == "FT" or final:
        selected = None if shell.selected is None else shell.selected[:k]
        p = full.diagonal() if method == "FDM" else thermal(shell.energy[:k], T, selected)
        weight = abs(op[j, i])**2
        return delta, weight * p[i], sign * weight * p[j]
    if method == "CFS":
        # The conventional reduced density has support only on kept states.
        rho = np.zeros_like(op)
        rho[:k, :k] = dm
    else:
        rho = dm if method == "DMNRG" else full
    a = op[j, i]
    greater = a.conj() * (op @ rho)[j, i]
    left = (rho @ op)[j, i]
    # Conventional FDM resolves A^dagger P_j rho A, DM and CFS resolve
    # A^dagger rho P_j A. They coincide for the real autocorrelations.
    lesser = sign * (a.conj() * left if method == "FDM" else a * left.conj())
    return delta, greater, lesser


def window(delta, n, first, last, Lambda, scheme, goodE):
    """Linear interpolation between physical crossover energies, with constant tails."""
    sites = np.arange(first, last + 1)
    stride = 1 if scheme == "NN1" else 2
    if scheme == "NN1" or len(sites) == 1:
        sequences = [sites]
    elif scheme == "NN2avg":
        sequences = [sites[::2], sites[1::2]]
    elif scheme == "NN2even":
        sequences = [sites[sites % 2 == 1]]  # solver iteration N=n-1
    else:
        raise ValueError(f"unknown shell selection: {scheme}")
    for sequence in sequences:
        if n in sequence:
            anchors = goodE * scale(sequence[::-1] - stride, Lambda)
            return np.interp(abs(delta), anchors, sequence[::-1] == n) / len(sequences)
    return np.zeros_like(delta)


def matsubara(omega, delta, greater, lesser, T, is_thermal):
    result = np.empty(len(omega), complex)
    weight = greater + lesser
    for index, frequency in enumerate(omega):
        if frequency:
            result[index] = np.sum(weight / (1j * frequency - delta))
        else:
            # The imaginary-time integral survives at zero splitting even
            # when the two weights cancel in the commutator.
            elastic = delta == 0
            # For thermal states detailed balance gives the difference
            # through the sum, without subtracting nearly equal populations.
            numerator = (greater - lesser) * np.tanh(delta / (2 * T)) if is_thermal else weight
            result[index] = -greater[elastic].sum() / T - np.sum(numerator[~elastic] / delta[~elastic])
    return result


def frequency_grid(maximum, minimum, ratio):
    if not (ratio > 1 and 0 < minimum < maximum):
        raise ValueError("invalid broadening mesh")
    count = int(np.ceil(np.log(maximum / minimum) / np.log(ratio)))
    positive = maximum * ratio**(-np.arange(count, dtype=float))
    return np.r_[-positive, positive[::-1]]


class Broadening:
    """Logarithmic binning followed by the log-Gaussian/Gaussian kernel at omega0=T."""

    def __init__(self, last, Lambda, T, bins, ratio, minimum, alpha, maximum=10.):
        self.emin = scale(last, Lambda) / 100
        self.low = np.floor(np.log10(self.emin))
        high = np.ceil(np.log10(100 * scale(0, Lambda)))
        self.bins = bins
        mesh = 10.**(self.low + np.arange((high - self.low) * bins + 1) / bins)
        self.poles = np.r_[mesh, -mesh]
        self.omega = frequency_grid(maximum, minimum, ratio)
        self.alpha, self.T = alpha, T

    def bin(self, delta, weight):
        energy = abs(delta)
        position = np.zeros_like(energy)
        high = energy >= self.emin
        position[high] = (np.log10(energy[high]) - self.low) * self.bins
        size = len(self.poles) // 2
        position = np.minimum(position, size - 1)
        index = np.minimum(position.astype(int), size - 2)
        fraction = position - index
        index += (delta < 0) * size
        weight = np.where(abs(weight) < energy * 1e-16, 0., weight)
        out = np.zeros(len(self.poles), dtype=weight.dtype)
        np.add.at(out, index, weight * (1 - fraction))
        np.add.at(out, index + 1, weight * fraction)
        return out

    def broaden(self, weights):
        w = self.omega[:, None]
        a = self.alpha
        blend = np.exp(-(np.minimum(0, np.log(abs(w) / self.T)) / a)**2)
        active = np.any(weights != 0, axis=1)
        x = self.poles[None, active]
        log = np.where(w * x > 0, np.exp(-(np.log(abs(w / x)) / a - a / 4)**2) / (abs(w) * a), 0.)
        gauss = np.exp(-((w - x) / self.T)**2) / self.T
        return (blend * log + (1 - blend) * gauss) @ weights[active] / np.sqrt(np.pi)


def spectra(shells, methods, T, Lambda, mesh, populations, *, mats, split, scheme, goodE):
    """Accumulate shell autocorrelations on both frequency axes."""
    last = len(shells) - 1
    exact = all(s.kept == len(s.energy) for s in shells)
    frequencies = {name: np.pi * T * (2 * np.arange(mats) + (name == "A_d")) for name in shells[0].operators}
    binned, imaginary = {}, {}
    for n, dm, full in densities(shells, T, populations):
        shell = shells[n]
        for method in methods:
            first = 0 if method == "FT" else 1
            if n < first:
                continue
            if method in ("CFS", "FDM") and n < last and shell.kept == len(shell.energy):
                continue
            for name in shell.operators:
                delta, g, l = transitions(shell, name, method, T, dm, full, n == last)
                parts = {method: g + l}
                if split and method in ("CFS", "FDM"):
                    parts.update({method + "gt": g, method + "ls": l})
                for label, weight in parts.items():
                    bins = mesh.bin(delta, weight)
                    if method in ("FT", "DMNRG"):
                        bins *= window(mesh.poles, n, first, last, Lambda, scheme, goodE)
                    key = (label, name)
                    binned[key] = binned.get(key, 0) + bins
                if mats and method != "CFS" and (not exact or n == last):
                    # Here the window acts on individual transitions, before the resolvent.
                    if not exact and method in ("FT", "DMNRG"):
                        patch = window(delta, n, first, last, Lambda, scheme, goodE)
                        g, l = g * patch, l * patch
                    value = matsubara(frequencies[name], delta, g, l, T, method == "FT" or n == last)
                    key = (method + "mats", name)
                    imaginary[key] = imaginary.get(key, 0) + value
    broadened = mesh.broaden(np.column_stack(list(binned.values())))
    for key, values in zip(binned, broadened.T):
        yield key, mesh.omega, values
    for key, values in imaginary.items():
        yield key, frequencies[key[1]], values
