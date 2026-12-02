"""Read normal mixchain coefficients and write a version 9 SL seed."""

from dataclasses import dataclass
from math import sqrt

import numpy as np


@dataclass
class Chain:
    header: dict
    blocks: dict

    @property
    def channels(self):
        return int(self.header["channels"])

    @property
    def complex(self):
        return self.header["complex"] == "1"

    @property
    def coupling(self):
        return self.blocks["V", 0] / sqrt(np.pi)


def read_chain(path):
    with path.open() as stream:
        if stream.readline().strip() != "# mixchain Wilson chain":
            raise ValueError(f"{path}: expected a mixchain Wilson chain")
        header = dict(field.split("=", 1) for field in stream.readline().lstrip("# ").split())
        if header["gauge"] != "polar" or header["complex"] not in ("0", "1"):
            raise ValueError(f"{path}: expected a normal polar chain with a valid complex flag")
        chain = Chain(header, {})
        dtype = complex if chain.complex else float
        seen = set()
        for line in stream:
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            kind, site, i, j, *parts = fields
            site, i, j = int(site), int(i) - 1, int(j) - 1
            if (kind not in ("V", "E", "T") or not 0 <= i < chain.channels or not 0 <= j < chain.channels
                    or len(parts) != (2 if chain.complex else 1) or (kind, site, i, j) in seen):
                raise ValueError(f"{path}: invalid matrix entry {line.strip()}")
            key = kind, site
            seen.add((kind, site, i, j))
            if key not in chain.blocks:
                chain.blocks[key] = np.zeros((chain.channels, chain.channels), dtype=dtype)
            value = complex(*map(float, parts)) if chain.complex else float(parts[0])
            if not np.isfinite(value):
                raise ValueError(f"{path}: nonfinite matrix entry {line.strip()}")
            chain.blocks[key][i, j] = value
        if len(seen) != len(chain.blocks) * chain.channels ** 2:
            raise ValueError(f"{path}: incomplete matrix block")
    return chain


def fingerprint(path):
    value = 14695981039346656037
    for byte in path.read_bytes():
        value = ((value ^ byte) * 1099511628211) & ((1 << 64) - 1)
    return value


def one_body_seed(chain, eps):
    coupling = chain.coupling
    return np.block([[np.diag(eps), coupling], [coupling.conj().T, chain.blocks["E", 0]]])


def write_derivatives(path, chain, neighbors, eps, vectors, sectors, row_index):
    fields = ("channels", "Lambda", "bandrescale", "Nmax", "complex", "gauge")
    if any(neighbor.header[key] != chain.header[key] for neighbor in neighbors for key in fields):
        raise ValueError("Neighboring z chains must use the same basis and discretization settings")
    z, z1, z2 = (float(item.header["z"]) for item in (chain, *neighbors))
    a, b = z1 - z, z2 - z
    if not (0 < z1 <= 1 and 0 < z2 <= 1 and a and b and a != b):
        raise ValueError("Invalid z finite-difference stencil")
    w1, w2 = (-b / a) / (a - b), (-a / b) / (b - a)

    def differentiate(base, first, second):
        return w1 * (first - base) + w2 * (second - base)

    hprime = differentiate(*(one_body_seed(item, eps) for item in (chain, *neighbors)))
    hprime = vectors.conj().T @ hprime @ vectors
    hprime = (hprime + hprime.conj().T) / 2
    modes = hprime.shape[0]
    directory = path.parent
    last = int(chain.header["Nmax"])

    with (directory / "dhdz.in").open("w") as stream:
        print("NRGLJUBLJANA-DHDZ 2", file=stream)
        print(fingerprint(path), fingerprint(directory / "chain.dat"), chain.header["z"], chain.header["Lambda"],
              chain.header["bandrescale"], "SL", chain.channels, 0, last, file=stream)
        print("seed", len(sectors), file=stream)
        for charge, sector in enumerate(sectors):
            block = np.zeros((len(sector), len(sector)), dtype=hprime.dtype)
            for col, (_, mask) in enumerate(sector):
                for j in range(modes):
                    if not mask & (1 << j):
                        continue
                    removed = mask ^ (1 << j)
                    sign_j = (mask & ((1 << j) - 1)).bit_count()
                    for i in range(modes):
                        if removed & (1 << i):
                            continue
                        row = row_index[charge][removed | (1 << i)]
                        parity = sign_j + (removed & ((1 << i) - 1)).bit_count()
                        block[row, col] += (-1) ** parity * hprime[i, j]
            print(charge, len(sector), file=stream)
            for row in block:
                print(" ".join(f"{value.real:.17g} {value.imag:.17g}" for value in row), file=stream)
        print("matrix", file=stream)
        for kind, sites in (("T", range(last)), ("E", range(1, last + 1))):
            for site in sites:
                block = differentiate(*(item.blocks[kind, site] for item in (chain, *neighbors)))
                for i, j in np.ndindex(block.shape):
                    value = block[i, j]
                    print(kind, site, i + 1, j + 1, f"{value.real:.17g} {value.imag:.17g}", file=stream)


def write_seed(path, chain, eps, neighbors=None):
    """Use Slater determinants of the site-zero one-body eigenmodes."""
    if chain.channels != len(eps):
        raise ValueError("The chain dimension must match the number of impurity levels")
    modes = 2 * chain.channels
    levels, vectors = np.linalg.eigh(one_body_seed(chain, eps))
    sectors = [[] for _ in range(modes + 1)]
    for mask in range(1 << modes):
        energy = sum(levels[k] for k in range(modes) if mask & (1 << k))
        sectors[mask.bit_count()].append((energy, mask))
    for sector in sectors:
        sector.sort()
    ground = min(sector[0][0] for sector in sectors)
    row_index = [{mask: i for i, (_, mask) in enumerate(sector)} for sector in sectors]

    def matrix_entry(value):
        if chain.complex:
            return f"({value.real:.17g},{value.imag:.17g})"
        return f"{value:.17g}"

    def write_creation(stream, label, mode):
        print(label, modes, sep="\n", file=stream)
        for charge in range(modes, 0, -1):
            print(charge, charge - 1, file=stream)
            block = np.zeros((len(sectors[charge]), len(sectors[charge - 1])), dtype=vectors.dtype)
            for column, (_, mask) in enumerate(sectors[charge - 1]):
                for k, amplitude in enumerate(vectors[mode].conj()):
                    bit = 1 << k
                    if not mask & bit:
                        sign = (-1) ** (mask & (bit - 1)).bit_count()
                        block[row_index[charge][mask | bit], column] = sign * amplitude
            for row in block:
                print(" ".join(map(matrix_entry, row)), file=stream)

    with path.open("w") as stream:
        print("# Spinless resonant-level seed\n# symtype SL", file=stream)
        if chain.complex:
            print("# options COMPLEX", file=stream)
        print("#!9", file=stream)
        print(chain.channels, chain.header["Nmax"], len(sectors), file=stream)
        for charge, sector in enumerate(sectors):
            print(charge, len(sector), sep="\n", file=stream)
            print(" ".join(f"{energy - ground:.17g}" for energy, _ in sector), file=stream)
        for j in range(chain.channels):
            write_creation(stream, f"f {j} 0", chain.channels + j)
        print("e", f"{ground:.17g}", sep="\n", file=stream)
        for i in range(chain.channels):
            write_creation(stream, f"dd{i + 1}", i)
    if neighbors is not None:
        write_derivatives(path, chain, neighbors, eps, vectors, sectors, row_index)
