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


def write_seed(path, chain, eps):
    """Use Slater determinants of the site-zero one-body eigenmodes."""
    if chain.channels != len(eps):
        raise ValueError("The chain dimension must match the number of impurity levels")
    modes = 2 * chain.channels
    coupling = chain.coupling
    h0 = np.block([[np.diag(eps), coupling], [coupling.conj().T, chain.blocks["E", 0]]])
    levels, vectors = np.linalg.eigh(h0)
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
