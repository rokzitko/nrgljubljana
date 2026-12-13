"""Adapters for the QSpace-Kondo archive and native SP2K Wilson strips."""

import configparser
import csv
import json
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction

import numpy as np
from scipy.linalg import eigh_tridiagonal

from .characters import dimension


def twice_spin(value):
    s = 2*Fraction(str(value))
    if s < 0 or s.denominator != 1:
        raise ValueError(f"Expected a nonnegative integer or half-integer spin, got {value}")
    return int(s)


@dataclass
class Run:
    k: int
    spin2: int
    lam: float
    seed_scale: float
    hoppings: list
    shells: dict   # n -> list of (shell energy, doubled spin, Dynkin labels)
    source: str
    cutoff: str

    def strip_scale(self, n):
        """Benchmark normalization: first positive free pole in shell units."""
        removed = int(self.spin2 > self.k)
        sites = n+1-removed
        if sites < 2:
            return None
        unit = self.seed_scale*self.lam**(-n/2)
        hops = np.asarray(self.hoppings[removed:n])/unit
        idx = (sites+1)//2   # skip the zero mode of the periodic strip
        pole, = eigh_tridiagonal(np.zeros(sites), hops, eigvals_only=True, select="i",
                                 select_range=(idx, idx), lapack_driver="stebz", tol=1e-12)
        if not math.isfinite(pole) or pole <= 0:
            raise ValueError(f"Unresolved free-chain spacing on shell {n}")
        return pole*(2 if sites%2 == 0 else 1)


def isotropic(jz, jperp, anisotropy, spin2):
    if jz != jperp or anisotropy != 0 or (spin2 and not jz > 0):
        raise ValueError("This BCFT requires isotropic antiferromagnetic exchange and zero anisotropy")


def restore_spin(rows, tolerance):
    """Decompose Sz weight counts at a common energy into full SU(2) irreps."""
    sectors = defaultdict(list)
    for energy, m, bath in rows:
        sectors[bath].append((energy, m))
    restored = []
    for bath, entries in sectors.items():
        entries.sort()
        start = 0
        while start < len(entries):
            e = entries[start][0]
            stop = start+1
            while stop < len(entries) and entries[stop][0]-e <= tolerance:
                stop += 1
            group = entries[start:stop]
            weights = Counter(m for _, m in group)
            center = sum(v for v, _ in group)/len(group)
            for m, freq in weights.items():
                if freq != weights[-m] or (m >= 2 and freq > weights[m-2]):
                    raise ValueError(f"Incomplete SU(2) multiplet near E={e} in Sp sector {bath}")
                if m >= 0:
                    restored.extend([(center, m, bath)]*(freq-weights[m+2]))
            start = stop
    return restored


def archive(path, filename, override, tolerance):
    cfg = json.loads((path/"case.json").read_text())
    k = cfg["channels"]
    if cfg.get("band", "flat") != "flat":
        raise ValueError("This benchmark adapter requires a metallic flat band")
    # Historical QSpace-Kondo cases are spin one and predate the spin field.
    s = twice_spin(cfg.get("spin", 1) if override is None else override)
    isotropic(cfg["jz"], cfg["jperp"], cfg["anisotropy"], s)
    file = path/filename
    shells = defaultdict(list)
    with file.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        labels = [f"a{i+1}" for i in range(k)]
        projection = "2Sz" in (reader.fieldnames or [])
        spin = "2Sz" if projection else "2S"
        required = {"shell", "energy", "degeneracy", spin, *labels}
        if set(reader.fieldnames or []) != required:
            raise ValueError(f"{file}: expected spin and all {k} symplectic Dynkin labels")
        for row in reader:
            bath = tuple(int(row[x]) for x in labels)
            j = int(row[spin])
            if min(bath) < 0 or int(row["degeneracy"]) != dimension(bath)*(1 if projection else j+1):
                raise ValueError(f"{file}: inconsistent Dynkin labels or physical degeneracy")
            shells[int(row["shell"])].append((float(row["energy"]), j, bath))
    if set(shells) != set(range(cfg["shells"])):
        raise ValueError(f"{file}: incomplete shell sequence")
    if projection:
        shells = {n: restore_spin(rows, tolerance) for n, rows in shells.items()}
    return Run(k, s, cfg["lambda_"], cfg["seed_scale"], cfg["hoppings"], shells, str(file), str(cfg.get("cutoff", "")))


def native(path, override, tolerance):
    cfg = configparser.ConfigParser(interpolation=None, inline_comment_prefixes=("#",))
    cfg.read(path/"param")
    p, extra = cfg["param"], cfg["extra"]
    k = extra.getint("channels")
    s = twice_spin(extra.get("spin", 1) if override is None else override)
    sym = p.get("symtype")
    if sym not in ("SP2KSU2", "SP2KSZ") or p.getint("Ninit", 0) != 0 or p.getboolean("substeps", False):
        raise ValueError("Expected an ungrouped spin Kondo strip with Ninit=0 and no substeps")
    if p.getboolean("dumpabs", False):
        raise ValueError("Use dumpabs=false: absolute energies lose small late-shell splittings")
    if not (p.get("band", "flat") == "flat" or
            (p.get("band") == "powerlaw" and p.getfloat("exponent") == 0)):
        raise ValueError("Metallic flat-band conformal towers do not describe a structured DOS")
    if any(extra.getfloat(key, 0) for key in ("B", "Bx", "By", "D4", "E")) or "spinmatrix" in extra:
        raise ValueError("The spin boundary must be isotropic and field-free")
    jz = extra.getfloat("jz", 0)
    isotropic(jz, extra.getfloat("jperp", jz), extra.getfloat("anisotropy", 0), s)
    data = (path/"data").read_text()
    header = re.search(r"^(\d+) (\d+) \d+\s*$", data, re.M)
    scale = re.search(r"^# SCALE (\S+)", data, re.M)
    if not header or int(header[1]) != k or f"# symtype {sym}\n" not in data or not scale:
        raise ValueError("Inconsistent native data header or missing seed scale")
    nmax, seed_scale = int(header[2]), float(scale[1])
    tables = iter(data.split("\nz\n", 1)[1].split())
    hops = None
    for onsite in (False, True):
        for _ in range(k):
            if int(next(tables)) != nmax:
                raise ValueError("Inconsistent native Wilson table length")
            values = [float(next(tables)) for _ in range(nmax+1)]
            if onsite and any(values):
                raise ValueError("Nonzero Wilson onsite energy")
            if not onsite:
                if hops is not None and values != hops:
                    raise ValueError("Inequivalent channel hoppings")
                hops = values
    lam = p.getfloat("Lambda", 2.)
    first = 0 if p.getboolean("calc0", True) else 1
    blocks = re.split(r"\n\s*\n", (path/"annotated.dat").read_text().strip())
    if len(blocks) != nmax+1-first:
        raise ValueError("Incomplete annotated spectrum or inconsistent calc0")
    shells = {}
    for n, block in enumerate(blocks, first):
        rows = []
        scale = p.getfloat("dumpEscale", 1.)
        if not math.isfinite(scale) or scale <= 0:
            raise ValueError("Expected a positive finite dumpEscale")
        if not p.getboolean("dumpscaled", True):
            scale /= seed_scale*lam**(-n/2)
        for line in block.splitlines():
            e, labels = line.split(maxsplit=1)
            energy = float(e)*scale
            if "(" in labels:
                groups = re.fullmatch(r"((?:\([^()]+\)\s*)+)\[(\d+)\]", labels)
                if not groups:
                    raise ValueError("Invalid grouped annotated row")
                sectors = re.findall(r"\(([^()]+)\)", groups[1])
            else:
                sectors = [labels]
            physical = 0
            for sector in sectors:
                ss, *a = map(int, sector.split())
                if len(a) != k or min(a) < 0 or (sym == "SP2KSU2" and ss < 1):
                    raise ValueError("Invalid native spin or symplectic label")
                physical += dimension(tuple(a))*(ss if sym == "SP2KSU2" else 1)
                rows.append((energy, ss-1, tuple(a)))
            if "(" in labels and physical != int(groups[2]):
                raise ValueError("Grouped spectrum disagrees with physical degeneracy")
        shells[n] = restore_spin(rows, tolerance) if sym == "SP2KSZ" else rows
    return Run(k, s, lam, seed_scale, hops, shells, str(path/"annotated.dat"), p.get("keepenergy", ""))


def read_run(path, filename=None, spin=None, tolerance=1e-8):
    if path.is_file():
        if filename is not None:
            raise ValueError("Give a spectrum file or --spectrum, not both")
        filename, path = path.name, path.parent
    if (path/"case.json").is_file() and filename != "annotated.dat":
        run = archive(path, filename or "ljubljana.tsv", spin, tolerance)
    else:
        if filename not in (None, "annotated.dat"):
            raise ValueError("TSV spectra require a neighboring case.json")
        run = native(path, spin, tolerance)
    if (not math.isfinite(run.lam) or run.lam <= 1 or not math.isfinite(run.seed_scale) or run.seed_scale <= 0
            or len(run.hoppings) < max(run.shells) or not all(math.isfinite(x) and x > 0 for x in run.hoppings[:max(run.shells)])):
        raise ValueError("Invalid Wilson grid or physical hopping table")
    for n, rows in run.shells.items():
        for e, j, bath in rows:
            if not math.isfinite(e) or j < 0 or len(bath) != run.k or min(bath) < 0:
                raise ValueError(f"Invalid energy or horizontal irrep on shell {n}")
            degree = sum(i*x for i, x in enumerate(bath, 1))
            if (j + degree - run.k*(n+1) - run.spin2) % 2:
                raise ValueError(f"Inconsistent spin/Sp center parity on shell {n}; check impurity spin and site count")
    return run
