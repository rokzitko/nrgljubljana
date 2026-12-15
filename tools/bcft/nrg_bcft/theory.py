"""Single-fused strip spectra and double-fused local boundary fields."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction

from .characters import character, dimension, fusion


@dataclass(frozen=True)
class State:
    primary_spin: int   # doubled affine spin, before residual-spin tensor products
    a: int              # fundamental Sp primary omega_a
    grade: int          # total spin + bath grade
    spin: int           # doubled horizontal spin after tensor products
    bath: tuple         # horizontal Sp Dynkin labels
    weight: Fraction    # absolute conformal weight
    gap: Fraction       # relative to the strip ground
    copies: int

    @property
    def degeneracy(self):
        return (self.spin+1)*dimension(self.bath)

    def row(self):
        return dict(primary_2j=self.primary_spin, primary_a=self.a, grade=self.grade,
                    spin2=self.spin, dynkin=",".join(map(str, self.bath)), weight=str(self.weight),
                    gap=str(self.gap), copies=self.copies, states_per_copy=self.degeneracy)


def spectrum(k, spin2, grade, *, odd=False, boundaries=1):
    if k < 1 or spin2 < 0 or grade < 0 or boundaries not in (0, 1, 2):
        raise ValueError("Require k>=1, 2S>=0, grade>=0 and zero, one or two fused ends")
    screened, residual = min(spin2, k), max(spin2-k, 0)
    counts = Counter()
    weights = {}
    for a in range(k+1):
        bath_primary = tuple(int(i == a) for i in range(1, k+1))
        fused = Counter({k-a if odd else a: 1})
        for _ in range(boundaries):
            following = Counter()
            for j, copies in fused.items():
                for b in fusion(k, j, screened):
                    following[b] += copies
            fused = following
        bath = character(1, bath_primary, grade)
        for j, copies in fused.items():
            weights[j, a] = Fraction(j*(j+2)+a*(2*k+2-a), 4*(k+2))
            for p, spins in enumerate(character(k, (j,), grade)):
                for (s,), mult in spins.items():
                    horizontal = Counter({s: mult})
                    if residual:
                        for _ in range(boundaries):
                            following = Counter()
                            for h, freq in horizontal.items():
                                for b in range(abs(h-residual), h+residual+1, 2):
                                    following[b] += freq
                            horizontal = following
                    for q in range(grade-p+1):
                        for labels, sp_mult in bath[q].items():
                            for total, freq in horizontal.items():
                                counts[j, a, p+q, total, labels] += copies*freq*sp_mult
    ground = min(weights.values())
    states = []
    for (j, a, n, s, bath), copies in counts.items():
        h = weights[j, a]+n
        states.append(State(j, a, n, s, bath, h, h-ground, copies))
    return sorted(states, key=lambda x: (x.gap, x.spin, x.bath, x.grade, x.primary_spin, x.a))


def operators(k, spin2, grade):
    states = spectrum(k, spin2, grade, boundaries=2)
    rows = []
    for s in states:
        degree = sum(i*v for i, v in enumerate(s.bath, 1))
        singlet = s.spin == 0 and not any(s.bath)
        x = s.weight
        kind = "relevant" if x < 1 else "marginal" if x == 1 else "irrelevant"
        probe = ""
        if x == 0 and singlet:
            probe, kind = "identity", "identity"
        elif s.spin == 2 and not any(s.bath) and x < 1:
            probe = "magnetic field"
        elif s.spin == 4 and not any(s.bath) and x < 1:
            probe = "spin anisotropy"
        elif s.spin == 0 and s.bath == (0, 1) + (0,)*(k-2) and x < 1:
            probe = "channel anisotropy / pairing"
        elif s.spin == 0 and s.bath == (2,)+(0,)*(k-1) and x == 1:
            probe = "potential scattering (current component)"
        elif spin2 > k and singlet and x == 1:
            probe = "residual-spin ferromagnetic exchange (marginally irrelevant)"
        rows.append(dict(**s.row(), classification=kind, fermion_parity="odd" if degree%2 else "even",
                         full_symmetry=singlet, probe=probe, leading_irrelevant=False))
    # At grade G, every not-yet-computed state has x >= G+1. Equality
    # at that bound is insufficient to identify all leading operators.
    candidates = [Fraction(r["weight"]) for r in rows if r["full_symmetry"] and r["classification"] == "irrelevant"]
    if candidates and min(candidates) < grade+1:
        leading = str(min(candidates))
        for row in rows:
            row["leading_irrelevant"] = row["full_symmetry"] and row["weight"] == leading
    return rows
