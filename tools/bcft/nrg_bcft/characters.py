"""Integrable C_rank characters in finite Dynkin labels; SU(2) is C_1.

Coordinates e_i have norm squared 1/2. Long roots are 2e_i, the coroot
lattice is 2 Z^rank, and h^vee = rank+1. All coefficients are integers.
"""

from collections import Counter
from functools import cache
from math import prod


@cache
def dimension(labels):
    rho = tuple(range(len(labels), 0, -1))
    shifted = tuple(sum(labels[i:]) + r for i, r in enumerate(rho))

    def weyl(v):
        return prod(v) * prod(x*x - y*y for i, x in enumerate(v) for y in v[i+1:])

    return weyl(shifted) // weyl(rho)


def fold(v):
    """Finite Weyl dot action on a rho-shifted exponent, including its sign."""
    absolute = tuple(map(abs, v))
    if 0 in absolute or len(set(absolute)) != len(v):
        return None, 0
    reflections = sum(x < 0 for x in v) + sum(x < y for i, x in enumerate(absolute) for y in absolute[i+1:])
    chamber = sorted(absolute, reverse=True) + [0]
    return tuple(a-b-1 for a, b in zip(chamber, chamber[1:])), (-1)**reflections


@cache
def oscillators(rank, grade):
    """Weight coefficients of prod_{n>=1,w in adj}(1-q^n e^w)^(-1)."""
    zero = (0,) * rank
    weights = [zero] * rank
    for i in range(rank):
        for sign in (-1, 1):
            root = list(zero)
            root[i] = 2*sign
            weights.append(tuple(root))
            root[i] = sign
            for j in range(i):
                for other in (-1, 1):
                    root[j] = other
                    weights.append(tuple(root))
                root[j] = 0
    series = [Counter() for _ in range(grade+1)]
    series[0][zero] = 1
    for n in range(1, grade+1):
        for w in weights:
            for d in range(n, grade+1):
                for v, count in series[d-n].items():
                    series[d][tuple(a+b for a, b in zip(v, w))] += count
    return series


def translations(shifted, height, budget):
    """Enumerate only coroot translations contributing within the grade bound."""
    if not shifted:
        yield (), 0
        return
    v = shifted[0]
    # Each coordinate costs H*m^2 + v*m >= 0 in the integrable alcove.
    for sign in (1, -1):
        m = 0 if sign == 1 else -1
        while (cost := height*m*m + v*m) <= budget:
            for tail, extra in translations(shifted[1:], height, budget-cost):
                yield (v + 2*height*m, *tail), cost+extra
            m += sign


@cache
def character(level, labels, grade):
    """Weyl–Kac numerator times current oscillators, decomposed by finite Weyl alternation."""
    rank = len(labels)
    if not rank or min(labels) < 0 or sum(labels) > level or level < 1 or grade < 0:
        raise ValueError("Nonintegrable highest weight, level or grade")
    shifted = tuple(sum(labels[i:])+rank-i for i in range(rank))
    currents = oscillators(rank, grade)
    result = [Counter() for _ in range(grade+1)]
    for translated, cost in translations(shifted, level+rank+1, grade):
        for n in range(grade-cost+1):
            for w, count in currents[n].items():
                dynkin, sign = fold(tuple(a+b for a, b in zip(translated, w)))
                if sign:
                    result[cost+n][dynkin] += sign*count
    if any(v < 0 for row in result for v in row.values()):
        raise ArithmeticError("Negative affine branching multiplicity")
    return tuple(+row for row in result)


def fusion(k, j, s):
    """SU(2)_k fusion in doubled-spin labels."""
    if not (0 <= j <= k and 0 <= s <= k):
        raise ValueError("Affine spin exceeds the level")
    return range(abs(j-s), min(j+s, 2*k-j-s)+1, 2)
