import itertools
import math
import unittest
from collections import Counter

from nrg_bcft.characters import character, fusion
from nrg_bcft.theory import operators, spectrum


def shift(weights, vector):
    return {tuple(x+d for x, d in zip(w, vector)): count for w, count in weights.items() if count}


def fock_weights(k, odd, grade):
    """Many-body Cartan weights of independent fermions in half-grade units."""
    modes = [(s, *(sign*int(i == a) for i in range(k)))
             for a, sign, s in itertools.product(range(k), (-1, 1), (-1, 1))]
    series = [Counter() for _ in range(2*grade+1)]
    series[0][(-k if odd else 0, *(0,)*k)] = 1
    if odd:
        # R zero modes: choose the 2k creation operators of positive spin.
        for w in modes:
            if w[0] == 1:
                series[0].update(shift(series[0], w))
    for level in range(2 if odd else 1, len(series), 2):
        for w in modes:
            for n in range(len(series)-1, level-1, -1):
                series[n].update(shift(series[n-level], w))
    return series


def highest_weights(k, weights):
    """Multiply by both finite Weyl denominators and retain dominant terms."""
    roots = [(2, *(0,)*k)]
    for i in range(k):
        roots.append((0, *(2*int(p == i) for p in range(k))))
        for j in range(i+1, k):
            for sign in (-1, 1):
                roots.append((0, *(int(p == i)+sign*int(p == j) for p in range(k))))
    product = weights.copy()
    for root in roots:
        product.subtract(shift(product, tuple(-x for x in root)))
    result = {}
    for (spin, *bath), copies in product.items():
        labels = tuple(a-b for a, b in zip(bath, bath[1:]+[0]))
        if copies and spin >= 0 and min(labels) >= 0:
            result[spin, labels] = copies
    return result


class Exact(unittest.TestCase):
    def test_free_fermion_characters(self):
        for k in (1, 2, 3):
            for odd in (False, True):
                reference = fock_weights(k, odd, 3)
                counts = [Counter() for _ in reference]
                dimensions = [0]*len(reference)
                for row in spectrum(k, 0, 3, odd=odd):
                    if row.gap <= 3:
                        self.assertEqual((2*row.gap).denominator, 1)
                        n = int(2*row.gap)
                        counts[n][row.spin, row.bath] += row.copies
                        dimensions[n] += row.copies*row.degeneracy
                for n, weights in enumerate(reference):
                    self.assertEqual(dimensions[n], sum(weights.values()))
                    self.assertEqual(dict(counts[n]), highest_weights(k, weights))

    def test_null_and_currents(self):
        for k in range(1, 7):
            self.assertNotIn((k+2,), character(k, (k,), 1)[1])
            self.assertEqual(character(1, (0,)*k, 1)[1], {(2,)+(0,)*(k-1): 1})
        self.assertNotIn((4,), character(1, (0,), 2)[2])
        self.assertIn((4,), character(2, (0,), 2)[2])
        # Nontrivial multiplicities after affine null subtraction.
        self.assertEqual(character(1, (0,), 4)[4], {(4,): 1, (2,): 2, (0,): 2})

    def test_fusion_ring(self):
        for k in range(1, 7):
            angle = math.pi/(k+2)
            qdims = [math.sin((j+1)*angle)/math.sin(angle) for j in range(k+1)]
            for a, b in itertools.product(range(k+1), repeat=2):
                self.assertAlmostEqual(qdims[a]*qdims[b], sum(qdims[c] for c in fusion(k, a, b)))
                for c in range(k+1):
                    self.assertEqual(Counter(y for x in fusion(k, a, b) for y in fusion(k, x, c)),
                                     Counter(y for x in fusion(k, b, c) for y in fusion(k, a, x)))

    def test_complementary_boundaries(self):
        for k in range(1, 6):
            for s in range(k+1):
                self.assertEqual(spectrum(k, s, 1), spectrum(k, k-s, 1, odd=True))

    def test_under_and_double_fusion(self):
        ground = [(r.spin, r.bath) for r in spectrum(1, 2, 1) if r.gap == 0]
        self.assertCountEqual(ground, [(0, (0,)), (2, (0,)), (1, (1,))])
        rows = operators(5, 2, 3)
        probes = {r["probe"]: r["weight"] for r in rows if r["probe"]}
        self.assertEqual(probes["magnetic field"], "2/7")
        self.assertEqual(probes["spin anisotropy"], "6/7")
        self.assertEqual(probes["channel anisotropy / pairing"], "5/7")
        self.assertEqual(probes["potential scattering (current component)"], "1")
        self.assertEqual([r["weight"] for r in rows if r["leading_irrelevant"]], ["9/7"])
        self.assertEqual({r["weight"] for r in operators(2, 2, 2) if r["leading_irrelevant"]}, {"2"})


if __name__ == "__main__":
    unittest.main()
