"""Cross-check the three reductions of the same AutoSym Anderson chain with NumPy ED."""

import json
from pathlib import Path
import unittest

import numpy as np

from ed_siam import AndersonModel, solve, wilson_hopping


FIXTURES = Path(__file__).resolve().parent / "fixtures/autosym"


class AndersonReferenceTests(unittest.TestCase):
    def test_symmetric_reductions(self):
        # (U/2)(n_d-1)^2 differs from epsilon_d n_d + U n_up n_down by U/2.
        seed = solve(AndersonModel(-1.5, 3, 1, (0,), ()))
        first = solve(AndersonModel(-1.5, 3, 1, (0, 0), (wilson_hopping(0, 2),)))
        omega = np.pi * 0.25 * np.arange(1, 8, 2)
        greens = first.greens(0.25, 1j * omega)
        for case, symmetry in (("symmetric", "QS"), ("symmetric_iso", "ISO"), ("symmetric_qsz", "QSZ")):
            with self.subTest(symmetry=symmetry):
                ref = json.loads((FIXTURES / case / "expected.json").read_text())
                self.assertEqual(ref["symtype"], symmetry)
                self.assertEqual(ref["temperature"], 0.25)
                for solution, shell in zip((seed, first), ref["shells"], strict=True):
                    orbitals = 1 + len(solution.model.zeta)
                    levels = {tuple(s["projection"]): s["energies"] for s in shell["sectors"]}
                    self.assertEqual(len(levels), len(solution.sector_energies))
                    for (up, down), energies in solution.sector_energies.items():
                        projection = (up + down - orbitals, up - down + int(symmetry == "QSZ"))
                        np.testing.assert_allclose(levels[projection], energies + 1.5, atol=1e-12, rtol=0)
                    averages = solution.expectations(shell["omega"])
                    fluctuation = 1 - averages["n_d"] + 2 * averages["n_d_ud"]
                    self.assertAlmostEqual(shell["custom"]["asQsq_d"], fluctuation, delta=1e-12)
                spectra = {s["pair"]: s["matsubara"] for s in ref["spectra"] if s["prefix"] == "spec"}
                suffixes = ("-u", "-d") if symmetry == "QSZ" else ("",)
                for spin, suffix in enumerate(suffixes):
                    frequency, real, imag = np.asarray(spectra["asA_d-asA_d" + suffix]).T
                    np.testing.assert_allclose(frequency, omega, atol=1e-12, rtol=0)
                    np.testing.assert_allclose(real + 1j * imag, greens[spin], atol=1e-12, rtol=0)
