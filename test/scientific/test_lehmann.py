"""Self-checks for the spin-resolved shell calculation."""

import unittest

import numpy as np

from ed_siam import flat_band_model, solve
from lehmann import Broadening, chain, densities, ensemble, matsubara, projected_ensemble, spectra, thermal, transitions, window


class LehmannTests(unittest.TestCase):
    def test_untruncated_chain_against_ed(self):
        T = 0.1
        shells = chain(1., 0.1, 0.1, 2., [0.] * 3, keep=1000)
        ed = solve(flat_band_model(dict(U=1., epsilon_d=-0.4, Gamma=0.1, D=1., Lambda=2., z=1., bath_sites=3)))
        # delta*n + U/2*(n-1)^2 includes an additive U/2.
        np.testing.assert_allclose(shells[-1].energy, np.sort(ed.energies) + 0.5, atol=1e-13, rtol=0.)
        populations, thermo = ensemble(shells, T, 0.)
        td = ed.thermodynamics(T)
        expected = [[T, td["E"] + 0.5, td["C"], td["F"] + 0.5, td["S"]]]
        np.testing.assert_allclose(thermo, expected, atol=1e-13, rtol=0.)
        mesh = Broadening(2, 2., T, 50, 1.2, 0.01, 0.3)
        methods = ("FT", "DMNRG", "FDM")
        results = spectra(shells, methods, T, 2., mesh, populations, mats=5, split=False, scheme="NN2avg", goodE=2.)
        tables = {key: values for key, _, values in results}
        green = ed.greens(T, 1j * np.pi * T * (2 * np.arange(5) + 1))[0]
        for method in methods:
            np.testing.assert_allclose(tables[method + "mats", "A_d"], green, atol=1e-13, rtol=0.)

    def test_projected_ensemble_against_number_sectors(self):
        # With three orbitals, Q = N_up + N_down - 3 has opposite parity to electron number.
        T = 0.1
        ed = solve(flat_band_model(dict(U=1., epsilon_d=-0.4, Gamma=0.1, D=1., Lambda=2., z=1., bath_sites=2)))
        for project, parity in (("evenQ", 1), ("oddQ", 0), ("even", 0), ("odd", 1)):
            with self.subTest(project=project):
                selected = [sum(sector) % 2 == parity for sector in ed.sectors]
                levels = ed.energies[selected] + 0.5
                Z = np.exp(-levels / T).sum()
                shells = chain(1., 0.1, 0.1, 2., [0., 0.], keep=1000, project=project)
                weights, thermo = projected_ensemble(shells, T, 0., project)
                np.testing.assert_allclose(thermo[0, 3], -T * np.log(Z), atol=1e-13, rtol=0.)
                np.testing.assert_allclose(np.sort(weights[-1][weights[-1] > 0]), np.sort(np.exp(-levels / T) / Z), atol=1e-13, rtol=0.)

    def test_discarded_basis_and_fermion_sum_rules(self):
        T = 0.4
        shells = chain(1., 0.1, 0.1, 2., [0.] * 4, keep=12)
        populations, _ = ensemble(shells, T, 0.)
        weights = [p.sum() for p in populations]
        self.assertTrue(all(w > 0 for w in weights[1:]))
        final = shells[-1]
        occupation = thermal(final.energy, T) @ final.operators["n_d"].diagonal()
        totals = {"CFS": np.zeros(2), "FDM": np.zeros(2)}
        full_occupation = 0.
        for n, dm, full in densities(shells, T, populations):
            if not n:
                continue
            self.assertAlmostEqual(dm.trace(), 1., delta=1e-13)
            self.assertAlmostEqual(full.trace(), sum(weights[n:]), delta=1e-13)
            start = 0 if shells[n] is final else shells[n].kept
            full_occupation += populations[n] @ shells[n].operators["n_d"].diagonal()[start:]
            for method in totals:
                _, g, l = transitions(shells[n], "A_d", method, T, dm, full, shells[n] is final)
                totals[method] += [g.sum(), l.sum()]
        # Per spin: integrated addition and removal weights are 1-<n_up> and <n_up>.
        for method, number in (("CFS", occupation), ("FDM", full_occupation)):
            np.testing.assert_allclose(totals[method], [1 - number / 2, number / 2], atol=1e-13, rtol=0.)

    def test_static_boson(self):
        def static(delta, g, l, is_thermal):
            return matsubara([0.], np.array([delta]), np.array([g]), np.array([l]), 0.25, is_thermal)[0]

        self.assertEqual(static(1e-20, 1., -1., True), -4.)
        self.assertEqual(static(0., 2., -1., False), -8.)
        self.assertAlmostEqual(static(1e-8, 2., -1., False), -1e8)

    def test_signed_logarithmic_bins(self):
        mesh = Broadening(4, 2., 0.1, 50, 1.2, 0.01, 0.3)
        last = len(mesh.poles) // 2 - 1
        middle = np.sqrt(mesh.poles[100] * mesh.poles[101])
        delta = np.array([0., middle, -middle, mesh.poles[last], -2 * mesh.poles[last]])
        bins = mesh.bin(delta, np.array([1., 2j, -4j, 3., -5.]))
        expected = np.zeros_like(bins)
        expected[0], expected[last], expected[-1] = 1., 3., -5.
        expected[100:102] = 1j
        expected[last + 101:last + 103] = -2j
        np.testing.assert_allclose(bins, expected, atol=1e-13, rtol=0.)

    def test_complementary_windows(self):
        energy = np.r_[0., np.geomspace(1e-5, 1e3, 500)]
        for scheme in ("NN1", "NN2even", "NN2avg"):
            for first in (0, 1):
                for last in range(first, 7):
                    with self.subTest(scheme=scheme, first=first, last=last):
                        total = sum(window(energy, n, first, last, 3., scheme, 1.2) for n in range(first, last + 1))
                        np.testing.assert_allclose(total, 1., atol=1e-15, rtol=0.)


if __name__ == "__main__":
    unittest.main()
