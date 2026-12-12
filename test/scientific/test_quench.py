"""Self-checks for the exact quench references used to validate TDNRG."""

from dataclasses import replace
from math import atan2, cos, sin, sqrt
import os
import unittest

import numpy as np

from ed_siam import AndersonModel, dense_hamiltonian, quench, solve
from quench_free import chain_matrix, loschmidt, occupation, rlm_wide_band


class QuenchReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.initial = AndersonModel(-0.41, 0.93, -0.27, (0.14, -0.22, 0.05), (0.31, 0.18), B=0.19)
        cls.final = replace(cls.initial, epsilon_d=0.12, U=0.4, B=-0.07)
        cls.times = np.array([0.0, 0.3, 1.7, 4.0, 11.0, 37.5])

    def test_no_quench_is_stationary(self):
        for T in (0.05, 0.7):
            result = quench(self.initial, self.initial, T)
            equilibrium = solve(self.initial).expectations(T)
            for name in ("n_d", "n_d_ud"):
                with self.subTest(T=T, observable=name):
                    np.testing.assert_allclose(
                        result.expectation(name, self.times), equilibrium[name], rtol=0, atol=2e-13)

    def test_initial_value_is_initial_equilibrium(self):
        for T in (0.05, 0.7):
            result = quench(self.initial, self.final, T)
            equilibrium = solve(self.initial).expectations(T)
            with self.subTest(T=T):
                self.assertAlmostEqual(result.expectation("n_d", [0.0])[0], equilibrium["n_d"], delta=2e-13)
                self.assertAlmostEqual(result.expectation("n_d_ud", [0.0])[0], equilibrium["n_d_ud"], delta=2e-13)
                spin_sum = result.expectation("n_d_up", self.times) + result.expectation("n_d_down", self.times)
                np.testing.assert_allclose(spin_sum, result.expectation("n_d", self.times), rtol=0, atol=2e-13)

    def test_weights_sum_to_initial_value_and_long_time_average(self):
        result = quench(self.initial, self.final, 0.3)
        frequencies, weights = result.weights("n_d")
        self.assertAlmostEqual(weights.sum(), result.expectation("n_d", [0.0])[0], delta=1e-13)
        # The time average over a long window approaches the diagonal (E_r = E_s) terms.
        times = np.linspace(0.0, 4000.0, 40001)
        average = result.expectation("n_d", times).mean()
        self.assertAlmostEqual(average, result.long_time("n_d"), delta=2e-3)
        self.assertGreater(abs(result.long_time("n_d") - weights.sum()), 1e-2)

    def test_noninteracting_ed_matches_single_particle(self):
        initial = replace(self.initial, U=0.0)
        final = replace(self.final, U=0.0)
        for T in (0.04, 0.6):
            result = quench(initial, final, T)
            for spin, name, sign in ((0, "n_d_up", 1), (1, "n_d_down", -1)):
                h_i = chain_matrix(initial.epsilon_d + sign * initial.B / 2, initial.V, initial.zeta, initial.t)
                h_f = chain_matrix(final.epsilon_d + sign * final.B / 2, final.V, final.zeta, final.t)
                with self.subTest(T=T, spin=spin):
                    np.testing.assert_allclose(
                        result.expectation(name, self.times), occupation(h_i, h_f, T, self.times),
                        rtol=0, atol=3e-13)

    def test_loschmidt_against_fock_space(self):
        # Fixed bath: the -sum(zeta) energy offsets in dense_hamiltonian cancel between the runs.
        initial = AndersonModel(-0.2, 0, 0.1, (0.08, -0.07), (0.3,), B=0.11)
        final = replace(initial, epsilon_d=0.15, V=0.17, B=-0.05)
        ei, vi = np.linalg.eigh(dense_hamiltonian(initial, (0, 0, initial.B)))
        ef, vf = np.linalg.eigh(dense_hamiltonian(final, (0, 0, final.B)))
        for T in (1e-5, 0.2):
            p = np.exp(-(ei - ei.min()) / T)
            weight = np.abs(vf.conj().T @ vi)**2 * (p / p.sum())
            expected = [np.sum(weight * np.exp(-1j * t * (ef[:, None] - ei))) for t in self.times]
            amplitude = np.ones_like(self.times, dtype=complex)
            for sign in (-1, 1):
                hi, hf = (chain_matrix(m.epsilon_d + sign * m.B / 2, m.V, m.zeta, m.t) for m in (initial, final))
                amplitude *= loschmidt(hi, hf, T, self.times)
            np.testing.assert_allclose(amplitude, expected, rtol=0, atol=2e-13)

    def test_two_orbital_rabi_oscillation(self):
        # Impurity level e coupled by V to one bath site at zero energy; one spin species at T -> 0.
        # Start in the lower eigenstate of h_i (one particle) and evolve with h_f: closed form.
        e_i, e_f, V, T = -0.6, 0.25, 0.3, 1e-3
        h_i = np.array([[e_i, V], [V, 0.0]])
        h_f = np.array([[e_f, V], [V, 0.0]])
        theta_i = 0.5 * atan2(2 * V, e_i)
        theta_f = 0.5 * atan2(2 * V, e_f)
        # Lower eigenvector of [[e, V], [V, 0]] is (-sin theta, cos theta) with tan 2 theta = 2V/e.
        initial = np.array([-sin(theta_i), cos(theta_i)])
        lower = np.array([-sin(theta_f), cos(theta_f)])
        upper = np.array([cos(theta_f), sin(theta_f)])
        a, b = lower @ initial, upper @ initial
        splitting = sqrt(e_f ** 2 + 4 * V ** 2)
        expected = (a * lower[0]) ** 2 + (b * upper[0]) ** 2 \
            + 2 * a * b * lower[0] * upper[0] * np.cos(splitting * self.times)
        np.testing.assert_allclose(occupation(h_i, h_f, T, self.times), expected, rtol=0, atol=1e-12)

    # Two dense diagonalizations of order 4000 per bandwidth: run once, not again in the discovery children of test_star.
    @unittest.skipIf(os.environ.get("NRG_TEST_DISCOVERY_CHILD") == "1", "isolated discovery child")
    def test_wide_band_resonant_level(self):
        G, e0, e1 = 0.01, 0.0, -0.02
        equilibrium = lambda e: 0.5 - np.arctan(e / G) / np.pi
        np.testing.assert_allclose(rlm_wide_band(e0, e1, G, 0.0, [0.0, 1e6]),
                                   [equilibrium(e0), equilibrium(e1)], rtol=0, atol=2e-6)
        # A star of N levels on the flat band [-D, D] at the same T. The difference is the finite-band
        # correction, O(Gamma/D): it must be small and halve when D is doubled.
        times = np.array([0.5, 1.0, 2.0, 5.0, 10.0]) / G
        exact = rlm_wide_band(e0, e1, G, 1e-4, times)
        deviation = {}
        for D in (2.0, 4.0):
            e = np.linspace(-D, D, 4000)
            v = np.sqrt(G * (e[1] - e[0]) / np.pi)
            def star(ed):
                h = np.diag(np.concatenate(([ed], e)))
                h[0, 1:] = h[1:, 0] = v
                return h
            deviation[D] = np.max(np.abs(occupation(star(e0), star(e1), 1e-4, times) - exact))
        self.assertLess(deviation[2.0], 2e-3)
        self.assertLess(deviation[4.0], 0.6 * deviation[2.0])
        with self.assertRaises(ValueError):
            rlm_wide_band(e0, e1, 0.0, 0.0, [0.0])

    def test_invalid_input(self):
        with self.assertRaises(ValueError):
            quench(self.initial, replace(self.initial, zeta=(0.1,), t=()), 0.1)
        with self.assertRaises(ValueError):
            quench(self.initial, self.final, 0.0)
        with self.assertRaises(ValueError):
            quench(self.initial, self.final, 0.1).expectation("n_x", [0.0])
        with self.assertRaises(ValueError):
            occupation(np.eye(2), np.eye(3), 0.1, [0.0])


if __name__ == "__main__":
    unittest.main()
