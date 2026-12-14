"""Check the wide-band quench reference against dense finite-band stars."""

import unittest

import numpy as np

from quench_free import occupation, rlm_wide_band


class WideBandTests(unittest.TestCase):
    def test_finite_band_correction(self):
        G, e0, e1 = 0.01, 0.0, -0.02
        times = np.array([0.5, 1.0, 2.0, 5.0, 10.0]) / G
        exact = rlm_wide_band(e0, e1, G, 1e-4, times)
        # The finite-band correction is O(Gamma/D): small and halved when D is doubled.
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


if __name__ == "__main__":
    unittest.main()
