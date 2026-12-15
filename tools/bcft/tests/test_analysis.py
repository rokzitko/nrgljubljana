import csv
import importlib.util
import json
import math
import os
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from nrg_bcft.theory import State

SCIPY = importlib.util.find_spec("scipy") is not None
if SCIPY:
    from nrg_bcft.analysis import fit_window, match_sector
    from nrg_bcft.inputs import read_run, restore_spin
    from nrg_bcft.__main__ import main


@unittest.skipUnless(SCIPY, "Numerical BCFT analysis requires SciPy")
class Analysis(unittest.TestCase):
    def test_copies_and_gate(self):
        def state(g, n):
            return State(0, 0, 0, 0, (0,), g, g, n)
        g, h = Fraction(1), Fraction(2)
        predicted = {g: [state(g, 2)], h: [state(h, 1)]}
        rows = match_sector([0.3, .99, 1.01], predicted, .05)
        self.assertCountEqual([r["status"] for r in rows], ["shared", "shared", "missing", "unmatched"])
        rows = match_sector([1.51], predicted, .55)
        self.assertEqual([r["status"] for r in rows if r["measured"] is not None], ["ambiguous"])

    def test_projection(self):
        rows = [(0., m, (1,)) for m in (-3, -1, -1, 1, 1, 3)]
        self.assertCountEqual(restore_spin(rows, 1e-8), [(0., 1, (1,)), (0., 3, (1,))])
        with self.assertRaises(ValueError):
            restore_spin(rows[1:], 1e-8)

    def test_exponents(self):
        ns = list(range(10, 30, 2))
        values = [0.41+1.4*2**(-n*0.3/2) for n in ns]
        for d in (None, .3):
            intercept, exponent, rms, _ = fit_window(ns, values, 2, d, False)
            self.assertAlmostEqual(intercept, .41, places=7)
            self.assertAlmostEqual(exponent, .3, places=7)
            self.assertLess(rms, 1e-8)
        quad = [v+2**(-n*.3) for n, v in zip(ns, values)]
        self.assertAlmostEqual(fit_window(ns, quad, 2, .3, False, True)[0], .41)
        logs = [.7+2/(n*math.log(2)) for n in ns]
        self.assertAlmostEqual(fit_window(ns, logs, 2, None, True)[0], .7)
        self.assertIsNone(fit_window(ns, [0.]*len(ns), 2, None, False))

    def test_native_grouped_and_archive(self):
        with TemporaryDirectory() as name:
            root = Path(name)
            (root/"param").write_text("[param]\nsymtype=SP2KSU2\nLambda=2\n[extra]\nchannels=1\nspin=1/2\njz=1\n")
            (root/"data").write_text("#!9\n# symtype SP2KSU2\n1 2 3\n# SCALE 1\nz\n2\n1\n0.7\n0.5\n2\n0\n0\n0\n")
            (root/"annotated.dat").write_text("0 (1 0) [1]\n\n0 (2 0) [2]\n0.5 (1 1) (3 1) [8]\n\n0 (1 0) [1]\n")
            run = read_run(root)
            self.assertEqual(len(run.shells[1]), 3)
            self.assertAlmostEqual(run.strip_scale(1), 2*math.sqrt(2))
            main(["analyze", str(root), "--output", str(root/"result"), "--grade", "2"])
            main(["report", str(root/"result"), "--format", "tex"])
            self.assertTrue((root/"result"/"levels.tex").is_file())
            (root/"case.json").write_text(json.dumps(dict(channels=1, spin="1/2", shells=3, jz=1., jperp=1.,
                anisotropy=0., lambda_=2., seed_scale=1., hoppings=[1., .7])))
            (root/"ljubljana.tsv").write_text("shell\tenergy\tdegeneracy\t2S\ta1\n0\t0\t1\t0\t0\n"
                "1\t0\t2\t1\t0\n1\t0.5\t2\t0\t1\n1\t0.5\t6\t2\t1\n2\t0\t1\t0\t0\n")
            self.assertEqual(read_run(root).shells, run.shells)
            with self.assertRaisesRegex(ValueError, "center parity"):
                read_run(root, spin="1")

    @unittest.skipUnless(os.environ.get("BCFT_BENCHMARK"), "Optional QSpace-Kondo archive")
    def test_archived_table(self):
        from nrg_bcft.analysis import match_run, targets
        from nrg_bcft.theory import spectrum
        root = Path(os.environ["BCFT_BENCHMARK"])
        with (root/"bcft-levels.tsv").open() as stream:
            table = list(csv.DictReader(stream, delimiter="\t"))
        for k in range(1, 6):
            run = read_run(root/"bcft"/"lambda2-cut4.5"/f"k{k}")
            states = {p: targets(spectrum(k, 2, 2, odd=p), 2) for p in (False, True)}
            rows, _ = match_run(run, states, 2, .15)
            refs = [r for r in table if int(r["k"]) == k]
            self.assertTrue(refs)
            for r in refs:
                matches = [s for s in rows if s["shell"] == int(r["shell"]) and s["spin2"] == int(r["2j"])
                           and s["dynkin"] == r["dynkin"] and s["gap"] == r["CFT_gap"] and s["measured"] is not None]
                self.assertTrue(matches, r)
                self.assertLess(min(abs(s["measured"]-float(r["normalized_NRG"])) for s in matches), 1e-8)


if __name__ == "__main__":
    unittest.main()
