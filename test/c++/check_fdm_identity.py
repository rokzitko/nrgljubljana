"""The FDM trace of the identity is one, even when truncation starts on the first shell."""

import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


INIT, NRG = sys.argv[1:3]
EPS, U, T = -0.17, 0.7, 0.25


class FDMIdentity(unittest.TestCase):
    def measure(self, shell, nmax=3, complex_run=False, **settings):
        # All bath states have zero energy. With keep=18 QS multiplets and the
        # degeneracy safeguard, shell 0 discards double occupation, shell 1
        # discards the empty impurity, and only single occupation reaches shell 2.
        with tempfile.TemporaryDirectory(dir=".") as tmp:
            path = Path(tmp)
            for name in ("xi.dat", "zeta.dat"):
                (path / name).write_text("0\n" * (nmax + 1))
            (path / "theta.dat").write_text("2\n")
            params = dict(model="SIAM", variant="EPS", symtype="QS", Lambda=2, band="manual", tri="manual",
                          Nmax=nmax, keep=18, T=T, ops="I n_d n_d_ud Q1 Qtot", fdmexpv="true", fdmexpvn=shell,
                          prec_custom=17, width_custom=25, log="w", checkrho="true", **settings)
            if complex_run:
                params.update(options="COMPLEX", fdm="true", h5raw="true", ops=params["ops"] + " imag")
                (path / "modeloperators.m").write_text('mtSingletOp["imag", I hubbard[d[]]];\n')
            (path / "param").write_text("[param]\n" + "".join(f"{k}={v}\n" for k, v in params.items()) +
                                        f"[extra]\neps={EPS}\nU={U}\nGamma=0\n")
            for exe in (INIT, NRG):
                result = subprocess.run([exe], cwd=path, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                self.assertEqual(result.returncode, 0, result.stdout)
            self.assertTrue((path / "DONE").is_file())

            # The decoupled bath cancels from the exact atomic partition function.
            single, double = 2 * math.exp(-EPS / T), math.exp(-(2 * EPS + U) / T)
            z = 1 + single + double
            weights = [float(w) for w in re.findall(r"^w\[\d+\]=(\S+)", result.stdout, re.M)]
            self.assertEqual(len(weights), nmax)
            expected = [1.] if nmax == 1 else [double / z, 1 / z, single / z]
            for n, weight in enumerate(expected):
                self.assertAlmostEqual(weights[n], weight, delta=1e-12, msg=f"w[{n}]")
            if nmax == 1:
                # lastalloverride leaves only 48 of 64 states in the kept space.
                self.assertRegex(result.stdout, r"\bnrkeptmult=48\b.*\bnrallmult=64\b")

            lines = (path / "customfdm").read_text().splitlines()
            if shell >= nmax:
                self.assertEqual(len(lines), 2)
                objects = subprocess.check_output(["h5dump", "-n", "raw-dm.h5"], cwd=path, text=True)
                self.assertNotIn("/fdm/expv", objects)
                return
            self.assertEqual(len(lines), 3)
            obs = dict(zip(lines[1].split()[1:], map(float, lines[2].split())))
            self.assertAlmostEqual(obs["I"], 1., delta=1e-12, msg=f"<I> at fdmexpvn={shell}")

            occupation = (single + 2 * double) / z
            self.assertAlmostEqual(obs["n_d"], occupation, delta=1e-12)
            self.assertAlmostEqual(obs["n_d_ud"], double / z, delta=1e-12)
            self.assertAlmostEqual(obs["Qtot"], occupation - 1, delta=1e-12)
            self.assertAlmostEqual(obs["Q1"], shell + 2, delta=1e-12)  # one electron per bath site
            if complex_run:
                # Only raw-dm.h5 retains the imaginary part of i n_up n_down.
                dump = subprocess.check_output(["h5dump", "-y", "-m", "%.17g", "-d", "/fdm/expv/imag", "raw-dm.h5"],
                                               cwd=path, text=True)
                pair = re.search(r"DATA\s*\{\s*\{\s*([^,]+),\s*([^}]+)\}", dump)
                self.assertIsNotNone(pair, dump)
                self.assertAlmostEqual(complex(*map(float, pair.groups())), 1j * double / z, delta=1e-12)

    def test_early_truncation(self):
        for shell in range(3):
            with self.subTest(fdmexpvn=shell):
                self.measure(shell, complex_run=shell == 1)

    def test_single_shell_with_lastalloverride(self):
        self.measure(0, nmax=1, lastalloverride="true")

    def test_projected_sectors(self):
        # Half of the zero-energy bath states satisfy either parity constraint.
        self.measure(1, project="evenQ")

    def test_energy_cutoff_does_not_remove_expectation_weight(self):
        self.measure(2, fdm_cutoff=0.1)  # w[0] is below the thermodynamic cutoff

    def test_out_of_range(self):
        self.measure(3, fdm="true", h5raw="true")


if __name__ == "__main__":
    unittest.main(argv=sys.argv[:1])
