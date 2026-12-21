"""Exact thermal traces and charge correlators for decoupled Wilson sites."""

import math
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile
import unittest


INIT, NRG = sys.argv[1:3]
EPS, U, T = -0.17, 0.7, 0.25


class FDMIdentity(unittest.TestCase):
    def solve(self, path):
        for exe in (INIT, NRG):
            result = subprocess.run([exe], cwd=path, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            self.assertEqual(result.returncode, 0, result.stdout)
        self.assertTrue((path / "DONE").is_file())
        return result.stdout

    def measure(self, shell, nmax=3, complex_run=False, spectra=False, **settings):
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
                          prec_custom=17, width_custom=25, log="w", checkrho="true")
            params.update(settings)
            if spectra:
                pairs = "I-Q1 Q1-I Qtot-Qtot Q1-Q1 Q1-Qtot"
                if complex_run:
                    pairs += " imag-Q1 Q1-imag"
                params.update(specs=pairs, fdmmats="true", mats=3, fdmgt="true", fdmls="true",
                              broaden="false", savebins="true", reim="true", prec_xy=17, discard_trim=0)
            if complex_run:
                params.update(options="COMPLEX", fdm="true", h5raw="true", ops=params["ops"] + " imag")
                (path / "modeloperators.m").write_text('mtSingletOp["imag", I hubbard[d[]]];\n')
            (path / "param").write_text("[param]\n" + "".join(f"{k}={v}\n" for k, v in params.items()) +
                                        f"[extra]\neps={EPS}\nU={U}\nGamma=0\n")
            log = self.solve(path)

            # The decoupled bath cancels from the exact atomic partition function.
            single, double = 2 * math.exp(-EPS / T), math.exp(-(2 * EPS + U) / T)
            z = 1 + single + double
            weights = [float(w) for w in re.findall(r"^w\[\d+\]=(\S+)", log, re.M)]
            self.assertEqual(len(weights), nmax)
            expected = [1.] if nmax == 1 else [double / z, 1 / z, single / z]
            for n, weight in enumerate(expected):
                self.assertAlmostEqual(weights[n], weight, delta=1e-12, msg=f"w[{n}]")
            if nmax == 1:
                # lastalloverride leaves only 48 of 64 states in the kept space.
                self.assertRegex(log, r"\bnrkeptmult=48\b.*\bnrallmult=64\b")

            occupation = (single + 2 * double) / z
            if settings.get("fdm_cutoff") == 0.1:
                # The retained ensemble consists of the empty and singly occupied
                # impurity and all four bath orbitals. Do not lose their entropy.
                p = single / (1 + single)
                retained_z = (1 + single) * 4**(nmax + 1)
                entropy = math.log(retained_z) + p * EPS / T
                heat = p * (1 - p) * (EPS / T)**2
                for label, value in (("Z_fdm", retained_z), ("F_fdm", -T * math.log(retained_z)),
                                     ("E_fdm", p * EPS), ("S_fdm", entropy), ("C_fdm", heat)):
                    actual = re.search(rf"^{label}=(\S+)", log, re.M)
                    self.assertIsNotNone(actual, label)
                    self.assertAlmostEqual(float(actual[1]), value, delta=2e-12, msg=label)
            if spectra:
                # Each of the four independent, half-filled bath orbitals contributes
                # mean 1 and variance 1/2. All operators commute with this Hamiltonian.
                bath = nmax + 1
                expected = {"I-Q1": bath, "Q1-I": bath, "Qtot-Qtot": (1 + double) / z + bath / 2,
                            "Q1-Q1": bath**2 + bath / 2, "Q1-Qtot": bath * (occupation - 1) + bath / 2}
                if complex_run:
                    expected.update({"imag-Q1": -1j * bath * double / z, "Q1-imag": 1j * bath * double / z})
                for pair, value in expected.items():
                    def output(algo, ext):
                        return path / f"corr_{algo}_dens_{pair}.{ext}"
                    mats = [complex(*map(float, line.split()[1:])) for line in output("FDMmats", "dat").read_text().splitlines()]
                    self.assertEqual(len(mats), params["mats"])
                    self.assertAlmostEqual(-T * mats[0], value, delta=2e-12, msg=pair)
                    for m in mats[1:]:
                        self.assertAlmostEqual(m, 0, delta=2e-12, msg=pair)
                    for algo, sign in (("FDMgt", 1), ("FDMls", -1)):
                        peaks = struct.iter_unpack("ddd", output(algo, "bin").read_bytes())
                        self.assertAlmostEqual(sum(complex(x, y) for _, x, y in peaks), sign * value, delta=2e-12, msg=algo + pair)
            if params["fdmexpv"] == "false":
                return
            lines = (path / "customfdm").read_text().splitlines()
            if shell >= nmax:
                self.assertEqual(len(lines), 2)
                objects = subprocess.check_output(["h5dump", "-n", "raw-dm.h5"], cwd=path, text=True)
                self.assertNotIn("/fdm/expv", objects)
                return
            self.assertEqual(len(lines), 3)
            obs = dict(zip(lines[1].split()[1:], map(float, lines[2].split())))
            self.assertAlmostEqual(obs["I"], 1., delta=1e-12, msg=f"<I> at fdmexpvn={shell}")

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
        # With four bath orbitals their first and second charge moments are unchanged.
        self.measure(1, project="evenQ")
        self.measure(2, project="oddQ", complex_run=True, spectra=True)

    def test_energy_cutoff_does_not_remove_expectation_weight(self):
        self.measure(2, fdm_cutoff=0.1)  # w[0] is below the thermodynamic cutoff

    def test_global_correlators(self):
        self.measure(0, spectra=True, fdmexpv="false", fdm_cutoff=0.1)
        self.measure(1, complex_run=True, spectra=True)

    def test_interleaved_channel_charges(self):
        # Two sites per channel with different occupations in the seed and on
        # the added site. Each spin is an independent Bernoulli variable.
        energies = ((-0.15, 0.2), (0.13, 0.25))
        p = [[1 / (1 + math.exp(e / T)) for e in channel] for channel in energies]
        q1, q2 = (2 * sum(channel) for channel in p)
        variance = 2 * sum(f * (1 - f) for channel in p for f in channel)
        expected = {"I-Q1": q1, "I-Q2": q2, "I-Qdiff": q2 - q1, "Qdiff-Qdiff": variance + (q2 - q1)**2}
        with tempfile.TemporaryDirectory(dir=".") as tmp:
            path = Path(tmp)
            for i, channel in enumerate(energies, 1):
                (path / f"xi{i}.dat").write_text("0\n0\n")
                (path / f"theta{i}.dat").write_text("2\n")
                (path / f"zeta{i}.dat").write_text("".join(f"{e}\n" for e in channel))
            (path / "modeloperators.m").write_text('mtGlobalOp["Qdiff", number[f[1]] - number[f[0]]];\n')
            (path / "param").write_text(
                f"[param]\nsymtype=QS\nmodel=ZERO\nNmax=1\nT={T}\nsubsteps=true\nLambda=2\nkeep=500\n"
                f"band=manual\ntri=manual\nops=I Q1 Q2 Qdiff\nspecs={' '.join(expected)}\n"
                "finitemats=true\ndmnrgmats=true\nfdmmats=true\nmats=2\nprec_xy=17\n")
            self.solve(path)
            for algo in ("FTmats", "DMNRGmats", "FDMmats"):
                for pair, value in expected.items():
                    table = path / f"corr_{algo}_dens_{pair}.dat"
                    static, dynamic = (complex(*map(float, line.split()[1:])) for line in table.read_text().splitlines())
                    self.assertAlmostEqual(-T * static, value, delta=2e-12, msg=table.name)
                    self.assertAlmostEqual(dynamic, 0., delta=2e-12, msg=table.name)

    def test_out_of_range(self):
        self.measure(3, fdm="true", h5raw="true")


if __name__ == "__main__":
    unittest.main(argv=sys.argv[:1])
