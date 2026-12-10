"""End-to-end studies of a spinless resonant level and a superconducting impurity."""

import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def exact_occupation(run):
    # For this U=0, flat-band example, G_dd is the (d,d) matrix element
    # of (iw-H)^-1 for an ordinary hopping chain d,0,...,Nmax.
    flow = json.loads((run / "flow.json").read_text())
    nmax = flow["Nmax"]
    eps_d, gamma, temperature = 0.03, 0.02, 0.03
    sites = [eps_d] + flow["chain"]["zeta"][0][:nmax + 1]
    bonds = [math.sqrt(2 * gamma / math.pi)] + flow["chain"]["xi"][0][:nmax]
    assert len(sites) == nmax + 2 and len(bonds) == nmax + 1

    def summand(n):
        w = (2 * n + 1) * math.pi * temperature
        inverse = 1j * w - sites[-1]
        for onsite, hop in zip(reversed(sites[:-1]), reversed(bonds)):
            inverse = 1j * w - onsite - hop**2 / inverse
        return (1 / inverse).real + eps_d / w**2

    # n_d = 1/2 + 2T sum_{w>0} Re G_dd(iw). Sum the -eps_d/w^2 tail
    # analytically. At 4096 terms the residual is < 2e-13 in both fixtures
    # (checked against direct single-particle diagonalization).
    return 0.5 - eps_d / (4 * temperature) + 2 * temperature * math.fsum(summand(n) for n in range(4096))


def runner(directory, driver, init, nrg):
    def invoke(options, status, *, target="expectation n_d", prepared=False):
        base = [sys.executable, driver, *target.split(), "--nrg", nrg]
        command = base + (["--prepared"] if prepared else ["--initializer", init]) + options.split()
        proc = subprocess.run(command, cwd=directory, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        expected_code = {"stable": 0, "failed": 1}.get(status, 2)
        assert proc.returncode == expected_code, (command, proc.stdout)
        report = json.loads(Path(proc.stdout.split("Report: ")[-1].strip()).read_text())
        assert report["status"] == status, report
        return report
    return invoke


def spinless(directory, invoke):
    source = (Path(__file__).parent / "examples/spinless/param").read_text()
    param = directory / "param"
    param.write_text(source)

    fixed = "--vary keep --keep-max 384 --tol 0.001"
    partial = invoke(f"{fixed} --max-runs 5", "budget_exhausted")
    assert partial["solver_launches"] == 5 and partial["consecutive_passes"] == 1
    complete = invoke(f"{fixed} --max-runs 1", "stable")
    assert complete["solver_launches"] == 1 and complete["consecutive_passes"] == 2
    trials = complete["trials"]
    assert [s["keep"] for s in trials] == [12, 24, 48, 96, 192, 384]
    assert [s["cached"] for s in trials] == [True] * 5 + [False]
    assert abs(trials[2]["change"]) > abs(trials[1]["change"]) > 0.001
    last = Path(trials[-1]["run"])
    occupation = exact_occupation(last)
    assert abs(trials[-1]["value"] - occupation) < 0.001
    assert abs(trials[0]["value"] - occupation) > 0.004
    replay = invoke("--vary keep --keep-max 384 --tol 0.0007 --max-runs 0", "stable")
    assert replay["solver_launches"] == 0
    assert param.read_text() == source
    assert not any((directory / f).exists() for f in ("DONE", "data", "customfdm", "flow.json"))

    (last / "customfdm").write_text("# T n_d\n0.03 0.5\n")
    corrupted = invoke(f"{fixed} --max-runs 0", "budget_exhausted")
    assert len(corrupted["trials"]) == 5
    param.write_text(source.replace("Gamma=0.02", "Gamma=0.04"))
    changed = invoke(f"{fixed} --max-runs 0", "budget_exhausted")
    assert not changed["trials"]

    param.write_text(source + "keepenergy=4\n")
    limited = invoke("--vary keepenergy --tol 0.001 --max-runs 2", "blocked")
    assert limited["solver_launches"] == 1 and limited["trials"][0]["cap_limited_shells"]
    relaxed = invoke("--vary keepenergy --keep-max 768 --tol 0.001 --max-runs 15", "stable")
    assert relaxed["last_tested"]["keep"] > 12 and not relaxed["last_tested"]["cap_limited_shells"]
    assert abs(relaxed["last_tested"]["value"] - occupation) < 0.001

    # Small enough to retain the entire many-body space. Here the exact
    # reference tests operator normalization, site count and temperature.
    param.write_text(source.replace("Nmax=16", "Nmax=4").replace("keep=12", "keep=64"))
    short = "--vary keep --keep-max 256 --values keep=64,128,256 --tol 1e-10 --max-runs 3"
    result = invoke(short, "stable")["last_tested"]
    assert abs(result["value"] - exact_occupation(Path(result["run"]))) < 1e-11
    shutil.copyfile(Path(result["run"]) / "data", directory / "data")
    from_data = invoke(short, "stable", prepared=True)["last_tested"]
    assert abs(from_data["value"] - result["value"]) < 1e-12

    (directory / "data").write_text("invalid seed\n")
    failed = invoke(short, "failed", prepared=True)
    assert failed["solver_launches"] == 1 and not failed["trials"]
    expired = invoke(f"{short} --max-walltime 1e-12", "budget_exhausted", prepared=True)
    assert expired["solver_launches"] == 0

    # An odd baseline, a nonstandard twist, and an active ratio overriding
    # explicit Nmax. At Lambda=1.6 matching omega alone needs Nmax=7;
    # the user's Tmin requires Nmax=9 at the same parity.
    case = source.replace("z=1", "z=0.6").replace("keep=12", "keep=1024")
    param.write_text(case + "keepenergy=100\nTmin_ratio=6.04\nbetabar=0.7\n")
    sweep = "--vary Lambda --values Lambda=2,1.8,1.6 --tol 0.1"
    partial = invoke(f"{sweep} --max-runs 2", "budget_exhausted")
    assert partial["consecutive_passes"] == 1
    complete = invoke(f"{sweep} --max-runs 1", "stable")
    trials = complete["trials"]
    assert [s["Lambda"] for s in trials] == [2, 1.8, 1.6]
    assert [s["Nmax"] for s in trials] == [5, 7, 9]
    assert [s["cached"] for s in trials] == [True, True, False]
    assert complete["untested"] == ["truncation", "Nz", "chain length"]
    assert complete["chain_matching"]["Tmin"] == 0.03 * 6.04
    for step in trials:
        run = Path(step["run"])
        assert step["terminal_omega"] <= trials[0]["terminal_omega"] and step["z"] == 0.6
        assert "keepenergy=100\n" in (run / "param").read_text() and step["keep"] == 1024
        assert abs(step["value"] - exact_occupation(run)) < 1e-11

    # Explicit Tmin takes precedence over the ratio. Follow the default
    # geometric sequence in log Lambda without inadvertently moving T.
    param.write_text(source.replace("Nmax=16", "Tmin=0.1") + "Tmin_ratio=0.01\n")
    default = invoke("--vary Lambda --tol 0.1 --max-runs 3", "stable")
    assert default["chain_matching"]["Tmin"] == 0.1
    assert [s["Nmax"] for s in default["trials"]] == [6, 8, 12]
    lam = 2.
    for step in default["trials"]:
        assert abs(step["Lambda"] - lam) < 1e-14
        lam = lam**0.75

    # Yoshida's scale differs from C/Z: using the wrong prefactor here
    # would silently keep Nmax=2 at Lambda=1.9.
    param.write_text(case.replace("Nmax=16", "Nmax=2").replace("discretization=Z", "discretization=Y")
                     + "bandrescale=2.3\n")
    yoshida = invoke("--vary Lambda --values Lambda=2,1.9 --tol 0.1 --max-runs 2", "unconfirmed")
    assert [s["Nmax"] for s in yoshida["trials"]] == [2, 4]
    param.write_text(source)
    unmatched = invoke("--vary Lambda --values Lambda=2,1.00001 --tol 0.001 --max-runs 2", "blocked")
    assert len(unmatched["trials"]) == 1 and unmatched["chain_matching"]["Tmin"] is None
    for values in ("3,2", "2,2.1", "2,2", "2,1"):
        invalid = invoke(f"--vary Lambda --values Lambda={values} --tol 0.001 --max-runs 3", "failed")
        assert invalid["solver_launches"] == 0
    refused = invoke(f"{sweep} --max-runs 3", "failed", prepared=True)
    assert "regenerate" in refused["reason"] and refused["solver_launches"] == 0

    case = source.replace("z=1", "z=0.6").replace("Nmax=16", "Nmax=4").replace("keep=12", "keep=256")
    param.write_text(case)
    sweep = "--vary Nz --tol 0.01 --jobs 2"
    partial = invoke(f"{sweep} --max-runs 3", "budget_exhausted")
    assert partial["solver_launches"] == len(partial["samples"]) == 3
    assert [s["Nz"] for s in partial["trials"]] == [1, 2]  # never compare a partial grid
    complete = invoke(f"{sweep} --max-runs 1", "stable")
    assert complete["solver_launches"] == 1
    expected = {}
    for sample in complete["samples"]:
        run = Path(sample["run"])
        z = sample["z"]
        expected[z] = exact_occupation(run)
        assert json.loads((run / "flow.json").read_text())["z"] == z
        assert sample["Nmax"] == 4 and abs(sample["value"] - expected[z]) < 1e-11
    grids = [[0.6], [0.6, 0.1], [0.6, 0.85, 0.1, 0.35]]
    assert len(complete["trials"]) == len(grids)
    for step, grid in zip(complete["trials"], grids):
        assert step["twists"] == grid and step["Nz"] == len(grid)
        assert abs(step["value"] - math.fsum(expected[z] for z in grid) / len(grid)) < 1e-11
    replay = invoke("--vary Nz --values Nz=1,2,4 --tol 0.01 --max-runs 0", "stable")
    assert [s["value"] for s in replay["trials"]] == [s["value"] for s in complete["trials"]]
    invalid = invoke(f"{sweep} --values Nz=1,2,3 --max-runs 1", "failed")
    assert invalid["solver_launches"] == 0
    for axis in ("Nz", "Nmax"):
        assert "regenerate" in invoke(f"--vary {axis} --tol 1 --max-runs 0", "failed", prepared=True)["reason"]
    invalid = invoke("--vary Nmax --values Nmax=4,5 --tol 1 --max-runs 1", "failed")
    assert invalid["solver_launches"] == 0

    # T*Tmin_ratio overrides the nominal Nmax. Nmax sweeps start at the
    # resolved length; for Nz an active cutoff can require two extra sites.
    param.write_text(case.replace("z=0.6", "z=1") + "Tmin_ratio=11\n")
    lengths = invoke("--vary Nmax --tol 0.1 --max-runs 3", "stable")["trials"]
    assert [s["Nmax"] for s in lengths] == [3, 5, 7]
    assert all(abs(s["value"] - exact_occupation(Path(s["run"]))) < 1e-11 for s in lengths[:2])
    mesh = invoke("--vary Nz --values Nz=1,2 --tol 1 --max-runs 2", "unconfirmed")
    assert [s["Nmax"] for s in mesh["samples"]] == [3, 5]
    assert mesh["samples"][1]["terminal_omega"] <= mesh["samples"][0]["terminal_omega"]
    param.write_text(source + "keepenergy=4\n")
    assert invoke("--vary Nz --tol 1 --max-runs 1", "blocked")["samples"][0]["cap_limited_shells"]


def superconducting(directory, invoke):
    param = directory / "param"
    case = "[param]\nsymtype=SPSU2\nmodel=SIAM\nU=0.3\ndelta=0\nGamma=0.02\nbcsgap=0.1\nLambda=2\nNmax=4\nkeep=96\n"
    param.write_text(case)
    target = "splitting --from 1:0 --to 2:0"
    report = invoke("--vary Nmax --values Nmax=4,6,8 --tol 0.015 --max-runs 3", "unconfirmed", target=target)
    _, middle, last = report["trials"]
    assert abs(middle["change"]) < 0.015 < abs(middle["parity_shift"])
    assert abs(last["change"]) < 0.015 and report["consecutive_passes"] == 1
    report = invoke("--vary Nmax --tol 0.001 --max-runs 2", "stable", target=target)
    assert [s["Nmax"] for s in report["trials"]] == [4, 6, 8, 10, 12]
    assert abs(report["last_tested"]["value"] + 0.06584374) < 1e-6
    assert abs(report["last_tested"]["parity_shift"]) < 0.001 and param.read_text() == case
    missing = invoke("--vary Nmax --tol 1 --max-runs 0", "blocked", target="splitting --from 1:999 --to 2:0")
    assert "rank 999 absent" in missing["reason"] and "dumpflow" in missing["reason"]

    # Two interleaved channels: the preceding complete site is two flow
    # records back. Check both energies directly in physical units.
    param.write_text(case.replace("model=SIAM", "model=ONE\nvariant=SIAM\nsubsteps=true").replace("Nmax=4", "Nmax=2")
                     + "absolute=true\ndata_has_rescaled_energies=false\n")
    interleaved = invoke("--vary Nmax --values Nmax=2,4 --tol 0.001 --max-runs 2", "unconfirmed", target=target)
    for sample in interleaved["trials"]:
        run = Path(sample["run"])
        shells = [json.loads(line) for line in (run / "flow.jsonl").read_text().splitlines()]
        for key, shell in [("value", shells[-1]), ("previous_shell_value", shells[-3])]:
            assert shell["N"] == 2 * (sample["Nmax"] - (key == "previous_shell_value"))
            singlet, doublet = (min(e for e, q, _, _ in shell["levels"] if q == [ss]) for ss in (1, 2))
            assert abs(sample[key] - (doublet - singlet) * shell["omega"]) < 1e-12

    # Decoupled impurity: the two singlets have E=U/2 and U/2+2*delta;
    # the doublet has E=delta. Bath excitations cost at least bcsgap=0.4.
    # Their ordering and signed splittings are independent of twist.
    param.write_text(case.replace("delta=0\n", "delta=0.02\n").replace("Gamma=0.02", "Gamma=0")
                     .replace("bcsgap=0.1", "bcsgap=0.4").replace("Nmax=4", "Nmax=2"))
    mesh = "--vary Nz --tol 1e-10 --jobs 2"
    for labels, value, budget in [("1:1 --to 2:0", -0.17, 4), ("2:0 --to 1:1", 0.17, 0), ("1:0 --to 2:0", -0.13, 0)]:
        report = invoke(f"{mesh} --max-runs {budget}", "stable", target=f"splitting --from {labels}")
        assert report["solver_launches"] == budget
        for sample in report["samples"]:
            assert abs(sample["value"] - value) < 1e-10 and abs(sample["previous_shell_value"] - value) < 1e-10
            assert not (Path(sample["run"]) / "customfdm").exists()


if __name__ == "__main__":
    suite, driver, init, nrg, parent = sys.argv[1:]
    with tempfile.TemporaryDirectory(dir=parent, prefix=f"autotune-{suite}-") as work:
        tests = {"spinless": spinless, "splitting": superconducting}
        tests[suite](Path(work), runner(work, driver, init, nrg))
