"""End-to-end studies of a spinless resonant level and a superconducting impurity."""

import json
import math
from pathlib import Path
import runpy
import shutil
import struct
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


def spinless_param(nmax=16, keep=12):
    # Keep the reference Hamiltonian and mesh independent of interactive
    # changes to the worked example's param.
    return (f"[extra]\nU=0\ndelta=0.03\nGamma=0.02\n\n[param]\nsymtype=SL\nmodel=SIAM\n"
            f"Lambda=2\ndiscretization=Z\nz=1\nNmax={nmax}\nkeep={keep}\n"
            "T=0.03\nops=n_d\nfdm=true\nfdmexpv=true\n")


def spinless(directory, invoke):
    source = spinless_param()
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

    # nrg truncates at keepenergy=10 if neither parameter is set, and keep alone disables the cutoff.
    rule = runpy.run_path(str(Path(__file__).with_name("autotune")))["truncation_rule"]
    assert rule({}) == (10000, 10) and rule({"keep": "100"}) == (100, -1)
    assert rule({"keepenergy": "8"}) == (10000, 8) and rule({"keep": "100", "keepenergy": "8"}) == (100, 8)
    small = param.read_text()
    param.write_text(source.replace("Nmax=16", "Nmax=4").replace("keep=12\n", ""))
    default = invoke("--vary keepenergy --values keepenergy=10,20 --tol 0.01 --max-runs 2", "unconfirmed")
    assert [(s["keep"], s["keepenergy"]) for s in default["trials"]] == [(10000, 10), (10000, 20)]
    assert not any(s["cap_limited_shells"] for s in default["trials"])
    param.write_text(small)

    (directory / "data").write_text("invalid seed\n")
    failed = invoke(short, "failed", prepared=True)
    assert failed["solver_launches"] == 1 and not failed["trials"]
    expired = invoke(f"{short} --max-walltime 1e-12", "budget_exhausted", prepared=True)
    assert expired["solver_launches"] == 0

    # An odd baseline, a nonstandard twist, and a length derived from
    # the temperature. At Lambda=1.6 matching omega alone needs Nmax=7;
    # the user's Tmin requires Nmax=9 at the same parity.
    case = source.replace("z=1", "z=0.6").replace("keep=12", "keep=1024")
    param.write_text(case.replace("Nmax=16\n", "") + "keepenergy=100\nTmin_ratio=6.04\nbetabar=0.7\n")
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

    # With T*Tmin_ratio Nmax sweeps start at the resolved length;
    # for Nz an active cutoff can require two extra sites.
    param.write_text(case.replace("z=0.6", "z=1").replace("Nmax=4\n", "") + "Tmin_ratio=11\n")
    lengths = invoke("--vary Nmax --tol 0.1 --max-runs 3", "stable")["trials"]
    assert [s["Nmax"] for s in lengths] == [3, 5, 7]
    assert all(abs(s["value"] - exact_occupation(Path(s["run"]))) < 1e-11 for s in lengths[:2])
    mesh = invoke("--vary Nz --values Nz=1,2 --tol 1 --max-runs 2", "unconfirmed")
    assert [s["Nmax"] for s in mesh["samples"]] == [3, 5]
    assert mesh["samples"][1]["terminal_omega"] <= mesh["samples"][0]["terminal_omega"]
    param.write_text(source + "keepenergy=4\n")
    assert invoke("--vary Nz --tol 1 --max-runs 1", "blocked")["samples"][0]["cap_limited_shells"]


def automatic(directory, invoke):
    source = spinless_param()
    param = directory / "param"
    case = spinless_param(nmax=3, keep=16)
    param.write_text(case)
    options = "--vary auto --keep-max 64 --tol 0.016 --jobs 2"
    partial = invoke(f"{options} --max-runs 3", "budget_exhausted")
    assert partial["untested"] == ["Nz", "chain length"]
    assert [s["phase"] for s in partial["trials"]] == ["baseline", "survey", "pilot"]
    partial = invoke(f"{options} --max-runs 21", "budget_exhausted")
    assert partial["solver_launches"] == 21 and not partial["untested"]
    assert all(state["consecutive_passes"] == 2 for state in partial["axes"].values())
    assert len(partial["mesh_truncation_checks"][-1]["samples"]) == 3   # no comparison of a partial four-twist mean
    assert partial["last_tested"]["phase"] == "mesh_truncation" and partial["last_tested"]["keep"] == 32
    report = invoke(f"{options} --max-runs 3", "unconfirmed")
    assert "combined" in report["reason"] and report["consecutive_passes"] == 1
    assert [s["axis"] for s in report["trials"][1:6]] == ["keep", "Lambda", "Nmax", "Nz", "keep"]
    assert all("consecutive_passes" not in s for s in report["trials"] if s["phase"] == "pilot")
    assert report["axes"]["Lambda"]["fixed_truncation"] == {"keep": 64}
    assert abs(report["trials"][-2]["change"] - 0.02022045) < 1e-6
    assert [s["Nmax"] for s in report["trials"][-3:]] == [3, 7, 9] and param.read_text() == case

    limited = invoke("--vary auto --tol 0.02 --max-runs 2", "unconfirmed")
    assert limited["untested"] == ["truncation"] and not limited["joint_checks"]
    assert all(s["keep"] == 16 for s in limited["trials"])
    blocked = invoke(f"{options} --values Lambda=2,1.00001 --max-runs 0", "blocked")
    assert blocked["axes"]["Lambda"]["status"] == "blocked" and blocked["axes"]["Nmax"]["status"] == "active"
    assert blocked["untested"] == ["Lambda"] and not blocked["joint_checks"]

    # With a one-worker budget an unfinished Nz=16 grid must yield to the
    # other directions. Only the complete grids at the refined keep count.
    strict = invoke("--vary auto --tol 1e-6 --max-runs 80 --keep-max 10000", "unconfirmed")
    assert not strict["untested"] and not strict["joint_checks"]
    assert strict["axes"]["Lambda"]["status"] == "limited"
    mesh_trials = [s for s in strict["trials"] if s["phase"] in ("survey", "refine")]
    assert [s["Lambda"] for s in mesh_trials if s["axis"] == "Lambda"] == [1.9, 1.8, 1.7, 1.6, 1.5, 1.4, 1.3, 1.2]
    assert [s["Nz"] for s in mesh_trials if s["axis"] == "Nz"] == [2, 4, 8]
    nz = strict["axes"]["Nz"]
    assert 8 < len(nz["samples"]) < 16 and all(s["keep"] == 64 for s in nz["samples"])
    assert len(nz["pilot"]["samples"]) == 2 and all(s["keep"] == 16 for s in nz["pilot"]["samples"])
    schedule = runpy.run_path(str(Path(__file__).with_name("autotune")))["schedule"]
    assert list(schedule("Lambda", 1.25, None, None, auto=True)) == [1.25, 1.225, 1.2]
    assert list(schedule("Lambda", 1.19, None, None, auto=True)) == [1.19]
    assert list(schedule("Lambda", 1.2, "1.2,1.1", None, auto=True)) == [1.2, 1.1]

    # At small keep the occupation drifts away from the finite-chain reference
    # as Lambda falls. Auto first resolves truncation and probes a finite range.
    param.write_text(source)
    stable = invoke("--vary auto --keep-max 384 --tol 0.001 --max-runs 30", "stable")
    assert stable["axes"]["Lambda"]["fixed_truncation"] == {"keep": 384}
    assert [s["Lambda"] for s in stable["trials"] if s.get("axis") == "Lambda" and s["phase"] != "pilot"] == [1.9, 1.8]
    samples = stable["joint_checks"][-1]["samples"]
    exact_mean = math.fsum(exact_occupation(Path(s["run"])) for s in samples) / len(samples)
    assert abs(stable["last_tested"]["value"] - exact_mean) < 0.001
    assert abs(stable["last_tested"]["value"] - 0.32449583271831) < 0.001  # continuum resonant level
    # The joint shifts pass this tighter tolerance, but hide a larger isolated
    # truncation error. Fail at the ceiling; spend a higher allowance on keep.
    assert max(abs(s["change"]) for s in stable["trials"][-2:]) < 0.0006
    ceiling = invoke("--vary auto --keep-max 384 --tol 0.0006 --max-runs 0", "unconfirmed")
    assert "finest mesh" in ceiling["reason"] and not ceiling["joint_checks"]
    mesh = [s for s in ceiling["trials"] if s["phase"] == "mesh_truncation"]
    assert [s["keep"] for s in mesh] == [96, 192, 384]
    assert all((s["Lambda"], s["Nz"], s["Nmax"]) == (1.8, 4, 24) for s in mesh)
    assert abs(mesh[1]["change"] - 0.00087238) < 1e-7
    extended = invoke("--vary auto --keep-max 768 --tol 0.0006 --max-runs 6", "stable")
    assert extended["last_tested"]["keep"] == 768 and extended["last_tested"]["Lambda"] == 1.8
    replay = invoke("--vary auto --keep-max 768 --tol 0.0006 --max-runs 0", "stable")
    assert replay["solver_launches"] == 0 and replay["consecutive_passes"] == 2

    limited = invoke("--vary auto --tol 1e-6 --max-runs 0", "unconfirmed")
    assert all(s["phase"] == "pilot" for s in limited["trials"][1:]) and not limited["joint_checks"]

    # Energy truncation with a cutoff-derived length: verify every joint
    # average against exact diagonal elements on the actual finite chains.
    param.write_text(source.replace("Nmax=16\n", "") + "Tmin_ratio=18\nkeepenergy=100\n")
    options = "--vary auto --tol 0.2 --values Lambda=2,1.98,1.96 --values Nmax=1,3,5 --jobs 2"
    capped = invoke(f"{options} --keep-max 384 --max-runs 70", "blocked")
    assert capped["cap_limited_trials"] and max(s["keep"] for s in capped["cap_limited_trials"]) == 384
    assert all(state["status"] == "stable" for state in capped["axes"].values()) and not capped["joint_checks"]
    report = invoke(f"{options} --keep-max 1024 --max-runs 45", "stable")
    assert report["chain_matching"]["Tmin"] == 0.03 * 18 and "keepenergy" in report["axes"]
    for detail, step in zip(report["joint_checks"], report["trials"][-3:]):
        samples = detail["samples"]
        assert len(samples) == step["Nz"] == len(step["twists"])
        for sample in samples:
            assert sample["Nmax"] % 2 == 1 and sample["terminal_omega"] <= detail["target_omega"] * (1 + 2e-15)
            assert sample["keepenergy"] == detail["settings"]["keepenergy"] and sample["keep"] <= 1024
            assert sample["Lambda"] == detail["settings"]["Lambda"] and not sample["cap_limited_shells"]
        exact_mean = math.fsum(exact_occupation(Path(s["run"])) for s in samples) / step["Nz"]
        assert abs(step["value"] - exact_mean) < 1e-11


def superconducting(directory, invoke):
    param = directory / "param"
    case = "[extra]\nU=0.3\ndelta=0\nGamma=0.02\n\n[param]\nsymtype=SPSU2\nmodel=SIAM\nbcsgap=0.1\nLambda=2\nNmax=4\nkeep=96\n"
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
    survey = invoke("--vary auto --keep-max 384 --tol 0.015 --max-runs 2", "budget_exhausted", target=target)
    pilot = survey["trials"][1]
    assert pilot["axis"] == "keep" and abs(pilot["change"]) < 0.015 < abs(pilot["parity_shift"])
    assert survey["axes"]["keep"]["consecutive_passes"] == 0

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


def entropy(directory, invoke):
    case = spinless_param(nmax=4, keep=64).replace("Gamma=0.02", "Gamma=0")
    (directory / "param").write_text(case)
    bath = directory / "bath"
    bath.mkdir()
    reference = "[param]\nsymtype=SL\nmodel=CLEAN\n"
    (bath / "param").write_text(reference)
    target = "entropy --temperature-range 0.48 0.65 --bath bath"
    fixed = "--vary keep --keep-max 256 --tol 1e-10"
    partial = invoke(f"{fixed} --max-runs 1", "budget_exhausted", target=target)
    assert not partial["trials"] and len(partial["unpaired_trials"]) == 1
    pair = invoke(f"{fixed} --max-runs 5", "stable", target=target)["last_tested"]
    total = invoke(f"{fixed} --max-runs 0", "stable", target=target.split(" --bath")[0])["last_tested"]
    assert total["value"] == pair["total_entropy"] and pair["bath"]["run"] != pair["run"]
    assert (bath / "param").read_text() == reference and not (bath / "data").exists()
    refused = invoke(f"{fixed} --max-runs 0", "blocked", target="entropy --temperature-range 0.01 0.1")
    assert "coverage" in refused["reason"] and not refused["trials"]

    mesh = "--vary Nz --values Nz=1,2,4 --jobs 2"
    report = invoke(f"{mesh} --tol 1e-5 --max-runs 8", "unconfirmed", target=target)
    prev, last = report["trials"][-2:]
    assert len(report["samples"]) == 4 and report["consecutive_passes"] == 0
    assert 0.48 < last["change_temperature"] < 0.65 and abs(last["change"]) > 1e-5
    assert all(abs(last["value"]["S"][i] - prev["value"]["S"][i]) < 1e-5 for i in [0, -1])

    # The decoupled spinless impurity is a single thermal orbital. At its
    # native shell temperatures the impurity entropy is exactly binary entropy.
    def analytic(t):
        x = 0.03 / t
        return math.log1p(math.exp(-x)) + x / (1 + math.exp(x))

    def reference_at(sample, t):
        shell_t = sorted(float(line.split()[0]) for line in (Path(sample["run"]) / "td").read_text().splitlines()[1:])
        lo = max(k for k in shell_t if k <= t)
        hi = min(k for k in shell_t if k >= t)
        return analytic(t) if lo == hi else ((hi - t) * analytic(lo) + (t - lo) * analytic(hi)) / (hi - lo)

    for t, value in zip(last["value"]["T"], last["value"]["S"]):
        assert abs(value - math.fsum(reference_at(s, t) for s in report["samples"]) / 4) < 1e-12
    replay = invoke(f"{mesh} --tol 2.5e-5 --max-runs 0", "stable", target=target)
    assert replay["solver_launches"] == 0
    auto = invoke("--vary auto --keep-max 256 --values Lambda=2,1.9,1.8 --tol 0.01 --max-runs 48", "stable", target=target)
    assert auto["consecutive_passes"] == 2 and auto["last_tested"]["Nz"] == 4
    (bath / "param").write_text(reference + "bandrescale=1.1\n")
    mismatch = invoke(f"{fixed} --max-runs 1", "failed", target=target)
    assert "bath chain or shell conventions differ" in mismatch["reason"]
    (bath / "param").write_text(reference + "Nmax=4\n")
    shutil.copyfile(Path(pair["run"]) / "data", directory / "data")
    shutil.copyfile(Path(pair["bath"]["run"]) / "data", bath / "data")
    prepared = invoke(f"{fixed} --max-runs 6", "stable", target=target, prepared=True)
    assert prepared["last_tested"]["value"] == pair["value"]
    (Path(prepared["last_tested"]["bath"]["run"]) / "td").write_text("stale output\n")
    stale = invoke(f"{fixed} --max-runs 0", "budget_exhausted", target=target, prepared=True)
    assert len(stale["trials"]) == 2 and len(stale["unpaired_trials"]) == 1


def spectral(directory, invoke):
    case = spinless_param(nmax=4, keep=64).replace("ops=n_d", "ops=n_d A_d")
    (directory / "param").write_text(case + "specs=n_d-n_d\nspecd=A_d-A_d\n")
    fermion = "spectral-weight spec_FDM_dens_A_d-A_d.bin"
    density = "spectral-weight corr_FDM_dens_n_d-n_d.bin"
    fixed = "--vary keep --keep-max 256 --tol 1e-10"
    result = invoke(f"{fixed} --max-runs 3", "stable", target=fermion)
    assert all(abs(s["value"] - 1) < 1e-11 for s in result["trials"])  # {d,d†}=1
    imag = invoke(f"{fixed} --max-runs 3", "stable", target=fermion + " --component imag")
    assert imag["last_tested"]["value"] == 0 and "reim=true" in (Path(imag["last_tested"]["run"]) / "param").read_text()
    auto = invoke("--vary auto --keep-max 256 --tol 1e-8 --max-runs 24", "stable", target=fermion)
    assert abs(auto["last_tested"]["value"] - 1) < 1e-8
    neg = invoke(f"{fixed} --max-runs 3", "stable", target=density + " --omega -2 0")["last_tested"]
    pos = invoke(f"{fixed} --max-runs 0", "stable", target=density + " --omega 0 2")["last_tested"]
    assert -0.16 < neg["value"] < -0.15 and abs(pos["value"] + neg["value"]) < 1e-12  # commutator
    filename = Path(pos["run"]) / density.split()[1]
    with filename.open("ab") as out:
        out.write(b"?")
    invalid = invoke(f"{fixed} --max-runs 0", "budget_exhausted", target=density)
    assert len(invalid["trials"]) == 2  # corrupted consumed artifact is not reusable
    missing = invoke(f"{fixed} --max-runs 1", "failed", target="spectral-weight spec_FDM_dens_missing-missing.bin")
    assert "operator pair" in missing["reason"] and not missing["trials"]

    read_weight = runpy.run_path(str(Path(__file__).with_name("autotune")))["spectral_weight"]
    path = directory / "window.bin"
    for reim in (False, True):
        columns = 3 if reim else 2
        record = struct.Struct("=" + "d" * columns)
        rows = [(-1, -2, 4), (0, 3, -5), (1, 7, 9)]
        path.write_bytes(b"".join(record.pack(*row[:columns]) for row in rows))
        assert read_weight(path, reim, "real", (-1, 0)) == 1
        assert read_weight(path, reim, "real", (2, 3)) == 0
        if reim:
            assert read_weight(path, True, "imag", (0, 0)) == -5
        path.write_bytes(b"")
        assert read_weight(path, reim, "real", None) == 0
        for bad in [b"?", record.pack(*([math.nan] * columns))]:
            path.write_bytes(bad)
            try:
                read_weight(path, reim, "real", None)
            except ValueError:
                pass
            else:
                raise AssertionError("malformed spectral data accepted")


if __name__ == "__main__":
    suite, driver, init, nrg, parent = sys.argv[1:]
    with tempfile.TemporaryDirectory(dir=parent, prefix=f"autotune-{suite}-") as work:
        tests = {"spinless": spinless, "splitting": superconducting, "auto": automatic, "entropy": entropy, "spectral": spectral}
        tests[suite](Path(work), runner(work, driver, init, nrg))
