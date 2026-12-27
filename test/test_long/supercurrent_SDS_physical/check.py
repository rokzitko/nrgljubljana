"""Check real-gauge SDS against the free dot between *physical* L/R superconductors."""

import configparser
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


def modes(phi, gap, gamma, sites):
    """Positive energies of one (up electron, down hole) BdG block, including multiplicity.

    Each physical lead has uniform Delta = gap exp(+/- i phi/2) and real
    tunneling v/sqrt(2) to the dot. Its surface Green function has diagonal
    x/(x^2-b^2) and anomalous entry Delta/(x^2-b^2), where b^2 = gap^2+t^2.
    This holds both for one site (t=0) and for the end of a two-site dimer.
    Summing the two lead self-energies gives the dot secular equation
        [x (x^2-b^2-v^2)]^2 = [v^2 gap cos(phi/2)]^2.
    The two cubics have opposite roots. The dimer leads also leave two modes
    at +b. No initializer coefficients, rotated hoppings or data enter here.
    """
    # First hopping of the flat Z-discretized normal band at D=z=1, Lambda=2.
    t = 0 if sites == 1 else 1 / (math.sqrt(7) * math.log(2))
    b = math.hypot(gap, t)
    v2 = 2 * gamma / math.pi
    r = math.sqrt((b**2 + v2) / 3)
    angle = math.acos(v2 * gap * math.cos(phi / 2) / (2 * r**3)) / 3
    roots = [abs(2 * r * math.cos(angle + k * 2 * math.pi / 3)) for k in range(3)]
    return roots if sites == 1 else roots + [b, b]


def close(label, value, expected, tolerance=1e-9):
    if not math.isclose(value, expected, rel_tol=0, abs_tol=tolerance):
        raise AssertionError(f"{label}: got {value}, expected {expected}")


def check_seed(data, gap, gamma, phi):
    lines = [line.strip() for line in data.splitlines() if line.strip() and not line.startswith("#")]
    channels, last, _ = map(int, lines[0].split())
    if (channels, last) != (2, 1) or "T" in lines or "# COMPLEX" in data or lines.count("sjc2") != 1:
        raise AssertionError("expected a direct real two-channel, full-chain seed with one jc2 block")
    close("seed ground energy", float(lines[lines.index("e") + 1]), -sum(modes(phi, gap, gamma, 1)))
    tables = iter(lines[lines.index("Z") + 1:])
    for name, value in (("delta1", gap), ("delta2", -gap), ("kappa1", 0), ("kappa2", 0)):
        if int(next(tables)) != last:
            raise AssertionError(f"{name} does not cover sites 0 through {last}")
        for site in range(last + 1):
            close(f"{name}[{site}]", float(next(tables)), value, 1e-14)


def check_report(report, gap, gamma, phi):
    # calc0 reports the input eigensystem unchanged. The next report contains
    # only kept states, so comparing the entire spectrum also checks no truncation.
    sections = re.split(r"^=== Report N=\d+\s*$", report, flags=re.M)
    if len(sections) != 3:
        raise AssertionError("expected the input seed and exactly one solver step")
    for sites, section in enumerate(sections[1:], 1):
        energies = modes(phi, gap, gamma, sites)
        expected = [-sum(energies)]  # tr(h)=0; the quasiparticle vacuum is the singlet ground state.
        for e in energies:
            expected = [base + shift for base in expected for shift in (0, e, e, 2 * e)]
        measured = []
        for ss, energy in re.findall(r"^I=(\d+) n=\d+ E=(\S+)", section, re.M):
            measured.extend([float(energy)] * int(ss))  # SPSU2 labels multiplets by 2S+1.
        if len(measured) != len(expected):
            raise AssertionError(f"{sites} site(s)/lead: {len(measured)} of {len(expected)} states reported")
        for i, (actual, ref) in enumerate(zip(sorted(measured), sorted(expected))):
            close(f"{sites} site(s)/lead, energy {i}", actual, ref)

        gs = re.search(r"^I=1 n=0 E=(\S+)\s+<jc2>=(\S+)", section, re.M)
        if not gs:
            raise AssertionError(f"{sites} site(s)/lead: no singlet ground-state jc2")
        close("singlet ground energy", float(gs[1]), expected[0])
        h = 1e-5
        # jc2 = 2 dE_GS/dphi in e/hbar units; differentiate in the physical gauge.
        current = (sum(modes(phi - h, gap, gamma, sites)) - sum(modes(phi + h, gap, gamma, sites))) / h
        measured_current = float(gs[2])
        close("signed ground-state jc2", measured_current, current, 1e-8)
        if gap and abs(measured_current) < 1e-4:
            raise AssertionError(f"vanishing jc2 at phi={phi}: {measured_current}")
        print(f"  {len(measured)} states: E0={gs[1]}, jc2={measured_current:.10g} (L/R: {current:.10g})")


def run_case(initializer, solver, model, phase_pi, gaps=None, reject=False, model_suffix=""):
    param = configparser.ConfigParser(interpolation=None)
    param.optionxform = str  # Gamma and Lambda are case-sensitive.
    with Path("param").open() as source:
        param.read_file(source)  # staged by add_chain_test with its chosen full-chain backend
    p = param["param"]
    if model == "model.m":
        p["model"] = model
        del p["variant"]  # validation here must come from the explicit sdsgapcheck[] call
    param["extra"]["phi"] = f"!{phase_pi} Pi"
    if gaps is not None:
        del p["bcsgap1"], p["bcsgap2"]
        p.update(gaps)
    print(f"{model} tri={p['tri']} phi={phase_pi} Pi: {gaps if gaps is not None else 'physical gaps'}", flush=True)
    with tempfile.TemporaryDirectory(prefix="sds-", dir=Path.cwd()) as tmp:
        # Mathematica searches the parent too. Keep the staged modeloperators.m out of ONE/SDS.
        work = Path(tmp) / "run"
        work.mkdir()
        with (work / "param").open("w") as output:
            param.write(output, space_around_delimiters=False)
        if model == "model.m":
            (work / "model.m").write_text(Path("model.m").read_text() + model_suffix)
            shutil.copyfile("modeloperators.m", work / "modeloperators.m")
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
        result = subprocess.run(initializer, cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        data = work / "data"
        if reject:
            # Inspect the diagnostic, not the echoed [param] input in the Mathematica log.
            diagnostic = result.stdout.rsplit("Aborting.", 1)[0].strip().splitlines()[-3:]
            if result.returncode <= 0 or data.exists() or not re.search(r"bcsgap|chain_file", " ".join(diagnostic), re.I):
                raise AssertionError(f"expected a gap diagnostic and no seed (exit {result.returncode}):\n{result.stdout}")
            return
        if result.returncode or not data.is_file():
            raise RuntimeError(f"initializer failed (exit {result.returncode}):\n{result.stdout}")
        gap, gamma, phi = p.getfloat("bcsgap1", fallback=0), param.getfloat("extra", "Gamma"), phase_pi * math.pi
        check_seed(data.read_text(), gap, gamma, phi)
        result = subprocess.run([solver], cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if result.returncode or not (work / "DONE").is_file():
            raise RuntimeError(f"solver failed (exit {result.returncode}):\n{result.stdout}")
        check_report((work / "report.nrg").read_text(), gap, gamma, phi)


if __name__ == "__main__":
    check, solver, *initializer = sys.argv[1:]
    for model in ("ONE", "model.m"):
        if check == "physical":
            for phase in (0.3, 0.5):
                run_case(initializer, solver, model, phase)
        elif check == "gap_inputs":
            normal = {"bcsgap": "0"} if model == "ONE" else {"bcsgap1": "0", "bcsgap2": "0"}
            run_case(initializer, solver, model, 0.3, normal)
            for invalid in (
                {"bcsgap": "0.125"},
                {"bcsgap": "0", "bcsgap1": "0.125", "bcsgap2": "-0.125"},
                {"bcsgap1": "0.125", "bcsgap2": "0.125"},
                {"bcsgap1": "0.125", "bcsgap2": "-0.0625"},
                {"bcsgap1": "0.125"},
                {"bcsgap2": "0"},  # an incomplete pair is not an explicit normal limit
                {"bcsgap1": "!I/8", "bcsgap2": "!-I/8", "options": "COMPLEX"},
                {"bcsgap1": "0.125", "bcsgap2": "-0.125", "chain_file": "external.h5"},
            ):
                run_case(initializer, solver, model, 0.3, invalid, reject=True)
            if model == "model.m" and len(initializer) == 1:
                # Rebuilding H0 with a different gap after sdsgapcheck[] must not pass.
                run_case(initializer, solver, model, 0.3, reject=True,
                         model_suffix="\ncoefdelta = (0 &); def2ch[1]; H = H0 + H1 + Hc;\n")
        else:
            raise ValueError(f"unknown check: {check}")
