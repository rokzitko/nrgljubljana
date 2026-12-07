#!/usr/bin/env python3
"""The superconducting gap of each coefficient set multiplies f^dag_up f^dag_down (its conjugate f_down f_up) with the
same sign on every Wilson-chain site, site 0 included, in both initializers and in the solver.

Each case generates data (nrginit++, and the Mathematica nrginit if a kernel is given), runs NRG without truncation
(Lambda=2, absolute energies), and compares the complete spectrum of the last shell with exact diagonalization of the
finite chain. The ED chain has the dot (delta n_d + U/2 (n_d - 1)^2), the hybridization V_k to site 0 of channel k,
the z=1 flat-band hoppings t_n, and the gap D_k on every site. Also checked: gaps given as bcsgap, bcsgap1 (one
channel), bcsgap1/bcsgap2 of opposite sign, complex gaps; model=ONE variant=SDS with bcsgap2 = -bcsgap1 against the
junction in the lead basis (equal gaps, phase phi/2 in one hybridization); and refusals (nonzero exit, no data):
SDS with equal gaps, bcsgap with bcsgap1/bcsgap2, an incomplete set, and (Mathematica) SDSCORRECT.

Usage: check_pairing.py NRGINIT++ NRG WORKDIR [NRGINIT KERNEL]
"""
import os
import re
import shutil
import subprocess
import sys
from math import cos, exp, expm1, log, pi, sin, sqrt

try:
    import numpy as np
except ImportError:
    print("numpy not available: skipped")
    sys.exit(77)

TOLERANCE = 2e-5  # absolute_energies.dat has six significant digits
LAMBDA = 2.0
failures = []


def check(condition, message):
    print(("ok   " if condition else "FAIL ") + message, flush=True)
    if not condition:
        failures.append(message)


def hopping(n):
    """z=1 flat-band Wilson-chain hopping t_n (half bandwidth 1)."""
    a = log(LAMBDA)
    return ((-expm1(-a) / a) * exp(-n * a / 2) * (-expm1(-(n + 1) * a))
            / sqrt((-expm1(-(2 * n + 1) * a)) * (-expm1(-(2 * n + 3) * a))))


def annihilators(spin_orbitals):
    """Dense Jordan-Wigner annihilation operators."""
    dim = 2 ** spin_orbitals
    result = []
    for j in range(spin_orbitals):
        c = np.zeros((dim, dim))
        for state in range(dim):
            if state >> j & 1:
                c[state ^ (1 << j), state] = (-1) ** bin(state & ((1 << j) - 1)).count("1")
        result.append(c)
    return result


def exact_spectrum(U, delta, V, gaps, sites, stagger=False):
    """Spectrum (relative to the ground state) of the dot and len(V) chains of `sites` sites; with stagger, the gap
    alternates in sign along the chain."""
    channels = len(V)
    c = annihilators(2 * (1 + channels * sites))
    cd = [x.T for x in c]
    index = lambda orbital, spin: 2 * orbital + spin
    site = lambda k, n: 1 + k * sites + n
    one = np.eye(c[0].shape[0])
    nd = cd[index(0, 0)] @ c[index(0, 0)] + cd[index(0, 1)] @ c[index(0, 1)]
    H = (delta * nd + U / 2 * (nd - one) @ (nd - one)).astype(complex)
    for k in range(channels):
        for s in (0, 1):
            a, b = index(site(k, 0), s), index(0, s)
            H += V[k] * cd[a] @ c[b] + np.conj(V[k]) * cd[b] @ c[a]
            for n in range(sites - 1):
                a, b = index(site(k, n), s), index(site(k, n + 1), s)
                H += hopping(n) * (cd[a] @ c[b] + cd[b] @ c[a])
        for n in range(sites):
            gap = gaps[k] * ((-1) ** n if stagger else 1)
            up, down = index(site(k, n), 0), index(site(k, n), 1)
            H += gap * cd[up] @ cd[down] + np.conj(gap) * c[down] @ c[up]
    energies = np.linalg.eigvalsh(H)
    return np.sort(energies - energies.min())


def nrg_spectrum(path):
    """Last shell of absolute_energies.dat; each SPSU2 multiplet (subspace SS) counts SS times."""
    last = open(path).read().split("===== Iteration number:")[-1]
    values = []
    for match in re.finditer(r"Subspace: (\d+)\n([^\n]*)", last):
        values += [float(x) for x in match.group(2).split()] * int(match.group(1))
    values = np.sort(np.array(values))
    return values - values.min()


MODEL_FILE = {
    1: "def1ch[1];\nH = H0 + H1 + gammaPolch1 hop[f[0], d[]];\n",
    2: "def2ch[1];\nH = H0 + H1 + gammaPolch1 hop[f[0], d[]] + gammaPolch2 hop[f[1], d[]];\n",
}
U, DELTA, GAMMA = 0.3, -0.1, (0.03, 0.05)
SOLVER = """keep=100000
keepenergy=-1
strategy=all
T=0.1
dumpabsenergies=true
absolute=true
data_has_rescaled_energies=false
ops=n_d
"""


def generate(work, initializer, param, model_file=None):
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    with open(os.path.join(work, "param"), "w") as f:
        f.write(param)
    if model_file:
        with open(os.path.join(work, "model.m"), "w") as f:
            f.write(model_file)
    result = subprocess.run(initializer, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    data = os.path.join(work, "data")
    return result.returncode, result.stdout, os.path.exists(data) and os.path.getsize(data) > 0


def compare(label, work, initializer, nrg, param, expected, model_file=None):
    code, log_text, has_data = generate(work, initializer, param, model_file)
    if code != 0 or not has_data:
        check(False, f"{label}: initialization failed\n{log_text[-2000:]}")
        return None
    result = subprocess.run([nrg], cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode != 0:
        check(False, f"{label}: NRG failed\n{result.stdout[-2000:]}")
        return None
    actual = nrg_spectrum(os.path.join(work, "absolute_energies.dat"))
    if len(actual) != len(expected):
        check(False, f"{label}: {len(actual)} NRG states, {len(expected)} ED states")
        return None
    deviation = np.abs(actual - expected).max()
    check(deviation < TOLERANCE, f"{label}: NRG = ED (max deviation {deviation:.1e})")
    return actual


def refuse(label, work, initializer, param, message):
    code, log_text, has_data = generate(work, initializer, param, MODEL_FILE[2])
    check(code != 0 and not has_data and message in log_text, f"{label}: refused without data ({message!r})")


def param_text(channels, gaps, nmax, model="model=model.m", extra="", options=""):
    gamma = "".join(f"Gamma{k + 1}={GAMMA[k]}\n" for k in range(channels))
    return (f"[extra]\nU={U}\ndelta={DELTA}\n{gamma}{extra}\n[param]\nsymtype=SPSU2\n{model}\nband=flat\n"
            f"discretization=Z\nLambda={LAMBDA}\nNmax={nmax}\n{gaps}{SOLVER}{options}")


def main():
    if len(sys.argv) not in (4, 6):
        sys.exit(__doc__)
    nrginit_cpp, nrg, root = sys.argv[1:4]
    initializers = [("nrginit++", [nrginit_cpp])]
    if len(sys.argv) == 6:
        initializers.append(("nrginit", [sys.argv[4], sys.argv[5]]))
    V = [sqrt(2 * g / pi) for g in GAMMA]
    phi, gap = 0.9, 0.1
    for name, initializer in initializers:
        work = lambda case: os.path.join(root, name, case)
        compare(f"{name} one channel, bcsgap=-0.1", work("one"), initializer, nrg,
                param_text(1, "bcsgap=-0.1\n", 2), exact_spectrum(U, DELTA, V[:1], [-0.1], 3), MODEL_FILE[1])
        compare(f"{name} one channel, bcsgap1=0.1", work("one1"), initializer, nrg,
                param_text(1, "bcsgap1=0.1\n", 1), exact_spectrum(U, DELTA, V[:1], [0.1], 2), MODEL_FILE[1])
        actual = compare(f"{name} two channels, bcsgap1=0.1, bcsgap2=-0.07", work("two"), initializer, nrg,
                         param_text(2, "bcsgap1=0.1\nbcsgap2=-0.07\n", 1), exact_spectrum(U, DELTA, V, [0.1, -0.07], 2),
                         MODEL_FILE[2])
        if actual is not None:
            staggered = exact_spectrum(U, DELTA, V, [0.1, -0.07], 2, stagger=True)
            check(np.abs(actual - staggered).max() > 1e-2, f"{name} two channels: a staggered gap would be detected")
        compare(f"{name} two channels, complex gaps", work("complex"), initializer, nrg,
                param_text(2, "bcsgap1=!0.1+0.05I\nbcsgap2=!-0.03-0.06I\n", 1, options="options=COMPLEX\n"),
                exact_spectrum(U, DELTA, V, [0.1 + 0.05j, -0.03 - 0.06j], 2), MODEL_FILE[2])
        # S-D-S junction: leads with gaps Delta e^{+-i phi/2}, gauged into the hybridizations and combined into even and
        # odd channels; in the lead basis the gaps are equal and one hybridization carries the phase phi/2.
        sds = param_text(2, f"bcsgap1={gap}\nbcsgap2={-gap}\n", 1, model="model=ONE\nvariant=SDS",
                         extra=f"phi={phi}\nGamma={GAMMA[0]}\n").replace(f"Gamma1={GAMMA[0]}\nGamma2={GAMMA[1]}\n", "")
        lead = sqrt(2 * GAMMA[0] / pi) / sqrt(2)
        compare(f"{name} ONE SDS, bcsgap2=-bcsgap1, = junction in the lead basis", work("sds"), initializer, nrg, sds,
                exact_spectrum(U, DELTA, [lead * complex(cos(phi / 2), sin(phi / 2)), lead], [gap, gap], 2))
        refuse(f"{name} ONE SDS with equal gaps", work("sds_equal"), initializer,
               sds.replace(f"bcsgap1={gap}\nbcsgap2={-gap}\n", f"bcsgap={gap}\n"), "opposite gaps")
        refuse(f"{name} bcsgap with bcsgap1, bcsgap2", work("both"), initializer,
               param_text(2, "bcsgap=0.1\nbcsgap1=0.1\nbcsgap2=0.1\n", 1), "not both")
        refuse(f"{name} incomplete channel gaps", work("incomplete"), initializer,
               param_text(2, "bcsgap1=0.1\n", 1), "one ")
        if name == "nrginit":
            refuse(f"{name} ONE SDSCORRECT", work("sdscorrect"), initializer,
                   sds.replace("variant=SDS", "variant=SDSCORRECT"), "SDSCORRECT is inconsistent")
    if failures:
        print(f"{len(failures)} check(s) failed")
        sys.exit(1)
    print("all pairing checks passed")


if __name__ == "__main__":
    main()
