"""One Cartesian spin response in charge, isospin and mirror symmetries."""

import math
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile


XI = 1 / (math.sqrt(7) * math.log(2))  # flat band, Z discretization, Lambda=2, z=1
T = 0.25
MATS = 4


def spin_green(temp, omega):
    # Two independent dimers with eigenenergies +/-XI and site-zero weights 1/2.
    # For Sz(0)+Sz(1) the two channels and two spins cancel the spin factor 1/4.
    # The diagonal occupations contribute only at zero Matsubara frequency.
    f = 1 / (1 + math.exp(XI / temp))
    inter = -(1 - 2 * f) * XI / (omega**2 + 4 * XI**2)
    return inter - (f * (1 - f) / (2 * temp) if omega == 0 else 0)


def reference():
    step = 0.5 / math.log(2)  # chitp=1
    weight = math.tanh(XI / (2 * T)) / 4
    frequencies = [2 * math.pi * T * n for n in range(MATS)]
    return {
        "Matsubara": [(w, spin_green(T, w), 0.) for w in frequencies],
        "T*chi": [(step, -step * spin_green(step, 0)), (math.sqrt(2) * step, 0.25)],
        "W(-), W(+)": [(-weight, weight)],
    }


def solve(case, initializer, nrg, tri):
    case.mkdir()
    (case / "param").write_text(f"""[param]
symtype={case.name}
model=model.m
Lambda=2
discretization=Z
tri={tri}
Nmax=1
keep=512
T={T}
ops=S
spect=S-S
specchit=S-S
chitp=1
fdmmats=true
mats={MATS}
prec_xy=16
fdm=true
savebins=true
broaden=false
""")
    (case / "model.m").write_text("def2ch[0]; H = H0;\n")
    # Mirror-even, isospin-singlet spin vector. With explicit Sz, select
    # just q=0 in the triplet block so every case exercises the same trace.
    z = "spinz[f[0]] + spinz[f[1]]"
    plus = "-(spinplus[f[0]] + spinplus[f[1]])/Sqrt[2]"
    minus = "(spinminus[f[0]] + spinminus[f[1]])/Sqrt[2]"
    if "SZ" in case.name:
        plus = minus = "0"
    (case / "modeloperators.m").write_text(f'mtTripletOp["S", {{{plus}, {z}, {minus}}}];\n')
    for program in (initializer, nrg):
        run = subprocess.run([program], cwd=case, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if run.returncode:
            raise RuntimeError(f"{case.name}: {program} failed:\n{run.stdout}")
    counts = re.findall(r"nrkeptmult=(\d+) nrall=\d+ nrallmult=(\d+)", run.stdout)
    if not (case / "DONE").is_file() or counts != [("256", "256")]:
        raise ValueError(f"{case.name}: expected one untruncated step:\n{run.stdout}")

    def rows(name):
        return [tuple(map(float, line.split())) for line in (case / name).read_text().splitlines()]

    weights = [0., 0.]
    for w, value in struct.iter_unpack("dd", (case / "spin_FDM_dens_S-S.bin").read_bytes()):
        if not math.isfinite(w) or w == 0 or math.copysign(1, w) * value < -1e-12:
            raise ValueError(f"{case.name}: invalid spin bin ({w}, {value})")
        weights[w > 0] += value
    return {
        "Matsubara": rows("spin_FDMmats_dens_S-S.dat"),
        "T*chi": rows("chit_CHIT_dens_S-S.dat"),
        "W(-), W(+)": [weights],
    }


def compare(label, actual, expected):
    for key, rows in expected.items():
        values = actual[key]
        if (list(map(len, values)) != list(map(len, rows)) or
                not all(abs(x - y) < 1e-11 for a, b in zip(values, rows) for x, y in zip(a, b))):
            raise ValueError(f"{label} {key}: {values} != {rows}")
    print(f"{label}: Gzz(i0)={actual['Matsubara'][0][1]:.12g}")


def main():
    initializer, nrg, backend, mirrors = sys.argv[1:]
    tri = {"legacy": "old", "rkpw": "rkpw"}[backend]
    types = ["QSZ", "ISO", "ISO2", "ISOSZ"]
    if mirrors == "1":
        types.extend(["ISOLR", "ISO2LR", "ISOSZLR"])
    with tempfile.TemporaryDirectory(prefix="iso-spin-", dir=Path.cwd()) as tmp:
        qs = solve(Path(tmp) / "QS", initializer, nrg, tri)
        compare("QS vs exact", qs, reference())
        for sym in types:
            compare(f"{sym} vs QS", solve(Path(tmp) / sym, initializer, nrg, tri), qs)


if __name__ == "__main__":
    main()
