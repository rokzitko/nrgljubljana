#!/usr/bin/env python3
"""Check the discarded-weight diagnostic of nrg (discarded_weight.dat).

    check_discarded_weight.py NRG NRGINIT WORK_DIR

Runs nrginit++ and nrg for a small symmetric SIAM (U=0.2, Gamma=0.01, Lambda=2, Nmax=30) in WORK_DIR and checks:
  - the file layout: header, one row per shell ndx = first ... Nmax-1-n0 with N = ndx+1, trace of rho^[n;n0] equal to 1, and
    0 <= eps_min <= eps_chi <= 1;
  - the summary (max over truncated shells, iteration N = ndx+1) against the rows and against a stored reference value;
  - independence of the symmetry type (QS and QSZ give the same eps_n);
  - monotonic decrease of eps_D with keepenergy;
  - weak dependence on n0, and the rank-deficiency warning for too small n0;
  - agreement with fdm=true (unitaries stored by the DM machinery, DM sweep run afterwards);
  - eps_D = 0 without truncation, the message for a chain shorter than n0, and the validation of
    discarded_weight_chi and discarded_weight_n0;
  - the entanglement spectra (entanglement_flow>0, here without discarded_weight): entanglement/flow.json(l) in the flow
    format, one record per evaluated shell, levels xi_r - xi0 >= 0 in ascending order, and the same spectra (with
    multiplicities) for QS and QSZ.
"""

import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

BASE = {
    "symtype": "QS",
    "model": "SIAM",
    "U": "0.2",
    "Gamma": "0.01",
    "delta": "0",
    "Lambda": "2.0",
    "Nmax": "30",
    "discretization": "Z",
    "z": "1.0",
    "keepenergy": "6",
    "keep": "5000",
    "discarded_weight": "true",
}

# eps_D(chi=0.05, n0=6) of the base case; nrg 2026.12, macOS arm64 (Accelerate) and Linux (OpenBLAS) builds.
REFERENCE_EPS_CHI = 1.7949867098e-12


def fail(msg):
    sys.exit("FAIL: " + msg)


def run(nrg, init, work, name, overrides, expect_ok=True):
    d = work / name
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    p = dict(BASE)
    p.update(overrides)
    lines = {k: f"{k}={v}\n" for k, v in p.items() if v is not None}
    (d / "param").write_text("[extra]\n" + "".join(lines.pop(k) for k in ("U", "Gamma", "delta")) + "\n[param]\n" + "".join(lines.values()))
    r = subprocess.run([init], cwd=d, capture_output=True, text=True)
    if r.returncode and not expect_ok:  # nrginit++ validates the shared solver parameters too
        return None, r.stdout + r.stderr
    if r.returncode:
        fail(f"{name}: nrginit++ failed\n{r.stdout[-2000:]}{r.stderr[-2000:]}")
    r = subprocess.run([nrg], cwd=d, capture_output=True, text=True)
    (d / "nrg.log").write_text(r.stdout + r.stderr)
    if expect_ok and r.returncode:
        fail(f"{name}: nrg failed\n{r.stdout[-2000:]}{r.stderr[-2000:]}")
    if not expect_ok:
        if r.returncode == 0:
            fail(f"{name}: nrg accepted invalid input")
        return None, r.stdout + r.stderr
    return (read(d / "discarded_weight.dat") if (d / "discarded_weight.dat").exists() else None), r.stdout


def read(path):
    header, rows = {}, []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            for key, val in re.findall(r"(\w+(?:\(\w+\))?)=(\S+)", line):
                header[key] = val
            m = re.match(r"# eps_D\((\w+)\)=(\S+) at N=(\S+)", line)
            if m:
                header["eps_" + m.group(1)] = float(m.group(2))
                header["n_" + m.group(1)] = None if m.group(3) == "-" else int(m.group(3))
            continue
        f = line.split()
        if int(f[0]) != int(f[1]) + 1:
            fail(f"{path}: N != ndx+1 in line {line}")
        rows.append(dict(n=int(f[1]), omega=float(f[2]), truncated=bool(int(f[3])), kept=int(f[4]), total=int(f[5]),
                         trace=float(f[6]), Emax=float(f[7]), window=int(f[8]), eps_chi=float(f[9]),
                         eps_min=float(f[10]), rank_bound=float(f[11])))
    return header, rows


def eps_D(rows, key):
    vals = [r[key] for r in rows if r["truncated"]]
    return max(vals) if vals else 0.0


def check_layout(name, data, n0, nmax, first=0):
    header, rows = data
    ns = [r["n"] for r in rows]
    if ns != list(range(first, nmax - n0)):
        fail(f"{name}: shells {ns[:3]}...{ns[-3:]} != {first}...{nmax - 1 - n0}")
    if int(header["n0"]) != n0:
        fail(f"{name}: header n0={header['n0']}")
    for r in rows:
        if abs(r["trace"] - 1.0) > 1e-12:
            fail(f"{name}: Tr rho = {r['trace']} at n={r['n']}")
        if not (0.0 <= r["eps_min"] <= r["eps_chi"] * (1 + 1e-12) <= 1.0):
            fail(f"{name}: eps out of order at n={r['n']}: {r}")
        if r["kept"] > r["total"] or r["truncated"] != (r["kept"] < r["total"]):
            fail(f"{name}: kept/total inconsistent at n={r['n']}")
        if r["truncated"] and r["kept"] > r["rank_bound"]:
            fail(f"{name}: kept states exceed the rank bound at n={r['n']}")
        if not (0 < r["window"] <= r["kept"]):
            fail(f"{name}: window {r['window']} at n={r['n']}")
    for key in ("chi", "min"):
        if not math.isclose(header["eps_" + key], eps_D(rows, "eps_" + key), rel_tol=1e-6, abs_tol=1e-300):
            fail(f"{name}: summary eps_D({key})={header['eps_' + key]} disagrees with the rows")
        trunc = [r for r in rows if r["truncated"]]
        if trunc:
            top = max(trunc, key=lambda r: r["eps_" + key])
            if header["n_" + key] != top["n"] + 1:
                fail(f"{name}: summary N={header['n_' + key]} for eps_D({key}), rows give N={top['n'] + 1}")


def same_rows(name, a, b, rel, floor):
    if [r["n"] for r in a] != [r["n"] for r in b]:
        fail(f"{name}: different shells")
    for ra, rb in zip(a, b):
        if (ra["kept"], ra["total"], ra["truncated"]) != (rb["kept"], rb["total"], rb["truncated"]):
            fail(f"{name}: different truncation at n={ra['n']}")
        for key in ("eps_chi", "eps_min"):
            if not math.isclose(ra[key], rb[key], rel_tol=rel, abs_tol=floor):
                fail(f"{name}: {key} differs at n={ra['n']}: {ra[key]} vs {rb[key]}")


def read_entanglement(name, d, n0=6):
    header = json.loads((d / "entanglement" / "flow.json").read_text())
    records = [json.loads(l) for l in (d / "entanglement" / "flow.jsonl").read_text().splitlines() if l.strip()]
    if header.get("quantity") != "entanglement" or header.get("format") != "nrgljubljana-flow" or header.get("n0") != n0:
        fail(f"{name}: entanglement/flow.json header {header.get('quantity')} {header.get('format')} {header.get('n0')}")
    for r in records:
        E = [l[0] for l in r["levels"]]
        if r["N"] != r["ndx"] + 1 or not E or E[0] != 0 or any(b < a for a, b in zip(E, E[1:])) or r["xi0"] < -1e-12:
            fail(f"{name}: malformed entanglement record N={r['N']}")
    return records


def expanded(levels, cutoff):
    """Entanglement levels below cutoff, each repeated with its multiplicity."""
    return sorted(e for e, _I, m, _k in levels if e < cutoff for _ in range(m))


def check_partial(nrg, init, work):
    # A deliberately wide ground-space window straddles the physical cutoff. The first
    # reduced density matrix needs all 16 states in the window, including discarded ones.
    settings = dict(Nmax="4", keep="5", keepenergy="-1", safeguard="0", delta="0.037",
                    discarded_weight_n0="1", grouptol="1.2", diag="dsyevr", entanglement_flow="10")
    full, _ = run(nrg, init, work, "full", settings)
    if full[1][0]["rank_bound"] != 16 * 4 or full[1][0]["kept"] != 10:
        fail(f"unexpected ground space or truncation: {full[1][0]}")
    ref = read_entanglement("full", work / "full", 1)
    for name, options in (("partial", {}), ("complex", dict(options="COMPLEX", diag="zheevr")),
                          ("flow_only", dict(discarded_weight="false"))):
        data, _ = run(nrg, init, work, name, dict(settings, diagratio="0.01", **options))
        if name != "flow_only":
            same_rows(name, full[1], data[1], rel=1e-9, floor=1e-14)
            if [r["rank_bound"] for r in data[1]] != [r["rank_bound"] for r in full[1]]:
                fail(f"{name}: incomplete ground space")
        records = read_entanglement(name, work / name, 1)
        if len(records) != len(ref):
            fail(f"{name}: missing entanglement shells")
        for a, b in zip(ref, records):
            ea, eb = expanded(a["levels"], 15), expanded(b["levels"], 15)
            if len(ea) != len(eb) or any(abs(x - y) > 1e-8 for x, y in zip([a["xi0"]] + ea, [b["xi0"]] + eb)):
                fail(f"{name}: different entanglement spectrum at N={a['N']}")

    # Use a narrow tolerance so both conventions select only the ground multiplet.
    settings["grouptol"] = "1e-8"
    scaled, _ = run(nrg, init, work, "scaled", settings)
    absolute, _ = run(nrg, init, work, "absolute", dict(settings, absolute="true", data_has_rescaled_energies="false"))
    same_rows("absolute", scaled[1], absolute[1], rel=1e-9, floor=1e-14)
    for a, b in zip(scaled[1], absolute[1]):
        if not math.isclose(a["Emax"], b["Emax"], rel_tol=1e-9) or a["window"] != b["window"]:
            fail(f"absolute: Emax or window differs: {a} vs {b}")
    run(nrg, init, work, "bad_grouptol", dict(settings, grouptol="-1"), expect_ok=False)
    print("ok partial diagonalization, entanglement flow and shell energy units")


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    nrg, init, work = str(Path(sys.argv[1]).resolve()), str(Path(sys.argv[2]).resolve()), Path(sys.argv[3]).resolve()
    work.mkdir(parents=True, exist_ok=True)
    nmax = int(BASE["Nmax"])
    check_partial(nrg, init, work)

    base, log = run(nrg, init, work, "qs_ek6", {})
    check_layout("qs_ek6", base, 6, nmax)
    if "Discarded weight (n0=6, chi=0.05): eps_D(chi)=" not in log:
        fail("qs_ek6: no summary line on stdout")
    if "[DM]" in log:
        fail("qs_ek6: discarded_weight alone started a DM-NRG sweep")
    eps6 = eps_D(base[1], "eps_chi")
    if not math.isclose(eps6, REFERENCE_EPS_CHI, rel_tol=1e-5):
        fail(f"qs_ek6: eps_D(chi)={eps6:.10e}, reference {REFERENCE_EPS_CHI:.10e}")
    print(f"ok qs_ek6 eps_D(chi)={eps6:.4e} eps_D(min)={base[0]['eps_min']:.4e}")

    # Each SU(2) block eigenvalue stands for 2S+1 states; with QSZ the same states appear one by one.
    qsz, _ = run(nrg, init, work, "qsz_ek6", {"symtype": "QSZ"})
    check_layout("qsz_ek6", qsz, 6, nmax)
    same_rows("QS vs QSZ", base[1], qsz[1], rel=1e-6, floor=1e-14)
    print("ok QS and QSZ agree")

    eps = {}
    for ek in ("4", "8"):
        d, _ = run(nrg, init, work, f"qs_ek{ek}", {"keepenergy": ek})
        check_layout(f"qs_ek{ek}", d, 6, nmax)
        eps[ek] = eps_D(d[1], "eps_chi")
    if not (eps["4"] > 10 * eps6 and eps6 > 10 * eps["8"]):
        fail(f"eps_D not decreasing with keepenergy: 4:{eps['4']:.3e} 6:{eps6:.3e} 8:{eps['8']:.3e}")
    print(f"ok keepenergy 4/6/8: {eps['4']:.3e} > {eps6:.3e} > {eps['8']:.3e}")

    n08, _ = run(nrg, init, work, "qs_ek6_n08", {"discarded_weight_n0": "8"})
    check_layout("qs_ek6_n08", n08, 8, nmax)
    ratio = eps_D(n08[1], "eps_chi") / eps6
    if not 0.1 < ratio < 10:
        fail(f"n0=8 vs n0=6: ratio {ratio}")
    print(f"ok n0=8/n0=6 ratio {ratio:.3f}")

    # n0=3: rank(rho) <= g 4^3 = 64 is below the ~400-900 kept states, so eps is unreliable and nrg must say so.
    d = work / "qs_ek6_n03"
    _, log = run(nrg, init, work, "qs_ek6_n03", {"discarded_weight_n0": "3"})
    if "WARNING: discarded weight" not in log or "# WARNING" not in (d / "discarded_weight.dat").read_text():
        fail("qs_ek6_n03: no rank-deficiency warning")
    if "WARNING" in (work / "qs_ek6" / "discarded_weight.dat").read_text():
        fail("qs_ek6: spurious rank-deficiency warning")
    print("ok rank-deficiency warning for n0=3")

    fdm, log = run(nrg, init, work, "qs_ek6_fdm", {"fdm": "true", "T": "1e-6"})
    if "[DM]" not in log and "FDM" not in log:
        fail("qs_ek6_fdm: no DM sweep")
    # Roundoff in the smallest density-matrix eigenvalues is absolute, not relative to the discarded weight.
    same_rows("fdm=true", base[1], fdm[1], rel=1e-12, floor=1e-18)
    print("ok agreement with fdm=true")

    # Nmax=5 with keep above the 4^6 states of the last shell: nothing is truncated.
    full, log = run(nrg, init, work, "untruncated", {"Nmax": "5", "keep": "100000", "keepenergy": "-1",
                                                     "discarded_weight_n0": "2"})
    check_layout("untruncated", full, 2, 5)
    if any(r["truncated"] for r in full[1]) or full[0]["eps_chi"] != 0.0 or full[0]["n_chi"] is not None:
        fail("untruncated: nonzero discarded weight")
    if "no truncation" not in log:
        fail("untruncated: no 'no truncation' message")
    print("ok eps_D = 0 without truncation")

    short, log = run(nrg, init, work, "short", {"Nmax": "5"})
    if short[1] or "no shell evaluated" not in log:
        fail("short chain: rows written or message missing")
    print("ok chain shorter than n0")

    for name, ov, msg in (("bad_chi", {"discarded_weight_chi": "1.5"}, "discarded_weight_chi must lie in (0, 1)"),
                          ("bad_n0", {"discarded_weight_n0": "0"}, "discarded_weight_n0 must be at least 1")):
        _, out = run(nrg, init, work, name, ov, expect_ok=False)
        if msg not in out:
            fail(f"{name}: message '{msg}' missing")
    print("ok parameter validation")

    ent = {}
    for sym in ("QS", "QSZ"):
        name = f"entanglement_{sym.lower()}"
        dw, log = run(nrg, init, work, name, {"symtype": sym, "discarded_weight": "false", "entanglement_flow": "200"})
        if dw is not None or "[DM]" in log or "Entanglement spectra written" not in log:
            fail(f"{name}: discarded_weight.dat written, DM sweep started, or no message")
        ent[sym] = read_entanglement(name, work / name)
    if [r["N"] for r in ent["QS"]] != [row["n"] + 1 for row in base[1]]:
        fail("entanglement records do not cover the shells of discarded_weight.dat")
    for r, row in zip(ent["QS"], base[1]):
        if r["nkept_states"] > row["kept"]:
            fail(f"N={r['N']}: {r['nkept_states']} entanglement states exceed {row['kept']} kept states")
    for a, b in zip(ent["QS"], ent["QSZ"]):
        cutoff = min(a["levels"][-1][0], b["levels"][-1][0]) - 1e-6
        ea, eb = expanded(a["levels"], cutoff), expanded(b["levels"], cutoff)
        if len(ea) != len(eb) or any(abs(x - y) > 1e-6 for x, y in zip(ea, eb)) or abs(a["xi0"] - b["xi0"]) > 1e-8:
            fail(f"N={a['N']}: QS and QSZ entanglement spectra differ ({len(ea)} vs {len(eb)} states below {cutoff:.3f})")
    print(f"ok entanglement spectra: {len(ent['QS'])} shells, QS and QSZ agree")


if __name__ == "__main__":
    main()
