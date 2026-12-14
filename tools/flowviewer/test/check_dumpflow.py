#!/usr/bin/env python3
"""Check the dumpflow output of nrg (flow.json, flow.jsonl).

    check_dumpflow.py NRG CASE_DIR WORK_DIR

Runs nrg on CASE_DIR/param and CASE_DIR/data (copied to WORK_DIR) with dumpflow and dumpannotated, and checks:
the header (format, quantum numbers, f-operator labels, chain coefficients, resolved parameters, verbatim param),
the iteration numbering against the log, omega = SCALE(N) and T = omega/betabar, the energies, sectors and
multiplicities against annotated.dat (written with dumpgroups=false), the truncation fields, and that flow.jsonl does
not depend on the annotated.dat reporting options dumpscaled and dumpEscale.
"""

import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path


def run(nrg, case, work, extra):
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    shutil.copy(case / "data", work / "data")
    text = (case / "param").read_text()
    text = "\n".join(l for l in text.splitlines() if not re.match(r"\s*(dumpflow|dumpannotated|dumpgroups|dumpscaled|dumpEscale)\s*=", l))
    (work / "param").write_text(text + "\n" + extra)
    log = subprocess.run([nrg], cwd=work, capture_output=True, text=True)
    if log.returncode:
        sys.exit("nrg failed:\n" + log.stdout[-2000:] + log.stderr[-2000:])
    (work / "nrg.log").write_text(log.stdout)
    header = json.loads((work / "flow.json").read_text())
    records = [json.loads(l) for l in (work / "flow.jsonl").read_text().splitlines() if l.strip()]
    return header, records, log.stdout


def scale(N, h):
    L = h["Lambda"]
    s = 0.5 * (1 + 1 / L) if h["discretization"] == "Y" else (1 - 1 / L) / math.log(L)
    return s * L ** (-(N - 1) / 2 + 1 - h["z"]) * h["bandrescale"]


def annotated_blocks(path):
    blocks, cur = [], []
    lines = path.read_text().split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    for line in lines:
        if not line.strip():
            blocks.append(cur)
            cur = []
        else:
            f = line.split()
            cur.append((float(f[0]), [int(x) for x in f[1:]]))
    if cur:
        blocks.append(cur)
    return blocks


def main():
    nrg, case, work = str(Path(sys.argv[1]).resolve()), Path(sys.argv[2]), Path(sys.argv[3])
    errors = []

    def check(cond, msg):
        if not cond:
            errors.append(msg)

    h, recs, log = run(nrg, case, work / "a", "dumpflow=12\ndumpannotated=12\ndumpgroups=false\n")
    check(h["format"] == "nrgljubljana-flow" and h["format_version"] == 1, "format")
    check(h["records"] == "flow.jsonl", "records")
    check([q["name"] for q in h["quantum_numbers"]] == ["Q", "SS"], "quantum numbers %s" % h["quantum_numbers"])
    check(h["invar_f"] == [1, 2] and h["invar_singlet"] == [0, 1], "invar_f/invar_singlet")
    check(len(h["chain"]["xi"]) == 1 and len(h["chain"]["xi"][0]) >= h["Nmax"], "chain xi")
    check(h["params"]["dumpflow"] == {"value": "12", "supplied": True}, "params dumpflow")
    check(h["params"]["keep"]["supplied"] is True, "params keep")
    check("dumpflow=12" in h["param_file"], "param_file")
    # numbering: N=0 is the calc0 record, then "Iteration N/Nmax"
    iters = [int(m) for m in re.findall(r"\[NRG\] Iteration (\d+)/", log)]
    check([r["N"] for r in recs] == [0] + iters, "N sequence %s vs log %s" % ([r["N"] for r in recs], iters))
    for r in recs:
        check(abs(r["omega"] - scale(r["N"], h)) <= 1e-13 * r["omega"], "omega(N=%d)" % r["N"])
        check(abs(r["T"] - r["omega"] / h["betabar"]) <= 1e-13 * r["T"], "T(N=%d)" % r["N"])
        lv = r["levels"]
        check(lv[0][0] == 0, "ground state at zero (N=%d)" % r["N"])
        check(all(lv[i][0] <= lv[i + 1][0] for i in range(len(lv) - 1)), "sorted (N=%d)" % r["N"])
        check(all(l[2] == l[1][1] for l in lv), "QS multiplicity is SS (N=%d)" % r["N"])
        kept = [l for l in lv if l[3]]
        check(len(kept) <= r["nkept"], "kept count (N=%d)" % r["N"])
        if r["Ecut"] is not None:
            check(all(l[0] <= r["Ecut"] + 1e-9 for l in kept), "kept below Ecut (N=%d)" % r["N"])
            check(all(l[0] >= r["Edisc"] - 1e-9 for l in lv if not l[3]), "discarded above Edisc (N=%d)" % r["N"])
    check(recs[-1]["last"] and not any(r["last"] for r in recs[:-1]), "last flag")
    blocks = annotated_blocks(work / "a" / "annotated.dat")
    check(len(blocks) == len(recs), "number of annotated.dat blocks %d vs %d records" % (len(blocks), len(recs)))
    for b, r in zip(blocks, recs):
        check(len(b) == len(r["levels"]), "level count (N=%d)" % r["N"])
        for (E, I), l in zip(b, r["levels"]):
            check(abs(E - l[0]) <= 2e-7 * max(1, abs(E)), "energy (N=%d): %g vs %g" % (r["N"], E, l[0]))
        check(sorted(map(tuple, (x[1] for x in b))) == sorted(tuple(l[1]) for l in r["levels"]), "sectors (N=%d)" % r["N"])
    # flow.jsonl does not depend on the annotated.dat reporting options
    _, recs2, _ = run(nrg, case, work / "b", "dumpflow=12\ndumpannotated=12\ndumpscaled=false\ndumpEscale=3.0\n")
    check(len(recs) == len(recs2), "flow.jsonl record count depends on dumpscaled/dumpEscale")
    for a, b in zip(recs, recs2):
        # E0 is written at full precision, unlike the 12-digit level energies.
        check(math.isclose(a["E0"], b["E0"], rel_tol=1e-14, abs_tol=1e-14), f"E0 differs at N={a['N']}: {a['E0']} vs {b['E0']}")
        check(a == {**b, "E0": a["E0"]}, f"flow.jsonl depends on dumpscaled/dumpEscale at N={a['N']}")
    if errors:
        print("\n".join("FAIL: " + e for e in errors))
        return 1
    print("dumpflow: %d records checked" % len(recs))
    return 0


if __name__ == "__main__":
    sys.exit(main())
