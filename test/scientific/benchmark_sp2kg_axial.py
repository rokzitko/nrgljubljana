#!/usr/bin/env python3
"""Time a matched 3+2 Kondo run in SU(2) and fixed-Sz sectors at D=0."""

import argparse
import os
from pathlib import Path
import re
import sys

import numpy as np

from benchmark_sp2k_groups import GTP, LAM, crossing, parameters, scattering, shell_scale, spectra
from validate_spin1_kondo import check_spin_projection, run_command


KEEP = 6000
SAFEGUARDMAX = 2000


def run(args, axial):
    name = "SP2KGSZ" if axial else "SP2KGSU2"
    work = args.work_root / name
    j = (0.4+2*args.delta/5, 0.4-3*args.delta/5)
    # Do not let a multiplet cap or safeguard cap cut the projected copy
    # of an SU(2) multiplet. The physical energy criterion is unchanged.
    param = parameters("signed", j, args.cutoff, args.last, grouped_sym=name, keep=KEEP, safeguardmax=SAFEGUARDMAX, partial=args.partial)
    if not args.analyze:
        work.mkdir()
        (work/"param").write_text(param)
        run_command([args.build/"tools/instantiate", "--sp2k-kondo"], work, "init.log")
        # Sampled solver memory can miss the high-water mark during LAPACK.
        timer = []
        if sys.platform == "darwin":
            timer = ["/usr/bin/time", "-l"]
        elif sys.platform == "linux" and Path("/usr/bin/time").is_file():
            timer = ["/usr/bin/time", "-f", "peak RSS: %M KiB"]
        run_command([*timer, args.build/"c++/nrg"], work, "run.log")
    if (work/"param").read_text() != param or not (work/"DONE").is_file():
        raise ValueError(f"{work}: inputs do not match or run incomplete")
    log = (work/"run.log").read_text()
    counts = np.array(re.findall(r"nrkept=(\d+) nrkeptmult=(\d+)", log), int)
    if len(counts) != args.last or counts[:, 0].max() >= KEEP or "WARNING:" in log:
        raise ValueError(f"{work}: check truncation, warnings and shell count")
    if any(int(n) >= SAFEGUARDMAX for n in re.findall(r"Safeguard: keep additional (\d+) states", log)):
        raise ValueError(f"{work}: safeguard cap reached")
    elapsed = float(re.search(r"\bAll: ([\d.]+) s", log)[1])
    blocks = list(map(int, re.findall(r"Stats: nr=\d+ min=\d+ max=(\d+)", log)))
    rss = re.search(r"(\d+)  maximum resident set size", log)
    rss_kib = re.search(r"peak RSS: (\d+) KiB", log)
    print(f"{name}: {elapsed:.2f} s, largest block {max(blocks[:args.last])}, "
          f"most kept multiplets {counts[:, 0].max()}", flush=True)
    if rss:
        print(f"  process peak RSS {int(rss[1])/2**20:.1f} MiB", flush=True)
    elif rss_kib:
        print(f"  process peak RSS {int(rss_kib[1])/1024:.1f} MiB", flush=True)
    else:
        print("  process peak RSS unavailable", flush=True)
    return work, counts[:, 1]


def thermodynamics(work):
    with (work/"td").open() as f:
        header = next(line.split()[1:] for line in f if line.split()[:2] == ["#", "T"])
    values = np.loadtxt(work/"td")[:, [header.index(col) for col in ("T", "S", "Tchi_z", "C")]]
    if not np.isfinite(values).all():
        raise ValueError(f"{work}: nonfinite thermodynamics")
    return values


def compare_runs(paths, last, delta):
    (su2, count), (sz, projected_count) = paths
    np.testing.assert_array_equal(count, projected_count)
    pairs = zip(spectra(su2, last), spectra(sz, last), strict=True)
    errors = [check_spin_projection(a, b, f"shell {n}") for n, (a, b) in enumerate(pairs)]
    td, reference = thermodynamics(sz), thermodynamics(su2)
    np.testing.assert_allclose(td, reference, rtol=0, atol=1e-8)
    edge, ref_edge = scattering(sz, axial=True), scattering(su2)
    np.testing.assert_allclose(edge, ref_edge, rtol=0, atol=1e-8)
    print("Max retained level error (shell units):", max(errors))
    print("Max thermodynamic errors (S, Tchi_z, C):", np.max(abs(td-reference), axis=0)[1:])
    print("Max scattering errors (A, B):", np.max(abs(edge-ref_edge), axis=0)[::2])
    log_t = np.log([GTP*shell_scale(n, LAM) for n in range(1, last)])
    for label, curve in (("SU(2)", ref_edge), ("axial", edge)):
        contrast = np.sign(delta)*(curve[:, 2]-curve[:, 0])
        if all(np.any((part[:-1] < 0.5) & (part[1:] >= 0.5)) for part in (contrast[::2], contrast[1::2])):
            by_parity = [crossing(log_t[start::2], contrast[start::2], 0.5) for start in (0, 1)]
            print(f"{label} scattering T* (contrast 0.5): {np.exp(np.mean(by_parity)):.9g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--work-root", type=Path, required=True)
    parser.add_argument("--cutoff", type=float, default=4.5)
    parser.add_argument("--last", type=int, default=6)
    parser.add_argument("--delta", type=float, default=0.0016)
    parser.add_argument("--threads", type=int, default=1, help="BLAS thread limit; solver runs are sequential")
    parser.add_argument("--partial", action="store_true", help="use two-pass dsyevr for both runs")
    parser.add_argument("--analyze", action="store_true")
    args = parser.parse_args()
    if args.last < 2 or args.threads < 1:
        parser.error("require --last >= 2 and a positive --threads")
    args.build = args.build.resolve()
    if not args.analyze:
        args.work_root.mkdir(parents=True)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[var] = str(args.threads)
    os.environ["LC_ALL"] = "C"
    print(f"Lambda={LAM}, keepenergy={args.cutoff}, deltaJ={args.delta}, sites 0..{args.last}", flush=True)
    compare_runs([run(args, axial) for axial in (False, True)], args.last, args.delta)


if __name__ == "__main__":
    main()
