"""Automated continuum and convergence checks for the runnable cases."""

import argparse
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from check_solver import array


EXAMPLES = Path(__file__).resolve().parents[1]


def resonant_level(case, field):
    for projection, spin in ((1, "u"), (-1, "d")):
        omega, adaptive = np.loadtxt(case / f"adaptive-{spin}.dat").T
        other, fixed = np.loadtxt(case / f"fixed-{spin}.dat").T
        np.testing.assert_array_equal(omega, other)
        eps = -0.05 + projection * field / 2
        gamma = 0.001
        mask = np.abs(omega - eps) < 6 * gamma
        w = omega[mask]
        shift = (gamma / np.pi) * np.log((1 + w) / (1 - w))
        exact = (gamma / np.pi) / ((w - eps - shift)**2 + gamma**2)
        errors = [np.linalg.norm(y[mask] - exact) / np.linalg.norm(exact) for y in (adaptive, fixed)]
        assert errors[0] < errors[1], (case, spin, errors)
        print(f"B={field:g}, {spin}: relative RMS error adaptive {errors[0]:.4f}, fixed {errors[1]:.4f}")


def interacting_siam(case, reference, field):
    peak_positions = []
    for spin in ("u", "d"):
        for directory in (case, reference):
            paths = list(directory.glob(f"[0-9]*/spec_FDM_dens_A_d-A_d-{spin}.h5"))
            assert paths, directory
            for path in paths:
                records = array(path, "/bins").reshape(-1, 2)
                np.testing.assert_allclose(records[:, 1].sum(), 1.0, atol=0.005, err_msg=str(path))

        w, density = np.loadtxt(case / f"adaptive-{spin}.dat").T
        w_ref, density_ref = np.loadtxt(reference / f"adaptive-{spin}.dat").T
        np.testing.assert_array_equal(w, w_ref)
        window = np.abs(w) < 0.003
        error = np.linalg.norm(density[window] - density_ref[window]) / np.linalg.norm(density_ref[window])
        assert error < 0.05, (case, spin, error)
        pos = w[window][np.argmax(density[window])]
        ref_pos = w[window][np.argmax(density_ref[window])]
        peak_positions.append(pos)
        print(f"{case.name}, {spin}: peak at {pos:.4g}, refined {ref_pos:.4g}, relative RMS difference {error:.4f}")
    if field:
        # Opposite spin responses have displaced maxima for B about ten times T_K.
        assert peak_positions[0] * peak_positions[1] < 0, peak_positions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-root", type=lambda s: Path(s).resolve())
    parser.add_argument("--nrg", type=lambda s: Path(s).resolve())
    parser.add_argument("--nrginit", type=lambda s: Path(s).resolve())
    parser.add_argument("--broaden", type=lambda s: Path(s).resolve())
    parser.add_argument("--rlm", nargs=2, metavar=("ZERO_FIELD", "FINITE_FIELD"), type=Path)
    parser.add_argument("--siam", nargs=3, metavar=("CONVERGED", "REFINED", "FIELD"))
    args = parser.parse_args()
    if args.siam:
        case, reference, field = args.siam
        interacting_siam(Path(case), Path(reference), float(field))
    elif args.rlm:
        for case, field in zip(args.rlm, (0, 0.001)):
            resonant_level(case, field)
    else:
        if not all((args.work_root, args.nrg, args.nrginit, args.broaden)):
            parser.error("generation requires --work-root, --nrg, --nrginit, and --broaden")
        args.work_root.mkdir(parents=True, exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix="resonant-level-", dir=args.work_root))
        for field in ("0", "0.001"):
            case = work / f"rlm-B{field}"
            env = dict(os.environ, WORK=str(case), NRGINIT=str(args.nrginit), NRG=str(args.nrg), BROADEN=str(args.broaden))
            subprocess.run(["bash", str(EXAMPLES / "run.sh"), "resonant-level", "quick", field], env=env,
                           cwd=work, check=True, timeout=480)
            resonant_level(case, float(field))


if __name__ == "__main__":
    main()
