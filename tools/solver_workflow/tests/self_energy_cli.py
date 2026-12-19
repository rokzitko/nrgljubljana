"""Exercise directory, probe, raw retarded sample and pole output contracts."""
from itertools import product
from importlib.util import find_spec
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile


def fixture(directory, h):
    directory.mkdir()
    (directory/"customfdm").write_text(f"# T SigmaHartree\n0.1 {h}\n")
    # w_+ - w_- need not vanish. The atomic self-energy pole is at 1-h.
    for pair, weights in (("A_d-A_d", (1-h/2, h/2)), ("self_d-A_d", (0., h)),
                          ("A_d-self_d", (0., h)), ("self_d-self_d", (0., 2*h))):
        (directory/f"spec_FDM_dens_{pair}.bin").write_bytes(struct.pack("4d", -1., weights[0], 1., weights[1]))


def check(cli, root):
    def run(*cmd, error=None):
        p = subprocess.run([cli, *cmd], cwd=root, capture_output=True, text=True)
        if error is None:
            assert p.returncode == 0, (cmd,p.stderr)
        else:
            assert p.returncode == 1 and error in p.stderr, (cmd,p.stderr)
        return p.stderr

    def rows(name):
        return [list(map(float, s.split())) for s in (root/name).read_text().splitlines() if not s.startswith("#")]

    fixture(root/"1", .5)
    fixture(root/"2", 1.5)
    (root/"probes").write_text("0 1\n")
    for order, expected in (("discrete-per-z", 1-.6j), ("discrete-averaged", 1-1j)):
        base = ("--order", order, "--nz", "2")
        for method in ("ifg", "fg", "fg-right"):
            run(*base, "--estimator", method, "--save-poles")
            poles = rows("poles.dat")
            groups = {int(r[0]) for r in poles}
            assert groups == ({0} if order.endswith("averaged") else {1,2})
            z = sum(complex(a,b)/(1j-e if kind else 1.) for _,kind,e,a,b in poles)/len(groups)
            assert abs(z-expected) < 1.e-13
            run(*base, "--estimator", method, "--probes", "probes")
            x,y,a,b = rows("sigma.dat")[0]
            assert x == 0. and y == 1. and abs(complex(a,b)-expected) < 1.e-13
    diag = run("--nz", "2", "--diagnostics")
    assert diag.count("negative_mass=0") == 2 and diag.count("moment:") == 2
    mesh = [-2.,-1.,-.7,-.2,.2,.7,1.,2.]
    (root/"mesh").write_text("".join(f"{x} 0\n" for x in mesh))
    for order, method in product(("discrete-per-z","discrete-averaged","continuous-per-z","continuous-averaged"),
                                 ("fg","fg-right","ifg","ifg-im","ifg-crossover")):
        reason = "require a continuous" if order.startswith("discrete") and method.startswith("ifg-") else None
        run("--order", order, "--estimator", method, "--nz", "2", "--mesh", "mesh",
            "--temperature", ".1", "--alpha", ".5", "--kernel", "gaussian", error=reason)
        if reason is None:
            data = rows("sigma.dat")
            assert [x for x,_,_ in data] == mesh and all(math.isfinite(a+b) for _,a,b in data)
            if order == "discrete-averaged" and method == "ifg":
                for x, _, im in data:
                    assert abs(im+2*math.sqrt(math.pi)*math.exp(-4*x*x)) < 1.e-13

    (root/"samples").write_text("0 1 1 -2 0 1 2 -1 0 -3\n")
    for method, ref in (("fg", 1j/(1-2j)), ("fg-right", (2-1j)/(1-2j)), ("ifg", 1-3j-1j/(1-2j)*(2-1j))):
        run("--estimator", method, "--samples", "samples", "--out", "selected")
        assert abs(complex(*rows("selected")[0][1:])-ref) < 1.e-13
    run("--samples", "samples", "--out", "./samples", error="separate")
    run("--samples", "samples", "--alpha", ".3", error="require --mesh")
    run("--samples", "samples", "--electron", "other", error="continuous-averaged")
    run("--samples", "samples", "--crossover", ".05", error="require ifg-crossover")
    (root/"samples").write_text("1 0 1 0 0 0 0 0 0 -1e-317\n")
    run("--samples", "samples")
    assert rows("sigma.dat")[0][2] == -1.e-317
    (root/"samples").write_text("1 0 1 0 0 0 0 0 0 -1e-600\n")
    run("--samples", "samples", error="Invalid number")
    run("--probes", "probes", "--out", "1/spec_FDM_dens_self_d-A_d.bin", "1", error="separate")
    (root/"1/param").write_text("[param]\nreim=YES\n")
    run("1", "--diagnostics", error="reim=false")
    (root/"1/param").write_text("[param]\nreim=0\n")
    run("1", "--diagnostics")
    (root/"samples").write_text("1 1 1 -2 0 1 2 -1 0 -3\n0 1 1 -2 0 1 2 -1 0 -3\n")
    run("--samples", "samples", error="mesh")
    run("--nz", "2", "--order", "discrete-per-z", "--out", "./poles.dat", "--save-poles", error="separate")
    run("--nz", "2", "1", error="explicit directories")
    run("--order", "unknown", error="Unknown")
    run("--estimator", "unknown", error="Unknown")
    path = root/"2/spec_FDM_dens_A_d-self_d.h5"
    path.touch()
    run("2", "--diagnostics", error="Ambiguous twist")
    path.unlink()
    (root/"2/spec_FDM_dens_A_d-self_d.bin").unlink()
    run("--nz", "2", "--diagnostics", error="A_d-self_d")
    if find_spec("h5py"):
        import h5py
        # With no param, the HDF5 layout still distinguishes real and complex
        # weights. Reading just the real part would hide a Hermiticity defect.
        for imaginary, count, error in ((True, 1, "reim=false"), (False, 2, "averaged bins"), (False, 1, None)):
            with h5py.File(path, "w") as h:
                h["spectrum_version"], h["averaged_runs"] = [1], [count]
                h["adaptive"], h["imaginary"] = [0], [int(imaginary)]
                h["bins"] = [[1., 1.5, 0.1]] if imaginary else [[1., 1.5]]
            run("2", "--order", "discrete-per-z", "--save-poles", error=error)
        with h5py.File(path, "r+") as h:
            h["run"] = [.5, 2., .1, 1.]
        other = root/"2/spec_FDM_dens_self_d-A_d.h5"
        other.with_suffix(".bin").unlink()
        other.write_bytes(path.read_bytes())
        run("2", "--diagnostics")
        with h5py.File(other, "r+") as h:
            h["run"][0] = 1.
        run("2", "--diagnostics", error="Inconsistent twist")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        check(Path(sys.argv[1]).resolve(), Path(work))
