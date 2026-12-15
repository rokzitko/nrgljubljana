"""Run TDNRG quench calculations: an initial and a final run, for several twists z.

Used by the examples, diagnostics and use cases in this directory. A calculation directory
ROOT/z<k> holds i/ (tdnrg=initial) and f/ (tdnrg=final), each prepared by nrginit++ (which writes
seed.vec because tdnrg is set). This works for every model and symmetry type that nrginit++
supports, real or complex (options=COMPLEX in param). With template=True, both runs are instead
instantiated from one nrginit++ template in bundle/.

    from quench import QuenchSetup, run_quench
    setup = QuenchSetup(param={...}, initial={...}, final={...})
    finals = run_quench("work", setup, bindir, Nz=4, jobs=4)   # list of final-run directories
    O, static = averaged(finals, "n_d", times)                 # z-averaged O(t), t -> infinity limit

param holds the [param] keys shared by all runs (model, chain, truncation, T, ops, tdnrg_*);
initial and final hold the [extra] model parameters of H_i and H_f; extra_initial and extra_final
add [param] keys for one of the runs. files copies input files (a local model.m, coefficient tables
xi.dat, ...) into both run directories, files_initial and files_final into one of them, e.g.
different Wilson-chain tables for a quench of the bath (band=manual, tri=manual); each maps the
name in the run directory to a source path. With final_fdmexpv=True the
final run also computes the thermal expectation values of H_f at T (customfdm), the reference
for the long-time limit. The unitaries of the initial run are deleted after the final run unless
keep_checkpoints=True.
"""

import os
import shutil
import subprocess
import sys
from dataclasses import dataclass, field


@dataclass
class QuenchSetup:
    param: dict
    initial: dict
    final: dict
    final_fdmexpv: bool = True
    keep_checkpoints: bool = False
    extra_initial: dict = field(default_factory=dict)
    extra_final: dict = field(default_factory=dict)
    files: dict = field(default_factory=dict)
    files_initial: dict = field(default_factory=dict)
    files_final: dict = field(default_factory=dict)
    template: bool = False


def tool(bindir, name):
    if bindir:
        for sub in ("c++", "nrginit++", "tools", ""):
            path = os.path.join(bindir, sub, name)
            if os.path.isfile(path):
                return path
    found = shutil.which(name)
    if not found:
        sys.exit(f"{name} not found (give the build directory)")
    return found


def write_param(path, param, extra):
    with open(path, "w") as f:
        f.write("[param]\n" + "".join(f"{k}={v}\n" for k, v in param.items()))
        f.write("\n[extra]\n" + "".join(f"{k}={v}\n" for k, v in extra.items()))


def _run(cmd, cwd, log=None):
    with open(os.path.join(cwd, log), "w") if log else open(os.devnull, "w") as out:
        result = subprocess.run(cmd, cwd=cwd, stdout=out, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        raise RuntimeError(f"{os.path.basename(cmd[0])} failed in {cwd}" + (f", see {log}" if log else ""))


def run_one(root, setup, bindir, z=1.0):
    """Template, initial and final run for one twist z; returns the final-run directory.

    A completed calculation is reused if ROOT/done records the same setup and z (and the same
    contents of the input files)."""
    contents = {name: open(path, "rb").read() for d in (setup.files, setup.files_initial, setup.files_final)
                for name, path in sorted(d.items())}
    signature = repr((setup, z, contents))
    done = os.path.join(root, "done")
    if os.path.isfile(done) and open(done).read() == signature:
        return os.path.join(root, "f")
    final = _run_one(root, setup, bindir, z)
    with open(done, "w") as f:
        f.write(signature)
    return final


def _copy(files, directory):
    for name, path in files.items():
        shutil.copy(path, os.path.join(directory, name))


def _run_one(root, setup, bindir, z):
    shutil.rmtree(root, ignore_errors=True)
    for sub in ("bundle", "i", "f") if setup.template else ("i", "f"):
        os.makedirs(os.path.join(root, sub))
        _copy(setup.files, os.path.join(root, sub))
    _copy(setup.files_initial, os.path.join(root, "i"))
    _copy(setup.files_final, os.path.join(root, "f"))
    common = dict(setup.param, z=z)
    if setup.template:
        _copy(setup.files_initial, os.path.join(root, "bundle"))  # chain tables of a band=manual template
        options = " ".join(filter(None, [str(common.get("options", "")), "GENERATE_TEMPLATE"]))
        bundle = dict(common, options=options)
        bundle.pop("tdnrg_work", None)  # template generation has no TDNRG role
        write_param(os.path.join(root, "bundle", "param"), bundle, setup.initial)
    write_param(os.path.join(root, "i", "param"), dict(common, tdnrg="initial", resume="true", fdmexpv="true",
                                                       fdmexpvn=0, prec_custom=17, **setup.extra_initial), setup.initial)
    final = dict(common, tdnrg="final", tdnrg_initial="../i/ckpt", **setup.extra_final)
    if setup.final_fdmexpv:
        final.update(fdmexpv="true", fdmexpvn=0, prec_custom=17)
    write_param(os.path.join(root, "f", "param"), final, setup.final)
    if setup.template:
        _run([tool(bindir, "nrginit++")], os.path.join(root, "bundle"))
        for sub in ("i", "f"):
            _run([tool(bindir, "instantiate"), "--template-dir", "../bundle", "--seed-vectors"], os.path.join(root, sub))
    else:
        for sub in ("i", "f"):
            _run([tool(bindir, "nrginit++")], os.path.join(root, sub), "init.log")
    _run([tool(bindir, "nrg"), "--checkpoint-dir", "ckpt"], os.path.join(root, "i"), "log")
    _run([tool(bindir, "nrg")], os.path.join(root, "f"), "log")
    if not setup.keep_checkpoints:
        shutil.rmtree(os.path.join(root, "i", "ckpt"))  # large and recomputable
    return os.path.join(root, "f")


def run_quench(root, setup, bindir, Nz=1, jobs=1):
    """Runs for z = k/Nz, k = 1..Nz, jobs of them at a time; returns the list of final-run directories."""
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        return list(pool.map(lambda k: run_one(os.path.join(root, f"z{k}"), setup, bindir, z=k / Nz), range(1, Nz + 1)))


def averaged(finals, op, times, broaden=0.0):
    """z-averaged O(t) from the binned weights of the final runs (tdnrgavg.py), and the static part."""
    from tdnrgavg import evaluate, read_bins
    import numpy as np
    curves = []
    for d in finals:
        omega, weight, _, sine = read_bins(os.path.join(d, f"tdnrg_{op}.bin"))
        curves.append(evaluate(omega, weight, times, broaden, sine=sine))
    static = np.mean([read_header(os.path.join(d, f"tdnrg_{op}.dat"))[0] for d in finals])
    return np.mean(curves, axis=0), static


def free_energy_change(final):
    """F_f - F_i from the full-chain FDM thermodynamics of a run pair (needs final_fdmexpv=True)."""
    def free_energy(path):
        with open(path) as log:
            for line in log:
                if line.startswith("F_fdm="):
                    return float(line.split("=")[1])
        raise ValueError(f"{path}: missing F_fdm")

    return free_energy(os.path.join(final, "log")) - free_energy(os.path.join(final, "..", "i", "log"))


def wilson_chain(data_file):
    """xi_n and zeta_n (n = 0..Nmax) from the z block of a single-channel data file."""
    import numpy as np
    with open(data_file) as f:
        lines = [line.strip() for line in f]
    k = lines.index("z")
    n = int(lines[k + 1]) + 1
    xi = np.array(lines[k + 2:k + 2 + n], dtype=float)
    m = int(lines[k + 2 + n]) + 1
    zeta = np.array(lines[k + 3 + n:k + 3 + n + m], dtype=float)
    return xi, zeta


def read_customfdm(path):
    """Thermal expectation values (full density matrix) from a customfdm file: {name: value}."""
    lines = [l for l in open(path) if l.strip()]
    names = lines[1].lstrip("#").split()
    return dict(zip(names, map(float, lines[-1].split())))


def read_header(path):
    """Static part (t -> infinity) and trace from the header of tdnrg_<op>.dat."""
    words = open(path).readline().replace(",", "").split()
    return float(words[words.index("part") + 1]), float(words[-1])
