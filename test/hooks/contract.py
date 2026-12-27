"""Exercise callbacks against a staged installation, outside the source tree."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

build, source, bindir, libdir, datadir, config, *mpi = sys.argv[1:]
source = Path(source)
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    prefix = root / "install"
    for sub in ("c++", "nrginit++"):
        subprocess.run(["cmake", "--install", str(Path(build)/sub), "--prefix", prefix, "--config", config], check=True)
    env = os.environ.copy()
    for key, path in [("PATH", prefix/bindir), ("LD_LIBRARY_PATH", prefix/libdir)]:
        env[key] = str(path) + os.pathsep + env.get(key, "")
    def run(args, cwd=root, **kw):
        return subprocess.run(args, cwd=cwd, env=env, check=True, **kw)

    installed = prefix/datadir/"ljubljana/hooks"
    if list(installed.rglob("ref")) or list(installed.rglob("check.sh")):
        sys.exit("Repository validation files in installation")
    for case in ("spectrum", "operator", "truncation"):
        work = root/case
        shutil.copytree(installed/case, work)
        run(["./run.sh"], work)
        run(["./inspect.sh"], work, stdout=subprocess.DEVNULL)
        run([source/"hooks"/case/"check.sh", work/"out"])

    module = root/"test.so"
    with (source/"test/hooks/observe.cc").open("rb") as inp:
        run(["nrg-hook-build", "-", "-o", module], stdin=inp)
    incompatible = root/"old.so"
    run(["nrg-hook-build", "-", "-o", incompatible], input=b'extern "C" const char *nrg_hook_build_id() {return "old";}\n')
    for complex_run in (False, True):
        work = root/("complex" if complex_run else "real")
        work.mkdir()
        param = (source/"hooks/operator/param").read_text().replace("ops=n_d", "ops=A_d").replace("Nmax=8", "Nmax=4")
        (work/"param").write_text(param + "keepenergy=0\nstrategy=kept\nresume=true\n"
                                  + ("options=COMPLEX\ndiag=zheevr\nfdm=true\nT=0.001\n" if complex_run else "diag=dsyevr\ndiagratio=0.5\n"))
        run(["nrginit++"], work)
        cmd = [*(mpi if complex_run else []), "nrg", "--hook", module, "--checkpoint-dir", work/"checkpoint"]
        for replay in (False, True):
            events = work/"events"
            events.unlink(missing_ok=True)
            run(cmd, work)
            expected = []
            for n in range(4):
                expected += [f"s {n} {int(not complex_run)} {int(replay)} {int(not replay)}", f"o {n} 1 1"]
            if complex_run:
                expected += [f"o {n} 0 0" for n in range(4)]
            expected += [f"end {int(complex_run)}"]
            actual = events.read_text().splitlines()
            if actual != expected or not (work/"DONE").is_file():
                sys.exit(f"Hook event mismatch: {actual} vs {expected}")
        for marker, message in [("request-missing", "missing seed operator"), ("fail-finish", "finish failed")]:
            (work/marker).touch()
            proc = subprocess.run(cmd, cwd=work, env=env, capture_output=True, text=True)
            if proc.returncode == 0 or message not in proc.stderr or (work/"DONE").exists():
                sys.exit(f"{marker}: wrong failure: {proc.stderr}")
            (work/marker).unlink()
        proc = subprocess.run(["nrg", "--hook", incompatible], cwd=work, env=env, capture_output=True, text=True)
        if proc.returncode == 0 or "Incompatible NRG hook" not in proc.stderr or (work/"DONE").exists():
            sys.exit(f"SDK mismatch not diagnosed: {proc.stderr}")
