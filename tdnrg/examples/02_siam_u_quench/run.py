#!/usr/bin/env python3
"""Interaction quench in the symmetric Anderson model: z-averaging, smoothing and checks.

Usage: run.py [BINDIR] [JOBS]    (nrg, nrginit++, instantiate from BINDIR or PATH; JOBS parallel runs)

U: 0 -> 12 Gamma at t=0 with eps_d = -U/2 (particle-hole symmetry, so n_d = 1 throughout),
Gamma = 1e-3, D = 1, T = 1e-7 (T_K of the final Hamiltonian ~ 2.2e-5), Lambda = 2, keep = 1000.
The double occupancy <n_up n_down> = n_d_ud relaxes from its noninteracting value 1/4 towards
the strongly suppressed value of the Kondo regime. The calculation is repeated for N_z = 8
twists, and the result is shown
  - for z = 1 alone,
  - averaged over z (tdnrgavg.py),
  - averaged over z and smoothed with a log-Gaussian of width b = 0.4 (tdnrgavg.py --broaden),
against the thermodynamic value of the final Hamiltonian. diagnostics/check_run.py verifies the
exact identities of every run. Writes summary.dat and figure.png.
"""

import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TDNRG = os.path.join(HERE, "..", "..")
sys.path.insert(0, TDNRG)
from quench import QuenchSetup, read_customfdm, read_header, run_quench  # noqa: E402

GAMMA = 1e-3
U = 12 * GAMMA
T = 1e-7
NZ = 8
BROADEN = 0.4


def main():
    bindir = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    param = dict(symtype="QS", model="SIAM", variant="EPS", Ninit=0, band="flat", bandrescale=1.0,
                 discretization="Z", Lambda=2.0, Nmax=56, tri="old", keep=1000, keepenergy=-1, keepmin=0,
                 ops="n_d n_d_ud", T=f"{T:g}")
    setup = QuenchSetup(param=param, initial=dict(U=0, eps=0, Gamma=GAMMA), final=dict(U=U, eps=-U / 2, Gamma=GAMMA))
    finals = run_quench(os.path.join(HERE, "run"), setup, bindir, Nz=NZ, jobs=jobs)

    check = subprocess.run([sys.executable, os.path.join(TDNRG, "diagnostics", "check_run.py"), *finals],
                           stdout=subprocess.PIPE, text=True)
    print(check.stdout)

    def tdnrgavg(dirs, out, *extra):
        subprocess.run([sys.executable, os.path.join(TDNRG, "tdnrgavg.py"), "--op", "n_d_ud", "--tmin", "10",
                        "--tmax", "1e8", "--ppd", "40", "--out", out, *extra, *dirs], check=True, stdout=subprocess.DEVNULL)
        return np.loadtxt(out)

    single = tdnrgavg([finals[-1]], os.path.join(HERE, "run", "single.dat"))  # z = 1
    avg = tdnrgavg(finals, os.path.join(HERE, "run", "avg.dat"))
    smooth = tdnrgavg(finals, os.path.join(HERE, "run", "smooth.dat"), "--broaden", str(BROADEN))
    static = np.mean([read_header(os.path.join(d, "tdnrg_n_d_ud.dat"))[0] for d in finals])
    thermo = np.mean([read_customfdm(os.path.join(d, "customfdm"))["n_d_ud"] for d in finals])
    t = avg[:, 0]
    late = (t * GAMMA >= 10) & (t * GAMMA <= 1e4)
    with open(os.path.join(HERE, "summary.dat"), "w") as f:
        f.write(f"# SIAM U: 0 -> {U:g} at eps=-U/2, Gamma={GAMMA:g}, T={T:g}, Lambda=2, keep=1000, Nz={NZ}\n")
        f.write("# quantity n_d_ud\n")
        f.write(f"initial(t=0) {avg[0, 1]:.6f}\n")
        f.write(f"long_time_static_part {static:.6f}\n")
        f.write(f"thermodynamic_final {thermo:.6f}\n")
        f.write(f"relative_long_time_error_percent {100 * (static - thermo) / thermo:+.1f}\n")
        for name, c in (("z=1", single), ("z-avg", avg), (f"z-avg+b={BROADEN:g}", smooth)):
            f.write(f"max_late_deviation_from_static[{name}] {np.max(np.abs(c[late, 1] - static)):.2e}\n")
    print(open(os.path.join(HERE, "summary.dat")).read())

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.0, 3.8), constrained_layout=True)
    ax.semilogx(t * GAMMA, single[:, 1], color="#9aa5b1", lw=1.0, label="$z=1$")
    ax.semilogx(t * GAMMA, avg[:, 1], color="#2a7ab0", lw=1.3, label=f"$N_z={NZ}$")
    ax.semilogx(t * GAMMA, smooth[:, 1], color="#d1495b", lw=1.6, label=f"$N_z={NZ}$, $b={BROADEN:g}$")
    ax.axhline(thermo, color="black", lw=0.9, ls=":", label="thermodynamic, final")
    ax.set_xlabel(r"$\Gamma t$")
    ax.set_ylabel(r"$\langle n_\uparrow n_\downarrow\rangle(t)$")
    ax.set_title(r"Symmetric Anderson model, $U$: $0\to12\Gamma$, $T=10^{-7}\approx T_K/200$")
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(os.path.join(HERE, "figure.png"), dpi=150)
    return check.returncode


if __name__ == "__main__":
    sys.exit(main())
