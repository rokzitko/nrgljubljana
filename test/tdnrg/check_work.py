#!/usr/bin/env python3
"""Two-measurement work and thermal Loschmidt echo: exact chains and fluctuation relations under truncation."""

import os
from pathlib import Path
import shutil
import sys

try:
    import numpy as np
except ImportError:
    print("numpy not available: skipped")
    sys.exit(77)

import check_quench as cq
from ed_siam import dense_hamiltonian, flat_band_model

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "tdnrg"))
from tdnrgavg import loschmidt, read_work  # noqa: E402

T = 0.25
OPTIONS = "tdnrg_work=true\ntdnrg_bins=10000000\ntdnrg_tmax=37\ntdnrg_ppd=6\ntdnrg_alpha=0.5\n"


def results(root):
    final = Path(root) / "f"
    w, p, parts = read_work(final / "tdnrg_work.bin", split=True)
    t, re, im, echo = np.loadtxt(final / "tdnrg_echo.dat").T
    G = re + 1j * im
    assert t[0] == 0 and np.all(np.diff(t) > 0) and np.all(np.diff(w) >= 0)
    assert abs(p.sum() - 1) < 1e-11 and abs(G[0] - 1) < 1e-11
    np.testing.assert_allclose(G, loschmidt(w, p, t, parts), atol=1e-11, rtol=0)
    np.testing.assert_allclose(echo, np.abs(G)**2, atol=1e-14, rtol=0)
    assert np.max(echo) <= 1 + 1e-11
    print(f"{Path(root).name}: {len(p)} lines, sum p={p.sum():.14g}, mean work={p @ w:.12g}, min L={echo.min():.7g}")
    return w, p, t, G


def compare_ed(root, Hi, Hf):
    w, p, times, G = results(root)
    Ei, Vi = np.linalg.eigh(Hi)
    Ef, Vf = np.linalg.eigh(Hf)
    boltzmann = np.exp(-Ei / T)
    prob = boltzmann / boltzmann.sum()
    # Compare probability masses directly. Group degenerate transitions in common intervals centred on multiples of 0.1.
    edges = np.arange(-5.05, 5.1, 0.1)
    exact_work = Ef[:, None] - Ei
    mass = np.abs(Vf.conj().T @ Vi)**2 * prob
    expected = np.histogram(exact_work, bins=edges, weights=mass)[0]
    np.testing.assert_allclose(np.histogram(w, bins=edges, weights=p)[0], expected, atol=1e-11, rtol=0)

    # Evaluate the thermal trace in the original Fock basis, independently of work binning.
    def trace(t):
        left = (Vi * (prob * np.exp(1j * Ei * t))) @ Vi.conj().T
        right = (Vf * np.exp(-1j * Ef * t)) @ Vf.conj().T
        return np.sum(left * right.T)

    reference = np.array([trace(t) for t in times])
    assert np.max(np.abs(reference.imag)) > 1e-2 and np.min(np.abs(reference)) < 0.95
    np.testing.assert_allclose(G, reference, atol=1e-10, rtol=0)
    rho = (Vi * prob) @ Vi.conj().T
    assert abs(p @ w - np.trace(rho @ (Hf - Hi))) < 1e-11
    assert abs(p @ np.exp(-w / T) - np.exp(-Ef / T).sum() / boltzmann.sum()) < 1e-10
    assert p[w < 0].sum() > 1e-3 and p[w > 0].sum() > 1e-3


def offset_final(directory):
    """Only add a constant to H_f: change the seed origin, with no change to any eigenvector."""
    if Path(directory).name == "f":
        data = Path(directory) / "data"
        lines = data.read_text().splitlines()
        i = lines.index("e") + 1
        lines[i] = str(float(lines[i]) - 0.375)
        data.write_text("\n".join(lines) + "\n")
        seed = Path(directory) / "seed.vec"
        fp = cq.fnv1a(data.read_bytes())
        seed.write_text("".join(f"data {fp}\n" if line.startswith("data ") else line for line in seed.read_text().splitlines(True)))


def check_small_splitting(tools, work, split_run):
    # Give the 16 seed states four equally populated energies on one side of the quench.
    # Decoupled sites leave the spectrum unchanged. Only the split run truncates, so the
    # three excited levels must travel as distinct projectors to the other run's last shell.
    gap = 2.**-57
    time = np.pi / gap
    common = cq.COMMON.format(symtype="QS", variant="EPS", ops="n_d", band="flat", tri="old",
                              Lambda=2., Nmax=2, keep=2, keepmin=0, keepenergy=-1, T=1.)
    common += "absolute=true\ndata_has_rescaled_energies=false\nfixeps=0\nsafeguard=0\n"

    def prepare(directory):
        d = Path(directory)
        data, seed = d / "data", d / "seed.vec"
        lines = data.read_text().splitlines()
        # nrg skips the comment lines of seed.vec. Drop them: the energies then follow the dimension of the subspace.
        vec = [line for line in seed.read_text().splitlines() if not line.startswith("#")]
        for sector, k in {"-2 1": 0, "-1 2": 1, "0 1": 0, "0 3": 2, "1 2": 3, "2 1": 2}.items():
            idx = lines.index(sector)
            levels = [str(k * gap if d.name == split_run else 0.)] * int(lines[idx + 1])
            lines[idx + 2] = vec[vec.index(sector) + 2] = " ".join(levels)
        lines[lines.index("e") + 1] = "-1.375" if d.name == "f" else "-1"
        data.write_text("\n".join(lines) + "\n")
        seed.write_text("\n".join(vec) + "\n")
        cq.cut_chain(directory, 0)  # also refresh the seed fingerprint

    options = f"tdnrg_work=true\ntdnrg_tmin={time}\ntdnrg_tmax={time}\n"
    root = cq.direct_case(tools, work, f"split_{split_run}", common, cq.INITIAL, cq.INITIAL, options, prepare)
    w, p, _, G = results(root)
    np.testing.assert_array_equal(w, [-0.375] * 4)
    np.testing.assert_allclose(p, 0.25, atol=1e-13, rtol=0)
    assert abs(G[-1]) < 1e-13
    _, _, parts = read_work(Path(root) / "f/tdnrg_work.bin", split=True)
    sign = 1 if split_run == "f" else -1
    np.testing.assert_allclose(parts[:, 2] / gap, np.sort(sign * np.arange(4)), atol=1e-13, rtol=0)


def check_initial_replay(nrg, root):
    # Older two-column scale files suffice for singlets. Work needs the increments, which
    # replaying the initial checkpoints must reproduce without rediagonalization.
    initial, final = Path(root) / "i", Path(root) / "f"
    scales = initial / "ckpt/tdnrg_scales"
    original = scales.read_text()
    scales.write_text("".join(" ".join(line.split()[:2]) + "\n" for line in original.splitlines()))
    r = cq.run([nrg], final, expect_ok=False)
    assert r.returncode != 0 and "rerun the tdnrg=initial" in r.stdout
    param = (final / "param").read_text()
    (final / "param").write_text(param.replace("tdnrg_work=true", "tdnrg_work=false"))
    cq.run([nrg], final)
    (final / "param").write_text(param)
    r = cq.run([nrg, "--checkpoint-dir", "ckpt"], initial)
    assert "Loading checkpoint for iteration 0" in r.stdout and scales.read_text() == original
    cq.run([nrg], final)


def main():
    tools = tuple(os.path.abspath(a) for a in sys.argv[1:4])
    work = Path(sys.argv[4]).resolve()
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    exact = dict(Lambda=2.0, Nmax=1, keep=1000, keepmin=0, keepenergy=-1, T=T)
    for split_run in ("i", "f"):
        check_small_splitting(tools, work, split_run)

    def h(p, field=(0, 0, 0)):
        model = flat_band_model(dict(D=1.0, Lambda=2.0, z=1.0, bath_sites=2, epsilon_d=p["eps"], U=p["U"], Gamma=p["Gamma"]))
        return dense_hamiltonian(model, field)

    Hi, Hf = h(cq.INITIAL), h(cq.FINAL)
    root = cq.quench_case(tools, work, "exact", exact, cq.FINAL, OPTIONS)
    check_initial_replay(tools[0], root)
    compare_ed(root, Hi, Hf)
    cq.run([sys.executable, str(HERE.parent.parent / "tdnrg/diagnostics/check_run.py"), os.path.join(root, "f")], work)

    # The first shell is complete. After the cut, the added sites have zero Hamiltonian,
    # so even the transitions between different discard shells can be checked against ED.
    cut = dict(exact, Nmax=5, keep=70)
    root = cq.quench_case(tools, work, "cut", cut, cq.FINAL, OPTIONS, prepare=lambda d: cq.cut_chain(d, 1))
    assert sum(line.startswith("Kept:") and "ratio=1" not in line for line in (Path(root) / "i/log").read_text().splitlines()) >= 2
    compare_ed(root, Hi, Hf)

    # A rotated field tests complex overlaps and propagation, without any singlet operator request.
    common = cq.COMMON.format(**cut, symtype="U1", variant="MAGFIELDXYZ", ops="", band="flat", tri="old") + "options=COMPLEX\n"
    initial = dict(U=0.7, delta=0.05, Gamma=0.08, Bx=0.3, By=0, Bz=0)
    final = dict(initial, Bx=0, By=0.4, Bz=0.1)
    root = cq.direct_case(tools, work, "complex_cut", common, initial, final, OPTIONS, prepare=lambda d: cq.cut_chain(d, 1))
    model = dict(cq.INITIAL, eps=-0.3)
    compare_ed(root, h(model, (0.3, 0, 0)), h(model, (0, 0.4, 0.1)))

    # With genuine truncation (nonzero hoppings), Crooks and Jarzynski hold for the two
    # approximate complete-basis Hamiltonians. Use the independent FDM free energies.
    truncated = dict(exact, Lambda=3.0, Nmax=6, keep=30)
    forward = cq.quench_case(tools, work, "forward", truncated, cq.FINAL, OPTIONS)
    reverse = cq.quench_case(tools, work, "reverse", truncated, cq.INITIAL, OPTIONS, initial=cq.FINAL)
    w, p, times, G = results(forward)
    _, _, _, reverse_G = results(reverse)

    def free_energy(root):
        log = (Path(root) / "i/log").read_text().splitlines()
        return float(next(line.split("=")[1] for line in log if line.startswith("F_fdm=")))

    delta_F = free_energy(reverse) - free_energy(forward)
    tilted = p * np.exp((delta_F - w) / T)
    assert abs(tilted.sum() - 1) < 1e-10
    np.testing.assert_allclose(loschmidt(w, tilted, times), reverse_G.conj(), atol=1e-10, rtol=0)

    for label, shift, prepare in (("identical", 0.0, None), ("shift", -0.375, offset_final)):
        root = cq.quench_case(tools, work, label, truncated, cq.INITIAL, OPTIONS, prepare=prepare)
        w, p, times, G = results(root)
        assert p[np.abs(w - shift) > 1e-12].sum() < 1e-12
        np.testing.assert_allclose(G, np.exp(-1j * times * shift), atol=1e-11, rtol=0)


if __name__ == "__main__":
    main()
