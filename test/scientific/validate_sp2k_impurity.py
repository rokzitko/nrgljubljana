#!/usr/bin/env python3
"""Independent spin and Fock-space checks of reduced SP2K models."""

import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from validate_spin1_kondo import bath_correction, compare, expanded, run_command, run_solver, wilson_hopping


EXAMPLES = Path(__file__).resolve().parents[2] / "docs/docs/examples/sp2k"
TEMP = 0.17
EXCHANGE = bath_correction(10)  # multiplies the exchange couplings of the model files, and its square root the hoppings
MODES = ("SP2KSU2", "SP2KSZ")


def parameters(mode, settings):
    return f"""[param]
symtype={mode}
Lambda=10
z=1
discretization=Y
Nmax=1
calc0=true
dumpgroups=false
dumpannotated=10000
dumpprecision=17
dumpabs=true
dumpscaled=false
keep=10000
fixeps=1e-12
finitemats=true
mats=4
prec_xy=17
T={TEMP}
{settings}
"""


def run(args, root, tag, mode, text, settings):
    work = root / (tag + "-" + mode)
    work.mkdir()
    (work / "param").write_text(parameters(mode, settings))
    (work / "model").write_text(text)
    run_command([args.instantiate, "--sp2k-impurity", "model"], work, "init.log")
    flow, _, _ = run_solver(args.nrg, work, 2)
    return work, [expanded(block, mode) for block in flow]


def matsubara(e, u, op, odd=False):
    """Single physical component, including the zero-frequency elastic term."""
    p = np.exp(-(e-e.min())/TEMP)
    p /= p.sum()
    delta = e[:, None]-e
    w = np.abs(u.conj().T @ op @ u)**2
    if odd:
        weights = w * (p + p[:, None])
        compare(weights.sum(), 1., "canonical fermion normalization", 1e-12)
    else:
        weights = w * (p - p[:, None])
    result = []
    for n in range(4):
        iw = 1j*np.pi*TEMP*(2*n+int(odd))
        elastic = np.abs(iw-delta) < 1e-10
        value = (weights[~elastic]/(iw-delta)[~elastic]).sum()
        value -= (w*p)[elastic].sum()/TEMP
        result.append(value)
    return np.array(result)


def check_mats(work, family, name, reference):
    data = np.loadtxt(work / f"{family}_FTmats_dens_{name}-{name}.dat")
    compare(data[:, 1]+1j*data[:, 2], reference, f"{work.name}: {name} Matsubara", 2e-10)


def creation(n, i):
    result = np.zeros((2**n, 2**n))
    for state in range(2**n):
        if not state & (1 << i):
            result[state | (1 << i), state] = (-1)**(state & ((1 << i)-1)).bit_count()
    return result


def hopping(a, b):
    m = a @ b.T
    return m + m.T


def anderson(args, root, mode):
    text = (EXAMPLES / "anderson.sp").read_text()
    axial = mode == "SP2KSZ"
    settings = "ops=d I\nspecd=d-d\n" + ("specs" if axial else "spect") + "=I-I"
    work, flow = run(args, root, "anderson", mode, text, settings)
    for n, actual in enumerate(flow):
        d, down, *bath = [creation(4+2*n, i) for i in range(4+2*n)]
        identity = np.eye(len(d))
        up0, down0 = d @ d.T - identity/2, down @ down.T - identity/2
        h = 0.4*up0 @ down0 + 0.16*np.sqrt(EXCHANGE)*(hopping(d, bath[0])+hopping(down, bath[1]))
        if n:
            h += wilson_hopping(0, 10)*sum(hopping(bath[i], bath[i+2]) for i in range(2))
        e, u = np.linalg.eigh(h)
        compare(actual, e, f"{mode}: symmetric Anderson shell {n}", 2e-12)
    # The untruncated final chain supplies the whole Lehmann sum.
    fermion = matsubara(e, u, d, odd=True)
    charge = matsubara(e, u, (up0+down0)/2)
    check_mats(work, "spec", "d", fermion)
    check_mats(work, "corr" if axial else "spin", "I", charge)
    if axial:
        # The other spin component and a change of phase of the charge
        # doublet. Contract only charge <- spin; the adjoint supplies the reverse.
        phased = text.replace("tensor d 1 -1 1", "tensor d 1 -1 1 -1")
        phased = phased.replace("block d charge spin 0 -1.4142135623730951", "block d charge spin 0 (0,-1.4142135623730951)")
        phased = phased.replace("block d spin charge 0  1.4142135623730951", "block d spin charge 0 (0,-1.4142135623730951)")
        phased = phased.replace("hybridize d 0.16", """tensor forward 1 -1 1
block forward charge spin 0 -1.4142135623730951
contract forward f0 (0,0.16)""")
        other, levels = run(args, root, "phased", mode, phased, settings+"\noptions=COMPLEX\ndiag=zheevd")
        for n in range(2):
            compare(levels[n], flow[n], "phase of hybridization", 2e-12)
        check_mats(other, "spec", "d", fermion)


def cluster(args, root, mode, count):
    name, op = ("hund", "S1") if count == 2 else ("trimer", "S3")
    text = (EXAMPLES / f"{name}.sp").read_text()
    axial = mode == "SP2KSZ"
    settings = f"ops={op}\n{'specs' if axial else 'spect'}={op}-{op}"
    if count == 3:
        settings += "\noptions=COMPLEX\ndiag=zheevd"
    work, flow = run(args, root, name, mode, text, settings)
    # Cartesian spins in the uncoupled product basis.
    spins = []
    for i in range(count):
        plus = np.kron(np.kron(np.eye(2**i), [[0., 1.], [0., 0.]]), np.eye(2**(count-1-i)))
        spins.append([(plus+plus.T)/2, (plus-plus.T)/(2j), (plus @ plus.T-plus.T @ plus)/2])
    def dot(i, j):
        return sum(a @ b for a, b in zip(spins[i], spins[j]))
    h0 = -0.24*dot(0, 1) if count == 2 else 0.2*dot(0, 1)+0.12*dot(1, 2)
    vector, j = (spins[0], 0.2) if count == 2 else (spins[2], 0.23)
    for n, actual in enumerate(flow):
        up, down, *rest = [creation(2+2*n, i) for i in range(2+2*n)]
        plus = up @ down.T
        spin = [(plus+plus.T)/2, (plus-plus.T)/(2j), (up @ up.T-down @ down.T)/2]
        h = np.kron(h0, np.eye(len(up))) + EXCHANGE*j*sum(np.kron(a, b) for a, b in zip(vector, spin))
        if n:
            h += wilson_hopping(0, 10)*np.kron(np.eye(len(h0)), hopping(up, rest[0])+hopping(down, rest[1]))
        e, u = np.linalg.eigh(h)
        compare(actual, e, f"{mode}: {name} shell {n}", 2e-12)
    response = matsubara(e, u, np.kron(vector[2], np.eye(len(up))))
    check_mats(work, "corr" if axial else "spin", op, response)
    if count == 2:
        # An alternative description of the same exchange using the
        # site spin vector, nonzero only in the singly occupied sector.
        term = """site spin 2 1 0
site_block spin 0 0 0 0.8660254037844386
contract S1 spin 0.1"""
        alternate = text.replace("spin_exchange S1 0.2", term)
        other, levels = run(args, root, "spin_contract", mode, alternate, settings)
        for n in range(2):
            compare(levels[n], flow[n], "spin-vector contraction", 2e-12)
        check_mats(other, "corr" if axial else "spin", op, response)


def generator(args, root, mode):
    # Sp(2) is SU(2) isospin. The adjoint contraction has to reproduce the
    # Casimir shortcut, including the factor of two from adding its adjoint.
    base = """sp2k 1 1
sector F 0 1 1 1 0
tensor G 0 1 2
block G F F 0 0.8660254037844386
"""
    interaction = """site g 0 1 2
site_block g 1 1 0 0.8660254037844386
contract G g 0.1
"""
    settings = "ops=G\n" + ("spect" if mode == "SP2KSU2" else "specs") + "=G-G"
    _, direct = run(args, root, "casimir", mode, base+"sp_exchange 0.2\n", settings)
    _, reduced = run(args, root, "contract", mode, base+interaction, settings)
    compare(direct[0], EXCHANGE*np.array([-0.15, 0, 0, 0, 0, 0.05, 0.05, 0.05]), "isospin singlet and triplet", 1e-13)
    for a, b in zip(direct, reduced):
        compare(a, b, "generator exchange vs adjoint contraction", 1e-12)


def sp4(args, root):
    # Work in the staggered Nambu Fock basis. The fundamental completeness
    # identity is sum_A T^A (x) T^A = (swap - |J><J|)/4, J the symplectic form.
    form = np.kron([[0., 1.], [-1., 0.]], np.eye(2))
    g = [creation(4, i) for i in range(4)]
    dual = np.einsum("ij,jab->iab", form, g)
    seed = 0.05*EXCHANGE*np.block([[g[j] @ g[i].T - dual[i] @ dual[j].T for j in range(4)] for i in range(4)])
    second = np.kron(seed, np.eye(16))
    parity = np.diag([(-1)**i.bit_count() for i in range(16)])
    link = sum(np.kron(c @ parity, c.T) for c in g)
    second += wilson_hopping(0, 10)*np.kron(np.eye(4), link+link.T)
    spectra = []
    for h in (seed, second):
        bath = len(h)//4
        # Diagonalize by Nambu fermion number. Use the same partition
        # function for every block, with one fixed diagonal generator.
        charge = np.tile([i.bit_count() for i in range(bath)], 4)
        observable = np.repeat([0.5, 0., -0.5, 0.], bath)
        levels, numerator, z = [], 0, 0
        for q in np.unique(charge):
            ix = np.flatnonzero(charge == q)
            e, u = np.linalg.eigh(h[np.ix_(ix, ix)])
            levels.extend(e)
            norm = np.exp(-e/TEMP).sum()
            numerator += norm*matsubara(e, u, np.diag(observable[ix]))
            z += norm
        spectra.append(np.sort(levels))
    response = numerator/z
    for mode in MODES:
        settings = "ops=G\n" + ("spect" if mode == "SP2KSU2" else "specs") + "=G-G"
        work, flow = run(args, root, "sp4", mode, (EXAMPLES / "sp4.sp").read_text(), settings)
        for n, actual in enumerate(flow):
            compare(actual, spectra[n], f"{mode}: Sp(4) shell {n}", 2e-12)
        check_mats(work, "spin" if mode == "SP2KSU2" else "corr", "G", response)


def outer_copies(args, root):
    # The 16 of Sp(4) occurs twice in 16 x 10. For an isolated impurity
    # each normalized adjoint has <A^dag A>=1/10 per component. The
    # mixed response must vanish, even after recoupling both Wilson sites.
    text = """sp2k 1 2
sector F 0 1 1 1 1 0
tensor A 0 1 2 0
tensor B 0 1 2 0
block A F F 0 1
block B F F 1 1
"""
    settings = "ops=A B\nspect=A-A B-B A-B\nh5raw=true\nh5all=true\nh5ops=true"
    work, _ = run(args, root, "copies", "SP2KSU2", text, settings)
    for names in ("A-A", "B-B", "A-B"):
        data = np.loadtxt(work / f"spin_FTmats_dens_{names}.dat")
        expected = 0. if names == "A-B" else -1/(10*TEMP)
        compare(data[:, 1]+1j*data[:, 2], [expected, 0., 0., 0.], names, 2e-11)
    listing = subprocess.check_output(["h5dump", "-n", work / "raw.h5"], text=True)
    for shell in range(2):
        for op in ("A", "B"):
            path = f"/{shell}/tensor/{op}/"
            for suffix in ("labels", "0/", "1/"):
                assert path+suffix in listing, path+suffix


def independent_grades(args, root):
    # A decoupled spinless fermion changes parity but not the Sp centre.
    # A spin octupole acts identically in its two charge sectors.
    text = """sp2k 1 1
sector empty 3  1 0 1 0
sector full  3 -1 0 1 0.26
tensor c 0 -1 0
block c full empty 0 1
tensor O 6 1 0
block O empty empty 0 1
block O full full 0 1
"""
    settings = "ops=c O\nspecd=c-c\nspect=O-O"
    work, _ = run(args, root, "grading", "SP2KSU2", text, settings)
    omega = np.pi*TEMP*(2*np.arange(4)+1)
    check_mats(work, "spec", "c", 1/(1j*omega-0.26))
    check_mats(work, "spin", "O", [-1/(7*TEMP), 0., 0., 0.])


def ordered_products(args, root):
    # Two odd matrices. AB and BA are different occupation projectors;
    # no extra string, exchange sign or adjoint is implicit in a product.
    text = """sp2k 1 1
sector a 0  1 0 1 0
sector b 0 -1 0 1 0.26
tensor A 0 -1 0
tensor B 0 -1 0
block A a b 0 (0,1)
block B b a 0 (0,-1)
product AB A B 0 0 0 (0,1)
product BA B A 0 0 0 (0,1)
"""
    settings = "ops=AB BA\nspect=AB-AB BA-BA AB-BA\noptions=COMPLEX\ndiag=zheevd"
    work, _ = run(args, root, "ordered", "SP2KSU2", text, settings)
    p = 1/(1+np.exp(-0.26/TEMP))
    for name, prob in (("AB", p), ("BA", 1-p)):
        check_mats(work, "spin", name, [-prob/TEMP, 0., 0., 0.])
    data = np.loadtxt(work / "spin_FTmats_dens_AB-BA.dat")
    compare(data[:, 1]+1j*data[:, 2], np.zeros(4), "orthogonal products", 2e-11)

    # The spinor coupled from S and f0 must have the same phase and
    # normalization as [H_K, f0^dagger], also in a mixed response.
    text = f"""sp2k 1 1
sector i 2 1 0 1 0
spin_exchange total 0.4
tensor S 2 1 0
block S i i 0 1.4142135623730951
product F S f0 1 1 0 {-0.34641016151377546*EXCHANGE}
"""
    settings = "ops=F T_imp\nspecd=F-F F-T_imp T_imp-T_imp"
    work, _ = run(args, root, "spinor", "SP2KSU2", text, settings)
    reference = np.loadtxt(work / "spec_FTmats_dens_T_imp-T_imp.dat")
    assert np.linalg.norm(reference[:, 1:]) > 0.01
    for pair in ("F-F", "F-T_imp"):
        compare(np.loadtxt(work / f"spec_FTmats_dens_{pair}.dat"), reference, pair, 2e-11)


def malformed(args, root):
    work = root / "malformed"
    work.mkdir()
    (work / "param").write_text(parameters("SP2KSU2", ""))
    base = "sp2k 1 1\nsector a 1 1 0 1 0\n"
    for extra, message in [
        ("sector a 1 1 0 1 0", "duplicate sector"),
        ("sector b 0 1 -1 1 0", "Dynkin"),
        ("sector b 1 1 0 2 0 1 0 0", "Hermitian"),
        ("sector b 1 1 0 2 0 (0,1) (0,-1) 0", "COMPLEX"),
        ("sector b 1 1 0 2 0 1 2", "matrix entries"),
        ("tensor X 2 1 0\nblock X a a 1 1", "Forbidden symplectic"),
        ("tensor X 2 -1 0\nblock X a a 0 1", "grading"),
        ("tensor X 0 1 2\nblock X a a 0 1", "Forbidden symplectic"),
        ("tensor X 2 1 0\ncontract X f0 1", "Mismatched"),
        ("product X f0 X 0 2 0 1", "Unknown operand"),
        ("product X f0 f0 1 2 0 1", "Forbidden spin"),
        ("product X f0 f0 0 2 1 1", "Forbidden symplectic coupling"),
        ("product X f0 f0 0 2 0 (0,1)", "COMPLEX"),
        ("tensor X 2 1 0\nblock X a a 0 1\nblock X a a 0 2", "Duplicate reduced"),
        ("tensor X 2 1 0\nsite Y 2 1 0\nsite_block Y 0 2 0 1", "site degree"),
        ("spin_exchange total 0.1 0.2", "jz=jperp"),
        ("sp_exchange 0.2 trailing", "Unexpected field"),
    ]:
        (work / "model").write_text(base+extra+"\n")
        (work / "data").write_text("previous data")
        result = subprocess.run([args.instantiate, "--sp2k-impurity", "model"], cwd=work, text=True, capture_output=True)
        if not result.returncode or message not in result.stderr:
            raise AssertionError(f"expected {message}: {result.stdout}\n{result.stderr}")
        assert not (work / "data").exists()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--instantiate", type=Path, required=True)
    parser.add_argument("--nrg", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for mode in MODES:
            cluster(args, root, mode, 2)
            cluster(args, root, mode, 3)
            anderson(args, root, mode)
            generator(args, root, mode)
        sp4(args, root)
        outer_copies(args, root)
        independent_grades(args, root)
        ordered_products(args, root)
        malformed(args, root)


if __name__ == "__main__":
    main()
