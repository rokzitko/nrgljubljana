"""Check positive-frequency IFG weight independently of real-axis pole extraction."""
import argparse
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

from fdm_benchmark import save
from fdm_runs import cases
from ifg import PAIRS, bins
from validate_ifg import ifg, projected_chain, resolvent


def contour(e, w):
    """Sum IFG residues in (0.01, 0.05) using the residue theorem and reflection."""
    use = (w != 0.).any(axis=(1,2))
    e, w = e[use], w[use].reshape(-1,4).astype(complex)
    previous = None
    for n in (128,256,512,1024,2048,4096):
        # Midpoints on the upper semicircle. The constant Hartree term integrates to zero.
        r = .02*np.exp(1j*np.pi*(np.arange(n)+.5)/n)
        m = np.vstack([1/(.03+t[:,None]-e) @ w for t in np.split(r,n//16)])
        mass = (r*ifg(0.,m.reshape(-1,2,2))).real.mean()
        if previous is not None and abs(mass-previous) < 1.e-13:
            assert mass >= -1.e-13
            return mass
        previous = mass
    raise ArithmeticError("Unresolved IFG weight at a window edge")


def extract(cli, path, source, iw, expected, mass):
    p = subprocess.run([cli,"--order","discrete-per-z","--save-poles","--diagnostics",source],
                       cwd=path, text=True, capture_output=True)
    (path/"nrg-selfenergy.log").write_text(p.stdout+p.stderr)
    if p.returncode:
        for token,status in (("spectral residue at energy","residue"),("Interlacing root did not converge","root")):
            if token in p.stderr:
                return status,-1.,-1.,-1.
        p.check_returncode()
    poles = np.loadtxt(path/"poles.dat")
    e,w = poles[poles[:,1]==1,2:4].T
    assert w.min() >= 0. and np.all(poles[:,4] == 0.)
    np.testing.assert_allclose(1/(iw[:,None]-e) @ w,expected,rtol=0.,atol=2.e-12)
    use = (.01 < e)&(e < .05)
    np.testing.assert_allclose(w[use].sum(),mass,rtol=0.,atol=2.e-13)
    if not use.any():
        return "ok",0.,0.,0.
    i = np.argmax(w[use])
    return "ok",w[use].sum(),e[use][i],w[use][i]


def measure(work, scratch, cli, c):
    src = c.path(work)/"sqrt"
    assert (src/"DONE").is_file()
    a,b,_,_,_,x,contract = projected_chain(src,c.keep,c.T,c.U,c.eps)
    u,s,_ = np.linalg.svd(x,full_matrices=False)
    proj = contour(a,b)
    shell = contour(*contract((u*s)@u.T,True))
    if c.keep == 10000:
        assert abs(proj) < 1.e-13 and abs(shell) < 1.e-13
    if c.keep == 7 and c.z == .5:
        assert abs(proj) < 1.e-13
        np.testing.assert_allclose(shell,.0046972128,rtol=0.,atol=1.e-10)

    tables = np.array([bins(src,"FDM",pair) for pair in PAIRS])
    e = tables[0,:,0]
    assert np.all(tables[:,:,0] == e)
    w = tables[:,:,1].T.reshape(-1,2,2)
    mass = contour(e,w)
    iw = 1j*np.pi*c.T*(2*np.arange(8)+1)
    expected = ifg(0.,resolvent(e,w,iw))
    path = c.path(scratch)
    path.mkdir(parents=True)
    status,total,pole,residue = extract(cli,path,src,iw,expected,mass)

    # Underflow control on a copy: remove a whole matrix if any entry is subnormal.
    # Keep the original CLI status and compare both outputs with the original bins.
    values = abs(tables[:,:,1])
    sub = ((values > 0.) & (values < np.finfo(float).tiny)).any(axis=0)
    control = path/"control"
    control.mkdir()
    shutil.copyfile(src/"customfdm",control/"customfdm")
    tables[:,sub,1] = 0.
    for pair,table in zip(PAIRS,tables,strict=True):
        table.tofile(control/f"spec_FDM_dens_{pair}.bin")
    check,filtered,_,_ = extract(cli,control,control,iw,expected,mass)
    assert check == "ok" and (status == "ok" or sub.any()), path
    h = b[:,0,1].sum()
    return dict(z=c.z,keep=c.keep,S1=h*(c.U-h),projected=proj,shell=shell,binned=mass,
                status=status,cli_sum=total,cli_pole=pole,cli_residue=residue,
                subnormal_bins=sub.sum(),removed=values[:,sub].sum(),control_sum=filtered)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work","out","cli"):
        parser.add_argument(name,type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    scratch = Path(tempfile.mkdtemp(dir=args.work.resolve(),prefix="pole-check-"))
    print("CLI logs and controls:",scratch,flush=True)
    rows = [measure(args.work.resolve(),scratch,args.cli.resolve(),c) for c in cases("short")
            if c.bath=="siam" and c.T==.001]
    save(args.out/"ifg-poles.dat",rows)
