"""Small independent checks of the low-temperature self-energy analysis."""
import numpy as np
from numpy.testing import assert_allclose

from ifg_axes import broaden, estimate
from ifg_cthyb import bath, box_kernel, thermal_kernel
from ifg_fl import METHODS, curvature, fits, gaussian_after, pool, quasiparticles, thermal_fits, zero_kernel
from ifg_fl_ct import jackknife, paired
from ifg_lineshape import gaussian
from ifg_qp import quasiparticle_weights
from ifg_siam import BETA, EPS, GAMMA, IW


def levels():
    # Particle and hole levels and their impurity residues are known directly
    # by diagonalizing the finite renormalized resonant level.
    v, t, e = .08, np.array([.5,.25,.12,.07]), np.array([.01,-.02,0.,.03,-.01])
    for level, Z in ((0.,1.),(.002,.07),(-.004,.1)):
        hop = np.r_[v*np.sqrt(Z),t]
        f,u = np.linalg.eigh(np.diag(np.r_[level,e])+np.diag(hop,1)+np.diag(hop,-1))
        p = np.searchsorted(f,0.)
        z, eps, weights = quasiparticles((v,t,e),f[p],-f[p-1])
        assert_allclose([z,eps],[Z,level],rtol=0.,atol=2.e-13)
        assert_allclose(weights,u[0,[p,p-1]]**2,rtol=0.,atol=2.e-13)


def convolution():
    # The second orbital generates Sigma(z) = h + v^2/(z-b).
    h, v, b = .03,.02,.004
    e,u = np.linalg.eigh([[EPS+h,v],[v,b]])
    a = np.array([[1.,0.],[h,v]])@u
    weights = np.einsum("ie,je->eij",a,a).reshape(2,4)
    for width in (.0004,.005,.05):
        target = h+v*v*zero_kernel(np.array([b]),width)[0]
        assert_allclose(gaussian_after(e,weights,h,width),target,rtol=0.,atol=2.e-13)
        grid = width*np.linspace(-5.,5.,257)
        target = h+v*v*zero_kernel(b-grid,width)
        assert_allclose(gaussian(grid,width,lambda z: h+v*v/(z-b)),target,rtol=0.,atol=2.e-13)
    for alpha in (None,.2):
        assert_allclose(zero_kernel(np.array([0.]),.01,alpha),-1j*np.sqrt(np.pi)/.01,rtol=1.e-14)
    # Independent principal-value integral of the hybrid kernel about zero.
    poles = np.array([-.021,-.009,0.,.004,.012])
    x = (np.arange(4096)+.5)*.15/4096
    a = broaden(np.r_[-x[::-1],0.,x],poles,np.eye(len(poles)),.2,.01)
    pv = (a[:,:4096][:,::-1]-a[:,4097:])@(1/x)*.15/4096
    assert_allclose(zero_kernel(poles,.01,.2),pv-1j*np.pi*a[:,4096],rtol=2.e-13,atol=2.e-13)
    # Only the second pole occurs in both baths.
    baths = [(poles[i:i+2],weights,h,np.zeros((3,2,2)),[1.,0.,0.]) for i in (0,1)]
    ep,wp,*_ = pool(baths)
    f = .01j
    assert_allclose(1/(f-ep)@wp,np.mean([1/(f-r[0])@r[1] for r in baths],axis=0),atol=1.e-13)
    # Low-frequency expansion with an exactly causal test self-energy.
    # -Im Sigma ~ 2*A*w^2/L^3 and Sigma'(0)=-A/L^2.
    L,A = .01,.0002
    x,w = np.polynomial.hermite.hermgauss(48)
    w /= np.sqrt(np.pi)
    width = 1.e-7
    z = x*width
    sigma = h+A*z/(z+1j*L)**2
    g = 1/(z+h+1j*GAMMA-sigma)
    m = np.stack([g,g*sigma,g*sigma,sigma-h+g*sigma*sigma],axis=1).reshape(len(x),2,2)
    c, slope = 2*A/L**3, -A/L**2
    for method, extra in zip(METHODS,(slope*(slope-1),slope**2),strict=True):
        before = estimate(np.einsum("k,kij->ij",w,m),h,method)
        after = w@estimate(m,h,method)
        assert_allclose(-2*after.imag/width**2,c,rtol=2.e-5)
        assert_allclose(-2*before.imag/width**2,c+extra/GAMMA,rtol=2.e-5)
    # The fitted slope must be independent of a constant residual damping.
    r = np.arange(8,65,4)
    x = r**2/2
    rates = 1.e-12*(3.e5+c*x-.015*x*x)
    result = fits(np.column_stack([r,rates]),1.e-6)
    assert_allclose(result[:,2],c,rtol=1.e-12)
    assert_allclose(result[:,3],3.e5/np.pi**2,rtol=1.e-12)
    # An additional T^2*eta^2 term changes the finite-T frequency slope.
    # The extrapolation removes it even with a nonzero constant offset.
    thermal = c+.01*x
    a = np.column_stack([rates,2*rates])
    b = np.column_stack([thermal,thermal])
    slope,fit = thermal_fits(a+(np.pi*1.e-6)**2*b,a+(np.pi*3.e-6)**2*b,3.e-6)
    assert_allclose(slope,b,rtol=1.e-12)
    assert_allclose(fit[:,2:4],np.tile([c,2*c],(6,1))+.09*np.pi**2,rtol=1.e-12)
    assert_allclose(fit[:,4:6],np.tile([c,2*c],(6,1)),rtol=1.e-12)


def monte_carlo():
    assert_allclose(box_kernel(1000,65537),thermal_kernel(None,0,65537),rtol=0.,atol=1.e-15)
    # A perfectly regular CT-HYB configuration at beta=10000: 112 disjoint
    # segments of length 5, regularly spaced. The unscaled determinant underflows.
    beta = 10000
    times = (np.arange(112)*beta)//112
    diff = times[:,None]-times+5
    matrix = box_kernel(beta,beta+1)[diff%beta]*np.sign(diff)
    assert np.linalg.cond(matrix) < 2.
    _,logdet = np.linalg.slogdet(matrix)
    assert logdet < np.log(np.nextafter(0.,1.))
    with np.errstate(under="ignore"):
        assert np.linalg.det(matrix) == 0.
    assert np.isfinite(np.linalg.det(32**2*matrix)) and np.linalg.det(32**2*matrix) != 0.
    assert_allclose(np.linalg.slogdet(32**2*matrix)[1],logdet+2*len(matrix)*np.log(32.),atol=2.e-12,rtol=0.)
    for beta in (4000,10000,30000,100000):
        iw = IW*(BETA/beta)
        # Compare with direct positive- and negative-energy box integration.
        n = (32 << (beta-1).bit_length())+1
        indices = np.array([0,1,7,n//6,n//2,n-2,n-1])
        tau = indices*beta/(n-1)
        x,w = np.polynomial.legendre.leggauss(24)
        edge = np.r_[0.,2.**np.arange(-18,1)]
        s = np.diff(edge)[:,None]/2
        e = (edge[:-1,None]+s*(1+x)).ravel()
        weight = (s*w).ravel()/(1+np.exp(-beta*e))
        exact = -GAMMA/np.pi*(np.exp(-tau[:,None]*e)+np.exp(-(beta-tau[:,None])*e))@weight
        delta = box_kernel(beta,n)
        assert_allclose(delta[indices],exact,rtol=0.,atol=1.e-15)
        delta[[0,-1]] *= .5
        for z in iw[:3]:
            assert_allclose(delta@np.exp(z*np.arange(n)*beta/(n-1))*beta/(n-1),bath(None,0,z),rtol=0.,atol=2.e-9)
        c = 11000.
        sigma = .045-14*iw-1j*c*((np.pi/beta)**2+iw**2)
        assert_allclose(curvature(sigma,1/beta),c,rtol=1.e-13)
        assert_allclose(quasiparticle_weights(-sigma[:3].imag,1/beta),1/15,rtol=1.e-13)
        for offset in (-1.e-4,1.e-4):
            z = quasiparticle_weights(-sigma[:3].imag+offset,1/beta)
            assert_allclose(z,[1/(15+offset*beta/np.pi),1/15],rtol=1.e-13)
        c1,c2 = curvature(sigma-1.e-4j,1/beta)
        assert_allclose(3*c2-2*c1,c,rtol=1.e-13)
    # Compare vectorized jackknife to independent explicit omissions.
    rng = np.random.default_rng(42)
    g = 1/(iw-EPS-bath(None,0,iw)-sigma)+rng.normal(size=(10,8))*.1j
    rows = {k:np.ones(10) for k in ("n","double","spin","order","hybrid")}
    # G is purely imaginary here, so the real noise in F drives Im(F/G).
    rows.update(g=g,f=g*sigma+.003*(rng.normal(size=g.shape)+1j*rng.normal(size=g.shape)))
    j = jackknife(rows,beta)
    copies = {k:np.repeat(v,2,axis=0) for k,v in rows.items()}
    configs = [{"random_seed":30000000+i} for i in range(20)]
    together = jackknife(paired(copies,configs),beta)
    identical = jackknife(rows,beta,rows)
    for key in j:
        assert_allclose(together[key],j[key],rtol=0.,atol=0.)
        assert_allclose(identical[key],0.,rtol=0.,atol=0.)
    coarse = dict(rows,g=g+.05j)
    change = jackknife(rows,beta,coarse)
    for method in ("dyson","fg"):
        values, differences = [], []
        for omit in range(10):
            v = np.delete(g,omit,axis=0).mean(0)
            f = np.delete(rows["f"],omit,axis=0).mean(0)
            a,b = [curvature(iw-EPS-bath(None,0,iw)-1/y if method == "dyson" else f/y,1/beta) for y in (v,v+.05j)]
            values.append(a)
            differences.append(a-b)
        assert_allclose([j[method+"_C01"][1],j[method+"_C02"][1]],3*np.std(values,axis=0),rtol=1.e-10)
        assert_allclose([change[method+"_C01"][1],change[method+"_C02"][1]],3*np.std(differences,axis=0),rtol=1.e-8)


if __name__ == "__main__":
    levels()
    convolution()
    monte_carlo()
    print("Finite resonant level, convolution, quasiparticle weight, curvature, box kernel and replica checks passed.")
