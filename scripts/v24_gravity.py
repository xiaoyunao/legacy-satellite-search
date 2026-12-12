"""pc, km/s, solar masses, Myr. McMillan (2017) best-fit density monopole."""
import numpy as np
from astropy import constants, units as u
from scipy.integrate import cumulative_trapezoid, quad
from scipy.special import roots_legendre

G=constants.G.to_value(u.pc*(u.km/u.s)**2/u.Msun)
TIME=(u.pc/(u.km/u.s)).to(u.Myr)
FACTOR=(2**(2/3)-1)**-.5


def galactocentric(ra,dec,d):
    a,b=np.deg2rad(ra-266.4051),np.deg2rad(dec)
    c=np.deg2rad(-28.936175)
    cospsi=np.sin(b)*np.sin(c)+np.cos(b)*np.cos(c)*np.cos(a)
    return np.sqrt(d*d+8.2**2-16.4*d*cospsi)


def tide(r,m,rho):
    return G*(3*m/r**3-4*np.pi*rho)


def monopole(n=4096,order=192):
    # Average the density in mu=|cos(theta)|, then integrate spheres.
    # Parameters as in galpy McMillan17, disk lengths converted to pc.
    r=np.geomspace(.01,600000,n)
    mu,w=roots_legendre(order)
    mu=(mu+1)/2
    R=r[:,None]*np.sqrt(1-mu**2)
    z=r[:,None]*mu
    b=np.hypot(R,z/.5)
    rho=98.4*np.exp(-(b/2100)**2)/(1+b/75)**1.8
    for s,h,l in [(896,300,2500),(183,900,3020)]:
        rho+=s/(2*h)*np.exp(-R/l-z/h)
    for s,h,l,hole in [(53.1,85,7000,4000),(2180,45,1500,12000)]:
        e=np.exp(-z/h)
        rho+=s/h*np.exp(-hole/R-R/l)*e/(1+e)**2
    rb=rho@(w/2)
    mb=cumulative_trapezoid(4*np.pi*r*r*rb,r,initial=0.)
    x=r/19600
    mh=4*np.pi*.00854*19600**3*(np.log1p(x)-x/(1+x))
    rh=.00854/(x*(1+x)**2)
    return dict(R_kpc=r/1000,Mb=mb,Mh=mh,Tb=tide(r,mb,rb),Th=tide(r,mh,rh))


def field(g,R,h=1.):
    assert R.min()>=1 and R.max()<=600
    return np.exp(np.interp(np.log(R),np.log(g['R_kpc']),np.log(g['Tb']+h*g['Th'])))


def gravity(g,R,a,m,N,age):
    h=a*FACTOR
    M=np.where(m>0,m,np.nan)
    dyn=TIME*np.sqrt(h**3/(G*M))
    def relax(gamma):
        take=gamma*N>1
        val=np.full(len(m),np.nan)
        val[take]=.138*N[take]/np.log(gamma*N[take])*dyn[take]/1000
        return val
    tau=relax(.11)
    rho=3*M/(8*np.pi*h**3)
    T=field(g,R)
    positive=np.where(T>0,T,np.nan)
    J=np.cbrt(G*M/positive)
    L=np.sqrt(np.where(J>a,J**2-a**2,np.nan))
    tidal=3*positive/(4*np.pi*G)
    ratio=rho/tidal
    ok=np.isfinite(L)
    np.testing.assert_allclose(G*M[ok]/(L[ok]**2+a[ok]**2)**1.5,T[ok],rtol=1e-10)
    np.testing.assert_allclose(ratio,.5*(J/h)**3)
    assert np.array_equal(L>h,ratio>1)
    return dict(Rgc_kpc=R,half3_pc=h,N_living=N,age_Gyr=age,rho_living=rho,dyn_Myr=dyn,
                trh_Gyr=tau,trh_age=tau/age,trh_dyn=tau*1000/dyn,trh_alt_Gyr=relax(.4),
                T_circ=T,rho_tide_circ=tidal,Rrho_circ=ratio,rJ_circ_pc=J,fJ_circ=h/J,
                rL_circ_pc=L,fL_circ=h/L,eta_required=1/ratio,
                Rrho_light_halo=ratio*T/field(g,R,.9),Rrho_heavy_halo=ratio*T/field(g,R,1.1),
                sigma_global_kms=np.sqrt(np.pi*G*M/(32*a)))


def validate(g):
    for slope in [0,1]:
        assert np.isclose(tide(1,1,slope/(4*np.pi))/G,3-slope)
    assert np.isclose(FACTOR**3/(1+FACTOR**2)**1.5,.5)
    assert np.isclose(np.sqrt(1-1.e-12),1)
    # Isotropic Jeans solution, luminosity-weighted over the entire sphere.
    sig=quad(lambda x:3*x*x/(1+x*x)**3/6,0,np.inf)[0]
    assert np.isclose(sig,np.pi/32)
    assert abs(TIME-.977792)<1e-6 and abs(G-.004301)<1e-6
    r=np.geomspace(1,500,500)
    err=float(np.max(abs(field(g,r)/field(monopole(8192,320),r)-1)))
    assert err<.0002
    return dict(max_force_change=err,M50_Msun=float(np.interp(50,g['R_kpc'],g['Mh']+g['Mb'])),
                G=float(G),pc_per_kms_Myr=float(TIME),jeans_factor=sig)


if __name__=='__main__':
    print(validate(monopole()))
