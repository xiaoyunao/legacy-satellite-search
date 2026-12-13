"""Present position differentials on the predeclared eleven lines of sight."""
from pathlib import Path
import sys
import numpy as np
from astropy.coordinates import SkyCoord, Galactocentric
from astropy import units as u
from scripts.v24_gravity import G
from scripts.v24_population import OUT, DATA, rows, write

LOW='002 024 031 083 103 104 108 117 118'.split()
CASES=['DR11-'+k for k in LOW+['007','115']]


def tensor(R,z,step):
    from galpy import potential as gp
    from galpy.potential.McMillan17 import McMillan17 as pot,ro,vo
    # Natural units. Cartesian at phi=0, so F_R / R is the azimuthal eigenvalue.
    x,y=R/ro,z/ro
    kw=dict(use_physical=False)
    def force(r,t):
        return np.array([gp.evaluateRforces(pot,r,t,**kw),gp.evaluatezforces(pot,r,t,**kw)])
    d=np.hypot(x,y)*step
    rr,zr=(force(x+d,y)-force(x-d,y))/(2*d)
    rz,zz=(force(x,y+d)-force(x,y-d))/(2*d)
    cross=(rz+zr)/2
    phi=force(x,y)[0]/x
    scale=(vo/(1000*ro))**2
    jac=np.array([[rr,0,cross],[0,phi,0],[cross,0,zz]])*scale
    source=-4*np.pi*gp.evaluateDensities(pot,x,y,**kw)*scale
    eigen=np.linalg.eigvalsh(jac)
    return eigen,source,(rz-zr)*scale


def spherical(T,omega2):
    return np.column_stack([-omega2,-omega2,T-omega2])


def run(tmp):
    cat=rows(OUT/'DR11_candidates.csv')
    with np.load(DATA/'joint.npz') as d:
        i=d['draws'][:,0].astype(int)
        ids=np.where(np.isin(d['names'][i],CASES))[0]
        col=lambda k:np.array([float(t[k]) for t in cat])[i[ids]]
        frame=Galactocentric(galcen_coord=SkyCoord(266.4051*u.deg,-28.936175*u.deg),
                             galcen_distance=8.2*u.kpc,z_sun=0*u.pc,roll=0*u.deg)
        coords=SkyCoord(col('ra_deg')*u.deg,col('dec_deg')*u.deg,
                        distance=d['distance_kpc'][ids]*u.kpc).transform_to(frame)
        xyz=coords.cartesian.xyz.to_value(u.kpc).T
        R=np.linalg.norm(xyz,axis=1)
        np.testing.assert_allclose(R,d['Rgc_kpc'][ids],rtol=1e-12)
        T=d['T_circ'][ids]
    with np.load(DATA/'monopole.npz') as m:
        mass=np.exp(np.interp(np.log(R),np.log(m['R_kpc']),np.log(m['Mh']+m['Mb'])))
    omega2=G*mass/(R*1000)**3
    sph=spherical(T,omega2)
    uniq,inv=np.unique(xyz,axis=0,return_inverse=True)
    ev=[];trace=[];change=[];curl=[]
    for j,(x,y,z) in enumerate(uniq):
        rr=np.hypot(x,y)
        v,s,c=tensor(rr,z,2.e-5)
        ev.append(v)
        trace.append(abs((sum(v)-s)/s))
        curl.append(abs(c/v[-1]))
        if j%max(1,len(uniq)//12)==0:
            change.append(abs(tensor(rr,z,1.e-5)[0][-1]/v[-1]-1))
    eig=np.array(ev)[inv]
    from scripts.v24_gravity import tide
    # Kepler field at two radii in pc. The density vanishes away from the point mass.
    r=np.array([10.,75000.])
    unit=G*1.e10/r**3
    circ=tide(r,1.e10,0.)
    np.testing.assert_allclose(circ/unit,3.)
    np.testing.assert_allclose(spherical(circ,unit)/unit[:,None],[[-1,-1,2]]*2)
    tests=dict(n=int(len(ids)),locations=len(uniq),max_relative_trace=float(max(trace)),
               max_relative_step=float(max(change)),max_curl_over_lambda=float(max(curl)),
               min_lambda=float(eig[:,-1].min()),median_geo=float(np.median(eig[:,-1]/sph[:,-1])),
               frame_ratio=float(np.median(sph[:,-1]/T)))
    print(tests)
    assert max(trace)<1.e-3 and max(change)<1.e-5 and max(curl)<1.e-5
    write(tmp/'tensor.json',tests)
    np.savez_compressed(tmp/'tensor.npz',rows=ids,xyz_kpc=xyz,eigen_spherical=sph,
                        eigen_axisymmetric=eig,T_circ=T,trace_error=np.array(trace)[inv])


if __name__=='__main__':
    run(Path(sys.argv[1]))
