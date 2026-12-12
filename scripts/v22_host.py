"""Compare native count profiles to independently fitted off-core gradients and hosts."""
import csv
from functools import lru_cache
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.spatial import cKDTree
from scripts.v21_environment import project,elliptical,galaxies
from pathlib import Path

@lru_cache(1)
def roster():return list(csv.DictReader(open('references/census_comparison/host_geometry_20261212.csv')))
def neighbors(f,c,reg,name):
    hosts=[]
    for row in roster():
        if row['name'].replace(' ','').upper()==name.upper():continue
        v=project(f,float(row['ra']),float(row['dec']));r=float(row['rhalf'])
        sep=np.linalg.norm(c-v)
        if sep>max(85,6*r):continue
        q=max(.05,1-float(row['ellipticity'] or 0));pa=float(row['position_angle'] or 0)
        rr,t=elliptical(c[None,:],v,pa,q)
        hosts.append(dict(name=row['name'],arcmin=sep,major=r,elliptical_radius=rr[0]/r,theta=t[0],pa=pa,q=q,center=v,dm=float(row['distance_modulus']) if row['distance_modulus'] else None))
    nearby=sorted(hosts,key=lambda v:v['elliptical_radius'])
    ra,dec=f.sky(*c);g=galaxies(reg)
    g=g[(abs(g['dec']-dec)<2+g['diam']/30)&(abs((g['ra']-ra+180)%360-180)*np.cos(np.deg2rad(dec))<2+g['diam']/30)]
    loc=project(f,g['ra'],g['dec']);r,_=elliptical(c[None,:],loc,g['pa'],g['ba']);s=2*r/g['diam']
    gals=[dict(name=str(g['ref_id'][j]),center=loc[j],major=g['diam'][j]/2,pa=g['pa'][j],q=g['ba'][j],elliptical_radius=s[j],arcmin=np.linalg.norm(loc[j]-c)) for j in s.argsort() if np.linalg.norm(loc[j]-c)<85+g['diam'][j]]
    return nearby,gals

def track(root,f,c):
    # Galstreams Ibata et al 2024 sky track. Ignore its placeholder distance.
    tab=np.genfromtxt(root/'Pal5.ecsv',delimiter=',',comments='#',usecols=(0,1))
    path=project(f,*tab[np.isfinite(tab).all(1)].T)
    return path[np.linalg.norm(path-c,axis=1)<120]

def profile(xy,grid,depth,cell,c,rh,host,line=None):
    # Equal-area counts on a field-aligned grid. Exclude the full adopted core
    # in fitting background. Restrict predictions to actually observed pixels.
    R=min(55,max(12,6*rh));dr=max(.1,R/65)
    edges=(np.arange(-67,67)+.5)*dr
    def hist(x,w=None):
        return np.histogram2d(*(x-c).T,bins=[edges,edges],weights=w)[0]
    area=hist(grid)*cell;good=area>0
    area=area[good];obs=hist(xy)[good]
    side=(edges[1:]+edges[:-1])/2
    points=np.stack(np.meshgrid(side,side,indexing='ij'),-1)[good]
    rr=np.linalg.norm(points,axis=1)
    rel=hist(grid,np.clip(depth-np.median(depth),-.6,.6))[good]*cell/area
    inner=rr<=1.5*rh;fit=(~inner)&(rr<=R)
    if fit.sum()<6 or not inner.any():return None
    norm=(obs[fit].sum()+.5)/area[fit].sum()
    cols=[points[:,0]/R,points[:,1]/R,rel]
    if host:
        dist=elliptical(points+c,host['center'],host['pa'],host['q'])[0]/host['major']
        cols.append(-2*np.log1p(dist**2))
    if line is not None:
        dt=cKDTree(line).query(points+c)[0]
        cols.extend(np.exp(-.5*(dt/s)**2) for s in (4,12))
    B=np.stack(cols,1);B-=np.average(B[fit],axis=0,weights=area[fit])
    X=np.column_stack((np.ones(len(B)),B))
    def fun(beta):
        eta=X[fit]@beta;mu=area[fit]*norm*np.exp(eta)
        return (mu-obs[fit]*eta).sum()+.5*(beta@beta), X[fit].T@(mu-obs[fit])+beta
    sol=minimize(fun,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B',bounds=[(-3,3)]*4+[(0,2)]*(len(cols)-3))
    if not sol.success:raise RuntimeError(sol.message)
    bg=area*norm*np.exp(X@sol.x)
    cov=np.linalg.inv((X[fit].T*bg[fit])@X[fit]+np.eye(X.shape[1]))
    kernel=area/(np.pi*rh**2)/(1+(rr/rh)**2)**2
    def amplitude(m):
        def score(u):return np.sum(kernel[inner]*(obs[inner]/(m[inner]+u*kernel[inner])-1))
        return 0. if score(0)<=0 else brentq(score,0,1+(obs[inner].sum()+1)/kernel[inner].sum())
    amp=amplitude(bg);total=bg+amp*kernel
    def uncertainty(sub):
        g=X[sub].T@bg[sub];return np.sqrt(g@cov@g)
    stat=2*(obs[inner]*np.log(total[inner]/bg[inner])-amp*kernel[inner]).sum()
    bins=np.r_[0,np.geomspace(max(.13,.35*rh),R,12)]
    def binned(v):return np.histogram(rr,bins,weights=v)[0]
    sigma=[uncertainty((rr>=i)&(rr<j)) for i,j in zip(bins,bins[1:])]
    sig_amp=1./np.sqrt(np.sum(kernel[inner]**2/total[inner]))
    # Compare a second off-core normalization and a smaller exclusion radius.
    alt=(rr>2.5*rh)&(rr<=R)
    return dict(bin_edges=bins,n=binned(obs),area=binned(area),field=binned(bg),field_error=sigma,plus=binned(total),
                plus_error=np.hypot(sigma,sig_amp*binned(kernel)),n_on=obs[inner].sum(),pred=bg[inner].sum(),pred_error=uncertainty(inner),
                flat=area[inner].sum()*norm,outer=area[inner].sum()*(obs[alt].sum()+.5)/area[alt].sum() if alt.any() else None,
                amp=amp,amp_error=sig_amp,local_delta=stat,coefs=sol.x,mask_area=area[fit].sum(),R=R)
