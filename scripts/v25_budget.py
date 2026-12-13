"""Conditional compound Poisson populations on frozen joint photometric draws."""
import sys
from pathlib import Path
import numpy as np
from scipy.special import ndtr, ndtri
from scripts.v24_population import DATA, OUT, rows, table, digest, write
from scripts.v25_tensor import CASES, G

NEW=OUT.parent/'stellar_mass_budget_20261213'
B=NEW/'data'/'budget'
IFMR='8a18d0bdfd096d544653d3b3cf4f9dc74c2a8cd02af201119d7dc227d9fc02ee'
SEEDS=(20261213,17291213)
REPS=8
TYPES=['WD','NS','BH']
MODELS=['living','WD_co','WD_inside','all_co','all_inside']
FORCES=['circular','spherical','axisymmetric']


def remnants(m,z):
    """SPISEA IFMR_Spera15 low-Z branch only. Check against pinned code below."""
    assert z in (.0001,.0002)
    c=-2+34.535*(1/(1+10**((46.89-m)*.02199))+1/(1+10**((113.8-m)*.02602)))
    p=-2.333+.1559*c+.2700*c**2
    f=(1.911-647.6*z)*c+11.67+2300*z
    rem=np.where(m<7,.109*m+.394,np.where(c<5,np.maximum(1.27,p),np.where(c<=10,p,np.minimum(p,f))))
    return rem,np.searchsorted([1.4,3.0],rem)


def template(path,ref):
    with np.load(path) as f:
        m,w,y,act=(f[k] for k in ('ini','weight','integral','act'))
        assert 'Chabrier (2001) lognormal' in str(f['meta']) and f['phase'].max()<=8
        assert m.max()==m[-1] and np.all(m-act>=-5.1e-5)
        sha=str(f['sha'])
        z=.0002 if '0.00020' in str(f['meta']) else .0001
    # Normalize the same IMF2 by the full tabulated cumulative difference.
    cdf=ndtr((np.log10(m)+1)/.627)
    amp=(y[-1]-y[0])/(cdf[-1]-cdf[0])
    err=max(abs(y-y[0]-amp*(cdf-cdf[0])))
    assert err<.0002
    lo,hi=cdf[-1],ndtr(3/.627)
    grid=10**(.627*ndtri(np.linspace(lo,hi,262145))-1)
    grid[0]=m[-1]
    m0=(grid[1:]+grid[:-1])*.5
    final,typ=remnants(m0,z)
    if ref:
        code=ref.generate_death_mass(m0,np.full(len(m0),np.log10(z)+1.85387))
        np.testing.assert_allclose(code[0],final,rtol=1.e-12)
        np.testing.assert_array_equal(code[1],typ+101)
    assert ((final>0)&(final<m0)).all()
    # Integrate moments over equal probability intervals. Draws below use continuous masses.
    rate=amp*(hi-lo)/w.sum()
    dead=rate*m0.mean()
    mass=w@m/w.sum()+dead
    info=dict(label=path.stem,sha256=sha,Z=z,m_min=m.min(),live_end=m[-1],W=w.sum(),
              amplitude=amp,cdf_error=err,dead_per_live=rate,initial_per_live=mass,
              n_live=1/mass,initial_live=(w@m/w.sum())/mass,current_live=(w@act/w.sum())/mass,
              initial_dead=dead/mass)
    for j,t in enumerate(TYPES):
        take=typ==j
        info['n_'+t]=rate*take.mean()/mass
        info['mass_'+t]=rate*final[take].sum()/len(m0)/mass
    info['loss']=1-info['current_live']-sum(info['mass_'+t] for t in TYPES)
    return (z,rate,lo,hi),info


def sample(tmp,d,idx,cache,seed):
    n=len(idx)
    keys=d['draws'][idx,:3].astype(int)
    norm=np.empty((n,5))
    for i,j in np.unique(keys[:,:2],axis=0):
        name=d['names'][i]
        sub=(keys[:,0]==i)&(keys[:,1]==j)
        wh=idx[sub]
        with np.load(tmp/'norm'/(name+'.npz')) as f:
            np.testing.assert_array_equal(keys[sub,2],np.arange(192))
            np.testing.assert_array_equal(d['template'][wh],f['labels'][f[f't{j}']])
            np.testing.assert_array_equal(d['retention'][wh],f[f'c{j}'])
            norm[sub]=f[f'N{j}']
    np.testing.assert_array_equal(norm[:,0],d['N_living'][idx])
    np.testing.assert_allclose(norm[:,1],norm[:,3]/(d['retention'][idx]*norm[:,4]),rtol=2e-14)
    counts=np.zeros((n,REPS,3),int)
    mass=np.zeros_like(counts,float)
    initial=np.zeros((n,REPS))
    ids=[int(name[-3:]) for name in d['names']]
    for l,(i,j,k) in enumerate(keys):
        rng=np.random.default_rng([seed,ids[i],int(j),int(k)])
        z,rate,lo,hi=cache[d['template'][idx[l]]]
        num=rng.poisson(rate*norm[l,1],REPS)
        a=rng.uniform(lo,hi,num.sum())
        m=10**(.627*ndtri(a)-1)
        final,typ=remnants(m,z)
        r=np.repeat(np.arange(REPS),num)
        bins=3*r+typ
        counts[l]=np.bincount(bins,minlength=3*REPS).reshape(REPS,3)
        mass[l]=np.bincount(bins,weights=final,minlength=3*REPS).reshape(REPS,3)
        initial[l]=np.bincount(r,weights=m,minlength=REPS)
    lost_dead=initial-mass.sum(2)
    lost_live=norm[:,2]-d['living_mass_msun'][idx]
    assert (lost_dead>=0).all() and (lost_live>=-5.1e-5*norm[:,0]).all()
    np.testing.assert_allclose(norm[:,2,None]+initial,
                               (d['living_mass_msun'][idx]+lost_live)[:,None]+mass.sum(2)+lost_dead)
    return dict(norm=norm,counts=counts,formed=mass,initial_dead=initial,lost_live=lost_live,
                lost_dead=lost_dead,rows=idx)


def quantities(tmp,d,s):
    idx=s['rows']
    live=d['living_mass_msun'][idx,None]/2
    h=d['rh_pc'][idx]/np.sqrt(2**(2/3)-1)
    np.testing.assert_allclose(h,d['half3_pc'][idx])
    req=np.full((len(idx),3),np.nan)
    req[:,0]=d['T_circ'][idx]*h**3/G
    with np.load(tmp/'tensor.npz') as f:
        j=np.searchsorted(idx,f['rows'])
        np.testing.assert_array_equal(idx[j],f['rows'])
        for k,key in enumerate(FORCES[1:],1):
            eigen=f['eigen_'+key].max(1)
            req[j,k]=eigen*h[j]**3/G
    valid=d['valid_force'][idx]
    np.testing.assert_allclose(live[valid,0]/req[valid,0],d['Rrho_circ'][idx][valid])
    wd=s['formed'][:,:,0]
    all_rem=s['formed'].sum(2)
    available=np.stack([np.broadcast_to(live,wd.shape),live+.5*wd,live+wd,live+.5*all_rem,live+all_rem],2)
    return req,available


def case_probs(d,idx,req,av):
    probs={}
    x=d['draws'][idx]
    for name in CASES:
        sub=(d['names'][x[:,0].astype(int)]==name)
        for tag in ['mixture','native','principal',*np.unique(x[sub,1]).astype(int)]:
            w=d[tag][idx][sub] if isinstance(tag,str) else (x[sub,1]==tag)*1.
            for j,force in enumerate(FORCES):
                r=req[sub,j]
                assert (r>0).all()
                for k,model in enumerate(MODELS):
                    probs[name,str(tag),force,model]=float(np.average((av[sub,:,k]>=r[:,None]).mean(1),weights=w))
    return probs


def run(tmp,pilot):
    with np.load(DATA/'joint.npz') as f:
        d=dict(f)
    sel=np.isin(d['names'][d['draws'][:,0].astype(int)],CASES)
    idx=np.flatnonzero(sel) if pilot else np.arange(len(sel))
    ref=None
    if (tmp/'ifmr.py').exists():
        assert digest(tmp/'ifmr.py')==IFMR
        sys.path.insert(0,str(tmp))
        import ifmr
        ref=ifmr.IFMR_Spera15(seed=1)
    cache={}; data=[]
    for label in np.unique(d['template'][idx]):
        cache[label],info=template(tmp/(label+'.npz'),ref)
        data.append(info)
        print(label,info['Z'],info['dead_per_live'],info['loss'],flush=True)
    s=sample(tmp,d,idx,cache,SEEDS[0])
    req,av=quantities(tmp,d,s)
    p=case_probs(d,idx,req,av)
    if pilot:
        s2=sample(tmp,d,idx,cache,SEEDS[1])
        p2=case_probs(d,idx,*quantities(tmp,d,s2))
        checks=[dict(zip(['name','weight','force','model'],k),first=p[k],second=p2[k],
                     abs_diff=abs(p[k]-p2[k])) for k in p]
        print(max(checks,key=lambda x:x['abs_diff']))
        assert max(x['abs_diff'] for x in checks)<.02
        table(tmp/'seed_check.csv',checks)
    else:
        B.mkdir(parents=True,exist_ok=True)
        for r in rows(tmp/'seed_check.csv'):
            assert float(r['first'])==p[tuple(r[k] for k in ('name','weight','force','model'))]
        table(B/'templates.csv',data)
        np.savez_compressed(B/'budget.npz',**s,required=req,available=av,forces=FORCES,models=MODELS)


if __name__=='__main__':
    run(Path(sys.argv[1]),sys.argv[2]=='pilot')
