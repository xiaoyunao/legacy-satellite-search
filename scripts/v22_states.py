"""Bind the native posterior, each chart and every aperture to the same sampled state."""
from pathlib import Path
import json
import numpy as np
from scripts.v20_native import keyed
from scripts.v20_inputs import read,OLD
from scripts.v20_physical import basins,physical
from scripts.v22_audit import save
from scripts.v22_support import run
from ls_satsearch.data import Field
from ls_satsearch.run import sha

def marked(prev,k):
    bad={}
    for path,key,why in [(prev/'residual'/(k+'.json'),'native_ids','Gaia parallax'),(OLD/'motion'/(k+'.json'),'excluded_ids','secure spectrum')]:
        if path.exists():bad.update({tuple(t):why for t in read(path).get(key,[])})
    return bad
def posterior(root,k,name,remove=()):
    prev=root.parent/'candidate_completion_20261212'
    ref=read(root/'refine'/(name+'.json'));path=Path(ref['path'])
    p0=read(prev/'physical'/(k+'.json'))
    with np.load(path) as a:z=dict(a)
    fit=read(path.with_suffix('.json'))
    field=prev/'fields'/(k+'.npz')
    with np.load(field) as h:
        assert np.array_equal(z['ids'],h['ids'][z['idx']])
        f=Field(**json.loads(str(h['field'])));seed=h['centre']
        models=[h[key] for key in sorted(h.files) if key.startswith('model')]
        names=[str(h[key]) for key in sorted(h.files) if key.startswith('template')]
    bad=set(marked(prev,k))|set(remove)
    excluded=np.array([tuple(i) in bad for i in z['ids']])
    pp=z['p'];corr=np.log(np.maximum(1.-pp[:,excluded],1.e-14)).sum(1).astype(float)
    pp[:,excluded]=0
    w=z['native_importance']*np.exp(corr-corr.max());w/=w.sum()
    grid=z['dms'];di=np.searchsorted(grid,z['dm'])
    den=np.bincount(di,z['native_importance'],minlength=len(grid))
    ratio=np.bincount(di,z['native_importance']*np.exp(corr),minlength=len(grid))/np.where(den>0,den,1.)
    ratio[den==0]=np.sum(z['native_importance']*np.exp(corr))/z['native_importance'].sum()
    mass=z['dm_weight']*ratio;mass/=mass.sum()
    bins=sorted(basins(grid,mass),key=lambda b:-mass[b].sum())
    rng=np.random.default_rng(keyed(name+'22'))
    out=[];vectors={};probs=[]
    def med(v,q):
        o=v.argsort();return v[o[np.searchsorted(np.cumsum(q[o]),.5)]]
    for b in bins:
        if out and mass[b].sum()<.025:continue
        q=w*np.isin(di,b)
        if not q.sum():continue
        q/=q.sum();peak=grid[b[mass[b].argmax()]]
        offsets,ix=np.unique(z['delta'],axis=0,return_inverse=True)
        dc=offsets[np.bincount(ix,weights=q).argmax()]
        tt=np.bincount(z['template'],weights=q).argmax()
        mid=med(z['rh'],q);rich=med(z['richness'],q)
        cost=abs(z['dm']-peak)/.15+abs(np.log(z['rh']/mid))+np.linalg.norm(z['delta']-dc,axis=1)/max(.2,mid)+(z['template']!=tt)*3+.6*abs(np.log(z['richness']/rich))
        j=int(np.argmin(np.where(q>0,cost,np.inf)))
        c=z['origin']+z['delta'][j];rh=z['rh'][j];ti=int(z['template'][j])
        v=pp[j];probs.append(v)
        # Each distance basin keeps its own sample of positions, SSP, richness and radius.
        sample=rng.choice(len(q),8 if name in ("Fornax","Sculptor","NGC288") else 192,p=q)
        draws,_=physical(rng,z,models,pp,sample,rng.choice([.8,.9,1.],len(sample)))
        vectors['draws'+str(len(out))]=draws
        vectors['indices'+str(len(out))]=sample
        out.append(dict(weight=mass[b].sum(),dm_peak=peak,dm_interval=[min(grid[b]),max(grid[b])],x=c[0],y=c[1],center=c,
            ra_dec=f.sky(*c),offset=np.linalg.norm(c-seed),dm=z['dm'][j],rh_arcmin=rh,integral=z['integral'][j],richness=z['richness'][j],
            draw=j,template=ti,ssp=names[ti],limits=z['limits'],depth=z['depth'],native_bg=z['bg'][j],
            low=q[z['rh']==z['rh'].min()].sum(),high=q[z['rh']==z['rh'].max()].sum(),limits_hit=mass[[0,-1]].sum(),
            ess=1/(q@q),neff=v.sum()**2/max(1e-20,v@v),sum_p=v.sum(),quantiles=np.percentile(draws,[5,16,50,84,95],axis=0)))
    assert len(out)
    return dict(native=out,prior_ancillary=p0.get('adopt'),joint_modes=[(m['dm_peak'],m['mass']) for m in p0.get('modes',[])],
        original_score=p0['score'],native_grid_score=fit['score'],refinement=ref,unrepresented=z['dm_weight'][den==0].sum(),
        fit_R=fit['radius'],hashes=[sha(field),sha(path),sha(prev/'loci'/(k+'.npz'))]),dict(ids=z['ids'],idx=z['idx'],p=probs,dms=grid,mass=mass,**vectors)
def one(job):
    root,k,name=job;dest=root/'states'/name
    if dest.with_suffix('.json').exists():return
    obj,numeric=posterior(*job)
    np.savez_compressed(dest.with_suffix('.npz'),**numeric)
    save(dest.with_suffix('.json'),obj)
    print(name,len(obj['native']),round(obj['native'][0]['rh_arcmin'],3),flush=True)
if __name__=='__main__':run(one,'states')
