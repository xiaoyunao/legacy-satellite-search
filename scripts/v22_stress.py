"""Fixed-state amplitude refits and explicit selection/area companions."""
import numpy as np
import json,sys
from pathlib import Path
from scipy.optimize import brentq
from scripts.v22_audit import save
from scripts.v22_support import jobs,run,read

def strength(p,state,keep):
    # p_i=Ns_i/(Ns_i+b_i), recover s_i/b_i. Weighted deletion does not
    # change geometric support. This is conditional, without a discovery trials factor.
    x=p[keep].astype(float)
    x=x/np.maximum(1-x,1.e-7)/state['richness'];A=state['integral']
    n=brentq(lambda r:(x/(1+r*x)).sum()-A,0,1+len(x)/A) if x.sum()>A else 0.
    return [n,2*(np.log1p(n*x).sum()-A*n)]

def one(job):
    root,k,name=job;dest=root/'stress'/(name+'.json')
    if dest.exists():return
    path=root/'evidence'/(name+'.json')
    if not path.exists():return
    ev=read(path);out=[]
    with np.load(path.with_suffix('.npz')) as z:
        pflag=(z['flags']&1)>0
        stress=z['problem']|(~z['quality']&z['tested'])|pflag|~z['isolated']
        for i,t in enumerate(ev['state']['native']):
            p=z['p'+str(i)];good=np.ones(len(p),bool)
            rank=np.argsort(-p);rm=good.copy();rm[rank[:3]]=False
            m=ev['measurements'][i]
            out.append(dict(full=strength(p,t,good),no_suspect=strength(p,t,~stress),
                top_three_ids=z['ids'][rank[:3]],drop3=strength(p,t,rm),
                flags_available=(z['flags']>=0).sum(),masks={b:p[(z['masks']&(1<<b))>0].sum() for b in (12,13,17,18)}))
        if name in ('DR11-021','DR11-022'):
            save(root/(name+'-pair.json'),dict(core=z['core0'],id=z['ids'],p=z['p0']))
    if name.startswith('DR11-'):
        p=root.parent/'candidate_completion_20261212'
        with np.load(p/'fields'/(k+'.npz')) as a:
            cfg=json.loads(str(a['config']))
        path=p/'package/atlas'/(name+'-wide-values.npz')
        with np.load(path) as z:
            a=z['nominal_z'];v=z['stars_density']
            out[0].update(old_blank=(~np.isfinite(v)).mean(),old_contrast_blank=(~np.isfinite(a)).mean(),
                old_red=(a>=4).mean(),old_saturated=(abs(a)>=4).mean(),cuts={q:cfg[q] for q in ('g_max','r_max','min_snr','reject_maskbits')})
    save(dest,out)
if __name__=='__main__':run(one,'stress')
