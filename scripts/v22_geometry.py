"""Audit original support and compare map depth with count-conditioned v21 apertures."""
from pathlib import Path
import json
import numpy as np
from scripts.v22_audit import save
from scripts.v22_support import run,read,census
from scripts.v22_controls import match
from scripts.v22_states import marked
from scripts.v20_physical import basins
from ls_satsearch.data import Field
from ls_satsearch.search import CMD

def load(root,k,name):
    prev=root.parent/'candidate_completion_20261212'
    m=root/'maps'/name;meta=read(m.with_suffix('.json'))
    with np.load(m.with_suffix('.npz')) as f:h=dict(f)
    with np.load(prev/'fields'/(k+'.npz')) as z:
        f=Field(**json.loads(str(z['field'])));cfg=json.loads(str(z['config']));origin=z['centre']
    pix=meta['cell'];start=np.array([h['x'][0],h['y'][0]])*pix-f.limit
    h.update(meta=meta,f=f,cfg=cfg,start=start,pix=pix,origin=origin)
    return h

def maskdata(h,cat,key='science'):
    x,y=np.floor((cat[:,:2]-h['start'])/h['pix']).astype(int).T
    a=h[key];ok=(x>=0)&(x<a.shape[1])&(y>=0)&(y<a.shape[0])
    ok[ok]=a[y[ok],x[ok]]
    return ok
def sequence(s,lim,dm,locus,keep):
    seq=keep&(s[:,2:4]>=14).all(1)&(s[:,2:4]<=lim).all(1)
    if seq.any():seq[seq]=CMD.top_hat(s[seq,2:4],s[seq,4:6],dm,locus)
    return seq

def one(job):
    root,k,name=job;path=root/'geometry'/(name+'.json')
    if path.exists():return
    prev=root.parent/'candidate_completion_20261212';h=load(*job)
    f=h['f'];step=h['pix'];a=h['science'];meta=h['meta'];s=h['stars'];ids=h['ids']
    x,y=np.meshgrid((h['x']+.5)*step-f.limit,(h['y']+.5)*step-f.limit)
    why=h['reason'].copy()
    if meta['census']==0:
        h['census']=census().accept(*f.sky(x,y),0)
        why[(why==11)&~h['census']]=10
    assert (why[a]==0).all() or meta['frozen_without_depth']
    # Make boundary cells uniform, including the earliest pilot rasters.
    outside=(abs(x-h['origin'][0])>58-step/2+1e-8)|(abs(y-h['origin'][1])>58-step/2+1e-8)
    why[outside]=12
    p=read(prev/'physical'/(k+'.json'));ad=p.get('adopt',{})
    with np.load(prev/'inference'/p['source_grid']/(k+'.npz')) as z:
        lim=z['limits'];R=read(prev/'inference'/p['source_grid']/(k+'.json'))['radius']
        if not ad:
            grid=z['dms'];best=max(basins(grid,z['dm_weight']),key=lambda b:z['dm_weight'][b].sum())
            w=z['native_importance']*np.isin(np.searchsorted(grid,z['dm']),best);w/=w.sum()
            rr=np.unique(z['rh']);rh=rr[np.searchsorted(np.cumsum([w[z['rh']==v].sum() for v in rr]),.5)]
            ds,j=np.unique(z['delta'],axis=0,return_inverse=True)
            c=z['origin']+ds[np.bincount(j,w).argmax()]
            ad=dict(x=c[0],y=c[1],dm=p['adopt_dm'],rh_arcmin=rh,template=np.bincount(z['template'],w).argmax())
    c=np.array([ad['x'],ad['y']]);rh=ad['rh_arcmin'];env=read(prev/'environment'/(k+'.json'))
    with np.load(prev/'loci'/(k+'.npz')) as z:iso=z['locus'+str(ad['template'])]
    bad=marked(prev,k)
    seq=sequence(s,lim,ad['dm'],iso,maskdata(h,s)&np.array([tuple(i) not in bad for i in ids]))
    comparison=match(s[maskdata(h,s)],seq[maskdata(h,s)],c,rh,env['host'],a,h['depth'],h['start'],step,True)
    # Count the original extra denominator explicitly on the archived full raster.
    with np.load(prev/'fields'/(k+'.npz')) as z:old=np.unpackbits(z['area'])[:np.prod(z['shape'])].reshape(z['shape']).astype(bool)
    ax=(np.arange(len(old))+.5)*step-f.limit
    yy,xx=[np.flatnonzero(abs(ax-co)<45+max(6*rh,6.48)) for co in c[::-1]]
    u,v=np.meshgrid(ax[xx],ax[yy]);r=np.hypot(u-c[0],v-c[1]);ring=(r>=3.5*rh)&(r<=6*rh)
    avail=old[np.ix_(yy,xx)];cut=(abs(u-h['origin'][0])>=58)|(abs(v-h['origin'][1])>=58)
    exposure=avail&cut
    ww=(abs(x-c[0])<=45)&(abs(y-c[1])<=45)
    overlap=(np.hypot(x-c[0],y-c[1])<=1.5*rh)
    # A display partition is not an exposure gap.
    stats={}
    for tag,j in [('wide',ww),('core',overlap),('fit',np.hypot(x-h['origin'][0],y-h['origin'][1])<=R)]:
        stats[tag]=dict(pixels=j.sum(),reason=np.bincount(why[j],minlength=13),extra_context=(j&~a&h['display']).sum(),
                         bits={i:int(((h['bits'][j]&(1<<i))!=0).sum()) for i in range(20)})
    # The historical panel origin belongs to the private comparison record.
    origins=read(root/'comparison_origin.json')
    if name in origins:
        u0,v0=f.xy(*origins[name])
        region=(abs(x-u0)<45)&(abs(y-v0)<45)
        stats['S01']=dict(pixels=region.sum(),reason=np.bincount(why[region],minlength=13))
    a[outside]=False;h['display'][outside]=False
    np.savez_compressed(root/'geometry'/(name+'.npz'),science=a,display=h['display'],reason=why,census=h['census'])
    save(path,dict(comparison=comparison,archived_n=len(env['matched']),old_state=ad,stats=stats,legacy_core=env['core_on'],
        off_original=(ring&avail).sum()*step**2,off_spurious=(ring&exposure).sum()*step**2,pad_spurious=exposure.sum()*step**2,
        fit_extent=max(45,2.55*R),fit_spurious=(exposure&(r<max(45,2.55*R))).sum(),unexplained=int((why==11).sum())))
    print(name,len(env['matched']),len(comparison['legacy']),comparison['n'],comparison['star_rule_lost'],comparison['empty'],(why==11).sum(),flush=True)
if __name__=='__main__':run(one,'geometry')
