"""Local masked profile likelihood for fixed published/truth and free photometric hypotheses."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import csv,json,sys
import numpy as np
from scipy.special import logsumexp, ndtr
from scripts.v20_native import flat_pdf,density,log_likelihood_grid,keyed
from scripts.v20_physical import interval
from scripts.v20_inputs import read,write_json
from scripts.v21_catalog import previous
from ls_satsearch.data import Field

def gridfit(stars,area,field,seed,center,dm,model,limit,depth,ring,span,fine,aperture=6.):
    xy=stars[:,:2]-seed
    d=np.linalg.norm(xy,axis=1)
    mag=(stars[:,2:4]>=14).all(1)&(stars[:,2:4]<=limit).all(1)
    R=aperture; on=mag&(d<=R);off=mag&(d>=ring[0])&(d<ring[1])
    if off.sum()<8 or not on.any():return None
    g=(np.arange(len(area))+.5)*2*field.limit/len(area)-field.limit
    ii=np.flatnonzero(abs(g-seed[0])<ring[1]+1);jj=np.flatnonzero(abs(g-seed[1])<ring[1]+1)
    rr=np.hypot(g[ii][None,:]-seed[0],g[jj][:,None]-seed[1]);pixel=2*field.limit/len(area)
    aoff=(area[np.ix_(jj,ii)]&(rr>=ring[0])&(rr<ring[1])).sum()*pixel**2
    if aoff<=0:return None
    edges=[np.arange(13.95,x+.105,.1) for x in limit];obs=stars[on,2:4];idx=(obs-13.95)/.1-.5
    bg=flat_pdf(stars[off,2:4],edges,sigma=(1.7,1.7))+.5/np.prod([len(e)-1 for e in edges])
    pr=model[:,:2]+dm; w=model[:,2]/model[:,2].sum()
    sn=5*10**np.clip(.4*(depth-pr),-20,20)
    det=ndtr(sn-5).prod(1); err=np.maximum(.05,1.085736/np.maximum(sn,1e-20))
    prob=((ndtr((limit-pr)/err)-ndtr((14-pr)/err)).prod(1)*det)
    sig=flat_pdf(pr,edges,weights=w*det,sigma=(1.1,1.1))+1e-14
    ratio=density(sig/sig.sum(),idx)/(density(bg/bg.sum(),idx)*(off.sum()+.5)/aoff)
    # Integrate each Plummer profile over the observed mask using radial CDF quantiles.
    u=(np.arange(96)+.5)/96; polar=(np.arange(96)+.5)*2*np.pi/96
    disk=(np.sqrt(u/(1-u))[:,None,None]*np.stack([np.cos(polar),np.sin(polar)],axis=-1)[None,:,:]).reshape(-1,2)
    radii=np.geomspace(.035,max(4.,R*2/3),49 if fine else 25)
    # Both center grids use uniform weights in the same square domain.
    nn=(5 if fine else 3) if span else 1; ax=((np.arange(nn)+.5)/nn*2-1)*span
    centers=np.stack(np.meshgrid(ax,ax),axis=-1).reshape(-1,2)+center
    rich=np.geomspace(.05,max(80,on.sum()*1.3),36)
    vals=[];ints=[]
    for c in centers:
        d2=((stars[on,:2]-c)**2).sum(1)
        spatial=1/(np.pi*radii[:,None]**2*(1+d2/radii[:,None]**2)**2)
        sample=c+radii[:,None,None]*disk
        pix=np.floor((sample+field.limit)/pixel).astype(int)
        good=(pix>=0).all(2)&(pix<len(area)).all(2)&(np.linalg.norm(sample-seed,axis=2)<=R)
        pix=pix.clip(0,len(area)-1);integral=(good&area[pix[:,:,1],pix[:,:,0]]).mean(1)
        vals.append(log_likelihood_grid(spatial*ratio,integral,rich,0.));ints.append(integral)
    vals=np.asarray(vals);weights=np.exp(vals-logsumexp(vals)).ravel()
    center_i,rad_i,rich_i=np.unravel_index(vals.argmax(),vals.shape)
    rng=np.random.default_rng(keyed(str(tuple(seed))+str(dm)))
    ci,ri,ni=np.unravel_index(rng.choice(len(weights),384,p=weights),vals.shape)
    rdraw=radii[ri]; light=[];expm=[]; outer=[];inner=[]
    # Split stochastic luminosity into observed members and unobserved SSP light at this distance.
    for c,i,n in zip(ci,ri,ni):
        dist=np.linalg.norm(stars[on,:2]-centers[c],axis=1)
        odds=ratio*rich[n]/(np.pi*radii[i]**2*(1+(dist/radii[i])**2)**2)
        mem=odds/(1+odds);expm.append(mem.sum());outer.append(mem[dist>2].sum());inner.append(mem[dist<=2].sum())
        selected=rng.random(len(mem))<mem
        absolute=obs[selected]-dm
        flux=np.sum(10**(-.4*(absolute[:,0]-.5784*(absolute[:,0]-absolute[:,1])-.0038)))
        nj=rng.poisson(rich[n]/max(1e-10,w@prob)*w*(1-prob*ints[c][i]))
        flux+=nj@model[:,3];light.append(-2.5*np.log10(max(flux,1e-15)))
    return dict(dm=dm,radius_arcmin=interval(rdraw),rh_pc=interval(rdraw*10**((dm-10)/5)*np.pi/10.8),MV=interval(light),
                edge=float(np.mean((ri==0)|(ri==len(radii)-1))),lower_edge=float(np.mean(ri==0)),upper_edge=float(np.mean(ri==len(radii)-1)),radius_pc_p05_p95=(np.percentile(rdraw,[5,95])*10**((dm-10)/5)*np.pi/10.8).tolist(),ml_arcmin=float(radii[rad_i]),ml_richness=float(rich[rich_i]),
                ml_center=centers[center_i].tolist(),ts_local=2*float(vals.max()),members=interval(expm),outer2=interval(outer),inner2=interval(inner),
                background_count=int(off.sum()),background_density=off.sum()/aoff,center_step_arcmin=span*2/nn if span else 0,radius_nodes=len(radii))

def one(task):
    out,scope,k,truth,origin=task
    new=out if scope=='targets' else out/'trials'/scope
    old=previous(out) if scope=='targets' else previous(out)/'trials'/scope
    dest=out/'structure'/scope/(k+'.json');dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists() and (scope!='targets' or truth is not None or read(dest).get('profile_origin_version')==2):return
    p=read(old/'physical'/(k+'.json'));grid=old/'inference'/p['source_grid']
    with np.load(old/'fields'/(k+'.npz')) as z:
        f=Field(**json.loads(str(z['field'])));area=np.unpackbits(z['area'])[:np.prod(z['shape'])].reshape(z['shape']).astype(bool)
        stars=z['stars'];center=z['centre'];depth=z['depth']; model=z['model'+str(p.get('adopt',{}).get('template',0))]
        if origin: center=np.array(f.xy(*origin))
        elif scope=='targets': center=np.array([p['adopt']['x'],p['adopt']['y']])
        with np.load(grid/(k+'.npz')) as a:
            limit=a['limits'];idx=np.array(a['idx']);keep=np.ones(len(stars),bool)
            if scope=='targets':
                badfile=old/'residual'/(k+'.json');bad=set(map(tuple,read(badfile)['native_ids'])) if badfile.exists() else set()
                from scripts.v20_inputs import OLD
                spec=OLD/'motion'/(k+'.json')
                if spec.exists():bad.update(map(tuple,read(spec).get('excluded_ids',[])))
                if bad:keep=np.array([tuple(uid) not in bad for uid in z['ids']])
        stars=stars[keep]
    free_dm=p.get('adopt',{}).get('dm',p.get('adopt_dm')); weak=k in ('control-24','control-119')
    fixed_dm=truth if truth is not None else free_dm
    args=(stars,area,f,center,center)
    radius=float(p.get('adopt',{}).get('rh_arcmin',1.))
    aperture=6. if truth is not None else min(24.,max(6.,3*radius))
    def fit(dm,ring,span,fine):
        return gridfit(*args,dm,model,limit,depth,np.array(ring)*aperture/6,span,fine,aperture)
    main=fit(fixed_dm,(8,15),.75,True)
    result=dict(profile_origin_version=2,origin_xy_arcmin=center.tolist(),fixed_dm_free_center=main,coarse=fit(fixed_dm,(8,15),.75,False))
    if weak or truth is not None:
        result['fixed_center']=fit(fixed_dm,(8,15),0,True)
        result['alternate_background']=fit(fixed_dm,(15,23),.75,True)
    if free_dm!=fixed_dm:result['free_distance']=fit(free_dm,(8,15),.75,True)
    else:result['free_distance']=main
    write_json(dest,result)
def main(out,which,n):
    names=list(read(out/'reconciliation.json')['mapping']);tasks=[]
    if which in ('pilot','targets'):
        if which=='pilot':
            for k,dm,ra,dec in [('control-119',18.28,230.775,27.395),('control-24',17.97,222.104,17.468)]:
                tasks.append((out,'targets',k,dm,(ra,dec)))
        else:tasks.extend((out,'targets',k,None,None) for k in names)
    if which=='trials':
        from scripts.v18_replay import native
        for site in sorted((previous(out)/'trials').iterdir()):
            info,_,_=native.context(site.name)
            for k in read(site/'inputs.json'):tasks.append((out,site.name,k,20.,(float(info['ra_deg']),float(info['dec_deg']))))
    with ProcessPoolExecutor(n) as pool:list(pool.map(one,tasks))
    print('measured profiles',len(tasks),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
