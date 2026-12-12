"""Common, selection-normalized native point-process model and joint latent samples."""
from pathlib import Path
import hashlib, json, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize
from scipy.special import logsumexp, ndtr
from scripts.v18_inference import richness_rule
from scripts.v20_inputs import OLD
from scripts.v18_objects import read, write_json
from ls_satsearch.data import Field

def keyed(key):
    return int.from_bytes(hashlib.sha256(key.encode()).digest()[:8],'big')

def layout(arc):
    pts=np.array([[0,0],[.55,0],[-.55,0],[0,.55],[0,-.55]])
    return pts*arc

def density(im,xy):
    return map_coordinates(im,xy.T,order=1,mode='nearest')

def flat_pdf(values,edges,weights=None,sigma=(1.2,1.2)):
    return gaussian_filter(np.histogram2d(*values.T,bins=edges,weights=weights)[0],sigma,mode='constant')

def probabilities(ratio,sp,rich):
    q=ratio*sp*rich
    return q/(1+q)

def log_likelihood_grid(q,integral,richness,prior):
    # Interpolate log(1+richness*q) in log intensity ratio; linear error is
    # bounded by step^2/32 per source because sigmoid'(x) <= 1/4.
    step=.035
    u=np.clip((np.log(np.maximum(q,1e-30))+30)/step,0,1599.999)
    table=np.logaddexp(0,(-30+step*np.arange(1602))[:,None]+np.log(richness))
    result=[]
    for v,s in zip(u,integral):
        k=v.astype(int); frac=v-k
        h=np.bincount(k,1-frac,minlength=1602)+np.bincount(k+1,frac,minlength=1602)
        result.append(h@table-s*richness+prior)
    return np.array(result)

def fit(out,key,step=.125,bright=0.,draws=768,*,extended=False,cached_field=None):
    suffix=f'{step:g}-{bright:g}'
    if extended:suffix='extended-'+suffix
    target=out/'inference'/suffix
    if cached_field is None:target.mkdir(parents=True,exist_ok=True)
    dest=target/(key+'.json')
    if cached_field is None and dest.exists() and read(dest).get('version')==2:return 'cached'
    with np.load(out/'fields'/(key+'.npz')) as fp:
        cfg=json.loads(str(fp['config'])); field=Field(**json.loads(str(fp['field'])))
        area=np.unpackbits(fp['area'])[:np.prod(fp['shape'])].reshape(fp['shape']).astype(bool)
        stars=fp['stars'];ext=fp['ext']; ids=fp['ids']; origin=fp['centre'];seed=float(fp['seed_rh'])
        models=[fp[k] for k in sorted(fp.files) if k.startswith('model')]
        depth=fp['depth']
    R=float(np.clip(5*seed,4,14)); outer=max(15.,2.55*R)
    lim=np.minimum(depth-.5,[cfg['g_max'],cfg['r_max']])-bright
    # In this high-S/N cut the native efficiency transition lies mostly beyond
    # the tested domain. Use the local measured 5-sigma depths in both bands.
    edges=[np.linspace(14,v,max(16,int(np.ceil((v-14)/.085)))+1) for v in lim]
    ds=np.array([e[1]-e[0] for e in edges])
    xy=stars[:,:2]-origin
    ok=((stars[:,2:4]>=14)&(stars[:,2:4]<=lim)).all(1)
    r=np.linalg.norm(xy,axis=1)
    on=ok&(r<=R);off=ok&(r>R+1)&(r<outer)
    if off.sum()<15 or on.sum()<2:raise ValueError('insufficient selected on/off stars')
    cat=stars[on]; idx=np.flatnonzero(on);pos=xy[on]; fieldpos=xy[off]; obs=cat[:,2:4]
    pxy=(obs-14)/ds-.5
    fcmd=flat_pdf(stars[off,2:4],edges,sigma=(2,2))
    fcmd+=0.5/fcmd.size+0.04*flat_pdf(stars[ok & (r<45),2:4],edges,sigma=(3,3))*off.sum()/max(1,(ok&(r<45)).sum())
    fcmd/=fcmd.sum()
    field_sel=density(fcmd,pxy)
    axis=(np.arange(len(area))+.5)*2*field.limit/len(area)-field.limit
    ii=np.flatnonzero(abs(axis-origin[0])<outer+1); jj=np.flatnonzero(abs(axis-origin[1])<outer+1)
    gx,gy=np.meshgrid(axis[ii]-origin[0],axis[jj]-origin[1])
    gx,gy=gx[area[np.ix_(jj,ii)]],gy[area[np.ix_(jj,ii)]]
    pix=2*field.limit/len(area)
    # Midpoint quadrature subdivides each observed footprint pixel.
    sub=min(8,max(2,int(np.ceil(pix/.15))))
    offsets=((np.arange(sub)+.5)/sub-.5)*pix
    dx,dy=np.meshgrid(offsets,offsets)
    grid=np.column_stack(((gx[:,None]+dx.ravel()).ravel(),(gy[:,None]+dy.ravel()).ravel()))
    cell=(pix/sub)**2; rr=np.linalg.norm(grid,axis=1);inside=grid[rr<=R]; outside=grid[(rr>R+1)&(rr<outer)]
    if not len(outside):raise ValueError('no off-area')
    flat=(off.sum()+.5)/(len(outside)*cell)
    # On/off extended-source locations predict a spatial contaminant *field*.
    ex=ext[:,:2]-origin
    bounds=np.arange(-outer-2,outer+3,.75)
    extmap=flat_pdf(ex,[bounds,bounds],sigma=(1.75,1.75))
    extarea=flat_pdf(grid,[bounds,bounds],sigma=(1.75,1.75))*cell
    extmap/=np.maximum(extarea,.75**2*.35)
    def basis(x):
        return np.column_stack((x/outer,np.log1p(density(extmap,(x-bounds[0])/.75-.5))))
    # Integrate the Poisson field on area pixels, condition on the off count.
    bg_basis=basis(outside[::max(1,len(outside)//5500)])
    data_basis=basis(fieldpos); basis_mean=bg_basis.mean(0)
    bg_basis-=basis_mean; data_basis-=basis_mean
    def loss(b):
        t=bg_basis@b
        return len(fieldpos)*(logsumexp(t)-np.log(len(t)))-data_basis.sum(0)@b+.5*(b@b)
    coef=np.asarray(cached_field["field_coefficients"]) if cached_field is not None else minimize(loss,np.zeros(3),method='L-BFGS-B',bounds=[(-2,2),(-2,2),(0,3)]).x
    norm=logsumexp(bg_basis@coef)-np.log(len(bg_basis))
    backgrounds=np.stack([np.full(len(pos),flat),flat*np.exp((basis(pos)-basis_mean)@coef-norm)])
    if cached_field is not None:
        # Reconstruct only the cached field intensity. No parameter search or new evidence integration.
        assert len(cat)==cached_field['on'] and off.sum()==cached_field['off']
        return ids[on], backgrounds
    radii=np.geomspace(max(.12,min(.28,seed*.25)),min(R, max(3,3.8*seed)),12 if step>=.125 else 15)
    centres=layout(min(1.3,max(.22,.55*seed)))
    if extended:
        # Conditional rerun for prior-bound radii. Integrate even the smallest
        # profiles on the mask by equal-mass Plummer quantiles below.
        radii=np.geomspace(.035,max(6.,2*R),31)
        ax=np.arange(-1,2)*min(.75,max(.12,.30*seed))
        centres=np.stack(np.meshgrid(ax,ax),axis=-1).reshape(-1,2)
    offsets=np.repeat(centres,len(radii),axis=0); radii=np.tile(radii,len(centres))
    def pl(x,i):
        return 1/(np.pi*radii[i]**2*(1+np.sum((x-offsets[i])**2,axis=1)/radii[i]**2)**2)
    spat=np.array([pl(pos,i) for i in range(len(radii))])
    if extended:
        u=(np.arange(96)+.5)/96; ang=2*np.pi*u
        unit=(np.sqrt(u/(1-u))[:,None,None]*np.stack([np.cos(ang),np.sin(ang)],axis=-1)[None,:,:]).reshape(-1,2)
        def masked(c,r):
            v=c+r*unit
            ij=np.floor((v+origin+field.limit)/pix).astype(int)
            return ((np.sum(v*v,axis=1)<=R**2)&area[ij[:,1].clip(0,len(area)-1),ij[:,0].clip(0,len(area)-1)]).mean()
        integral=np.array([masked(c,r) for c,r in zip(offsets,radii)])
    else:
        integral=np.array([pl(inside,i).sum()*cell for i in range(len(radii))])
    oldfile=OLD/'fits'/(key+'.json')
    dlo,dhi=14.,22.5
    if oldfile.exists():
        old=read(oldfile)['conditional_backgrounds'][0]['dm_nodes'];dlo=min(dlo,old[0][0]);dhi=max(dhi,old[-1][0])
    dms=np.arange(dlo,dhi+.2*step,step)
    n,prior=richness_rule(24)
    motionfile=OLD/'motion'/(key+'.json');motion=read(motionfile) if motionfile.is_file() else {}
    bad=set(map(tuple,motion.get('excluded_ids',[])))
    no_spec=np.array([tuple(i) not in bad for i in ids[on]])
    # Residual spectra enter as an identifiably nonstellar mark on a native ID.
    # Each model has the same field baseline; null and signal are optimized alike.
    all_lp=np.empty((2,len(models),len(dms),len(radii),len(n)),dtype='f4')
    cmd_ratios=np.empty((len(models),len(dms),len(pos)),dtype='f4')
    templates=[]
    for t,m in enumerate(models):
        nat,w=m[:,:2],m[:,2]; w=w/w.sum()
        for j,dm in enumerate(dms):
            pred=nat+dm
            sn=5*10**(.4*(depth-pred))
            detection=ndtr(sn[:,0]-5)*ndtr(sn[:,1]-5)
            hist=0
            # Apply the same observed rectangular limits to convolved models
            # and field. Smooth on a padded grid to include boundary scatter.
            padded=[np.r_[e[0]-ds[h]*np.arange(6,0,-1),e,e[-1]+ds[h]*np.arange(1,7)] for h,e in enumerate(edges)]
            for lo,hi in ((-np.inf,20),(20,22),(22,np.inf)):
                select=(pred[:,0]>=lo)&(pred[:,0]<hi)
                sample=(stars[off,2]>=lo)&(stars[off,2]<hi)
                err=np.median(stars[off,4:6][sample],axis=0) if sample.any() else np.array([.13,.13])
                hist+=flat_pdf(pred[select],padded,weights=(w*detection)[select],sigma=np.maximum(.7,np.hypot(err,.05)/ds))[6:-6,6:-6]
            hist+=1e-12
            ratio=density(hist/hist.sum(),pxy)/np.maximum(field_sel,1e-15)
            cmd_ratios[t,j]=ratio
            for b,base in enumerate(backgrounds):
                all_lp[b,t,j]=log_likelihood_grid(spat*(ratio*no_spec/base),integral,n,prior)
        templates.append(m)
    null=np.array([logsumexp(log_likelihood_grid(spat*(no_spec/base),integral,n,prior))-np.log(len(radii)) for base in backgrounds])
    z=logsumexp(all_lp,axis=(1,2,3,4))-np.log(len(models)*len(dms)*len(radii))
    score=min(z.min(),(z-null).min())
    bg_offset=np.array([0.,np.log(backgrounds[1]/flat).sum()-flat*cell*(np.exp((basis(inside)-basis_mean)@coef-norm)-1).sum()])
    all_lp+=bg_offset[:,None,None,None,None]
    # Restore the pure gr likelihood for the spectroscopically excluded stars.
    # Its exact distance marginal is kept alongside the residual distribution.
    native_only=all_lp.copy()
    for j in np.flatnonzero(~no_spec):
        for b,base in enumerate(backgrounds):
            intensity=cmd_ratios[:,:,j,None,None]*(spat[:,j,None]*n)/base[j]
            native_only[b]+=np.log1p(intensity)
    pure=np.exp(logsumexp(native_only.astype(float),axis=(0,1,3,4))-logsumexp(native_only.astype(float)))
    del native_only
    rng=np.random.default_rng(keyed(key))
    normalized=all_lp.astype(float)-logsumexp(all_lp.astype(float))
    native=np.exp(logsumexp(normalized,axis=(0,1,3,4)))
    log_tilt=np.logaddexp(np.log(.75),np.log(.25/len(dms))-np.log(np.maximum(native,1e-300)))
    proposal=normalized+log_tilt[None,None,:,None,None]
    draws_flat=rng.choice(normalized.size,draws,p=np.exp(proposal.ravel()-logsumexp(proposal)))
    bi,ti,di,si,ni=np.unravel_index(draws_flat,normalized.shape)
    pp=np.array([probabilities(cmd_ratios[t,d]*no_spec/backgrounds[b],spat[s],n[h]) for b,t,d,s,h in zip(bi,ti,di,si,ni)],dtype='f4')
    dp=target/(key+'.npz')
    p_phot=np.array([probabilities(cmd_ratios[t,d]/backgrounds[b],spat[s],n[h]) for b,t,d,s,h in zip(bi,ti,di,si,ni)],dtype='f4')
    extra_arrays={'p_phot':p_phot} if (~no_spec).any() else {}
    np.savez_compressed(dp,**extra_arrays,dm_weight_gr=pure,native_importance=np.exp(-log_tilt[di]),idx=idx,ids=ids[on],obs=obs,errors=cat[:,4:6],origin=origin,dms=dms,dm_weight=native,dm=dms[di],template=ti,rh=radii[si],delta=offsets[si],integral=integral[si],richness=n[ni],p=pp,bg=bi,limits=lim,depth=depth,dm_by_bg=np.exp(logsumexp(all_lp.astype(float),axis=(1,3,4))-logsumexp(all_lp.astype(float),axis=(1,2,3,4))[:,None]))
    write_json(dest,dict(version=2,background_log_offset=bg_offset.tolist(),score=float(score),log_evidence=z.tolist(),field_cmd_competitor=null.tolist(),on=int(on.sum()),off=int(off.sum()),radius=R,valid_fraction=min(1,len(inside)*cell/(np.pi*R**2)),field_coefficients=coef.tolist(),depth=depth.tolist(),limits=lim.tolist(),secure_excluded=int((~no_spec).sum()),n_bg=len(outside),n_model=len(models),approx_log_error_bound=len(cat)*.035**2/32))
    return 'measured'

def one(task):
    out,key,step,bright,draws=task
    try:return key,fit(out,key,step,bright,draws)
    except Exception as e:
        import traceback
        return key,traceback.format_exc()

def main(out,stage,workers,step,bright,draws):
    work=read(out/'inputs.json')
    pilot={'DR11-C014','DR11-C049','DR11-C075','DR11-C076','DR11-C086','DR11-C093','DR11-C096','DR11-C127','control-28','control-50','control-N140'}
    tasks=[(out,k,step,bright,draws) for k,v in work.items() if (stage=='all' or k in pilot or v['kind']=='positive') and (out/'fields'/(k+'.npz')).exists()]
    with ProcessPoolExecutor(workers) as pool:
        for a in pool.map(one,tasks):print(*a,flush=True)
if __name__=='__main__':
    main(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),int(sys.argv[6]))

