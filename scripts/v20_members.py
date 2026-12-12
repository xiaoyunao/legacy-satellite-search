"""Condition joint native samples on contributor evidence without counting native gr twice."""
import numpy as np
from scipy.special import expit,logit,logsumexp
from scipy.stats import norm
from scripts.v19_motion import dataset,lnorm,ext
from scripts.v20_inputs import OLD,read

def extras(key, data, p, idx):
    before=OLD/'stars'/(key+'.npz');after=OLD/'motion'/(key+'.npz')
    if not before.exists() or not after.exists(): return np.zeros(len(p)),p,0
    with np.load(before) as a, np.load(after) as b:
        if not np.array_equal(a['source_id'],b['source_id']):raise ValueError('extra-band ID mismatch')
        from scipy.special import logit
        # Cache contains conditional i/z factors estimated given gr. The colour
        # difference carries shared r calibration; gr is not added again.
        delta=logit(np.clip(b['p_after_colours'],1e-7,1-1e-7))-logit(np.clip(a['membership_by_dm'],1e-7,1-1e-7))
        ll=np.zeros(len(p)); count=0
        for i,k in enumerate(a['source_id']):
            j=idx.get(tuple(k))
            if j is None or np.max(abs(delta[:,i]))<1e-4:continue
            lr=np.interp(data['dm'],a['distance_nodes'],delta[:,i],left=0,right=0)
            factor=1+p[:,j]*np.expm1(lr)
            ll+=np.log(factor);p[:,j]=p[:,j]*np.exp(lr)/factor;count+=1
    return ll,p,count

def astrometry(rng, sky, matched, p, data, idx, centre):
    valid=[r for r in matched if r['quality'] and p[:,idx[tuple(r['contributor'])]].max()>.015]
    dist=np.hypot(((sky['RA']-centre[0]+180)%360-180)*np.cos(np.deg2rad(centre[1])),sky['DEC']-centre[1])*60
    field=sky[ext.quality(sky)&(dist>5)]
    ng=len(valid)
    if not ng or len(field)<20:
        return np.zeros(len(p)),p,{},dict(available=False,n_quality=ng,local_field=len(field))
    gi={int(s['SOURCE_ID']):i for i,s in enumerate(sky)}
    obs=sky[[gi[r['SOURCE_ID']] for r in valid]]
    y,c=dataset(obs); fy,fc=dataset(field)
    # Bound the number of importance centers in unusually rich fields. All
    # reliable matches still enter the likelihood at every systemic motion.
    anchors=np.arange(ng)
    if ng>96:
        relevance=np.array([p[:,idx[tuple(r['contributor'])]].mean() for r in valid])
        ranked=np.argsort(-relevance,kind='stable')
        anchors=np.r_[ranked[:48],ranked[48:][np.linspace(0,len(ranked)-49,48,dtype=int)]]
    mus=np.vstack(([0,0],y[anchors,1:]))
    mats=[np.eye(2)*16,*[v[1:,1:] for v in c[anchors]]]
    # Gaussian importance proposals for a common systemic motion. The same
    # quadrature nodes and parallax-offset prior apply to all posterior states.
    pm=np.vstack([mu+rng.normal(size=(48,2))@np.linalg.cholesky(v).T for mu,v in zip(mus,mats)])
    logq=np.array([lnorm(pm-mu,v) for mu,v in zip(mus,mats)])
    lw=logq[0]-logsumexp(logq,axis=0);lw-=logsumexp(lw)
    zp=np.tile(np.repeat([-.025*np.sqrt(3),0,.025*np.sqrt(3)],[8,32,8]),len(mus))
    m=len(p); final=np.empty((m,2)); ll=np.empty(m)
    ix=np.array([idx[tuple(r['contributor'])] for r in valid])
    probs=p[:,ix].astype(float)
    dm=data['dm'];unique=np.unique(dm)
    at_zero=[]; linear=[]; curvature=[]
    assoc=[]; old_assoc=[]; local_density=len(sky)/(np.pi*(.2*3600)**2)
    for j,(target,cov,star,mat) in enumerate(zip(y,c,obs,valid)):
        sep=mat['separation_arcsec']
        # Gaia positional errors are mas. The native centroid floor and PSF/SNR
        # approximation are carried through a narrower/wider association check.
        sn=1.085736/max(.01,np.max(data['errors'][ix[j]]))
        sig=np.hypot(.12,.7*1.4/sn)
        sig=np.hypot(sig,np.hypot(star['RA_ERROR'],star['DEC_ERROR'])/1000)
        def boundary(s):
            den=np.exp(-.5*(sep/s)**2)/(2*np.pi*s*s)
            return float(.9*den/(.9*den+.1*local_density))
        assoc.append(boundary(sig));old_assoc.append(np.exp(-.5*(sep/.45)**2))
        col=star['PHOT_BP_MEAN_MAG']-star['PHOT_RP_MEAN_MAG']
        fcol=field['PHOT_BP_MEAN_MAG']-field['PHOT_RP_MEAN_MAG']
        delta=((field['PHOT_G_MEAN_MAG']-star['PHOT_G_MEAN_MAG'])/.5)**2
        if np.isfinite(col):delta+=np.where(np.isfinite(fcol),((fcol-col)/.5)**2,9.)
        pool=np.argsort(delta)[:80]
        h=np.maximum(np.subtract(*np.percentile(fy[pool],[75,25],axis=0))/1.349*.52,[.15,.5,.5])
        cv=fc[pool]+cov+np.diag(h*h);v=fy[pool]-target
        logf=-.5*(3*np.log(2*np.pi)+np.linalg.slogdet(cv)[1]+np.einsum('ni,nij,nj->n',v,np.linalg.inv(cv),v))
        logf=np.logaddexp(np.log(.98)+logsumexp(logf)-np.log(len(pool)),np.log(.02)+lnorm(target,np.diag([4,100,100])))
        # Factor the Gaussian log likelihood into a quadratic in the model
        # parallax. Distance bins can then be integrated one at a time.
        delta=np.column_stack((target[0]+.017-zp,target[1:]-pm))
        inv=np.linalg.inv(cov)
        at_zero.append(lnorm(delta,cov)-logf)
        linear.append(delta@inv[:,0]);curvature.append(inv[0,0])
    a=np.asarray(assoc);a0=np.asarray(old_assoc);sens=[]
    const=np.asarray(at_zero);slope=np.asarray(linear);curve=np.asarray(curvature)[:,None]
    del at_zero,linear
    for d in unique:
        idxdm=np.flatnonzero(dm==d);parallax=10**((10-d)/5)
        rr=np.exp(np.clip(const+parallax*slope-.5*parallax**2*curve,-80,50))
        # Bound each temporary tensor, independently of the number of matched
        # stars or latent states in a distance bin.
        for start in range(0,len(idxdm),8):
            k=idxdm[start:start+8]; width=max(1,600000//(len(k)*len(pm)))
            logpost=np.broadcast_to(lw,(len(k),len(pm))).copy();alt=logpost.copy()
            for j in range(0,ng,width):
                sl=slice(j,j+width)
                pp=probs[k,sl,None]
                logpost+=np.log(np.maximum(1+pp*a[sl,None]*(rr[sl]-1),1e-100)).sum(1)
                alt+=np.log(np.maximum(1+pp*a0[sl,None]*(rr[sl]-1),1e-100)).sum(1)
            ll[k]=logsumexp(logpost,axis=1);ww=np.exp(logpost-ll[k,None])
            sens.extend((ll[k]-logsumexp(alt,axis=1)).tolist())
            final[k]=pm[[rng.choice(len(pm),p=u) for u in ww]]
            for j in range(0,ng,width):
                sl=slice(j,j+width);pp=probs[k,sl,None]
                mix=(1-a[sl,None])+a[sl,None]*rr[sl]
                updated=pp*mix/np.maximum((1-pp)+pp*mix,1e-100)
                p[np.ix_(k,ix[sl])]=np.sum(ww[:,None,:]*updated,axis=2)
    receipt=dict(available=True,n_quality=ng,proposal_centers=len(anchors),local_field=len(field),gaia_ids=[str(int(r['SOURCE_ID'])) for r in valid],indices=ix.tolist(),
                 association=a.tolist(),old_association=a0.tolist(),alternative_association_max_delta=float(np.max(np.abs(sens))))
    return ll,p,dict(pm=final),receipt

def velocity(spec,aliases,idx,p):
    rows={}
    for t in spec:
        for a in t['matches']:
            j=idx.get(tuple(a['contributor']))
            if j is not None and a['alias'] in aliases and a['reliable_RV'] and t.get('SPECTYPE')=='STAR' and t.get('ZWARN')==0:
                rows[str(t['target'])]=(j,a['VRAD'],a['VRAD_ERR'])
    if len(rows)<2:return np.zeros(len(p)),p,dict(n=len(rows),systemic='unconstrained')
    vel=np.arange(-650,651,2); lw=norm.logpdf(vel,scale=180);lw-=logsumexp(lw)
    results=[]
    for binary in [2.,10.]:
        logs=np.broadcast_to(lw,(len(p),len(vel))).copy();cond=[]
        for j,v,e in rows.values():
            prior=p[:,j,None];ratio=norm.pdf(v,vel,np.hypot(binary,e))/norm.pdf(v,scale=160)
            factor=1+prior*(ratio-1);logs+=np.log(np.maximum(factor,1e-30));cond.append(prior*ratio/np.maximum(factor,1e-30))
        ev=logsumexp(logs,axis=1);ww=np.exp(logs-ev[:,None]);results.append((ev,[np.sum(pp*ww,axis=1) for pp in cond]))
    ev=np.stack([v[0] for v in results]); total=logsumexp(ev,axis=0)
    weights=np.exp(ev-total)
    for i,(j,_,_) in enumerate(rows.values()):
        p[:,j]=sum(weights[b]*results[b][1][i] for b in range(2))
    return total-np.log(2),p,dict(n=len(rows),systemic='membership_limited',targetids=list(rows))

def apply(key, data, field, aliases, spec,rng):
    p=data['p'].astype('f8');idx={tuple(k):j for j,k in enumerate(data['ids'])}
    ll,p,ncol=extras(key,data,p,idx)
    if key.startswith('control-') and not (OLD/'motion'/(key+'.json')).exists():
        # Keep the representative nulls on the same native endpoint; Gaia evidence
        # is an ancillary classification and never a requirement for inclusion.
        return np.zeros(len(p)),p,{},dict(n_colour=0,astrometry={'available':False,'reason':'native_selected_control'})
    f,origin=field
    from ls_satsearch.data import Field
    ctr=f.sky(*origin)
    xy=data['xy']
    row=dict(ra_deg=ctr[0],dec_deg=ctr[1],dm=np.median(data['dm']),number=key)
    members=dict(source_id=data['ids'],probability=p.max(0),ra_dec=np.array(f.sky(*xy.T)).T)
    _,matches=ext.gaia_check(row,members)
    sky,_=ext.cone(*ctr,.2)
    a,p,draws,info=astrometry(rng,sky,matches,p,data,idx,ctr)
    v,p,vr=velocity(spec,aliases,idx,p)
    return ll+a+v,p,draws,dict(n_colour=ncol,astrometry=info,velocity=vr)
