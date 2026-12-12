"""Compare localized CMD and field-CMD models on exactly the same fitted support."""
from collections import Counter
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from ls_satsearch.search import CMD
from scripts.v22_author import read, rows, table
from scripts.v22_catalog import decide


def strength(q,integral):
    # Fixed Plummer shape. Field baseline, observed mask and intensity integral
    # do not change when a source is known a priori to be field-only.
    k=brentq(lambda v:np.sum(q/(1+v*q))-integral,0,1+len(q)/integral) if q.sum()>integral else 0.
    return k,np.log1p(k*q).sum()-integral*k


def ratio(signal,field,keep,area):
    s,ls=strength(signal[keep],area)
    f,lf=strength(field[keep],area)
    return ls-lf,s,ls,f,lf


def phase(model,segments):
    # Old PARSEC table: last stage-4 RGB tip precedes the equal-mass HB handoff.
    a=model[:,5].astype(int)
    labels=np.full(len(a),'other',dtype='U14')
    labels[a==1]='MS'
    labels[a==2]='SGB'
    labels[a==3]='RGB'
    labels[a==4]='HB'
    for i in segments['rgb_hb_handoffs']:labels[i-1]='RGB'
    stop=np.flatnonzero(a==1)[-1]
    labels[(a==1)&(model[:,0]<=model[stop,0]+.35)]='turnoff'
    return labels


def predict(z,loc,draws,ti,star):
    """gr conditioned on SSP and photometric errors. Integrate z prediction over saved draws."""
    g,r,eg,er=star[2:6]
    states,rep=np.unique(np.column_stack([ti,draws[:,0]]),axis=0,return_counts=True)
    parts=Counter()
    pred=second=0.
    for (k,dm),n in zip(states,rep):
        key=str(int(k));mod=z['model'+key]
        phases=phase(mod,loc[key])
        logw=np.log(np.maximum(mod[:,2],1.e-300))-.5*np.sum(((mod[:,:2]+dm-[g,r])/np.hypot([eg,er],.05))**2,axis=1)
        w=np.exp(logw-logw.max());w*=n/(len(draws)*w.sum())
        for stage in np.unique(phases):
            parts[str(stage)]+=w[phases==stage].sum()
        pred+=w@(mod[:,6]+dm)
        second+=w@(mod[:,6]+dm)**2
    top,prob=parts.most_common(1)[0]
    return top,prob,pred,np.sqrt(max(0.,second-pred**2))


def measure(base,record):
    name=record['name']
    folder=base/'evidence'/name
    data=read(folder/'evidence.json')
    d=data['state']
    def unpack(path):
        with np.load(path) as a:return dict(a)
    z=unpack(base/'cache'/(name+'.npz'))
    m=unpack(folder/'members.npz')
    loci=unpack(folder/'loci.npz')
    import json
    segments={k[8:]:json.loads(str(v)) for k,v in loci.items() if k.startswith('segments')}
    serial={tuple(int(v[j]) for j in ('release','brickid','objid')):v['serial'] for v in rows(folder/'contributors.csv')}
    ids=m['ids'];obs=m['observed']
    why={tuple(uid):reason for uid,reason in data['excluded']}
    reasons=np.array([why.get(tuple(k),'') for k in ids])
    clean=m['clean']
    assert np.array_equal(clean,reasons=='')
    secure=reasons=='secure spectrum'
    stress=m['problem']|(~m['quality']&m['tested'])|((m['flags']&1)>0)|~m['isolated']
    flux=10**(-.4*(obs[:,2]-20))
    retained=sum(t['weight'] for t in d['native'])
    modes=[];details=[]
    profile=base/'cache'/(name+'.json')
    for j,(t,u,h) in enumerate(zip(d['native'],data['measurements'],data['stress_refits'],strict=True)):
        key=str(j);op=z['p'][j].astype(float);p=m['p'+key].astype(float)
        assert np.array_equal(p,op*clean)
        originally,old_reason=decide(name,d,t,u,h)
        if not j:assert originally==record['disposition']
        ell=u['gradient']
        if name=='DR11-045':ell=read(profile)['large_profile']
        b=u['controls'];cnt=u['counts']
        rf=t['rh_arcmin'];r=np.linalg.norm(obs[:,:2]-t['center'],axis=1)
        inside=r<=1.5*rf
        locus=loci['locus'+str(t['template'])]
        selected=CMD.top_hat(obs[:,2:4],obs[:,4:6],t['dm'],locus)
        in_core=inside&selected
        coreids=set(map(tuple,m['core'+key]))
        assert set(map(tuple,ids[in_core&clean]))==coreids.intersection(map(tuple,ids))
        post=p/np.maximum(1.e-7,1-p)/t['richness']
        raw=op/np.maximum(1.e-7,1-op)/t['richness']
        field=1/(np.pi*rf**2*(1+(r/rf)**2)**2)/z['bg'][t['native_bg']]
        A=t['integral']
        before=ratio(raw,field,~secure,A)
        after=ratio(post,field,clean,A)
        robust=ratio(post,field,clean&~stress,A)
        assert np.allclose([after[1],2*after[2]],h['full'],rtol=1.e-5)
        assert np.allclose([robust[1],2*robust[2]],h['no_suspect'],rtol=1.e-5)
        indiv=np.log1p(after[1]*post)-np.log1p(after[3]*field)
        lost=(~clean)&~secure
        original=np.log1p(before[1]*raw)-np.log1p(before[3]*field)
        max_bg=max(a for a in (ell['flat'],ell['outer'],ell['pred'],b['median']) if a is not None)
        ext=cnt['extended']
        rms=np.sqrt(ext['on']+(cnt['area_on']/cnt['area_off'])**2*ext['off'])
        def frac(flag,q=p):
            return np.sum(q[flag]*flux[flag])/max(1.e-20,q@flux)
        def uid(i):return '-'.join(map(str,ids[i]))
        top=np.argsort(-p)
        focus=top[:min(24,np.searchsorted(np.cumsum(p[top]),.9*p.sum())+1)]
        focus=set(focus)|set(top[:min(len(p),6)])|set(np.flatnonzero(lost&((op>.1)|in_core)))
        draws=m['draws'+key];template=z['templates'+key]
        use=Counter();test=[]
        for i in sorted(focus,key=lambda i:-op[i]):
            star=obs[i];tag,prob,pred,sd=predict(z,segments,draws,template,star)
            f,ivar,trans,nobs,mask=z['zdata'][i]
            usable=(np.isfinite(pred) and nobs>0 and mask<.25 and ivar>0 and trans>0 and f*np.sqrt(ivar)>=5)
            mag=22.5-2.5*np.log10(f/trans) if usable else None
            err=np.hypot(1.085736/(f*np.sqrt(ivar)),np.hypot(.065,sd)) if usable else None
            pull=(mag-pred)/err if usable else None
            if clean[i] and not stress[i]:
                use[tag if prob>=.6 else 'ambiguous']+=p[i]*max(0.,indiv[i])
                if usable and p[i]>=.1:test.append(pull)
            details.append(dict(name=name,mode=j,id=uid(i),serial=serial.get(tuple(ids[i])),g=star[2],r=star[3],
                eg=star[4],er=star[5],offset=r[i],on_sequence=selected[i],core=inside[i],before_p=op[i],p=p[i],
                stress=stress[i],excluded=reasons[i],native_mean_p=z['marginal'][i],
                before_logterm=original[i] if not secure[i] else None,logterm=indiv[i] if clean[i] else None,
                phase=tag,phase_weight=prob,z=mag,z_pred=pred if usable else None,z_error=err,z_pull=pull))
        phases=' + '.join(k for k,v in use.most_common() if v>=.15*sum(use.values()) and v>0)
        if not phases:phases='ambiguous'
        values,counts=np.unique(draws[:,0],return_counts=True)
        q=np.percentile(draws,[16,50,84],axis=0)
        dominant_dm=values[counts.argmax()]
        step=.0625 if t['rh_arcmin'] and d['refinement']['extended'] else float(Path(d['refinement']['path']).parent.name.split('-')[0])
        precision='grid' if q[2,0]==q[0,0] else 'conditional'
        excluded_ids=' '.join(uid(i) for i in np.flatnonzero(lost&((op>.1)|in_core)))
        modes.append(dict(name=name,mode=j,mass=t['weight'],retained=retained,omitted=1-retained,
            ra=t['ra_dec'][0],dec=t['ra_dec'][1],rh_arcmin=rf,dm_state=t['dm'],ssp=t['ssp'],g_limit=t['limits'][0],r_limit=t['limits'][1],
            dm_peak_draw=dominant_dm,n_at_peak=int(max(counts)),grid_step=step,resolution=precision,
            median_dm=q[1,0],distance=q[1,1],rh_pc=q[1,3],MV=q[1,4],pr_rh_lt15=(draws[:,3]<15).mean(),
            coverage=cnt['coverage'],area=cnt['area_on'],on=u['signal_on'],clean_on=u['stress_count'],
            star_excess=cnt['star']['excess'],ext_excess=ext['excess'],ext_noise=rms,
            predicted=ell['pred'],pred_error=ell['pred_error'],flat=ell['flat'],outer=ell['outer'],controls=b['n'],median=b['median'],
            highest=max_bg,amp=ell['amp'],amp_err=ell['amp_error'],n_full=after[1],TS=2*after[2],n_clean=robust[1],clean_TS=2*robust[2],
            score_grid=d['native_grid_score'],before_LR=before[0],LR=after[0],clean_LR=robust[0],
            star_logloss=original[lost].sum(),removed_mass=op[lost].sum(),removed_flux=frac(lost,op),
            gaia_core=int((in_core&(reasons=='Gaia parallax')).sum()),gaia_aperture=int((inside&(reasons=='Gaia parallax')).sum()),
            removed_ids=excluded_ids,problem_weight=u['problem_weight'],problem_flux=frac(stress),
            low=t['low'],high=t['high'],edge_dm=t['limits_hit'],ESS=t['ess'],prior_dm=(d['prior_ancillary'] or {}).get('dm'),
            top_ids=' '.join(uid(i) for i in top[:5]),feature=phases,templates=len(set(template)),
            z_n=len(test),z_rms=np.sqrt(np.mean(np.square(test))) if test else None,z_outliers=sum(abs(v)>3 for v in test),
            seeing_g=z['seeing'][j,0],seeing_r=z['seeing'][j,1],rh_over_g_fwhm=60*rf/z['seeing'][j,0],
            original=originally,reason_v22=old_reason))
    return modes,details


def run(base,dest):
    dest.mkdir(exist_ok=True,parents=True)
    modes=[];stars=[]
    for record in rows(base/'DR11_candidates.csv'):
        if not (base/'cache'/(record['name']+'.npz')).exists():continue
        a,b=measure(base,record);modes.extend(a);stars.extend(b)
    table(dest/'audit.csv',modes)
    table(dest/'diagnostics.csv',stars)
    print(len(modes),len(stars))


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
