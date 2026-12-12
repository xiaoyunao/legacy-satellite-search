"""Physical draws and aperture diagnostics conditioned on the same joint latent state."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,sys
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from scipy.spatial import cKDTree
from scipy.special import ndtr,logsumexp
from ls_satsearch.data import Field
from ls_satsearch.search import CMD
from scripts.v20_inputs import OLD,read,write_json
from scripts.v20_native import keyed
from scripts.v20_members import apply

def interval(x):
    return np.quantile(x,[.16,.5,.84]).tolist()

def basins(grid,mass):
    smooth=gaussian_filter1d(mass,.14/(grid[1]-grid[0]),mode='nearest')
    peaks=list(find_peaks(np.r_[0,smooth,0],prominence=.025*smooth.max())[0]-1)
    if not peaks:peaks=[int(smooth.argmax())]
    split=[i+int(np.argmin(smooth[i:j+1]))+1 for i,j in zip(peaks,peaks[1:])]
    return [a for a in np.split(np.arange(len(grid)),split) if len(a)]

def local_counts(f,area,stars,ext,origin,dm,rh,model,lim,bad):
    r1=1.5*rh; lo=3.5*rh;hi=6*rh
    pix=2*f.limit/len(area)
    x=(np.arange(len(area))+.5)*pix-f.limit
    ii=np.flatnonzero(abs(x-origin[0])<hi+pix);jj=np.flatnonzero(abs(x-origin[1])<hi+pix)
    a=area[np.ix_(jj,ii)]
    # Subpixels handle central apertures smaller than a coverage pixel.
    ax=x[ii][None,:]-origin[0];ay=x[jj][:,None]-origin[1]
    aon=aoff=0.
    for dx in [-.375,-.125,.125,.375]:
        for dy in [-.375,-.125,.125,.375]:
            r=np.hypot(ax+dx*pix,ay+dy*pix)
            aon+=np.sum(a&(r<=r1))*pix**2/16
            aoff+=np.sum(a&(r>=lo)&(r<=hi))*pix**2/16
    out=dict(area_on=aon,area_off=aoff,coverage=min(1.,aon/(np.pi*r1**2)))
    for name,cat in [('star',stars),('extended',ext)]:
        rr=np.linalg.norm(cat[:,:2]-origin,axis=1)
        k=(rr<=hi)&(cat[:,2:4]>=14).all(1)&(cat[:,2:4]<=lim).all(1)
        if name=='star':k&=~bad
        keep=np.flatnonzero(k)
        if len(keep):
            # Interpolate within evolutionary phases; avoid the artificial HB bridge.
            from ls_satsearch.search import CMD
            ok=CMD.top_hat(cat[keep,2:4],cat[keep,4:6],dm,model)
            keep=keep[ok]
        n=int((rr[keep]<=r1).sum());m=int((rr[keep]>=lo).sum())
        out[name]=dict(on=n,off=m,excess=float(n-aon/aoff*m) if aoff>0 else None)
    return out

def locus(model):
    pieces=[]
    for phase in np.unique(model[:,5]):
        nodes=model[model[:,5]==phase,:2];length=np.r_[0,np.cumsum(np.linalg.norm(np.diff(nodes,axis=0),axis=1))]
        xx=np.linspace(0,length[-1],max(1,int(np.ceil(length[-1]/.015))+1))
        pieces.append(np.column_stack([np.interp(xx,length,n) for n in nodes.T]))
    return np.vstack(pieces)

def physical(rng,z,model,p,indices,retention):
    result=[]; forecasts=[];detected=[]
    for i,c in zip(indices,retention):
        tab=model[z['template'][i]]
        nat,weights,light,mass=tab[:,:2],tab[:,2],tab[:,3],tab[:,4]
        w=weights/weights.sum();dm=z['dm'][i];m=nat+dm
        sn=5*10**np.clip(.4*(z['depth']-m),-20,20)
        err=np.maximum(.045,1.085736/sn)
        response=(ndtr((z['limits']-m)/err)-ndtr((14-m)/err)).prod(1)*ndtr(sn-5).prod(1)
        sel=np.flatnonzero(rng.random(p.shape[1])<p[i]);observed=[]
        for j in sel:
            lp=np.log(np.maximum(w,1e-300))-.5*(((m-z['obs'][j])/np.hypot(z['errors'][j],.05))**2).sum(1)
            observed.append(rng.choice(len(w),p=np.exp(lp-logsumexp(lp))))
        obs=np.asarray(observed,int);total=z['richness'][i]/max(1e-12,c*(w@response))
        missing=rng.poisson(total*w*(1-np.clip(z['integral'][i]*c*response,0,1)))
        flux=light[obs].sum()+missing@light
        mv=-2.5*np.log10(max(flux,1e-15))
        dist=10**((dm-10)/5)
        rh=z['rh'][i]*dist*np.pi/10.8
        result.append((dm,dist,z['rh'][i],rh,mv,(mass[obs].sum()+missing@mass),mv+21.572+2.5*np.log10(2*np.pi*rh**2),len(obs),np.sum(z['obs'][sel,0]<20.5)))
        detected.append(sel)
        # Expected additional stars in the same aperture in native g slices.
        bins=np.arange(19.,28.)
        forecasts.append(np.histogram(m[:,0],bins=bins,weights=total*w*z['integral'][i]*(1-c*response))[0])
    return np.asarray(result),np.asarray(forecasts)

def run(out,key,src):
    dest=out/'physical';dest.mkdir(exist_ok=True)
    fpath=dest/(key+'.json')
    if fpath.exists() and read(fpath).get('physical_version')==3 and read(fpath).get('source_grid')==src.name:return 'cached'
    zpath=src/(key+'.npz')
    with np.load(zpath) as handle:z=dict(handle)
    with np.load(out/'fields'/(key+'.npz')) as h:
        f=Field(**json.loads(str(h['field']))); stars=h['stars']; ext=h['ext'];ids=h['ids']
        area=np.unpackbits(h['area'])[:np.prod(h['shape'])].reshape(h['shape']).astype(bool)
        model=[h[k] for k in sorted(h) if k.startswith('model')]
    z['xy']=stars[z['idx'],:2]
    rng=np.random.default_rng(keyed(key+'-joint'))
    controls=key.startswith('control-')
    item=read(out/'inputs.json')[key]
    weights=z['native_importance'].astype(float);weights/=weights.sum()
    p=z['p'];fields={};info={}
    if not controls:
        spec=read(OLD/'spectra/targets.json')
        ll,p,fields,info=apply(key,z,(f,z['origin']),item['aliases'],spec,rng)
    else:ll=np.zeros(len(weights))
    lw=np.log(weights)+ll;w=np.exp(lw-logsumexp(lw))
    grid=z['dms'];idx=np.searchsorted(grid,z['dm'])
    # Rao-Blackwellize the native marginal, integrating ancillary factors in
    # each sampled bin. Unrepresented bins retain native support and are flagged.
    den=np.bincount(idx,weights,minlength=len(grid))
    aux=np.bincount(idx,w,minlength=len(grid))/np.where(den>0,den,1)
    aux[den==0]=1
    marginal=z['dm_weight']*aux;marginal/=marginal.sum()
    groups=basins(grid,marginal)
    best=max(groups,key=lambda g:marginal[g].sum())
    chosen=np.isin(idx,best);cw=weights*chosen
    if not cw.sum():raise ValueError('no latent samples in primary basin')
    cw/=cw.sum()
    top=int(np.argmax(marginal[best]));adopt_dm=float(grid[best[top]])
    near=chosen&(abs(z['dm']-adopt_dm)<.151)
    if not near.any():near=chosen
    j=int(np.flatnonzero(near)[np.argmax(w[near])])
    # Adopt one sampled interpretation; probability averaged over compatible states.
    within=chosen & (z['template']==z['template'][j]); mw=weights*within;mw/=mw.sum()
    pmap=mw@z.get('p_phot',z['p']);mres=cw@z['p']
    # Use a high-support joint state closest to the conditional central radius,
    # modal center, and dominant template of the adopted distance basin.
    tw=w*near;tw/=tw.sum();tt=np.bincount(z['template'],tw).argmax()
    ds,di=np.unique(z['delta'],axis=0,return_inverse=True)
    dc=ds[np.bincount(di,tw).argmax()]
    rs=np.unique(z['rh']);rr=rs[np.searchsorted(np.cumsum([tw[z['rh']==v].sum() for v in rs]),.5)]
    costs=abs(z['dm']-adopt_dm)/.15+abs(np.log(z['rh']/rr))+np.linalg.norm(z['delta']-dc,axis=1)/max(.2,rr)+(z['template']!=tt)*3
    j=int(np.argmin(np.where(chosen,costs,np.inf)))
    within=chosen&(z['template']==z['template'][j]);mw=weights*within;mw/=mw.sum()
    pmap=mw@z.get('p_phot',z['p'])
    bad=np.zeros(len(stars),bool)
    specfile=OLD/'motion'/(key+'.json')
    if specfile.exists():
        rejected=set(map(tuple,read(specfile).get('excluded_ids',[])))
        if rejected:bad=np.array([tuple(k) in rejected for k in ids])
    center=z['origin']+z['delta'][j]; rh=z['rh'][j]
    counts=local_counts(f,area,stars,ext,center,z['dm'][j],rh,locus(model[z['template'][j]]),z['limits'],bad)
    msum=mres.sum()
    # Machine scores use the native best basin, independent of external availability.
    basebest=max(basins(grid,z['dm_weight']),key=lambda b:z['dm_weight'][b].sum())
    ww=weights*np.isin(idx,basebest);ww/=ww.sum()
    native_prob=ww@z['p']
    dm0=grid[basebest[np.argmax(z['dm_weight'][basebest])]]
    valid=np.flatnonzero((abs(z['dm']-dm0)<.151)&(ww>0))
    jj=int(valid[np.argmax(ww[valid])]) if len(valid) else int(ww.argmax())
    # Use the weighted central radius, modal center and modal template, not a random draw.
    vals=np.unique(z['rh']);rh0=vals[np.searchsorted(np.cumsum([ww[z['rh']==v].sum() for v in vals]),.5)]
    ds,di=np.unique(z['delta'],axis=0,return_inverse=True)
    center0=z['origin']+ds[np.bincount(di,ww).argmax()]
    tt=np.bincount(z['template'],ww).argmax()
    native_counts=local_counts(f,area,stars,ext,center0,dm0,rh0,locus(model[tt]),z['limits'],bad)
    quality=dict(counts=native_counts,neff=float(native_prob.sum()**2/max(1e-30,native_prob@native_prob)),members=float(native_prob.sum()),after_top3=float(native_prob.sum()-np.sort(native_prob)[-3:].sum()))
    if controls and item.get('kind')=='rejected' and key not in {'control-28','control-50','control-N140'} or key.startswith('control-trial'):
        write_json(fpath,dict(physical_version=3,source_grid=src.name,quality=quality,score=read(src/(key+'.json'))['score'],
                             scope='native calibration endpoint',adopt_dm=float(dm0)))
        return 'calibrated'
    sample=rng.choice(len(w),size=512,replace=True,p=w)
    retention=rng.choice([.8,.9,1.],len(sample))
    values,fore=physical(rng,z,model,p,sample,retention)
    cols='dm distance_kpc theta_arcmin rh_pc MV living_mass_msun muV members bright_members'.split()
    if not np.isfinite(values).all():raise ValueError('nonfinite physical draw')
    summary={k:interval(x) for k,x in zip(cols,values.T)}
    modeinfo=[]
    for b in groups:
        mass=float(marginal[b].sum());k=np.isin(idx[sample],b)
        if mass<.01:continue
        modeinfo.append(dict(dm_peak=float(grid[b[np.argmax(marginal[b])]]),mass=mass,range=[float(grid[b[0]]),float(grid[b[-1]])],
                             physical={n:interval(x[k]) for n,x in zip(cols,values.T)} if k.any() else {},forecast=np.round(np.median(fore[k],axis=0),2).tolist() if k.any() else []))
    # Each sampled state gives a posterior expectation of the stellar g-band LF.
    edges=np.arange(14.,26.5,.5)
    stellar_lf=np.stack([np.histogram(z['obs'][:,0],bins=edges,weights=probs)[0] for probs in p[sample]])
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    ra,dec=f.sky(*(z['origin']+z['delta'][sample]).T)
    sky=SkyCoord(ra,dec,unit='deg').galactic
    dd=values[:,1];cx=dd*np.cos(sky.b.rad)*np.cos(sky.l.rad);cy=dd*np.cos(sky.b.rad)*np.sin(sky.l.rad);gz=.0208+dd*np.sin(sky.b.rad)
    rgal=np.sqrt((8.122-cx)**2+cy**2+gz**2)
    columns_extra={'Rgal_kpc':rgal,'Zgal_kpc':gz,'candidate_ra_deg':ra,'candidate_dec_deg':dec,'L_V_solar':10**((4.83-values[:,4])/2.5)}
    for name,v in columns_extra.items():summary[name]=interval(v)
    l,b=SkyCoord(*f.sky(*center),unit='deg').galactic.spherical.lon.deg,SkyCoord(*f.sky(*center),unit='deg').galactic.b.deg
    forecast_median=np.median(fore,axis=0)
    substantial=[m for m in modeinfo if m['mass']>=.1 and m['forecast']]
    if len(substantial)>1:
        first,second=sorted(substantial,key=lambda v:-v['mass'])[:2]
        diff=abs(np.array(first['forecast'])-second['forecast'])/np.sqrt(1+np.array(first['forecast'])+second['forecast'])
        ib=int(np.argmax(diff));forecast_reason='largest difference between material distance modes per shot noise'
    else:
        usable=np.flatnonzero((np.arange(19,27)+1>z['limits'][0])&(np.cumsum(forecast_median)>=3))
        ib=int(usable[0]) if len(usable) else 7;forecast_reason='predicted additional resolved population, conditional on achieved completeness'
    useful=np.flatnonzero(pmap>.2)
    separations=cKDTree(z['xy']).query(z['xy'][useful],k=2)[0][:,1]*60 if len(useful) and len(z['xy'])>1 else []
    forecast=dict(dereddened_native_g_bin=[19+ib,20+ib],predicted_additional=interval(fore[:,ib]),criterion=forecast_reason,
                  proposed_diameter_arcmin=float(12*rh),fwhm_arcsec=min(1.,float(np.quantile(separations,.1))*.55) if len(separations) else None)
    pm=fields.get('pm')
    pm_summary=[interval(col) for col in pm[sample].T] if pm is not None and info.get('astrometry',{}).get('n_quality',0)>=2 else []
    mode_sample=np.isin(idx[sample],best)
    coords=z['xy']-center
    # Test for angular structure within 3 half-light radii using equal-radii
    # rotations restricted to native valid coverage. Low-information moments
    # remain diagnostics and never define a dynamical class.
    spatial=[];null=[];angles=[]
    from ls_satsearch.data import sample_pixels
    for si in sample[mode_sample][:192]:
        ix=np.flatnonzero((rng.random(len(coords))<p[si])&(np.linalg.norm(coords,axis=1)<3*rh))
        if len(ix)<8:continue
        pp=coords[ix];rad=np.linalg.norm(pp,axis=1)
        def moment(x):
            vals,vec=np.linalg.eigh(x.T@x)
            return 1-np.sqrt(max(vals[0],0)/max(vals[1],1e-10)),np.rad2deg(np.arctan2(vec[0,1],vec[1,1]))%180
        e,pa=moment(pp);spatial.append(e);angles.append(pa)
        rot=rng.uniform(0,2*np.pi,(len(ix),64))
        xx=rad[:,None]*np.cos(rot);yy=rad[:,None]*np.sin(rot)
        vi,vj=sample_pixels(f,area,xx+center[0],yy+center[1]);ok=area[vi,vj]
        if ok.any(axis=1).all():
            jj=ok.argmax(axis=1);null.append(moment(np.column_stack((xx[np.arange(len(ix)),jj],yy[np.arange(len(ix)),jj])))[0])
    shape=dict(status='insufficient independent angular information',draws=len(null))
    if len(null)>=32:
        shape.update(moment_ellipticity=interval(spatial),mask_conditional_isotropic=interval(null))
        if np.quantile(spatial,.16)>np.quantile(null,.95):
            ang=np.deg2rad(np.array(angles)*2);mid=np.rad2deg(np.angle(np.mean(np.exp(1j*ang))))/2%180
            offsets=((np.array(angles)-mid+90)%180)-90
            shape.update(status='resolved angular anisotropy',position_angle_deg=mid,offset_interval_deg=interval(offsets))
    fit=read(src/(key+'.json'))
    np.savez_compressed(dest/(key+'.npz'),draws=values,columns=cols,galactocentric=rgal,zgal=gz,stellar_g_edges=edges,stellar_lf=stellar_lf,indices=sample,p_mem=pmap,conditional_p=w@p,source_id=z['ids'],indices_native=z['idx'],dm=grid,dm_p=marginal,dm_native=z['dm_weight'],forecast=fore,latent_weight=w,pm=fields.get('pm',np.empty((0,2))))
    write_json(fpath,dict(physical_version=3,source_grid=src.name,adopt_ra_dec=list(map(float,f.sky(*center))),properties=summary,sky=[float(l),float(b)],shape=shape,forecast=forecast,motion=pm_summary,modes=modeinfo,quality=quality,adopt=dict(x=float(center[0]),y=float(center[1]),dm=float(z['dm'][j]),rh_arcmin=float(rh),template=int(z['template'][j]),integral=float(z['integral'][j])),score=fit['score'],counts=counts,ancillary=info,
              posterior_ess=float(1/(w@w)),native_missing_mass=float(z['dm_weight'][den==0].sum()),fraction_edge=float(marginal[[0,-1]].sum()),draws=len(values)))
    return 'ok'
def one(args):
    try:return args[1],run(*args)
    except Exception:
        import traceback
        return args[1],traceback.format_exc()
if __name__=='__main__':
    out=Path(sys.argv[1]); folder=out/'inference'/sys.argv[2]; workers=int(sys.argv[3])
    files=[p for p in sorted(folder.glob('*.json')) if read(p).get('version')==2]
    with ProcessPoolExecutor(workers) as pool:
        for name,result in pool.map(one,[(out,p.stem,folder) for p in files]):print(name,result,flush=True)

