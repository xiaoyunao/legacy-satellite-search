"""Measure local alternatives at the same native coordinates and photometric limits."""
from pathlib import Path
import os,csv,json,sys
from functools import lru_cache
import numpy as np
import fitsio
from scipy.spatial import cKDTree
from ls_satsearch.search import CMD
from ls_satsearch.data import Field
from scripts.v20_inputs import read,write_json,OLD
from scripts.v21_catalog import previous
from scripts.v21_loci import field_loci
from scripts.v14_post_images import stamp,bricknames,ROOT

def elliptical(xy,origin,pa,q):
    a=np.deg2rad(pa);vx,vy=(xy-np.asarray(origin)).T
    major=vx*np.sin(a)+vy*np.cos(a);minor=vx*np.cos(a)-vy*np.sin(a)
    return np.hypot(major,minor/q),np.arctan2(minor/q,major)

def project(f,ra,dec):return np.stack(f.xy(ra,dec),axis=-1)

@lru_cache(maxsize=2)
def galaxies(region):
    p=ROOT/region # SGA is shared across coadds within the instrument
    gals=fitsio.read(ROOT/'masking'/f'SGA2025-ellipse-v1.6-dr11-{region}.kd.fits',ext=1,lower=True,columns=['ra','dec','diam','ba','pa','ref_id','ref_cat'])
    return gals[(gals['diam']>0)&(gals['ba']>0)&(gals['ba']<=1)&(gals['pa']>=0)]

def galaxy(f,c,region):
    g=galaxies(region);ra,dec=f.sky(*c)
    nearby=g[(abs(g['dec']-dec)<=np.maximum(.25,2*g['diam']/60))&(abs((g['ra']-ra+180)%360-180)*np.cos(np.deg2rad(dec))<=np.maximum(.25,2*g['diam']/60))]
    if not len(nearby):return None
    ctr=project(f,nearby['ra'],nearby['dec']);r,_=elliptical(c[None,:],ctr,nearby['pa'],nearby['ba'])
    j=(r/(nearby['diam']/2)).argmin();g=nearby[j];s=r[j]/(g['diam']/2)
    if s>3:return None
    name=g['ref_cat']; name=name.decode() if isinstance(name,bytes) else str(name)
    return dict(name=f"{name.strip()}:{g['ref_id']}",arcmin=float(np.linalg.norm(c-ctr[j])),elliptical_radius=s,center=ctr[j].tolist(),pa=float(g['pa']),ba=float(g['ba']),major_arcmin=float(g['diam']/2))

def images(f,stars,ids,ranking,reg,gal):
    stamps=[]
    for j in ranking:
        rel,bid,oid=ids[j];name=bricknames(reg).get(int(bid))
        if not name:continue
        prefix=ROOT/reg/'coadd'/name[:3]/name/('legacysurvey-'+name)
        sky=f.sky(*stars[j,:2]);bands={}
        for band in 'gr':
            arr=[stamp(Path(f'{prefix}-{what}-{band}.fits.fz'),*sky) for what in ('image','model','invvar')]
            if any(x is None for x in arr):continue
            img,model,ivar=arr;yy,xx=np.ogrid[-7:8,-7:8];on=(xx**2+yy**2<=16)&(ivar>0)&np.isfinite(img+model+ivar)
            if on.sum()<12:continue
            residual=(img-model)[on];bands[band]=dict(rms=float(np.sqrt(np.mean(residual**2*ivar[on]))),fraction=float(abs(residual).sum()/max(abs(img[on]).sum(),1e-12)))
        if bands:
            ingr=gal and elliptical(stars[j,None,:2],gal['center'],gal['pa'],gal['ba'])[0][0]<=gal['major_arcmin']
            suspect=bool(ingr and all(b in bands and bands[b]['rms']>2 and bands[b]['fraction']>.5 for b in 'gr'))
            stamps.append(dict(index=int(j),id=list(map(int,ids[j])),suspect=suspect,bands=bands))
    return stamps

def measure(out,k,hostdata):
    dest=out/'environment'/(k+'.json')
    if dest.exists():
        cached=read(dest)
        if (not cached['host'] or cached.get('arc_sampling_version')==2) and (not k.startswith('control') or cached.get('geometry_version')==2):return
    old=previous(out);p=read(old/'physical'/(k+'.json'))
    # Fixed native fit geometry is identical after correcting the display/counting locus.
    meta=p.get('adopt',{});work=read(out/'inputs.json')[k];reg=read(work['binding']['scan'])['config'].get('region','south')
    with np.load(old/'fields'/(k+'.npz')) as h:
        f=Field(**json.loads(str(h['field']))); area=np.unpackbits(h['area'])[:np.prod(h['shape'])].reshape(h['shape']).astype(bool)
        stars=h['stars'];ids=h['ids'];c=np.array([meta['x'],meta['y']]) if meta else h['centre'];ext=h['ext']
    fit=read(old/'inference'/p['source_grid']/(k+'.json'));maxmag=fit['limits'];dm=meta.get('dm',p.get('adopt_dm'));rh=meta.get('rh_arcmin',1.5)
    template=meta.get('template',0)
    if not meta:
        from scripts.v20_physical import basins
        with np.load(old/'inference'/p['source_grid']/(k+'.npz')) as z:
            grid=z['dms']; best=max(basins(grid,z['dm_weight']),key=lambda b:z['dm_weight'][b].sum())
            weights=z['native_importance']*np.isin(np.searchsorted(grid,z['dm']),best); weights/=weights.sum()
            rad=np.unique(z['rh']); rh=rad[np.searchsorted(np.cumsum([weights[z['rh']==v].sum() for v in rad]),.5)]
            shifts,j=np.unique(z['delta'],axis=0,return_inverse=True);c=z['origin']+shifts[np.bincount(j,weights).argmax()]
            template=np.bincount(z['template'],weights).argmax()
    iso=field_loci(out,k)[0][template]
    keep=((stars[:,2:4]>=14)&(stars[:,2:4]<=maxmag)).all(1)
    badfile=old/'residual'/(k+'.json');bad=set(map(tuple,read(badfile)['native_ids'])) if badfile.exists() else set()
    spec=OLD/'motion'/(k+'.json')
    if spec.exists():bad.update(map(tuple,read(spec).get('excluded_ids',[])))
    if bad:keep&=np.array([tuple(i) not in bad for i in ids])
    def sequence(dm):
        ok=keep.copy();ok[keep]=CMD.top_hat(stars[keep,2:4],stars[keep,4:6],dm,iso);return ok
    seq=sequence(dm);host=None
    for h in hostdata:
        if (k,h['name'].lower()) in {('control-24','delve 5'),('control-119','delve 4')}:continue
        ctr=project(f,float(h['ra']),float(h['dec']));hl=float(h['rhalf']);q=max(.05,1-float(h['ellipticity'] or 0));pa=float(h['position_angle'] or 0)
        r,theta=elliptical(c[None,:],ctr,pa,q);sep=np.linalg.norm(c-ctr);norm=float(r[0]/hl)
        if sep>max(2,3*hl) or (host and norm>=host['elliptical_radius']):continue
        host=dict(name=h['name'],arcmin=sep,elliptical_radius=norm,theta=theta[0],q=q,pa=pa,center=ctr.tolist(),major=hl,
                  assumed_round=not bool(h['ellipticity']),dm=float(h['distance_modulus']) if h['distance_modulus'] else None)
    gal=galaxy(f,c,reg);rad=max(.35,1.5*rh)
    # Use disjoint apertures. Compare median faint-star effective point-source depths in both bands.
    dtree=cKDTree(stars[:,:2]);pix=2*f.limit/len(area)
    offsets=(np.arange(51)+.5)/51*2*rad-rad
    off=np.stack(np.meshgrid(offsets,offsets),axis=-1).reshape(-1,2);off=off[np.linalg.norm(off,axis=1)<rad]
    def aperture(x):
        ix=dtree.query_ball_point(x,rad);idx=np.asarray(ix,int)
        ij=np.floor((off+x+f.limit)/pix).astype(int);ok=(ij>=0).all(1)&(ij<len(area)).all(1)
        coverage=area[ij[ok,1],ij[ok,0]].sum()/len(ij)
        faint=idx[(stars[idx,2]>21)&(stars[idx,2]<23)&(stars[idx,4:6]>0).all(1)]
        dep=np.median(stars[faint,2:4]-2.5*np.log10(5*stars[faint,4:6]/1.085736),axis=0) if len(faint)>=3 else None
        return idx,coverage,dep
    idx,cov,dep=aperture(c);on=int(seq[idx].sum())
    ann=(np.linalg.norm(stars[:,:2]-c,axis=1)>=3.5*rh)&(np.linalg.norm(stars[:,:2]-c,axis=1)<=6*rh)
    # Native image/model stamps of the most influential stars, or nearest selected sources on negative controls.
    post=old/'physical'/(k+'.npz')
    if post.exists():
        with np.load(post) as z:
            ii=z['indices_native'];pp=z['p_mem'];order=ii[np.argsort(-pp)[:10 if gal else 3]]
    else:order=idx[seq[idx]][:3]
    stamps=images(f,stars,ids,order,reg,gal)
    suspect=[r['index'] for r in stamps if r['suspect']]
    clipped=seq.copy();clipped[suspect]=False
    hseq=sequence(host['dm']) if host and host['dm'] is not None else None
    ctrs=[];positions=[]
    angles=np.arange(72)*2*np.pi/72
    if host:
        rr=host['major']*host['elliptical_radius']
        steps=int(np.clip(np.ceil(2*np.pi*rr/max(.25,rad/2)),72,8192))
        t=2*np.pi*np.arange(steps)/steps+host['theta'];pa=np.deg2rad(host['pa']);q=host['q']
        positions=host['center']+rr*np.column_stack([np.cos(t)*np.sin(pa)+q*np.sin(t)*np.cos(pa),np.cos(t)*np.cos(pa)-q*np.sin(t)*np.sin(pa)])
    else:
        positions=c+max(3*rad,4.)*np.column_stack([np.cos(angles),np.sin(angles)])
    for xy in positions:
        if np.linalg.norm(xy-c)<2.1*rad or np.any(abs(xy-c)>45) or any(np.linalg.norm(xy-v['xy'])<2.1*rad for v in ctrs):continue
        ii,coverage,depth=aperture(xy)
        if cov<=0 or coverage<.65 or abs(coverage-cov)>.12 or dep is None or depth is None or np.max(abs(depth-dep))>.45:continue
        ctrs.append(dict(xy=xy.tolist(),coverage=coverage,depth=depth.tolist(),count=int(seq[ii].sum()),host_count=int(hseq[ii].sum()) if hseq is not None else None,distinct=int((seq[ii]&~hseq[ii]).sum()) if hseq is not None else None))
    pred=None;local=None
    if ctrs:
        counts=np.array([v['count']*cov/v['coverage'] for v in ctrs]);pred=float(np.median(counts));local=(1+int((counts>=on).sum()))/(len(counts)+1)
    host_gradient=None
    if host and len(ctrs)>=5:
        points=np.array([x['xy'] for x in ctrs])-c;scale=max(1,np.linalg.norm(points,axis=1).max())
        X=np.column_stack([np.ones(len(points)),points/scale]);y=np.array([v['count']*cov/v['coverage'] for v in ctrs])
        # Same elliptical radius fixes the radial host term. Fit residual azimuthal gradients.
        coef=np.linalg.lstsq(X,y,rcond=None)[0];host_gradient=float(max(0,coef[0]))
    write_json(dest,dict(geometry_version=2,arc_sampling_version=2,host=host,galaxy=gal,core_on=on,core_area_fraction=cov,depth=dep.tolist() if dep is not None else None,
              host_on=int(hseq[idx].sum()) if hseq is not None else None,candidate_only_on=int((seq[idx]&~hseq[idx]).sum()) if hseq is not None else None,
              galaxy_removed_on=int(on-clipped[idx].sum()),remaining_on=int(clipped[idx].sum()),annulus_count=int(clipped[ann].sum()),
              matched=ctrs,matched_median=pred,matched_rank=local,host_gradient_prediction=host_gradient,stamps=stamps))
def main(out,stage):
    (out/'environment').mkdir(exist_ok=True)
    hostdata=list(csv.DictReader(open('references/census_comparison/host_geometry_20261212.csv')))
    keys=list(read(out/'reconciliation.json')['mapping'])
    controls=[v['key'] for v in read(previous(out)/'control_diagnostics.json') if v['cohort']=='calibration' and v['score']>=1196.74]
    if stage=='positives':keys=['control-119','control-24']
    if stage=='hosts':keys=[p.stem for p in (out/'environment').glob('*.json') if read(p)['host']]
    from concurrent.futures import ProcessPoolExecutor
    from functools import partial
    with ProcessPoolExecutor(3) as pool:
        for k, _ in zip(keys if stage!='controls' else controls, pool.map(partial(measure,out,hostdata=hostdata),keys if stage!='controls' else controls)):
            print(k,flush=True)
if __name__=='__main__':main(Path(sys.argv[1]),sys.argv[2])
