"""Coadd support on the original DR11 equal-area lattice. Keep discovery and display distinct."""
from pathlib import Path
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import json,sys,time
import numpy as np
import fitsio
from astropy.wcs import WCS
from ls_satsearch.data import Field,regional_primary,select,REQUIRED,OPTIONAL
from ls_satsearch.fields import Census
from ls_satsearch.run import field_cache
from scripts.v14_post_images import ROOT,WCS_KEYS
from scripts.v20_inputs import DATA,read
from scripts.v20_window import bricks
from scripts.v22_audit import keys,TEST,save

@lru_cache(1)
def census():return Census(DATA)
def image(pre,kind,ra,dec):
    path=Path(f'{pre}-{kind}.fits.fz')
    result=np.zeros(len(ra),dtype='i4' if kind=='maskbits' else 'f4')
    if not path.exists():return result,np.zeros(len(ra),bool)
    with fitsio.FITS(path) as hd:
        h=hd[1];w=WCS({k:v for k,v in dict(h.read_header()).items() if k.startswith(WCS_KEYS)},naxis=2)
        x,y=np.rint(w.world_to_pixel_values(ra,dec)).astype(int)
        ny,nx=h.get_dims();valid=(x>=0)&(y>=0)&(x<nx)&(y<ny)
        if valid.any():
            u,v=x[valid],y[valid];i,j=int(u.min()),int(v.min())
            if len(u)>8000:
                result[valid]=h.read()[v,u]
            else:
                tile=h[j:int(v.max())+1,i:int(u.max())+1]
                result[valid]=tile[v-j,u-i]
    return result,valid&np.isfinite(result)
def sources(f,center,cfg,scan):
    try:
        fc,raw,_,_=field_cache(ROOT,DATA,scan['field'],cfg,None,cache_only=True)
        assert fc==f
    except FileNotFoundError:
        # For retired field caches restrict reads to intersecting primary
        # Tractor bricks. Verify exact selected source identity below.
        tab=bricks(ROOT,cfg['region'])
        ra,dec=f.sky(*center)
        tab=tab[(abs(tab['DEC']-dec)<1.7)&(abs((tab['RA']-ra+180)%360-180)*np.cos(np.deg2rad(f.dec))<1.8)]
        blocks=[]
        for b in tab:
            xx,yy=f.xy(np.array([b['RA1'],b['RA2']]),np.array([b['DEC1'],b['DEC2']]))
            if xx.min()>center[0]+58 or xx.max()<center[0]-58 or yy.min()>center[1]+58 or yy.max()<center[1]-58:continue
            name=b['BRICKNAME'].strip()
            path=ROOT/cfg['region']/'tractor'/name[:3]/f'tractor-{name}.fits'
            if not path.exists():continue
            with fitsio.FITS(path) as h:
                names={v.upper():v for v in h[1].get_colnames()}
                cat=h[1].read(columns=[names[j] for j in (*REQUIRED,*OPTIONAL,'BRICK_PRIMARY') if j in names],upper=True)
                blocks.append(cat[cat['BRICK_PRIMARY']])
        raw=np.concatenate(blocks)
    pieces=[]
    for start in range(0,len(raw),131072):
        p=raw[start:start+131072];x,y=f.xy(p['RA'],p['DEC'])
        pieces.append(p[(abs(x-center[0])<58)&(abs(y-center[1])<58)])
    return np.concatenate(pieces)
def one(job):
    root,k,name=job;prev=root.parent/'candidate_completion_20261212';d=root/'maps'/name
    if d.with_suffix('.json').exists():return
    t=time.monotonic()
    spec=read(read(prev/'inputs.json')[k]['binding']['scan'])
    with np.load(prev/'fields'/(k+'.npz')) as h:
        f=Field(**json.loads(str(h['field'])));cfg=json.loads(str(h['config']));center=h['centre']
        frozen=np.unpackbits(h['area'])[:np.prod(h['shape'])].reshape(h['shape']).astype(bool)
        old=h['ids'];original=h['stars']
    reg=cfg.setdefault('region','south');size=len(frozen);pix=2*f.limit/size
    axis=(np.arange(size)+.5)*pix-f.limit
    a,b=[np.flatnonzero(abs(axis-z)<=58-pix/2) for z in center];xx,yy=np.meshgrid(axis[a],axis[b])
    ra,dec=f.sky(xx,yy);region=regional_primary(ra,dec,reg)
    scan=spec['field'];survey=scan.get('survey')
    accept=census().accept(ra,dec,survey) if survey is not None else np.ones(ra.shape,bool)
    primary=scan.get('native_primary',cfg.get('regional_primary',reg=='north'))
    br=bricks(ROOT,reg);ra0,dec0=f.sky(*center)
    near=br[(abs(br['DEC']-dec0)<1.6)&(abs((br['RA']-ra0+180)%360-180)*np.cos(np.deg2rad(f.dec))<1.8)]
    bits=np.zeros(xx.shape,'i4');owner=np.zeros(xx.shape,'i2');foot=np.zeros(xx.shape,bool)
    dep=np.zeros((2,*xx.shape),'f4');exp=np.zeros_like(dep,dtype='u1');whole=foot.copy()
    names=['none']
    for row in near:
        ix=((ra[0]-row['RA1'])%360<(row['RA2']-row['RA1'])%360)
        iy=(dec[:,0]>=row['DEC1'])&(dec[:,0]<row['DEC2'])
        if not ix.any() or not iy.any():continue
        mask=iy[:,None]&ix[None,:];assert not owner[mask].any()
        brick=row['BRICKNAME'].strip();pre=ROOT/reg/'coadd'/brick[:3]/brick/('legacysurvey-'+brick)
        owner[mask]=len(names);names.append(brick)
        whole[mask]=row['PSFDEPTH_G']>0 and row['PSFDEPTH_R']>0
        u,v=ra[mask],dec[mask]
        bits[mask],foot[mask]=image(pre,'maskbits',u,v)
        for j,band in enumerate('gr'):
            m,ok=image(pre,'nexp-'+band,u,v);exp[j,mask]=np.where(ok,m.clip(0,255),0)
            iv,good=image(pre,'depth-'+band,u,v)
            dep[j,mask]=np.where(good&(iv>0),22.5-2.5*np.log10(5/np.sqrt(np.maximum(iv,1.e-20))),0)
    veto=sum(1<<i for i in {0,*cfg['reject_maskbits']})
    native=foot&(exp>0).all(0)&((bits&veto)==0)
    catalog=region if primary else np.ones_like(native)
    science=frozen[np.ix_(b,a)];recon=native&whole&catalog&accept
    display=native&catalog&(dep>0).all(0)
    why=np.select([owner==0,~foot,(exp==0).all(0),exp[0]==0,exp[1]==0,(bits&veto)!=0,~catalog,(dep==0).any(0),~whole,~accept,~science],np.arange(1,12),0).astype('u1')
    raw=sources(f,center,cfg,spec);frozen[:]=False;frozen[np.ix_(b,a)]=display|science
    stars,_,valid,mags,chosen=select(raw,f,frozen,cfg)
    ids=np.column_stack([raw[key][chosen] for key in ('RELEASE','BRICKID','OBJID')])
    flags={col:raw[col][chosen] for col in ('FITBITS','MASKBITS','FRACFLUX_G','FRACFLUX_R','RCHISQ_G','RCHISQ_R') if col in raw.dtype.names}
    ext=valid&np.isin(np.char.strip(raw['TYPE'].astype('U')),['REX','EXP','DEV','SER'])
    xy=np.stack(f.xy(raw['RA'][ext],raw['DEC'][ext]),axis=-1)
    err=np.column_stack([1.085736/(raw['FLUX_'+s][ext]*np.sqrt(raw['FLUX_IVAR_'+s][ext])) for s in 'GR'])
    extended=np.column_stack([xy,mags[ext],err])
    np.savez_compressed(d.with_suffix('.npz'),stars=stars,ids=ids,ext=extended,**flags,depth=dep.astype('f2'),exposures=exp,
        x=a,y=b,bits=bits,brick=owner,whole=whole,primary=region,census=accept,loaded=catalog,display=display,science=science,reason=why)
    missing=len(set(map(tuple,old))-set(map(tuple,ids)))
    lost=np.array([tuple(uid) not in setids for setids in [set(map(tuple,ids))] for uid in old])
    assert np.all(abs(original[lost,:2]-center).max(1)>=58-pix-1e-7)
    info=dict(region=reg,primary=primary,bricks=names,missing_ids=missing,census=survey,old_n=len(old),context_n=len(ids),
              reconstruction_delta=int(np.count_nonzero(science^recon)),frozen_without_depth=int(np.sum(science&~display)),
              cell=pix,origin=center,reason=np.bincount(why.ravel(),minlength=12),seconds=time.monotonic()-t)
    save(d.with_suffix('.json'),info)
    print(name,info['seconds'],missing,info['reconstruction_delta'],info['frozen_without_depth'],info['context_n'],flush=True)
def jobs(root,stage):
    for k,n in keys(root).items():
        if stage=='test' and n.startswith('DR11') and int(n[-3:]) not in TEST:continue
        if stage=='pilot' and n not in ['DR11-007','DELVE4','NGC288']:continue
        if stage=='rest' and (not n.startswith('DR11') or int(n[-3:]) in TEST):continue
        if stage not in ['test','pilot','all','rest'] and n not in stage.split(','):continue
        yield root,k,n
def run(fn,folder):
    root=Path(sys.argv[1]);(root/folder).mkdir(exist_ok=True)
    with ProcessPoolExecutor(int(sys.argv[3])) as pool:list(pool.map(fn,jobs(root,sys.argv[2])))
if __name__=='__main__':run(one,'maps')
