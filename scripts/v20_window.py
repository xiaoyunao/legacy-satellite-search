"""Reconstruct a bounded window on the original exposure/mask pixel lattice."""
import os
from functools import lru_cache
from pathlib import Path
import numpy as np
from ls_satsearch.data import Field,load_bricks,regional_primary,sweeps,_sample_brick,select
from ls_satsearch.search import load_isochrone
from ls_satsearch.fields import Census
from ls_satsearch.run import sha
from scripts.v14_post_review import DATA
from scripts.v18_objects import read

@lru_cache(2)
def bricks(root,region):
    return load_bricks(root,region)

def window(binding,half=58):
    scan=read(binding['scan']);spec=scan['field'];cfg=dict(scan['config']);region=cfg.setdefault('region','south')
    f=Field(spec['ra'],spec['dec'],spec['width'],min(cfg['radii_arcmin'])/3,buffer=spec.get('buffer_arcmin',102))
    x,y=f.xy(float(binding['mode']['fit_ra_deg']),float(binding['mode']['fit_dec_deg']))
    root=Path(os.environ['LS_DR11_ROOT']);raw,source=sweeps(root,f,region)
    if any(scan['inputs'][k]!=v for k,v in source.items()):raise ValueError('different sweep inventory')
    xx,yy=f.xy(raw['RA'],raw['DEC']);k=(abs(xx-x)<half)&(abs(yy-y)<half)
    primary=spec.get('native_primary',cfg.get('regional_primary',region=='north'))
    if primary:k&=regional_primary(raw['RA'],raw['DEC'],region)
    raw=raw[k]
    sub=cfg['coverage_subdivision'];size=sub*f.n;cell=f.step/sub
    axis=(np.arange(size)+.5)*cell-f.limit
    ix=np.flatnonzero(abs(axis-x)<half+2*cell);iy=np.flatnonzero(abs(axis-y)<half+2*cell)
    ra,_=f.sky(axis[ix],0);_,dec=f.sky(0,axis[iy])
    area=np.zeros((size,size),bool);catalog=bricks(root,region)
    near=f.overlap(catalog['RA1'],catalog['RA2'],catalog['DEC1'],catalog['DEC2'])
    census=Census(DATA) if spec.get('survey') is not None else None
    missing=set(scan['inputs']['area_bricks_missing_products'])
    for b in catalog[near&(catalog['PSFDEPTH_G']>0)&(catalog['PSFDEPTH_R']>0)]:
        a=np.flatnonzero((ra-b['RA1'])%360<(b['RA2']-b['RA1'])%360)
        d=np.flatnonzero((dec>=b['DEC1'])&(dec<b['DEC2']))
        if not len(a) or not len(d):continue
        name=b['BRICKNAME'].strip()
        _,_,_,local=_sample_brick((root,name,a,d,ra[a],dec[d],sum(1<<v for v in cfg['reject_maskbits']),region))
        if (local is None)!=(name in missing):raise ValueError('native exposure availability changed')
        if local is None:continue
        rg,dg=np.meshgrid(ra[a],dec[d])
        if primary:local&=regional_primary(rg,dg,region)
        if census is not None:local&=census.accept(rg,dg,spec['survey'])
        area[np.ix_(iy[d],ix[a])]=local
    sample,_,valid,mags,chosen=select(raw,f,area,cfg)
    path=DATA/'resources'/cfg['isochrone']
    if sha(path)!=scan['model_sha256']:raise ValueError('changed native template')
    return f,area,raw,sample,valid,mags,load_isochrone(path),cfg,raw[['RELEASE','BRICKID','OBJID']][chosen]

if __name__=='__main__':
    from scripts.v20_inputs import read,phot
    import sys
    p=Path(sys.argv[1]);item=read(p/'inputs.json')['DR11-C014']['binding']
    f,a,_,s,*_=window(item);_,b,_,t,*_=phot.local_data(item,58)
    ax=(np.arange(len(a))+.5)*2*f.limit/len(a)-f.limit
    x,y=f.xy(float(item['mode']['fit_ra_deg']),float(item['mode']['fit_dec_deg']))
    sl=np.ix_(abs(ax-y)<58,abs(ax-x)<58)
    assert np.array_equal(a[sl],b[sl]) and np.array_equal(s,t)
    print('exact mask pixels',a[sl].size,'identical stellar rows',len(s))

