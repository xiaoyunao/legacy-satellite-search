"""Audit independent native brick support against frozen searched WCS geometry."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
from time import monotonic

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import fitsio
import numpy as np
from scipy.spatial import cKDTree
import shapely

from ls_satsearch.data import Field, load_bricks
from ls_satsearch.expansion import unit
from ls_satsearch.run import sha, write_csv, write_json
from scripts.v14_closure_controls import geometry_inputs
from scripts.v14_mask_tiles import cache_key

ROOT=Path('results/v14')
PIXEL=360**2 / np.pi / (12*512**2)
REJECT=sum(1<<b for b in (0,1,5,6,10,19))


def points(data):
    arrays=[]
    for region in ('north','south'):
        with np.load(data/f'{region}_brick_grid.npz',allow_pickle=False) as f:
            arrays.append(dict(ra=f['ra'],dec=f['dec'],clean=f['clean'],
                               region=np.full(len(f['ra']),region),
                               layer=f['census'] if region=='south' else np.full(len(f['ra']),-1)))
        with np.load(data/f'{region}_outside_primary.npz',allow_pickle=False) as f:
            arrays.append(dict(ra=f['ra'],dec=f['dec'],clean=np.zeros(len(f['ra']),bool),
                               region=np.full(len(f['ra']),region),layer=np.full(len(f['ra']),-2)))
    return {k:np.concatenate([r[k] for r in arrays]) for k in arrays[0]}


def overlay(grid,reg,vectors):
    ra,dec=grid['ra'],grid['dec']
    y=np.sin(np.deg2rad(dec))
    order=ra.argsort()
    x=ra[order]
    scan=np.zeros(len(ra),bool)
    qualified=scan.copy()
    scan_same_native=scan.copy()
    cores=scan.copy()
    lookup={cache_key(r,reg):r for r in reg['records']}
    seam=[]
    for i,v in enumerate(vectors):
        key=v['cache_key']
        record=lookup[key]
        for label,bounds in enumerate(v['bounds']):
            if bounds is None:
                continue
            lo,hi=np.searchsorted(x,[bounds[0],bounds[2]],side='left')
            cand=order[lo:hi]
            cand=cand[(y[cand]>=bounds[1])&(y[cand]<=bounds[3])]
            file=Path(reg['cache'])/f'{key}-{label}.wkb'
            if not len(cand) and 'north_single_native' not in record['field']:
                continue
            raw=file.read_bytes()
            from hashlib import sha256
            if sha256(raw).hexdigest()!=v['geometry_sha256'][file.name]:
                raise ValueError(f'Changed WCS geometry: {key}')
            geom=shapely.from_wkb(raw)
            hit=cand[shapely.intersects_xy(geom,ra[cand],y[cand])]
            scan[hit]=True
            scan_same_native[hit[grid['region'][hit]==record['region']]]=True
            if v['classification']=='qualified_discovery':
                qualified[hit]=True
            if 'north_single_native' in record['field']:
                seam.append((record['field'],geom,v['classification']))
        geometry=record['geometry']
        field=Field(*geometry)
        # Use the longitude ordering for a conservative rectangular superset.
        spread=min(180.,field.width/max(.001,np.cos(np.deg2rad(min(89.99,abs(field.dec)+field.width)))))
        chunks=[]
        if field.ra-spread<0:
            chunks.append((360+field.ra-spread,360))
        if field.ra+spread>360:
            chunks.append((0,field.ra+spread-360))
        chunks.append((max(0,field.ra-spread),min(360,field.ra+spread)))
        for left,right in chunks:
            lo,hi=np.searchsorted(x,[left,right])
            cand=order[lo:hi]
            cand=cand[(~cores[cand])&(abs(dec[cand]-field.dec)<=field.width)]
            if len(cand):
                xx,yy=field.xy(ra[cand],dec[cand])
                cores[cand[(abs(xx)<field.width*30)&(abs(yy)<field.width*30)]]=True
        if (i+1)%1500==0:
            print('overlay',i+1,flush=True)
    assert np.all(~qualified|scan)
    return scan,qualified,scan_same_native,cores,seam


def native_status(root,region,ra,dec,bricks,tree):
    _, idx=tree.query(unit(ra,dec),k=4)
    b=bricks[idx]
    inside=((ra[:,None]-b['RA1'])%360<(b['RA2']-b['RA1'])%360)&(
        dec[:,None]>=b['DEC1'])&(dec[:,None]<b['DEC2'])
    pos,other=np.where(inside)
    result=np.full(len(ra),'outside_native_brick',dtype='U28')
    brick_ids=idx[pos,other]
    for j in np.unique(brick_ids):
        ii=pos[brick_ids==j]
        row=bricks[j]
        name=row['BRICKNAME'].strip()
        if row['PSFDEPTH_G']<=0 or row['PSFDEPTH_R']<=0:
            result[ii]='no_gr_brick_depth'
            continue
        prefix=root/region/'coadd'/name[:3]/name/f'legacysurvey-{name}'
        paths=[Path(f'{prefix}-{kind}.fits.fz') for kind in ('maskbits','nexp-g','nexp-r')]
        if not all(p.is_file() for p in paths):
            result[ii]='missing_coadd_products'
            continue
        with fitsio.FITS(paths[0]) as m, fitsio.FITS(paths[1]) as g, fitsio.FITS(paths[2]) as r:
            header=dict(m[1].read_header())
            keys=('CTYPE','CUNIT','CRPIX','CRVAL','CDELT','CD1_','CD2_','PC1_','PC2_','PV')
            wcs=WCS({k:v for k,v in header.items() if k.startswith(keys)},naxis=2)
            xp,yp=np.rint(wcs.world_to_pixel_values(ra[ii],dec[ii])).astype(int)
            ny,nx=m[1].get_dims()
            for k,x,y in zip(ii,xp,yp,strict=True):
                if not (0<=x<nx and 0<=y<ny):
                    result[k]='outside_native_wcs'
                elif min(int(g[1][y:y+1,x:x+1].item()),int(r[1][y:y+1,x:x+1].item()))<=0:
                    result[k]='no_native_gr_exposure'
                elif int(m[1][y:y+1,x:x+1].item())&REJECT:
                    result[k]='rejected_native_maskbits'
                else:
                    result[k]='good_native_gr'
    return result


def fine(grid,scan,cores,out):
    rng=np.random.default_rng(20261209)
    root=Path(os.environ['LS_DR11_ROOT'])
    sample_rows=[]
    # Minimal production spatial template. 64 equal-area test points per aperture.
    off=np.arange(64)
    ang=off*np.pi*(3-np.sqrt(5))
    inner=.75*np.sqrt((off+.5)/64)
    outer=np.sqrt(1.75**2+(3**2-1.75**2)*((off+.5)/64))
    for region in ('north','south'):
        bricks=load_bricks(root,region)
        tree=cKDTree(unit(bricks['RA'],bricks['DEC']))
        for inside in (True,False):
            pool=np.flatnonzero((grid['region']==region)&(~scan)&(cores==inside))
            if not len(pool):
                continue
            take=rng.choice(pool,min(len(pool),96),replace=False)
            ra,dec=grid['ra'][take],grid['dec'][take]
            state=native_status(root,region,ra,dec,bricks,tree)
            for k,count in Counter(state).items():
                sample_rows.append(dict(region=region,in_completed_geometric_core=inside,
                    coarse_population=len(pool),sample=len(take),native_state=k,count=count,
                    estimate_deg2=count/len(take)*len(pool)*PIXEL))
            good=np.flatnonzero(state=='good_native_gr')
            use=rng.choice(good,min(len(good),20),replace=False)
            if len(use):
                dr=np.concatenate((inner,outer))[None,:]
                aa=np.concatenate((ang,ang))[None,:]
                centre=SkyCoord(ra[use,None]*u.deg,dec[use,None]*u.deg)
                cir=centre.directional_offset_by(aa*u.rad,dr*u.arcmin)
                result=native_status(root,region,cir.ra.deg.ravel(),cir.dec.deg.ravel(),bricks,tree)
                vals=(result.reshape(-1,2,64)=='good_native_gr').mean(axis=2)
                # Centre-level sampling precision is binomial within each stratum.
                sample_rows.append(dict(region=region,in_completed_geometric_core=inside,
                    coarse_population=len(pool),sample=len(use),native_state='native_apertures_pass_0p5arcmin',
                    count=int(((vals[:,0]>=.75)&(vals[:,1]>=.60)).sum()),estimate_deg2=None))
    write_csv(out/'coverage_native_sample.csv',sample_rows)


def main(out):
    if not os.getenv('SLURM_JOB_ID'):
        raise RuntimeError('Use allocated CPUs')
    start=monotonic()
    data=Path(os.environ['LS_SAT_DATA'])/'runs/v14'
    reg,records,inputs=geometry_inputs()
    grid=points(data)
    out.mkdir(parents=True,exist_ok=False)
    scan,qualified,same,cores,seam=overlay(grid,reg,records)
    rows=[]
    for region in ('north','south'):
        for layer in sorted(set(grid['layer'][grid['region']==region])):
            for clean in (True,False):
                use=(grid['region']==region)&(grid['layer']==layer)&(grid['clean']==clean)
                if not use.any():
                    continue
                counts={k:int((use&v).sum()) for k,v in dict(target=np.ones(len(scan),bool),
                    scanned=scan,qualified=qualified,scanned_not_qualified=scan&~qualified,
                    missing_scan=~scan,residual_inside_geometric_core=~scan&cores,
                    residual_outside_geometric_core=~scan&~cores,covered_by_other_native=scan&~same).items()}
                rows.append(dict(region=region,census_layer=int(layer),primary_quality=clean,
                                 **{k+'_cells':v for k,v in counts.items()},
                                 **{k+'_deg2':v*PIXEL for k,v in counts.items()}))
    write_csv(out/'coverage_proxy.csv',rows)
    # Exact represented geometry for the seam, including subtraction of coincident formal masks.
    seam_union=shapely.union_all([g for _,g,_ in seam])
    coincident=[]
    for row in records:
        if row['classification']!='qualified_discovery':
            continue
        for label,b in enumerate(row['bounds']):
            if b and shapely.box(*b).intersects(seam_union):
                p=Path(reg['cache'])/f"{row['cache_key']}-{label}.wkb"
                if sha(p)!=row['geometry_sha256'][p.name]:
                    raise ValueError('Seam comparison geometry changed')
                coincident.append(shapely.from_wkb(p.read_bytes()).intersection(seam_union))
    union=shapely.union_all(coincident)
    write_csv(out/'coverage_seam_exact.csv',[dict(field=name,classification=kind,
        scanned_deg2=g.area*180/np.pi,already_qualified_deg2=g.intersection(union).area*180/np.pi,
        outside_qualified_deg2=g.difference(union).area*180/np.pi) for name,g,kind in seam])
    write_json(out/'coverage_manifest.json',dict(job=os.environ['SLURM_JOB_ID'],inputs=inputs,
        proxy_sources={p.name:sha(p) for p in data.glob('*_brick_grid.npz')},
        cell_area_deg2=PIXEL,centre_grid='ICRS nside=512',elapsed_overlay=monotonic()-start,
        seam_unique_deg2=seam_union.area*180/np.pi,
        seam_outside_qualified_deg2=seam_union.difference(union).area*180/np.pi,
        notes='Independent native brick/support strata. Coarse areas use sampled centres, exact seam uses accepted production geometry. Native sampling has no census or historical ownership cut.'))
    print('coarse overlay and seam complete',monotonic()-start,flush=True)
    fine(grid,scan,cores,out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    main(p.parse_args().output)
