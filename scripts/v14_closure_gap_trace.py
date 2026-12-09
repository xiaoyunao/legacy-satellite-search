"""Trace a representative sample of native-good residual cells through saved masks."""
import argparse
from collections import Counter
from functools import cache
import json
import os
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
from ls_satsearch.coverage_history import covered
from ls_satsearch.data import Field, load_bricks, ownership, regional_primary, sample_pixels
from ls_satsearch.expansion import unit
from ls_satsearch.fields import Census
from ls_satsearch.regional_pilot import brick_covered
from ls_satsearch.run import field_cache, sha, write_csv, write_json
from scripts.v14_closure_controls import geometry_inputs
from scripts.v14_closure_footprint import native_status, overlay, points


def contains(raster,field,xy):
    return bool(raster[sample_pixels(field,raster,*xy)])


@cache
def read_history(path):
    return json.loads(path.read_text())


def declined_ownership(data, field, spec, catalogues, census, full, xy):
    policy=spec['ownership']
    region=spec['region']
    yi,xi=sample_pixels(field,full,*xy)
    cell=field.step/(len(full)//field.n)
    ra,dec=field.sky((xi+.5)*cell-field.limit,(yi+.5)*cell-field.limit)
    a,b=np.atleast_1d(ra),np.atleast_1d(dec)
    if not ownership(a,b,policy)[0]:
        return 'ownership_cell_centre_outside_partition'
    primary=regional_primary(a,b,region)[0]
    if policy.get('single_native'):
        other='north' if region=='south' else 'south'
        bricks,tree,gr=catalogues[other]
        if primary or brick_covered(a,b,tree,bricks,gr)[0]:
            return 'ownership_single_native_assignment'
    elif not primary:
        return 'ownership_primary_native_boundary'
    if not policy.get('single_native') and policy.get('quality'):
        bricks,_,gr=catalogues[region]
        local=field.overlap(bricks['RA1'],bricks['RA2'],bricks['DEC1'],bricks['DEC2'])&gr
        local=bricks[local]
        if not len(local):
            return 'ownership_no_local_gr_bricks'
        _,near=cKDTree(unit(local['RA'],local['DEC'])).query(unit(a,b))
        obj=local[near[0]]
        latitude=abs(SkyCoord(a[0],b[0],unit='deg').galactic.b.deg)
        clean=(latitude>=policy['abs_b'] and obj['EBV']<policy['ebv']
               and np.isfinite(obj['PSFSIZE_G']+obj['PSFSIZE_R']))
        if clean!=(policy['quality']=='primary'):
            return 'ownership_primary_extension_quality_boundary'
    if policy.get('history_ids'):
        history=read_history(data/'runs'/policy['history_version']/'coverage_history.json')
        if history['inventory_id']!=policy['history_id']:
            raise ValueError('Changed historical coverage source')
        subset=[history['rasters'][i] for i in policy['history_ids']]
        labels={k:census.accept(a,b,k) for k in range(4)} if region=='south' else None
        if covered(data,subset,a,b,labels)[0]:
            return 'ownership_history_previous_raster'
    return 'ownership_no_explanation_from_replayed_policy'


def run(out,coverage):
    if not os.getenv('SLURM_JOB_ID'):
        raise RuntimeError('Use allocated CPUs')
    data=Path(os.environ['LS_SAT_DATA'])
    root=Path(os.environ['LS_DR11_ROOT'])
    reg,vectors,inputs=geometry_inputs()
    grid=points(data/'runs/v14')
    scan,_,_,cores,_=overlay(grid,reg,vectors)
    rng=np.random.default_rng(20261209)
    census=Census(data)
    fields=[Field(*r['geometry']) for r in reg['records']]
    centres=cKDTree(unit([f.ra for f in fields],[f.dec for f in fields]))
    rsearch=2*np.sin(np.deg2rad(5)/2)
    rows=[]
    ownership_details=[]
    catalogues={}
    for region in ('north','south'):
        bricks=load_bricks(root,region)
        catalogues[region]=bricks,cKDTree(unit(bricks['RA'],bricks['DEC'])),(
            (bricks['PSFDEPTH_G']>0)&(bricks['PSFDEPTH_R']>0))
    for region in ('north','south'):
        bricks,tree,_=catalogues[region]
        for inside in (True,False):
            pool=np.flatnonzero((grid['region']==region)&~scan&(cores==inside))
            if not len(pool):
                continue
            take=rng.choice(pool,min(len(pool),96),replace=False)
            ra,dec=grid['ra'][take],grid['dec'][take]
            state=native_status(root,region,ra,dec,bricks,tree)
            good=np.flatnonzero(state=='good_native_gr')
            # Advance the same stratified sampler as the original aperture check.
            rng.choice(good,min(len(good),20),replace=False)
            for k in good:
                a,b=ra[k:k+1],dec[k:k+1]
                candidates=centres.query_ball_point(unit(a,b),rsearch)[0]
                evidence=set()
                details=set()
                for j in candidates:
                    r,f=reg['records'][j],fields[j]
                    xy=tuple(v[0] for v in f.xy(a,b))
                    if max(map(abs,xy))>=f.width*30:
                        continue
                    if r['region']!=region:
                        evidence.add('other_native_only')
                        continue
                    path=Path(r['manifest'])
                    m=json.loads(path.read_text())
                    spec,cfg=m['field'],m['config']
                    own=spec.get('ownership')
                    if own and not ownership(a,b,own)[0]:
                        evidence.add('outside_this_field_ownership_partition')
                        continue
                    survey=spec.get('survey')
                    if survey is not None and not census.accept(a,b,survey)[0]:
                        evidence.add('census_assignment_differs')
                        continue
                    try:
                        _,_,full,_=field_cache(root,data,spec,cfg,None,cache_only=True)
                    except FileNotFoundError:
                        evidence.add('original_full_mask_cache_missing')
                        continue
                    if not contains(full,f,xy):
                        evidence.add('original_full_working_cell_rejected')
                        continue
                    owned=m.get('owned_coverage_path')
                    if owned and not contains(np.load(data/owned,mmap_mode='r'),f,xy):
                        evidence.add('ownership_or_history_removed_valid_cell')
                        details.add(declined_ownership(data,f,spec,catalogues,census,full,xy))
                    else:
                        evidence.add('saved_search_cell_accepts_vector_boundary_difference')
                order=('saved_search_cell_accepts_vector_boundary_difference',
                       'ownership_or_history_removed_valid_cell','original_full_working_cell_rejected',
                       'original_full_mask_cache_missing','census_assignment_differs',
                       'outside_this_field_ownership_partition','other_native_only')
                result=next((x for x in order if x in evidence),'no_matching_completed_core')
                rows.append(dict(region=region,inside_completed_geometric_core=inside,primary_reason=result,
                                 compatible_reasons='|'.join(sorted(evidence))))
                if result=='ownership_or_history_removed_valid_cell':
                    ownership_details.append(dict(region=region, reasons='|'.join(sorted(details))))
    out.mkdir(exist_ok=False,parents=True)
    n=Counter((x['region'],x['primary_reason']) for x in rows)
    write_csv(out/'coverage_gap_trace.csv',[dict(region=k[0],main_observed_reason=k[1],sampled_centres=v)
        for k,v in sorted(n.items())])
    counts=Counter((x['region'],x['reasons']) for x in ownership_details)
    write_csv(out/'coverage_ownership_reasons.csv',[dict(region=k[0],replayed_policy_reasons=k[1],sampled_centres=v)
        for k,v in sorted(counts.items())])
    write_json(out/'coverage_gap_trace_manifest.json',dict(job=os.environ['SLURM_JOB_ID'],
        coverage_receipt_sha256=sha(coverage/'coverage_manifest.json'),inputs=inputs,
        native_good_centres=len(rows),reproducible_seed=20261209,
        scope='Same 96-parent sample per region/geometry stratum. Coexisting masks can provide several explanations; priority favors exact accepted rasters and matching original working pixels. Counts are not exact uncovered area.'))
    print(n,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('coverage',type=Path)
    run(**vars(p.parse_args()))
