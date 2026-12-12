"""Bind a fixed analysis sample to the native survey data, including selected null peaks."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from tempfile import TemporaryDirectory
from pathlib import Path
import hashlib, json, os, sys
import numpy as np
from scripts.v18_objects import archive_binding, ARCHIVE, PAST, MIGRATION, DATA, read, read_csv, write_json
from scripts.v19_inventory import MASTER, PREV
from scripts.v18_inference import models, table
from scripts import v14_post_photometry as phot
from ls_satsearch.run import field_cache
from ls_satsearch.data import select

OLD = PREV.parent / "confirmation_20261211"

def bindings():
    index = {b["number"]: b for b in read(ARCHIVE/"branch_bindings.json")}
    for name in ("bindings.private.json","screen.private.json"):
        index.update((b["number"],b) for b in read(PAST/name))
    return index

def prepare(out):
    rows={r["number"]:r for r in read_csv(MASTER)}
    groups=read(OLD/"mapping.json")
    index=bindings()
    work={}
    negatives={}
    for key,g in groups.items():
        binding=archive_binding(rows[g['anchor']],index)
        work[key]=dict(binding=binding,aliases=g['aliases'],kind='object',archive=key,ra=g['ra'],dec=g['dec'])
    missing={}
    for n,r in rows.items():
        if r['assessment']!='0' and r['science_state']!='known_positive_control': continue
        try:
            b=archive_binding(r,index)
        except (ValueError,FileNotFoundError) as e:
            missing[n]=str(e);continue
        key='control-'+n
        work[key]=dict(binding=b,aliases=[n],kind='positive' if r['science_state']=='known_positive_control' else 'rejected',archive=key,ra=float(r['ra_deg']),dec=float(r['dec_deg']))
        if work[key]['kind']=='rejected' and n not in ('28','50','N140'):
            field=read(b['scan'])['field']
            unique=(round(field['ra'],2),round(field['dec'],2))
            negatives.setdefault(unique,[]).append(key)
    blocks=sorted(negatives,key=lambda b:hashlib.sha256(str(b).encode()).digest())
    for i,b in enumerate(blocks):
        keys=sorted(negatives[b],key=lambda k:hashlib.sha256(k.encode()).digest())
        work[keys[0]]['null_sample']='validation' if i%2 else 'calibration'
    write_json(out/'inputs.json',work);write_json(out/'missing_controls.json',missing)
    return work

def extract(job):
    out,key,item=job
    dest=out/'fields'/(key+'.npz')
    if dest.exists(): return key,'cached'
    b=item['binding'];scan=read(b['scan'])
    try:
        try:
            data=phot.local_data(b,58)
        except FileNotFoundError:
            from scripts.v20_window import window
            data=window(b,58)
        save_field(dest,b,scan,data)
        return key,'ok'
    except Exception as e:return key,repr(e)

def save_field(dest,b,scan,data):
    f,area,raw,stars,valid,mags,model,cfg,ids=data
    xy=np.array(f.xy(raw['RA'],raw['DEC'])).T
    ext=valid & np.isin(np.char.strip(raw['TYPE'].astype('U')),['REX','EXP','DEV','SER'])
    err=np.column_stack([1.085736/(raw['FLUX_'+band][ext]*np.sqrt(raw['FLUX_IVAR_'+band][ext])) for band in 'GR'])
    centre=np.array(f.xy(float(b['mode']['fit_ra_deg']),float(b['mode']['fit_dec_deg'])))
    core=np.hypot(*(xy-centre).T)<12
    depth=[]
    for band in 'GR':
        iv=raw['PSFDEPTH_'+band]; mw=raw['MW_TRANSMISSION_'+band]
        keep=core & (iv>0)&(mw>0)
        depth.append(float(np.median(22.5-2.5*np.log10(5/np.sqrt(iv[keep])/mw[keep]))))
    pack=dict(field=json.dumps(asdict(f)),config=json.dumps(cfg),area=np.packbits(area),shape=area.shape,centre=centre,stars=stars,ids=np.column_stack([ids[k] for k in ids.dtype.names]),ext=np.column_stack((xy[ext],mags[ext],err)),depth=depth,seed_rh=float(b['mode']['fit_rh_arcmin']))
    for j,(path,(native,imf,locus),lum) in enumerate(models(scan,ARCHIVE,MIGRATION)):
        hdr,t=table(path); mass=t[:,hdr.index('Mass' if 'Mass' in hdr else 'M_act' if 'M_act' in hdr else 'M_ini')];stage=t[:,hdr.index('stage' if 'stage' in hdr else 'label')]
        if lum is None: raise ValueError('missing aligned luminosity model')
        pack['model'+str(j)]=np.column_stack((native,imf,lum,mass,stage))
        pack['template'+str(j)]=path.name
        from ls_satsearch.search import load_isochrone
        pack['locus'+str(j)]=locus
        pack['segments'+str(j)]=json.dumps(load_isochrone(path,return_segments=True)[3])
    np.savez_compressed(dest.with_suffix('.part.npz'),**pack)
    dest.with_suffix('.part.npz').replace(dest)

def main(out,stage,workers):
    (out/'fields').mkdir(exist_ok=True)
    work=prepare(out) if not (out/'inputs.json').exists() else read(out/'inputs.json')
    pilot={'DR11-C014','DR11-C049','DR11-C075','DR11-C096','DR11-C127','DR11-C076','DR11-C086','DR11-C093','control-28','control-50','control-N140'}
    jobs=[(out,k,v) for k,v in work.items() if (stage=='all' or ((k in pilot or v['kind']=='positive') == (stage=='pilot'))) and not (out/'fields'/(k+'.npz')).exists()]
    with ProcessPoolExecutor(workers) as pool:
        for a in pool.map(extract,jobs):print(*a,flush=True)
if __name__=='__main__': main(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]))

