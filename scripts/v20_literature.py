"""Pin the comparison catalog and run the same blind endpoint on the named union."""
from pathlib import Path
import csv,json,sys,unicodedata,re
import numpy as np
from scipy.spatial import cKDTree
from ls_satsearch.run import read_csv,write_csv,write_json

PIN='ecd7ee951b906c0613062fff066dae550cae0bf8'
FILES=('dwarf_mw','gc_ambiguous','gc_mw_new','gc_harris')

def comparison(folder,dest):
    rows=[]
    for name in FILES:
        for r in read_csv(folder/(name+'.csv')):
            if not r['ra'] or not r['dec']:continue
            rows.append(dict(key=r['key'],name=r['name'],class_source=name,confirmed_galaxy=r['confirmed_galaxy'],
                ra_deg=r['ra'],dec_deg=r['dec'],D_kpc=r['distance'],published_dm=r['distance_modulus'],
                M_V=r['M_V'],MV_minus=r['M_V_em'],MV_plus=r['M_V_ep'],theta_h_arcmin=r['rhalf'],
                rh_major_pc=r['rhalf_physical'],r_h_pc=r['rhalf_sph_physical'],
                rh_minus_pc=r['rhalf_sph_physical_em'],rh_plus_pc=r['rhalf_sph_physical_ep'],
                dm_minus=r['distance_modulus_em'],dm_plus=r['distance_modulus_ep'],
                ref_structure=r['ref_structure'],ref_distance=r['ref_distance'],ref_light=r['ref_m_v'],
                source=f'https://github.com/apace7/local_volume_database/blob/{PIN}/data_input/{r["key"]}.yaml'))
    write_csv(dest,rows)

def key(n):
    return re.sub('[^a-z0-9]','',unicodedata.normalize('NFKD',n).encode('ascii','ignore').decode().lower())

def angle(ra,dec,ra0,dec0):
    ra,dec,ra0,dec0=map(np.deg2rad,(ra,dec,ra0,dec0))
    a=np.sin((dec-dec0)/2)**2+np.cos(dec)*np.cos(dec0)*np.sin((ra-ra0)/2)**2
    return 60*np.rad2deg(2*np.arcsin(np.sqrt(np.clip(a,0,1))))

def benchmark(out):
    from scripts import v14_production_benchmarks as original
    origin=read_csv(out/'benchmark_previous.csv')
    lit=read_csv(out/'literature.csv')
    roster=[{k:r[k] for k in ('name','ra_deg','dec_deg','D_kpc','M_V','theta_h_arcmin','r_h_pc','published_dm','reference')} for r in origin]
    for q in lit:
        if not q['D_kpc'] or not q['published_dm']:continue
        if any(key(q['name'])==key(r['name']) or (angle(float(r['ra_deg']),float(r['dec_deg']),float(q['ra_deg']),float(q['dec_deg']))<1 and abs(float(q['D_kpc'])/float(r['D_kpc'])-1)<.3) for r in roster):
            continue
        roster.append(dict(**{k:q[k] for k in roster[0] if k!='reference'},reference=q['source']))
    write_csv(out/'named_roster.csv',roster)
    original.OUT=out/'known'
    original.run(out/'named_roster.csv')
    result=read_csv(original.OUT/'known_recovery_summary.csv')
    for r in result:
        r['eligible']=r['centre_in_qualified_mask']=='True' and r['formal_main_distance']=='True'
        r['recovered']=r['eligible'] and r['ordinary_spatial_match']=='True' and r['retained_dm_within_0p25']=='True'
    write_csv(out/'known_recovery.csv',result)
    return result

def draco(out):
    from scripts.v18_external import cone
    from scripts.v20_inputs import OLD
    from ls_satsearch.data import Field
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    cat=read_csv(out/'smith2026_draco3_members.csv')
    gaia,_=cone(280.267,75.678,.2)
    ix={int(g['SOURCE_ID']):i for i,g in enumerate(gaia)}
    with np.load(out/'fields/DR11-C093.npz') as f:
        field=Field(**json.loads(str(f['field'])));stars=f['stars'];ids=f['ids']
        area=np.unpackbits(f['area'])[:np.prod(f['shape'])].reshape(f['shape']).astype(bool)
        native=SkyCoord(*field.sky(*stars[:,:2].T),unit='deg')
        reg=json.loads(str(f['config'])).get('region','south')
    with np.load(OLD/'stars/DR11-C093.npz') as f:
        pr=dict(zip(map(tuple,f['source_id']),f['membership_by_dm'].max(0)))
    controls=read_csv(out/'literature.csv')
    mapping=__import__('json').loads((OLD/'mapping.json').read_text())
    match={}
    for label,g in mapping.items():
        sep=np.asarray([angle(g['ra'],g['dec'],float(r['ra_deg']),float(r['dec_deg'])) for r in controls])
        match[label]=[dict(name=r['name'],key=r['key'],sep_arcmin=float(d),rh_arcmin=float(r['theta_h_arcmin'] or 0),dm=r['published_dm'],reference=r['source']) for r,d in zip(controls,sep) if d<=max(1,float(r['theta_h_arcmin'] or 0))]
    write_json(out/'identity_candidates.json',match)
    matched=[]
    for r in cat:
        gid=int(r['gaia_dr3_source_id']);row=dict(gaia_id=str(gid),found_gaia=gid in ix)
        if gid in ix:
            g=gaia[ix[gid]]
            row['table_to_gaia_arcsec']=float(SkyCoord(float(r['ra_deg']),float(r['dec_deg']),unit='deg').separation(SkyCoord(g['RA'],g['DEC'],unit='deg')).arcsec)
            options=[]
            for epoch in (2013.,2016.,2019.,2022.):
                dt=epoch-g['REF_EPOCH']; ra=g['RA']+dt*np.nan_to_num(g['PMRA'])/(3.6e6*np.cos(np.deg2rad(g['DEC'])));dec=g['DEC']+dt*np.nan_to_num(g['PMDEC'])/3.6e6
                sc=SkyCoord(ra,dec,unit='deg');j,d,_=sc.match_to_catalog_sky(native)
                options.append((np.asarray(d.arcsec).item(),np.asarray(j).item(),epoch))
            d,j,ep=min(options);from ls_satsearch.data import sample_pixels
            y,x=sample_pixels(field,area,*field.xy(g['RA'],g['DEC']))
            row.update(sep_arcsec=d,epoch=ep,native_gr_support=bool(area[y,x]),in_native_selected=d<.65,native_id=ids[j].tolist() if d<.65 else None,max_archived_p=float(pr.get(tuple(ids[j]),0)) if d<.65 else None)
        matched.append(row)
    ids=[tuple(r['native_id']) for r in matched if r.get('native_id')]
    assert len(ids)==len(set(ids)) and len(matched)==21
    write_json(out/'draco.json',dict(region=reg,members=matched))
if __name__=='__main__':
    if sys.argv[1]=='comparison':comparison(Path(sys.argv[2]),Path(sys.argv[3]))
    else:
        out=Path(sys.argv[1]);draco(out);benchmark(out)

