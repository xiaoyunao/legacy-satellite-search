"""Read only the saved gr draws and their native measurements on a shared CPU."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import fitsio
import numpy as np

from scripts.v18_inference import table
from scripts.v20_inputs import ARCHIVE, DATA, read
from scripts.v20_native import fit
from scripts.v22_support import ROOT, bricks, jobs
from scripts.v22_evidence import field_data, profile
from scripts.v22_audit import save
from ls_satsearch.run import sha


def context(job, ev, members, folder):
    root,k,name=job
    h=field_data(job)
    f=h['f']
    c0=np.array(ev['state']['native'][0]['center'])
    ra,de=f.sky(*c0)
    ra1,de1=f.sky(*(c0+1./60))
    assert (ra1-ra+180)%360>180 and de1>de
    masks=h['science']
    y,x=np.where(masks)
    grid=h['start']+(np.column_stack([x,y])+.5)*h['pix']
    depth=h['depth'][:,y,x].astype(float).min(0)
    seq_index={tuple(v):i for i,v in enumerate(h['ids'])}
    result={}
    for j,(st,m) in enumerate(zip(ev['state']['native'],ev['measurements'])):
        c=np.array(st['center'])
        rh=st['rh_arcmin']
        sel=np.array([seq_index[tuple(v)] for v in members[f'seq{j}']])
        stars=h['stars'][sel,:2]
        outer=np.max(abs(grid-c),axis=1)<=min(56,max(13,6*rh+1))
        def model(points,shape):
            return profile(points,grid[outer],depth[outer],h['pix']**2,c,rh,shape)
        shape=m['profile_shape']
        if name=='DR11-045':
            assert shape['name']=='4816362'
            big=next(g for g in m['galaxies'] if g['name']=='4733459')
            result.update(large=big,large_profile=model(stars,big))
        if name=='DR11-093' and j==1:
            from scripts.v22_geometry import sequence
            with np.load(root/'delivery/evidence'/name/'loci.npz') as z:
                locus=z['locus'+str(st['template'])]
            both=sequence(h['stars'][sel],st['limits'],m['host']['dm'],locus,np.ones(len(sel),bool))
            assert (both&(np.linalg.norm(stars-c,axis=1)<=1.5*rh)).sum()==m['common_core']
            result.update(shared=model(stars[both],shape),outside=model(stars[~both],shape))
        if name=='DR11-058' and j==0:
            use=np.zeros(len(h['stars']),bool)
            use[members['membership_index']]=members['problem']|(~members['quality']&members['tested'])|((members['flags']&1)>0)|~members['isolated']
            cleaned=stars[~use[sel]]
            assert (np.linalg.norm(cleaned-c,axis=1)<=1.5*rh).sum()==m['stress_count']
            result.update(cleaned=model(cleaned,shape))
    save(folder/(name+'.json'),result)


def extract(args):
    job,folder=args
    root,k,name=job
    dest=folder/(name+'.npz')
    if dest.exists():return
    ev=read(root/'evidence'/(name+'.json'))
    states=ev['state']['native']
    path=Path(ev['state']['refinement']['path'])
    fitmeta=read(path.with_suffix('.json'))
    base=root.parent/'candidate_completion_20261212'
    assert sha(path)==ev['state']['hashes'][1]
    with np.load(path) as z:
        ids=z['ids']
        sample=np.array([st['draw'] for st in states])
        p=z['p'][sample]
        weights=z['native_importance']
        marginal=np.average(z['p'],axis=0,weights=weights)
        ti=z['template'];dm=z['dm']
    with np.load(root/'evidence'/(name+'.npz')) as zz:
        m=dict(zz)
    if name[-3:] in ('045','058','093'):
        context(job,ev,m,folder)
    ids2,bg=fit(base,k,cached_field=fitmeta)
    assert np.array_equal(ids2,ids) and np.array_equal(m['ids'],ids)
    out=dict(p=p,marginal=marginal,bg=bg)
    for j,t in enumerate(states):
        assert np.allclose(p[j]*m['clean'],m['p'+str(j)])
        assert np.array_equal(m['draws'+str(j)][:,0],dm[m['indices'+str(j)]])
        out['templates'+str(j)]=ti[m['indices'+str(j)]]
    with np.load(base/'fields'/(k+'.npz')) as z:
        cfg=json.loads(str(z['config']))
        reg=cfg.get('region','south')
        out['reg']=reg
        for i,label in enumerate(sorted(key for key in z if key.startswith('template'))):
            path=DATA/'resources'/cfg['isochrone'] if not i else ARCHIVE/'templates'/str(z[label])
            hdr,nodes=table(path)
            model=z['model'+str(i)]
            assert len(nodes)==len(model)
            mag=nodes[:,hdr.index('z')] if reg=='south' and 'z' in hdr else np.full(len(nodes),np.nan)
            out['model'+str(i)]=np.column_stack([model,mag])
            out['mass'+str(i)]=next(v for v in ['Mass','M_act','M_ini'] if v in hdr)
        f=json.loads(str(z['field']))
    from ls_satsearch.data import Field
    f=Field(**f)
    xy=m['observed'][:,:2]
    ra,dec=f.sky(*xy.T)
    ix=np.where((np.max(p,axis=0)>.02)|(~m['clean']))[0]
    b=bricks(ROOT,reg)
    centers=np.array([s['ra_dec'] for s in states])
    subset=b[(abs(b['DEC']-centers[0,1])<1.5)&(abs((b['RA']-centers[0,0]+180)%360-180)*np.cos(np.deg2rad(f.dec))<1.8)]
    def inside(b,x,y):
        return ((x-b['RA1'])%360<(b['RA2']-b['RA1'])%360)&(y>=b['DEC1'])&(y<b['DEC2'])
    out['seeing']=np.full((len(states),2),np.nan)
    out['zdata']=np.full((len(ids),5),np.nan)
    for brick in subset:
        at=inside(brick,*centers.T)
        if at.any():
            for i,key in enumerate(['PSFSIZE_G','PSFSIZE_R']):
                if key in b.dtype.names:out['seeing'][at,i]=brick[key]
        wanted=ix[inside(brick,ra[ix],dec[ix])]
        if not len(wanted) or len(states)==1 or reg!='south':continue
        bn=brick['BRICKNAME'].strip()
        cat=ROOT/reg/'tractor'/bn[:3]/('tractor-'+bn+'.fits')
        if not cat.exists():continue
        cols=['RELEASE','BRICKID','OBJID','FLUX_Z','FLUX_IVAR_Z','MW_TRANSMISSION_Z','NOBS_Z','FRACMASKED_Z']
        with fitsio.FITS(cat) as hd:
            keys={s.upper():s for s in hd[1].get_colnames()}
            if not set(cols)<=keys.keys():continue
            t=hd[1].read(columns=[keys[n] for n in cols],upper=True)
        lookup={tuple(a):i for i,a in enumerate(np.stack([t[q] for q in cols[:3]],axis=1))}
        for i in wanted:
            j=lookup.get(tuple(ids[i]))
            if j is not None:out['zdata'][i]=[t[a][j] for a in cols[3:]]
    np.savez_compressed(dest,**out)
    print(name,len(states),reg,out['seeing'][0],np.isfinite(out['zdata'][:,0]).sum(),out['mass0'],flush=True)


if __name__=='__main__':
    folder=Path(sys.argv[1])/'cache'
    folder.mkdir(exist_ok=True)
    work=jobs(folder.parent.parent/'closeout_20261212',sys.argv[2])
    with ProcessPoolExecutor(int(sys.argv[3])) as pool:
        list(pool.map(extract,[(t,folder) for t in work if t[2].startswith('DR11-')]))
