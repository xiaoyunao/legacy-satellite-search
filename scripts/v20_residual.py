"""Check whether the native sequence excess survives secure foreground identifications."""
import json
from pathlib import Path
from scripts.v21_loci import field_loci

import numpy as np
from scripts.v20_members import ext
from scripts.v20_physical import basins, local_counts
from scripts.v20_inputs import OLD, read
from ls_satsearch.data import Field


def residual(out, key, meta):
    with np.load(out/'fields'/(key+'.npz')) as h:
        f=Field(**json.loads(str(h['field'])))
        stars=h['stars']; ids=h['ids']; centre=h['centre']
        pos=f.sky(*centre)
        # Every selected native point can match, irrespective of its fitted probability.
        in_core=np.linalg.norm(stars[:,:2]-centre,axis=1)<=12.
        members=dict(source_id=ids[in_core],probability=np.ones(in_core.sum()),
                     ra_dec=np.array(f.sky(*stars[in_core,:2].T)).T)
        report,matched=ext.gaia_check(dict(ra_deg=pos[0],dec_deg=pos[1],dm=16.5,number=key),members,matches_only=True)
        rows={tuple(r['contributor']):r for r in matched if r['quality']}
        index={tuple(i):j for j,i in enumerate(ids)}
        rejected=set()
        for uid,r in rows.items():
            # Require >5 sigma even at the *nearest* tested distance (DM 14).
            if r['PARALLAX']-.159 <= 5*np.hypot(r['PARALLAX_ERROR'],.05):continue
            j=index[uid]; sigma=np.hypot(.12,1.4*.7*max(stars[j,4:6])/1.085736)
            sig=np.hypot(sigma,np.hypot(r['RA_ERROR'],r['DEC_ERROR'])/1000)
            density=report['gaia_rows']/(np.pi*720**2)
            gauss=np.exp(-.5*(r['separation_arcsec']/sig)**2)/(2*np.pi*sig**2)
            if .9*gauss/(.9*gauss+.1*density)>=.95:rejected.add(uid)
        receipt=dict(quality_matches=len(rows),secure_count=len(rejected),native_ids=[list(map(int,i)) for i in sorted(rejected)])
        if not rejected:return receipt,meta['quality']
        model=[h[k] for k in sorted(h) if k.startswith('model')]
        area=np.unpackbits(h['area'])[:np.prod(h['shape'])].reshape(h['shape']).astype(bool);extcat=h['ext']
    spec=OLD/'motion'/(key+'.json')
    allbad=rejected | (set(map(tuple,read(spec).get('excluded_ids',[]))) if spec.exists() else set())
    path=out/'inference'/meta['source_grid']/(key+'.npz')
    with np.load(path) as z:
        selected=np.array([tuple(k) in rejected for k in z['ids']])
        grid=z['dms'];best=max(basins(grid,z['dm_weight']),key=lambda b:z['dm_weight'][b].sum())
        dm=grid[best[np.argmax(z['dm_weight'][best])]]
        w=z['native_importance']*np.isin(np.searchsorted(grid,z['dm']),best)
        p=z['p']
        # Importance ratio when a secure foreground mark has unit field and zero signal intensity.
        if selected.any():w*=np.exp(np.log(np.maximum(1-p[:,selected],1e-15)).sum(axis=1))
        w/=w.sum();p[:,selected]=0;prob=w@p
        rc=z['rh'];r=np.unique(rc);rh=r[np.searchsorted(np.cumsum([w[rc==i].sum() for i in r]),.5)]
        ds,di=np.unique(z['delta'],axis=0,return_inverse=True);center=z['origin']+ds[np.bincount(di,w).argmax()]
        tt=np.bincount(z['template'],w).argmax()
        count=local_counts(f,area,stars,extcat,center,dm,rh,field_loci(out,key)[0][tt],z['limits'],np.array([tuple(k) in allbad for k in ids]))
    return receipt,dict(counts=count,neff=float(prob.sum()**2/max(1e-30,prob@prob)),members=float(prob.sum()),after_top3=float(prob.sum()-np.sort(prob)[-3:].sum()))

def checkpoint(task):
    from scripts.v20_inputs import write_json
    out,key=task; meta=read(out/'physical'/(key+'.json'));dest=out/'residual'/(key+'.json')
    if dest.exists() and read(dest).get('count_hash')==meta['count_hash'] and read(dest).get('source_grid')==meta['source_grid']:return
    rec,q=residual(out,key,meta);rec.update(source_grid=meta['source_grid'],count_hash=meta['count_hash'],quality=q);write_json(dest,rec)

if __name__=='__main__':
    import sys
    from concurrent.futures import ProcessPoolExecutor
    out=Path(sys.argv[1]);(out/'residual').mkdir(exist_ok=True)
    tasks=[(out,f.stem) for f in sorted((out/'physical').glob('DR11*.json'))]
    with ProcessPoolExecutor(int(sys.argv[2])) as pool:list(pool.map(checkpoint,tasks))
    print('residual measurements',len(tasks))
