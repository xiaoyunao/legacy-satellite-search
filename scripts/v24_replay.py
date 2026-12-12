"""Recover the latent total count, verifying v22 physical draws. Allocated CPU only."""
import csv
import json
import os
import sys
from pathlib import Path
import numpy as np
from scipy.special import ndtr, logsumexp
from ls_satsearch.run import sha, read_csv, write_csv
from scripts.v20_native import keyed
from scripts.v22_support import jobs

# Reproduce v20_physical.physical through the last RNG use. Save missing counts
# alongside the nine independent checks instead of computing unused forecasts.
def physical(rng,z,model,p,indices,retention):
    result=[]; counts=[]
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
        counts.append(len(obs)+missing.sum())
    return np.array(result),np.array(counts)


def replay(job,dest):
    root,k,name=job
    s=json.loads((root/'evidence'/(name+'.json')).read_text())['state']
    path=Path(s['refinement']['path'])
    assert sha(path)==s['hashes'][1]
    with np.load(path) as f:
        z={k:f[k] for k in 'ids p template dm depth limits richness integral rh obs errors'.split()}
    with np.load(root.parent/'candidate_completion_20261212/fields'/(k+'.npz')) as f:
        models=[f[t] for t in sorted(f.files) if t.startswith('model')]
        labels=[str(f[t]) for t in sorted(f.files) if t.startswith('template')]
    rng=np.random.default_rng(keyed(name+'22'))
    out=dict(labels=labels,sha=s['hashes'][1])
    with np.load(root/'evidence'/(name+'.npz')) as m:
        assert np.array_equal(m['ids'],z['ids'])
        z['p'][:,~m['clean']]=0
        for j,t in enumerate(s['native']):
            ix=m[f'indices{j}']
            rng.random(len(ix))  # categorical weighted sample, already archived
            ret=rng.choice([.8,.9,1.],len(ix))
            x,n=physical(rng,z,models,z['p'],ix,ret)
            np.testing.assert_array_equal(x,m[f'draws{j}'])
            out[f'N{j}']=n
            out[f'c{j}']=ret
            out[f't{j}']=z['template'][ix]
    np.savez_compressed(dest/(name+'.npz'),**out)
    print(name,len(s['native']),labels)


def coverage(folder,points):
    import shapely
    receipt=Path('results/v14/production_integration/masks/post_outside_C_registration_20261120.json')
    r=json.loads(receipt.read_text())
    reg=Path(r['registration'])
    geo=json.loads(reg.read_text())
    idx=Path(geo['output'])/'vector_index.json'
    index=json.loads(idx.read_text())
    assert sha(reg)==r['registration_sha256']==index['registration_sha256']
    x=np.array([float(p['ra_deg']) for p in points])
    y=np.sin(np.deg2rad([float(p['dec_deg']) for p in points]))
    inside=np.zeros(len(x),bool)
    checked={}
    for rec in index['records']:
        if rec['classification']!='qualified_discovery':continue
        for j,b in enumerate(rec['bounds']):
            if b is None:continue
            ii=np.where((x>=b[0])&(x<=b[2])&(y>=b[1])&(y<=b[3])&~inside)[0]
            if not len(ii):continue
            path=Path(geo['cache'])/(rec['cache_key']+f'-{j}.wkb')
            checked[path.name]=sha(path)
            assert checked[path.name]==rec['geometry_sha256'][path.name]
            poly=shapely.from_wkb(path.read_bytes())
            inside[ii]=shapely.covers(poly,shapely.points(x[ii],y[ii]))
    write_csv(folder/'coverage.csv',[dict(p,covered=int(v)) for p,v in zip(points,inside)])
    (folder/'mask.json').write_text(json.dumps(dict(registration=sha(reg),index=sha(idx),polygons=checked)))
    print('mask',inside.sum(),len(x))


if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    folder=Path(sys.argv[1])
    points=read_csv(folder/'points.csv')
    pilot=sys.argv[2]=='pilot'
    dest=folder/'derived'
    dest.mkdir(exist_ok=True)
    selected={p['key'] for p in points}
    for job in jobs(folder.parent/'closeout_20261212','DR11-115' if pilot else 'all'):
        if job[-1] in selected and not (dest/(job[-1]+'.npz')).exists():
            replay(job,dest)
    coverage(folder,points[:4] if pilot else points)
