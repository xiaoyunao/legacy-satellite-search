"""Recover living IMF normalization and sampled initial mass, verifying v22 physical draws. Allocated CPU only."""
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
from scripts.v20_inputs import DATA,ARCHIVE
from scripts.v18_inference import table

PILOT={f'DR11-{k}' for k in '002,024,031,083,103,104,108,117,118,007,115'.split(',')}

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
        mini=tab[:,6]
        counts.append([len(obs)+missing.sum(),total,mini[obs].sum()+missing@mini,z['richness'][i],w@response])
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
        cfg=json.loads(str(f['config']))
        for j,label in enumerate(labels):
            path=DATA/'resources'/cfg['isochrone'] if j==0 else ARCHIVE/'templates'/label
            hdr,nodes=table(path)
            mi,fi=nodes[:,hdr.index('M_ini')],nodes[:,hdr.index('int_IMF')]
            np.testing.assert_array_equal(np.maximum(np.gradient(fi),0),models[j][:,2])
            np.testing.assert_array_equal(nodes[:,hdr.index('M_act')],models[j][:,4])
            models[j]=np.column_stack([models[j],mi])
            cache=dest.parent/(label+'.npz')
            if not cache.exists():
                hdrtext='\\n'.join(x for x in path.read_text().splitlines() if x.startswith('#'))
                np.savez_compressed(cache,ini=mi,integral=fi,act=models[j][:,4],phase=models[j][:,5],
                                    weight=models[j][:,2],sha=sha(path),meta=hdrtext)
            else:
                with np.load(cache) as old:assert str(old['sha'])==sha(path)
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

if __name__=='__main__':
    assert os.getenv('SLURM_JOB_ID')
    folder=Path(sys.argv[1])
    dest=folder/'norm'
    dest.mkdir(exist_ok=True)
    selected={p['key'] for p in read_csv(folder.parent/'population_20261212/points.csv')}
    for job in jobs(folder.parent/'closeout_20261212','all'):
        if job[-1] not in selected or (sys.argv[2]=='pilot' and job[-1] not in PILOT):continue
        if not (dest/(job[-1]+'.npz')).exists():replay(job,dest)
