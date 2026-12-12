"""Only the new representative requires an atlas render. Check actual projection and axes."""
import sys
from pathlib import Path
import numpy as np
from scripts.v22_atlas import render
from scripts.v22_audit import save
from scripts.v22_support import jobs,read
from ls_satsearch.data import Field
from scripts.v22_plates import plate


if __name__=='__main__':
    out=Path(sys.argv[1])/'panels'
    out.mkdir(exist_ok=True)
    root=out.parent.parent/'closeout_20261212'
    for job in jobs(root,'DR11-115'):
        render(job,mode=1,folder=out)
    proof=[]
    for _,k,name in jobs(root,'all'):
        if not name.startswith('DR11-'):continue
        with np.load(root/'fields'/(k+'.npz')) as h:
            import json
            f=Field(**json.loads(str(h['field'])))
        with np.load(root/'images'/(name+'.npz')) as a:
            axis=a['axis']
            im=a['context'][0]
        c=read(root/'delivery/evidence'/name/'qa.json')['context_center']
        x,y=np.searchsorted(axis,[.41,.22])
        ra,de=f.sky(c[0]+axis[x],c[1]+axis[y])
        ra0,de0=f.sky(*c)
        assert (ra-ra0)%360<1 and de>de0
        test=np.zeros_like(im)
        test[0,y,x]=1
        test[2]=1
        check=plate(test)
        length=len(axis)
        assert np.unravel_index(check[:,:length].argmin(),(length,length))==(length-1-y,length-1-x)
        proof.append(dict(name=name,east_deg=(ra-ra0)%360,north_deg=de-de0,left=int(x-length//2),up=int(y-length//2)))
    assert len(proof)==136
    save(out/'axes.json',proof)
    for name in ('002','007','017','092','093','115','132'):
        file='DR11-'+name+'-core.npz'
        with np.load((out if name=='115' else root/'atlas')/file) as d:
            np.savez_compressed(out/('density'+name+'.npz'),**{k:d[k] for k in ('stars_density','context_area','science_area')})
