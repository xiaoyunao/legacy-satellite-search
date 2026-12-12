"""Compact image evidence, aligned to immutable DR11 identifiers."""
from pathlib import Path
import sys,json
import numpy as np
from PIL import Image
def plate(cube):
    # North up, east left. Render images and models with identical transfer.
    data,model,iv=cube
    ok=iv>0
    noise=np.sqrt(np.maximum(iv,0))
    def encode(a):
        return np.where(ok,128-124*np.clip(np.arcsinh(a/2)/np.arcsinh(15),-1,1),0)
    return orient(np.concatenate([encode(data*noise),encode(model*noise),encode((data-model)*noise),
                           np.where(ok,8+240*np.sqrt(iv/max(1.e-8,float(iv.max()))),0)],-1).astype('u1'))


def orient(raw):
    # Transform each east-increasing tile independently, preserving panel order.
    assert raw.shape[-1] == 4 * raw.shape[-2]
    return np.concatenate([tile[...,::-1,::-1] for tile in np.split(raw,4,axis=-1)],axis=-1)

def make(job):
    from scripts.v20_selection import save
    from scripts.v22_audit import save as dump
    from scripts.v22_support import read
    root,k,name=job;dest=root/'delivery/evidence'/name;dest.mkdir(exist_ok=True,parents=True)
    if (dest/'qa.json').exists():return
    d=read(root/'evidence'/(name+'.json'))
    st=d['state']['native'];center=np.array(st[0]['center'])
    with np.load(root/'images'/(name+'.npz')) as a:
        context=np.concatenate([plate(b) for b in a['context']])
        Image.fromarray(context).save(dest/'context.png')
        keys=a['ids'];met=a['metrics'];xy=a['xy']
        stamps=a['stamps']
        if len(keys):
            nn=a['nearest_arcsec']
            pic=np.concatenate([plate(b) for b in stamps],axis=1)
            for m in range(0,len(pic),180):
                a1=pic[m:m+180];nr=(len(a1)+5)//6
                tiles=np.zeros((nr*6,68,134),'u1');tiles[:len(a1),1:-1,1:-1]=a1
                Image.fromarray(tiles.reshape(nr,6,68,134).transpose(0,2,1,3).reshape(nr*68,804)).save(dest/f'stars-{m+1:05d}.png')
        im_locus=read(root/'states'/(name+'.json'))['native'][0]['center']
        half=float(a['axis'][-1])
    removed={tuple(i):why for i,why in d['excluded']}
    rows=[]
    with np.load(root/'evidence'/(name+'.npz')) as z:
        idx={tuple(uid):i for i,uid in enumerate(z['ids'])}
        p=np.stack([z['p'+str(i)] for i in range(len(st))])
        core=set(map(tuple,z['core0']))
        val={q:z[q] for q in ('observed','masks','flags','isolated','problem','quality')}
        for i,v in enumerate(keys):
            j=idx[tuple(v)];pos=val['observed'][j]
            r=dict(name=name,serial=i+1,release=v[0],brickid=v[1],objid=v[2],dx=pos[0]-center[0],dy=pos[1]-center[1],g=pos[2],r=pos[3],
                eg=pos[4],er=pos[5],morphology='PSF',core=tuple(v) in core,p=p[0,j],max_p=p[:,j].max(),maskbits=val['masks'][j],fitbits=val['flags'][j],
                crowded=not val['isolated'][j],residual=val['problem'][j],usable=val['quality'][j],nearest_psf_arcsec=nn[i],excluded=removed.get(tuple(v),''))
            for b,band in enumerate('gr'):
                for n,m in enumerate(('pixels','rms','abs_fraction','wings_rms')):r[band+'_'+m]=met[b,i,n]
            rows.append(r)
        out={t:z[t] for t in z.files if not t.startswith('seq')}
        # All on-core IDs are included, even where the native probability is negligible.
        np.savez_compressed(dest/'members.npz',**out)
    save(dest/'contributors.csv',rows)
    with np.load(root.parent/'candidate_completion_20261212/loci'/(k+'.npz')) as a:
        np.savez_compressed(dest/'loci.npz',**dict(a))
    dump(dest/'qa.json',dict(n=len(rows),context_center=im_locus,half_arcmin=half,final_offset=center-im_locus,
        measured=len(core),missed=[m['unchecked'] for m in d['measurements']]))
    print(name,len(rows),flush=True)
if __name__=='__main__':
    from scripts.v22_support import run
    run(make,'plates')
