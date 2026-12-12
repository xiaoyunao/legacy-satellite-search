"""Common-WCS coadd data for every significant member and flux contributor."""
from pathlib import Path
import numpy as np
import json
from scipy.spatial import cKDTree
from scripts.v22_support import run,ROOT,bricks,image
from scripts.v20_inputs import read
from scripts.v22_audit import save
from ls_satsearch.data import Field
def contributors(prob,g):
    keep=(prob>=.1)
    for row in (prob,prob*10**(-.4*(g-20))):
        order=np.argsort(-row)
        if row.sum()>0:keep[order[:1+np.searchsorted(np.cumsum(row[order]),.90*row.sum())]]=True
    return keep
def mosaic(reg,f,x,y):
    ra,dec=f.sky(x,y);result=np.zeros((2,3,len(x)),'f4')
    b=bricks(ROOT,reg)
    ra0,dec0=f.sky(np.median(x),np.median(y))
    b=b[(abs((b['RA']-ra0+180)%360-180)*np.cos(np.deg2rad(f.dec))<2)&(abs(b['DEC']-dec0)<2)]
    for row in b:
        use=((ra-row['RA1'])%360<(row['RA2']-row['RA1'])%360)&(dec>=row['DEC1'])&(dec<row['DEC2'])
        if not use.any():continue
        brick=row['BRICKNAME'].strip();pre=ROOT/reg/'coadd'/brick[:3]/brick/('legacysurvey-'+brick)
        for j,band in enumerate('gr'):
            valid=np.ones(use.sum(),bool)
            for i,key in enumerate(('image','model','invvar')):
                v,ok=image(pre,key+'-'+band,ra[use],dec[use]);valid&=ok
                result[j,i,use]=np.where(ok,v,0.)
            result[j,2,use]*=valid
    return result

def one(job):
    root,k,name=job;dest=root/'images'/name
    if dest.with_suffix('.json').exists():return
    prev=root.parent/'candidate_completion_20261212'
    with np.load(prev/'fields'/(k+'.npz')) as h:
        s=h['stars'];f=Field(**json.loads(str(h['field'])));reg=json.loads(str(h['config'])).get('region','south')
    with np.load(root/'states'/(name+'.npz')) as z:
        p=z['p'];ix=z['idx'];ids=z['ids']
    states=read(root/'states'/(name+'.json'))['native']
    use=np.any([contributors(v,s[ix,2]) for v in p],0)
    # Inspect the full fitted footprint in a field where residual removal
    # redistributes probability to a new set of sources.
    if (root/'superseded'/(name+'.json')).exists():use[:]=True
    a=states[0];c=np.array(a['center'])
    yy,xx=np.mgrid[-16:17,-16:17];disk=(xx**2+yy**2)<=16;ring=((xx**2+yy**2)>36)&((xx**2+yy**2)<=144)
    # 0.262 arcsec per sample, tangent-plane coordinates, nearest native pixel.
    offsets=np.column_stack([xx.ravel(),yy.ravel()])*.262/60
    points=s[ix[use],:2];loc=(points[:,None,:]+offsets).reshape(-1,2)
    half=np.clip(2.2*a['rh_arcmin'],1.75,8)
    if name=='DR11-058':half=6.
    ax=np.linspace(-half,half,401);patch=np.stack(np.meshgrid(ax,ax),-1).reshape(-1,2)+c
    v=mosaic(reg,f,*np.vstack([patch,loc]).T)
    context=v[:,:,:len(patch)].reshape(2,3,len(ax),len(ax))
    stamps=v[:,:,len(patch):].reshape(2,3,len(points),33,33)
    # Keep the original source identifiers, including close blends.
    result=dict(context=context,axis=ax,stamps=stamps,ids=ids[use],xy=points,p=p[:,use],indices=ix[use])
    if len(points):
        dist=cKDTree(s[:,:2]).query(points,k=2)[0][:,1]*60
        result.update(nearest_arcsec=dist)
    summary=[]
    for j in range(2):
        im,model,iv=stamps[j];ok=(iv>0)&disk
        n=ok.sum((1,2));residual=im-model
        def total(t):return (t*ok).sum((1,2))
        rms=np.sqrt(total(residual**2*iv)/np.maximum(1,n))
        fraction=total(abs(residual))/np.maximum(1.e-9,total(abs(im)))
        # Structured positive/negative wings relative to pipeline model.
        wings=((residual*np.sqrt(np.maximum(iv,0)))**2*ring).sum((1,2))/np.maximum(1,((iv>0)&ring).sum((1,2)))
        summary.append(np.column_stack([n,rms,fraction,np.sqrt(wings)]))
    result['metrics']=np.array(summary)
    np.savez_compressed(dest.with_suffix('.npz'),**result)
    save(dest.with_suffix('.json'),dict(N=len(points),half=half,usable_both=int((result['metrics'][:,:,0]>=12).all(0).sum())))
    print(name,len(points),flush=True)
if __name__=='__main__':run(one,'images')
