"""Fit a local elliptical host profile to independent off-core bins on the native mask."""
from pathlib import Path
import json,sys
import numpy as np
from scipy.optimize import nnls
from scripts.v20_inputs import read,write_json
from scripts.v20_physical import basins
from scripts.v21_environment import elliptical
from scripts.v21_catalog import previous
from scripts.v21_loci import field_loci
from ls_satsearch.data import Field
from ls_satsearch.search import CMD

def measure(out,k,env):
    h=env['host'];hc=np.asarray(h['center']);pa=np.deg2rad(h['pa'])
    angle=h['theta'];rad=h['elliptical_radius']*h['major']
    c=hc+rad*np.array([np.cos(angle)*np.sin(pa)+h['q']*np.sin(angle)*np.cos(pa),np.cos(angle)*np.cos(pa)-h['q']*np.sin(angle)*np.sin(pa)])
    old=previous(out);p=read(out/'physical'/(k+'.json'));fit=old/'inference'/p['source_grid']
    with np.load(fit/(k+'.npz')) as z:
        limits=z['limits']
        if 'adopt' in p:
            a=p['adopt'];dm=a['dm'];rh=a['rh_arcmin'];template=a['template']
        else:
            dm=p['adopt_dm'];grid=z['dms'];best=max(basins(grid,z['dm_weight']),key=lambda b:z['dm_weight'][b].sum())
            w=z['native_importance']*np.isin(np.searchsorted(grid,z['dm']),best);w/=w.sum()
            rr=np.unique(z['rh']);rh=rr[np.searchsorted(np.cumsum([w[z['rh']==v].sum() for v in rr]),.5)]
            template=np.bincount(z['template'],w).argmax()
    aperture=max(.35,rh*1.5);locus=field_loci(out,k)[0][template]
    with np.load(out/'fields'/(k+'.npz')) as z:
        stars=z['stars'];ids=z['ids'];f=Field(**json.loads(str(z['field'])));area=np.unpackbits(z['area'])[:np.prod(z['shape'])].reshape(z['shape']).astype(bool)
    from scripts.v20_inputs import OLD
    rejected=set()
    for path,field in [(out/'residual'/(k+'.json'),'native_ids'),(OLD/'motion'/(k+'.json'),'excluded_ids')]:
        if path.exists():rejected.update(map(tuple,read(path).get(field,[])))
    ok=(stars[:,2:4]>=14).all(1)&(stars[:,2:4]<=limits).all(1)
    if rejected:ok&=np.array([tuple(uid) not in rejected for uid in ids])
    cat=stars[ok];cseq=CMD.top_hat(cat[:,2:4],cat[:,4:6],dm,locus)
    if h['dm'] is None:return dict(status='host distance unavailable')
    hseq=CMD.top_hat(cat[:,2:4],cat[:,4:6],h['dm'],locus)
    pixel=2*f.limit/len(area);g=(np.arange(len(area))+.5)*pixel-f.limit
    # Tile the observed neighborhood around the candidate. The host center may be
    # several degrees outside the native field, notably for Sagittarius.
    end=min(f.limit,max(15.,min(60.,3*h['major']),3*aperture))
    yy,xx=np.where(area&(abs(g[:,None]-c[1])<end)&(abs(g[None,:]-c[0])<end))
    pixels=np.c_[g[xx],g[yy]]
    rp=elliptical(pixels,hc,h['pa'],h['q'])[0]
    onp=np.linalg.norm(pixels-c,axis=1)<=aperture;onc=np.linalg.norm(cat[:,:2]-c,axis=1)<=aperture
    edges=np.linspace(-end,end,10)
    def cells(xy,w=None):return np.histogram2d(*(xy-c).T,bins=(edges,edges),weights=w)[0].ravel()
    area_bins=cells(pixels[~onp])*pixel**2
    pred={};usable=area_bins>max(1,3*pixel**2)
    if usable.sum()<6 or onp.sum()<5:return dict(status='insufficient independent off-core cells')
    for name,sel in [('candidate',cseq),('host',hseq),('distinct',cseq&~hseq)]:
        counts=cells(cat[sel&~onc,:2]);vals=[]
        for mult in [.75,1.,1.25]:
            prof=1/(1+(rp/(h['major']*mult))**2)**2
            sums=cells(pixels[~onp],prof[~onp])*pixel**2
            X=np.c_[area_bins,sums][usable];y=counts[usable];sigma=np.sqrt(y+.5)
            pars=nnls(X/sigma[:,None],y/sigma)[0]
            vals.append(float((pars[0]*onp.sum()+pars[1]*prof[onp].sum())*pixel**2))
        pred[name]=dict(observed=int((sel&onc).sum()),predicted=vals)
    return dict(status='measured',off_core_cells=int(usable.sum()),host_radius_scale=[.75,1,1.25],predictions=pred)
def main(out):
    dest=out/'host_models';dest.mkdir(exist_ok=True)
    for path in sorted((out/'environment').glob('*.json')):
        env=read(path)
        if env['host']:write_json(dest/path.name,measure(out,path.stem,env))
if __name__=='__main__':main(Path(sys.argv[1]))
