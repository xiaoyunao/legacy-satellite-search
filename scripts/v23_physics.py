"""Posterior propagation and observed counts. One categorical draw per object."""
from pathlib import Path
import sys
import numpy as np
from scripts.v22_author import rows, table, write, read


def histogram(x,bins,valid):
    idx=np.searchsorted(bins,x,side='right')-1
    ok=valid&(idx>=0)&(idx<len(bins)-1)
    y=np.zeros((x.shape[1],len(bins)-1),int)
    np.add.at(y,(np.where(ok)[1],idx[ok]),1)
    assert np.array_equal(y.sum(1),ok.sum(0))
    return y,int((~valid).sum()),int((valid&~ok).sum())


def propagate(out):
    paper=out/'paper'
    sample=rows(paper/'paper_candidates.csv')
    rng=np.random.default_rng(2912)
    nd=8192
    modes=rows(out/'support/modes.csv')
    data=[]; scenarios={}; quality=[]; compact=[]
    for k,r in enumerate(sample):
        name=r['name']
        quality.append(r['parameter_subset']=='True')
        compact.append(r['compact_sensitivity']=='True')
        group=[m for m in modes if m['name']==name]
        w=np.array([float(m['weight']) for m in group])
        raw=np.array([float(m['mass']) for m in group]);raw/=raw.sum()
        assert np.isclose(w.sum(),1)
        with np.load(out/'evidence'/name/'members.npz') as f:
            draws=np.stack([f['draws'+str(i)] for i in range(len(w))])
        u=rng.random(nd)
        j=rng.integers(192,size=nd)
        # Common uniforms and common joint-draw indices for all sensitivities.
        alt=w.copy()
        if name=='DR11-061':alt[5]=0;alt/=alt.sum()
        for scenario,v in [('mixture',w),('native',raw),('omit_061_5',alt),('representative',np.eye(len(w))[int(r['adopted_mode'])])]:
            ii=np.searchsorted(np.cumsum(v),u)
            scenarios.setdefault(scenario,[]).append(draws[ii,j][:,[1,3,4,5]])
        for i,m in enumerate(group):
            for h,z in enumerate(draws[i]):
                data.append((k,i,h,w[i]/192,raw[i]/192,*z))
    data=np.array(data)
    assert np.allclose(np.bincount(data[:,0].astype(int),weights=data[:,3]),1)
    names=np.array([r['name'] for r in sample])
    compact=np.array(compact);quality=np.array(quality)
    np.savez_compressed(paper/'joint.npz',names=names,compact=compact,precision=quality,draws=data)
    scenarios={k:np.array(v) for k,v in scenarios.items()}
    x=scenarios['mixture']
    scenarios['precision']=x[quality]
    shifted=x.copy();shifted[compact,:,2]+=2.5*np.log10((48/117)/.9)*(x[compact,:,2]<37.49)
    scenarios['compact_light']=shifted
    dist=[]
    for tag,x in scenarios.items():
        for feature,xx,bins in [('MV',x[:,:,2],np.arange(-12,10.01,.5)),('distance',x[:,:,0],np.arange(0,501,10))]:
            valid=xx<37.49 if feature=='MV' else xx>0
            hist,no,off=histogram(xx,bins,valid)
            for b,(lo,hi) in enumerate(zip(bins,bins[1:])):
                v=hist[:,b]
                dist.append(dict(scenario=tag,feature=feature,lo=lo,hi=hi,mean=v.mean(),p16=np.percentile(v,16),
                    p84=np.percentile(v,84),objects=len(x),draws=len(x)*nd,no_light=no,off_plot=off))
    table(paper/'distributions.csv',dist)
    stats=dict(nd=nd,omitted=sum(float(r['omitted']) for r in sample),max_omitted=max(float(r['omitted']) for r in sample))
    for label,index in [('all',np.ones(len(names),bool)),('precision',quality),('compact',compact)]:
        x=scenarios['mixture'][index]
        stats[label]=dict(n=len(x),expected_lt15=(x[:,:,1]<15).sum()/nd,
            rh=np.percentile(x[:,:,1],[16,50,84]).tolist(),distance=np.percentile(x[:,:,0],[16,50,84]).tolist(),
            mass=np.percentile(x[:,:,3],[16,50,84]).tolist(),MV=np.percentile(x[:,:,2][x[:,:,2]<37.49],[16,50,84]).tolist())
    for lo in [-2.5,1.5]:
        d=data[(data[:,9]>=lo)&(data[:,9]<lo+.5)]
        stats[str(lo)]=dict(expected=d[:,3].sum(),near=d[d[:,6]<35,3].sum(),far=d[d[:,6]>60,3].sum(),
            alternate=d[d[:,1]>0,3].sum(),precision=d[quality[d[:,0].astype(int)],3].sum())
    write(paper/'summary.json',stats)
    print(stats)


if __name__=='__main__':propagate(Path(sys.argv[1]))
