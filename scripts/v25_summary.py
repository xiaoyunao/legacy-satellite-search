"""Marginalize in joint rows, retaining the weight of undefined comparisons."""
import sys
import numpy as np
from scripts.v24_population import DATA, PROV, OUT, BASE, rows, table, digest
from scripts.v25_budget import NEW, B, FORCES, MODELS, TYPES, CASES, REPS
from scripts.v25_tensor import LOW


def quant(a,w):
    ok=(w>0)&np.isfinite(a)
    if not ok.any():return ['']*3
    a,w=a[ok],w[ok]
    if np.all(w==w[0]):return np.percentile(a,[16,50,84])
    rank=np.argsort(a)
    c=w[rank].cumsum()
    return a[rank[np.searchsorted(c,c[-1]*np.array([.16,.5,.84]))]]


def summary(d,s,mask,weights,force):
    fi=FORCES.index(force)
    r=s['required'][mask,fi]
    av=s['available'][mask]
    live=av[:,0,0]
    delta=np.maximum(0,r-live)
    valid=d['valid_force'][mask]&(r>0)
    w=weights*valid
    ww=np.repeat(w/REPS,REPS)
    def add(key,a):
        data[key+'_16'],data[key],data[key+'_84']=quant(a.ravel(),ww if a.ndim==2 else w)
    data=dict(valid=w.sum(),nonpositive=weights[r<=0].sum(),no_light=weights[~d['valid_force'][mask]].sum())
    for key in ('distance_kpc','rh_pc','MV'):
        add(key,d[key][mask])
    for key,a in [('live_h',live),('required',r),('delta',delta),('co_factor',r/live.clip(min=1e-15)),
                  ('frame_geometry_ratio',r/s['required'][mask,0])]:
        add(key,a)
    for i,t in enumerate(TYPES):
        add('n_'+t,s['counts'][mask,:,i])
        add('mass_'+t,s['formed'][mask,:,i])
    add('mass_all',s['formed'][mask].sum(2))
    for j,m in enumerate(MODELS):
        a=av[:,:,j]
        add('available_'+m,a)
        add('residual_'+m,np.maximum(0,r[:,None]-a))
        add('R_'+m,np.divide(a,r[:,None],out=np.full_like(a,np.nan),where=r[:,None]>0))
        data['p_'+m]=w@(a>=r[:,None]).mean(1)
        if j:
            rem=a-live[:,None]
            data['undefined_'+m]=ww@(rem.ravel()==0)
            add('delta_over_'+m,np.divide(delta[:,None],rem,out=np.full_like(rem,np.nan),where=rem>0))
    return data


def run():
    with np.load(DATA/'joint.npz') as f,np.load(B/'budget.npz') as b:
        d,s=dict(f),dict(b)
    parent=PROV/'parent_136.csv'
    assert digest(parent)=='f3c64041f297159c7d3aad779a30b32db8ee2d45471144e171e61b1131c35e93'
    cat=rows(OUT/'DR11_candidates.csv')
    assert len(cat)==110 and len(rows(parent))==136
    assert [r['name'] for r in rows(parent) if r['paper_inclusion']=='True']==list(d['names'])
    x=d['draws']
    assert x.shape==(46272,14) and len(np.unique(x[:,:2],axis=0))==241
    np.testing.assert_array_equal(s['rows'],np.arange(len(x)))
    np.testing.assert_allclose([d['mixture']@d[k] for k in
        ['invalid','Rrho_gt1','no_root','relaxed','tan','compact','faint']],
        [.00479461,78.92237,13.75403,97.98041,31.78126,23.09207,51.29539],atol=1e-5)
    result=[]
    for i,t in enumerate(cat):
        name=t['name']
        assert name==d['names'][i]
        mask=x[:,0]==i
        weight={k:d[k][mask] for k in ['mixture','native','principal']}
        weight.update({f'mode{j}':(x[mask,1]==j)/192 for j in np.unique(x[mask,1]).astype(int)})
        for tag,w in weight.items():
            np.testing.assert_allclose(w.sum(),1)
            for force in (FORCES if name in CASES else FORCES[:1]):
                r=dict(name=name,weight=tag,force=force)
                r.update(summary(d,s,mask,w,force))
                result.append(r)
                if tag=='mixture' and force=='circular':
                    for key in ['live_h','required','delta','mass_WD','mass_NS','mass_BH','mass_all','residual_all_inside']:
                        t['mix_circ_'+key+'_msun']=r[key]
                    for key in ['valid']+['p_'+m for m in MODELS]:
                        t['mix_circ_'+key]=r[key]
    table(B/'scenarios.csv',result)
    table(NEW/'DR11_candidates.csv',cat)
    assert [r['name'][-3:] for r in cat if r['mix_circ_p_living']<=.05]==LOW
    pop=[]
    for tag in ['mixture','principal','native']:
        sub=[r for r in result if r['weight']==tag and r['force']=='circular']
        assert len(sub)==110
        pop.append(dict(weight=tag,**{k:sum(r[k] for r in sub) for k in
                     ['valid','no_light']+['p_'+m for m in MODELS]}))
    print(pop)
    table(B/'population.csv',pop)
    evidence=[r for r in rows(BASE/'support/modes.csv') if r['name'] in CASES]
    table(B/'case_evidence.csv',evidence)
    assert len(evidence)==19
    for r in evidence:
        if int(r['mode'])==int(next(t for t in cat if t['name']==r['name'])['adopted_mode']):
            assert float(r['score_grid'])>0 and float(r['amp'])>float(r['amp_err'])
            assert float(r['clean_on'])>float(r['highest'])+np.hypot(float(r['pred_error']),np.sqrt(float(r['highest'])))
    print('checked',len(result))


if __name__=='__main__':
    run()
