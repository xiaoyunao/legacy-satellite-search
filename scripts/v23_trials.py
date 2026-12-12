"""Fixed 100 kpc experiment. Keep population and site crossed and radius paired."""
from pathlib import Path
import sys
import numpy as np
from scripts.v22_author import rows, table, write


def crossed(items, keys, pop, seed=2912, n=10000):
    sites=sorted({r['site'] for r in items})
    ids=sorted({r[pop] for r in items},key=int)
    assert len(sites)==3 and len(ids)==8 and len(items)==24
    cells={(r[pop],r['site']):r for r in items}
    cube=np.array([[[float(cells[i,s][k]) for k in keys] for s in sites] for i in ids])
    rng=np.random.default_rng(seed)
    sample=cube[rng.integers(8,size=(n,8,1)),rng.integers(3,size=(n,1,3))]
    return cube.sum((0,1)),sample.sum((1,2))


def ratios(a,b):
    ok=b>0
    return (list(np.quantile(a[ok]/b[ok],[.025,.975])) if ok.any() else [None,None])+[int((~ok).sum())]


def trials(base,out):
    out.mkdir(exist_ok=True,parents=True)
    pairs=[r for r in rows(Path('results/v14/paired_radius/full_stage_pairs.csv')) if r['arm']=='ls_base']
    assert len(pairs)==24 and all(r['parent10_N_rendered']==r['paired3_N_rendered'] for r in pairs)
    table(out/'paired.csv',pairs)
    result=[]
    for k,expected in [('N_rendered',(7113,7113)),('N_psf',(1709,719)),('N_used',(384,197)),('N_cmd',(384,176)),('L_PSF',None)]:
        keys=['parent10_'+k,'paired3_'+k]
        (a,b),draws=crossed(pairs,keys,'latent_population_id')
        lo,hi,missing=ratios(draws[:,1],draws[:,0])
        if expected:assert (a,b)==expected
        decreases=sum(float(v[keys[1]])<float(v[keys[0]]) for v in pairs)
        if k in ('N_psf','N_cmd'):assert decreases==24
        result.append(dict(quantity=k,parent10=a,paired3=b,ratio=b/a,lo=lo,hi=hi,undefined=missing,decreases=decreases))
    table(out/'ratios.csv',result)
    raw=rows(base/'radial.csv')
    assert len(raw)==1152
    radial=[]
    for old in rows(base/'figures/radial_transfer.csv'):
        group=[v for v in raw if v['g']==old['g'] and float(v['brightness'])==-3 and
               float(v['radius'])==float(old['rh']) and v['r_over_rh_lo']==old['r_over_rh_lo']]
        keys='rendered exposed assigned psf selected cmd'.split()
        a,draws=crossed(group,keys,'population')
        assert all(a[i]==float(old[k]) for i,k in enumerate(keys[:-1]))
        assert all(all(int(v[k])>=int(v[j]) for k,j in zip(keys,keys[1:])) for v in group)
        lo,hi,bad=ratios(draws[:,3],draws[:,1])
        radial.append(dict(rh=old['rh'],annulus=old['r_over_rh_lo'],g=old['g'],**dict(zip(keys,a)),lo=lo,hi=hi,undefined=bad))
    table(out/'radial_transfer.csv',radial)
    records=rows(base/'figures/trial_input.csv')
    assert len(records)==144
    fits=[r for r in rows(base/'figures/radius_recovery.csv') if r['fit']=='fixed_dm_free_center' and r['available']=='True']
    assert len(fits)==39
    table(out/'recovered.csv',fits)
    cells=[]
    for mag in [-3.,-1.5]:
        for rad in [3,10,30]:
            sub=[r for r in records if float(r['expected_MV_proxy'])==mag and float(r['rh_pc'])==rad]
            assert len(sub)==24 and all(float(r['D_kpc'])==100 for r in sub)
            def total(k):return sum(float(r[k]) for r in sub)
            ff=[r for r in fits if float(r['true_rh_pc'])==rad and any(v['site']==r['site'] and int(v['trial'])==int(r['trial']) for v in sub)]
            truth=[float(v['realized_MV_proxy']) for v in sub]
            cells.append(dict(proxy=mag,rh=rad,actual_min=min(truth),actual_max=max(truth),
                light_fraction=total('L_proxy_rendered')/total('L_proxy_full_IMF'),
                n_rendered=total('N_rendered'),n_imf=total('N_imf'),detections=len(ff),
                fitted=np.median([float(r['rh_pc']) for r in ff]) if ff else None,
                covered=sum(float(r['rh_pc_lo'])<=rad<=float(r['rh_pc_hi']) for r in ff) if ff else None))
    table(out/'cells.csv',cells)
    write(out/'range.json',dict(min_g=min(float(v['g_min']) for v in raw),max_g=max(float(v['g_max']) for v in raw)))


if __name__=='__main__':
    trials(*map(Path,sys.argv[1:]))
