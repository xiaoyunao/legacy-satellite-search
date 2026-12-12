"""Data for the single fixed DR11 author table. Run locally after v24_replay."""
from pathlib import Path
from collections import Counter
import shutil
import sys
import numpy as np
from scripts.v22_author import rows,table,write,read,digest
from scripts.v24_gravity import galactocentric,monopole,field,validate,gravity

PRIVATE=Path('results/v14/human_review/final_private')
BASE=PRIVATE/'physical_results_20261212'
P=BASE/'paper'
OUT=PRIVATE/'population_physics_20261212'
DATA=OUT/'data'
PROV=OUT/'provenance'
PUB=Path('results/v14/population_physics_20261212')
DOM=['tan','compact','faint','rest','invalid']
SCEN=['mixture','principal','native','precision']
LO,HI=-20,38
NREP=8192


def domain(mv,a,r):
    eligible=(r>=10)&(r<=300)
    bright=(mv>=-20)&(mv<=0)&eligible
    return np.select([mv>=37.5,bright&(a>=15)&(a<=3000),bright&(a<15),eligible&(mv>0)],
                     [4,0,1,2],default=3)


def reference(tmp):
    roster=rows(Path('references/census_comparison/roster.csv'))
    tags={x['source_row']:x for x in roster if x['roster'].startswith('tan_')}
    mask={x['key']:x for x in rows(tmp/'coverage.csv')}
    refs=rows(P/'literature.csv')
    assert len(mask)==396 and len(refs)==286
    for x in refs:
        ref=tags.get(x['key'],{})
        ra,de,D,r,m,dm=[float(x[k]) for k in ['ra_deg','dec_deg','D_kpc','r_h_pc','M_V','published_dm']]
        pt=mask[x['key']]
        assert ra==float(pt['ra_deg']) and de==float(pt['dec_deg'])
        R=galactocentric(ra,de,D)
        c=int(domain(np.array([m]),r,R)[0])
        cls='galaxy' if x['confirmed_galaxy']=='1' else ('ambiguous' if x['class_source'] in ('dwarf_mw','gc_ambiguous') else 'cluster')
        x.update(tan=ref.get('roster',''),assignment=ref.get('tan_assignment',''),Rgc_kpc=R,
                 covered=pt['covered'],domain=DOM[c],dm_eligible=int(16.5<=dm<=20.75),
                 reference_class=cls,common=int(c==0 and pt['covered']=='1'))
    assert sum(x['tan']=='tan_galaxy' for x in refs)==66
    table(DATA/'literature.csv',refs)
    table(DATA/'tan_unlinked.csv',[v for k,v in tags.items() if k not in mask])
    table(DATA/'coverage.csv',list(mask.values()))
    shutil.copy(tmp/'mask.json',PROV)
    return refs,mask


def stage(tmp):
    tmp.mkdir(parents=True,exist_ok=True)
    points=[dict(key=r.get('key',r['name']),ra_deg=r['ra_deg'],dec_deg=r['dec_deg'])
            for fn in ['literature','paper_candidates'] for r in rows(P/(fn+'.csv'))]
    assert len({p['key'] for p in points})==396
    table(tmp/'points.csv',points)


def replay(tmp,names,x):
    counts=[];ages=[];ret=[];templates=[]
    for i,name in enumerate(names):
        e=BASE/'evidence'/name
        mode_rows=x[x[:,0]==i]
        with np.load(tmp/'derived'/(name+'.npz')) as z,np.load(e/'members.npz') as m,np.load(e/'cached.npz') as cache:
            assert str(z['sha'])==read(e/'evidence.json')['state']['hashes'][1]
            age=[]
            for j,l in enumerate(z['labels']):
                assert str(cache[f'mass{j}']) in ('M_act','Mass')
                assert '10-' in l or '12' in l
                age.append(10 if '10-' in l else 12)
            for j in range(int(mode_rows[:,1].max())+1):
                b=mode_rows[mode_rows[:,1]==j]
                np.testing.assert_array_equal(b[:,2],np.arange(192))
                np.testing.assert_array_equal(b[:,5:],m[f'draws{j}'])
                ti=z[f't{j}']
                assert np.array_equal(ti,cache[f'templates{j}'])
                counts.extend(z[f'N{j}']);ages.extend(np.array(age)[ti]);ret.extend(z[f'c{j}'])
                templates.extend(z['labels'][ti])
    assert np.all(counts>=x[:,12])
    return np.array(counts),np.array(ages),np.array(ret),np.array(templates)


def interval(y):
    if not np.isfinite(y).any():return ['']*3
    return np.nanpercentile(y,[16,50,84])


def quantiles(q,subset):
    result={}
    for k,y in q.items():
        v=y[subset]
        result[k+'_lo'],result[k],result[k+'_hi']=interval(v)
    return result


def events(q,dom):
    rr=q['Rrho_circ']
    n=q['N_living']
    good=np.isfinite(rr)
    return {**{k:dom==j for j,k in enumerate(DOM)},
            'T_nonpositive':q['T_circ']<=0,'valid_force':good,'Rrho_gt1':rr>1,
            'root':np.isfinite(q['rL_circ_pc']),'root_gt_half':q['rL_circ_pc']>q['half3_pc'],
            'no_root':good&~np.isfinite(q['rL_circ_pc']),
            'fJ_lt_02':q['fJ_circ']<.2,'fJ_gt_05':q['fJ_circ']>.5,
            'light_gt1':q['Rrho_light_halo']>1,'heavy_gt1':q['Rrho_heavy_halo']>1,
            'valid_relax':np.isfinite(q['trh_Gyr']),'N_lt100':n<100,
            'valid_alt':np.isfinite(q['trh_alt_Gyr']),'relaxed':q['trh_age']<1,
            'alt_relaxed':q['trh_alt_Gyr']<q['age_Gyr'],'bad_log':.11*n<=1,
            'low_density':q['rho_living']<.001,'gt_10':rr>10}


def probabilities(e,w):
    return {k:float(w@v) for k,v in e.items()}


def sensitivity(g,q,weights,e,x):
    # Conditional summaries. No assigned remnant multiplier.
    result=[]
    for name,w in weights.items():
        for scale in [.9,1.,1.1]:
            R=q['Rgc_kpc']
            factor=q['T_circ']/field(g,R,scale)
            a=q['rh_pc']
            J=q['rJ_circ_pc']*np.cbrt(factor)
            L=np.sqrt(np.where(J>a,J**2-a**2,np.nan))
            rr=q['Rrho_circ']*factor
            result.append(dict(scenario=name,halo=scale,root=w@(L>0),
                               root_beyond_half=w@(L>q['half3_pc']),
                               enclosed=w@(rr>1),small=w@(q['half3_pc']<.2*J),
                               strongly_filled=w@(q['half3_pc']>.5*J)))
    table(DATA/'force.csv',result)
    for row in result:assert np.isclose(row['root_beyond_half'],row['enclosed'])
    idx=x[:,0].astype(int)
    def by_obj(v):return np.bincount(idx,weights=v)
    delta=[]
    for key in ('Rrho_gt1','root','relaxed','fJ_gt_05','tan'):
        p=by_obj(weights['principal']*e[key])
        for label in ('mixture','native'):
            v=by_obj(weights[label]*e[key])
            delta.append(dict(event=key,scenario=label,loss=np.maximum(p-v,0).sum(),
                     gain=np.maximum(v-p,0).sum(),absolute=np.abs(p-v).sum(),
                     majority_switch=int(np.count_nonzero((p>.5)!=(v>.5)))))
    table(DATA/'distance_sensitivity.csv',delta)


def make_table(catalog,x,q,e,weights,mask):
    support=[];published=[]
    source_modes=rows(BASE/'support/modes.csv')
    keep='name ra_deg dec_deg parameter_subset compact_sensitivity adopted_mode adopted_mass retained omitted grid_cell_dm host on stress_on core_coverage sum_p neff stress_logLR'.split()
    for i,row in enumerate(catalog):
        r={k:row[k] for k in keep}
        key=r['name']
        r['grid_step_dm']=next(t['grid_step'] for t in source_modes if t['name']==key and t['mode']==r['adopted_mode'])
        r['center_covered']=mask[key]['covered']
        assert float(mask[key]['ra_deg'])==float(r['ra_deg']) and float(mask[key]['dec_deg'])==float(r['dec_deg'])
        obj=x[:,0]==i
        for j in range(int(x[obj,1].max())+1):
            use=obj&(x[:,1]==j)
            p=quantiles(q,use)
            ev={k:np.mean(v[use]) for k,v in e.items()}
            support.append(dict(name=key,mode=j,adopted_weight=x[use,3].sum(),native_weight=x[use,4].sum(),
                                **p,**{'p_'+k:v for k,v in ev.items()}))
            if j==int(r['adopted_mode']):
                for field in ('distance_kpc','rh_pc','theta_arcmin','living_mass_msun','MV','muV','members'):
                    assert np.isclose(p[field],float(row[field])), (key,field,p[field],row[field])
                r.update(p)
                r['native_weight']=x[use,4].sum()
                r['other_mode_ge10']=bool(np.max(np.bincount(x[obj&~use,1].astype(int),weights=x[obj&~use,4]),initial=0)>=.1)
                r['missing']='|'.join(label for label,flag in [
                    ('no_light',ev['invalid']>0),('no_positive_root',ev['no_root']>0),
                    ('nonpositive_tide',ev['T_nonpositive']>0),('log_nonpositive',ev['bad_log']>0)] if flag)
        for label in SCEN[:3]:
            w=weights[label][obj]
            assert np.isclose(w.sum(),1)
            r.update({label+'_p_'+k:float(w@v[obj]) for k,v in e.items()})
        r['grid_bound']=r['distance_kpc'] in (r['distance_kpc_lo'],r['distance_kpc_hi'])
        r['invalid_support']='|'.join(k for k in ['invalid','bad_log','no_root','T_nonpositive'] if r['mixture_p_'+k]>0)
        published.append(r)
    table(DATA/'modes.csv',support)
    table(OUT/'DR11_candidates.csv',published)
    return published


def distributions(x,weights,dom,refs,compact,q,e):
    rng=np.random.default_rng(2912)
    mv=x[:,9];idx=x[:,0].astype(int)
    known=[v for v in refs if v['common']]
    cat=lambda f:np.array([float(v['M_V']) for v in known if f(v)])
    gal=cat(lambda v:v['reference_class']=='galaxy')
    tan=cat(lambda v:v['tan']=='tan_galaxy')
    amb=cat(lambda v:v['reference_class']=='ambiguous')
    curves=[];counts=[];features=[];diagnostics=[]
    uniforms=[(rng.random(NREP),rng.integers(192,size=NREP)) for _ in range(110)]
    for label,w in weights.items():
        draws=[]
        for i,(u,j) in enumerate(uniforms):
            rows_i=np.where(idx==i)[0]
            if w[rows_i].sum()==0:continue
            c=w[rows_i].reshape(-1,192).sum(1).cumsum()
            c[-1]=1.
            draws.append(rows_i[192*np.searchsorted(c,u,side='right')+j])
        draws=np.array(draws)
        assert np.isclose(w.sum(),len(draws))
        for group,cut in [('all',idx>=0),('flag',compact),('unflagged',~compact),
                          ('near',x[:,6]<35),('far',x[:,6]>60)]:
            stats=probabilities(e,w*cut)
            diagnostics.append(dict(scenario=label,group=group,total=w[cut].sum(),**stats))
        for l in [-2.5,1.5]:
            take=(mv>=l)&(mv<l+.5)
            features.append(dict(scenario=label,lower=l,count=w[take].sum(),**{
                k:w[take&v].sum() for k,v in dict(near=x[:,6]<35,far=x[:,6]>60,compact=x[:,8]<15,
                   flagged=compact,zero_bright=x[:,13]==0,one_bright=x[:,13]==1,many_bright=x[:,13]>1).items()}))
        for k,group in enumerate(DOM+['full']):
            take=dom==k if group!='full' else dom<4
            sim=take[draws]
            n=w[take].sum()
            lo,hi=np.percentile(sim.sum(0),[16,84])
            counts.append(dict(scenario=label,domain=group,expected=n,p16=lo,p84=hi,
                               below_plot=w[take&(mv<-7)].sum(),above_plot=w[take&(mv>=7)].sum()))
            if group=='invalid':continue
            for width in [1.,.5]:
                bins=np.arange(LO,HI+width,width)
                assert np.all((mv[take]>=LO)&(mv[take]<HI))
                y=np.histogram(mv[take],bins,weights=w[take])[0]
                b=np.floor((mv[draws]-LO)/width).astype(int)
                simcounts=np.zeros((NREP,len(y)),np.int16)
                ii,jj=np.where(sim)
                np.add.at(simcounts,(jj,b[ii,jj]),1)
                a,z=np.percentile(simcounts,[16,84],axis=0)
                ca,cz=np.percentile(simcounts.cumsum(1),[16,84],axis=0)
                assert np.isclose(n,y.sum())
                for j,t in enumerate(bins[1:]):
                    add=dict()
                    if group=='tan':
                        ng=int((gal<t).sum())
                        add=dict(known=ng,plus=ng+y[:j+1].sum(),tan_roster=int((tan<t).sum()),ambiguous=int((amb<t).sum()))
                    curves.append(dict(scenario=label,domain=group,width=width,left=bins[j],right=t,count=y[j],
                        p16=a[j],p84=z[j],cum=y[:j+1].sum(),cum16=ca[j],cum84=cz[j],
                        **{k:add.get(k,'') for k in ('known','plus','tan_roster','ambiguous')}))
    table(DATA/'luminosity.csv',curves)
    table(DATA/'domains.csv',counts)
    table(DATA/'features.csv',features)
    table(DATA/'diagnostics.csv',diagnostics)
    sums=np.array([r['expected'] for r in counts[:5]])
    assert np.isclose(sums.sum(),110)
    return sums.tolist()

def trials():
    old=PRIVATE/'fixed_catalog_20261212/internal/compact_trial_stages.csv'
    orig=rows(old)
    key=lambda t:(t['site'],int(t['trial']))
    raw={key(t):t for t in rows(BASE/'support/trial_input.csv')}
    assert len(orig)==len(raw)==144
    assert all(t['latent_population_id']==raw[key(t)]['latent_population_id'] for t in orig)
    eff=rows(BASE/'support/efficiency.csv')
    for row in eff:
        rr=[t for t in orig if t['rh_pc']==row['rh_pc'] and row['expected_MV_proxy'] in ('all',t['expected_MV_proxy'])]
        ids=Counter(t['latent_population_id'] for t in rr)
        assert len(ids)==int(row['latent_populations']) and set(ids.values())=={3}
        assert len({(t['site'],t['latent_population_id']) for t in rr})==len(rr)
        for label,stage in [('blind','spatial'),('postselection','available_postselection')]:
            val=sum(int(t[stage]) for t in rr)
            assert val==int(row[label+'_count'])
            row[label+'_any_site_upper95']=''
            if val==0:
                assert len(ids)==8 and len(rr)==24
                row[label+'_lo']=row[label+'_hi']=''
                row[label+'_any_site_upper95']=1-.05**(1/len(ids))
    table(DATA/'efficiency.csv',eff)
    shutil.copy(old,DATA)
    for p in ['paired','ratios','radial_transfer','cells']:
        shutil.copy(P/(p+'.csv'),DATA)
    pairs=rows(P/'paired.csv')
    assert len(pairs)==len(set((r['latent_population_id'],r['site']) for r in pairs))==24
    assert len(set(r['latent_population_id'] for r in pairs))==8
    for k,expect in [('N_psf',(719,1709)),('N_cmd',(176,384)),('N_used',(197,384))]:
        assert tuple(sum(int(r[p+k]) for r in pairs) for p in ('paired3_','parent10_'))==expect
    rec=rows(P/'recovered.csv')
    assert len(rec)==39
    for r in rec:
        assert r['fit']=='fixed_dm_free_center' and float(r['dm'])==20
        for suffix,rev in zip(['','_lo','_hi'],['','_hi','_lo']):
            r['rho_fixed'+suffix]=(float(r['true_rh_pc'])/float(r['rh_pc'+rev]))**3
    table(DATA/'recovered.csv',rec)
    radial=rows(DATA/'radial_transfer.csv')
    assert [(int(float(r['psf'])),int(float(r['exposed']))) for r in radial if r['rh']=='3' and r['g']=='20-22'][:3]==[(3,60),(22,33),(17,18)]


def run(tmp):
    for folder in [DATA,PROV,OUT/'tables',OUT/'figures',PUB]:folder.mkdir(parents=True,exist_ok=True)
    catalog=rows(P/'paper_candidates.csv')
    master=rows(BASE/'DR11_candidates.csv')
    assert len(master)==len({r['name'] for r in master})==136
    assert [r for r in master if r['paper_inclusion']=='True']==catalog
    shutil.copy(BASE/'DR11_candidates.csv',PROV/'parent_136.csv')
    shutil.copy(BASE/'support/known_recovery.csv',OUT/'tables')
    trials()
    shutil.copy(BASE/'methods.json',PROV/'input_methods.json')
    refs,mask=reference(tmp)
    g=monopole()
    test=validate(g)
    np.savez_compressed(DATA/'monopole.npz',**g)
    with np.load(P/'joint.npz') as f:
        x=f['draws'];names=f['names'];prec=f['precision'];flag=f['compact']
    assert x.shape==(46272,14) and len(catalog)==110 and prec.sum()==22 and flag.sum()==42
    assert list(names)==[r['name'] for r in catalog]
    idx=x[:,0].astype(int)
    def col(k):return np.array([float(r[k]) for r in catalog])[idx]
    R=galactocentric(col('ra_deg'),col('dec_deg'),x[:,6])
    np.testing.assert_allclose(x[:,6],10**((x[:,5]-10)/5))
    np.testing.assert_allclose(x[:,8],x[:,6]*x[:,7]*np.pi/10.8)
    np.testing.assert_allclose(x[:,11],x[:,9]+21.572+2.5*np.log10(2*np.pi*x[:,8]**2))
    assert np.array_equal(x[:,9]==37.5,x[:,10]==0)
    n,age,ret,ssp=replay(tmp,names,x)
    a,m=x[:,8],x[:,10]
    q=dict(zip('dm distance_kpc theta_arcmin rh_pc MV living_mass_msun muV members bright_members'.split(),x[:,5:].T))
    q['logM']=np.log10(np.where(m>0,m,np.nan))
    q.update(gravity(g,R,a,m,n,age))
    dom=domain(x[:,9],a,R)
    weights=dict(mixture=x[:,3],principal=(x[:,1]==col('adopted_mode'))/192,native=x[:,4],precision=x[:,3]*prec[idx])
    e=events(q,dom)
    np.savez_compressed(DATA/'joint.npz',names=names,draws=x,domain=dom,retention=ret,template=ssp,**q,**weights,**e)
    sensitivity(g,q,weights,e,x)
    final=make_table(catalog,x,q,e,weights,mask)
    test['domains']=distributions(x,weights,dom,refs,flag[idx],q,e)
    test['coverage']=sum(int(r['center_covered']) for r in final)
    test['master']=digest(PROV/'parent_136.csv')
    test['weights']=len(catalog)
    test['joint_rows']=len(x)
    test['templates']=sorted(set(map(str,ssp)))
    test['zero_mass_draws']=int((m==0).sum())
    write(PROV/'checks.json',test)
    print(test)


if __name__=='__main__':
    if sys.argv[2:]==['stage']:stage(Path(sys.argv[1]))
    else:run(Path(sys.argv[1]))
