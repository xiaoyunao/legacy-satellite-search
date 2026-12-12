"""Join actual native image trial stages, preserving each sky and latent population."""
from pathlib import Path
from collections import Counter
import csv,json,sys
import numpy as np
from scipy.stats import beta

def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def save(p,rows):
    if not rows:return
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
def selected(rows):
    return [r for r in rows if r['arm']=='ls_base']
def make(dest,source,private_dir):
    dest.mkdir(exist_ok=True,parents=True)
    k=lambda r:(r['site'],int(r['trial']))
    stage={k(r):r for r in selected(read(Path('results/v14/repeat_full/statistics/all_trial_diagnostics.csv')))}
    later=json.loads(source.read_text())
    assert len(stage)==len(later)==144 and {k(r) for r in later}==set(stage)
    rows=[]
    for r in later:
        v=stage[k(r)]
        assert v['latent_population_id']==r['latent_population_id'] and v['N_exposed']==r['N_exposed'] and v['N_used']==r['N_used']
        row={name:v[name] for name in ['site','trial','latent_population_id','D_kpc','rh_pc','N_imf','N_rendered','N_exposed','N_final','N_psf','N_used','N_cmd_at_truth_dm','expected_MV_proxy','realized_MV_proxy','L_proxy_full_IMF','L_proxy_rendered','L_proxy_exposed','L_proxy_detected','L_proxy_PSF','L_proxy_hard_selected','L_proxy_CMD']}
        row.update({name:int(r[name]=='True') for name in ['spatial','A_joint','C_joint_DM','numerical','available_postselection']})
        rows.append(row)
    private_dir.mkdir(parents=True,exist_ok=True)
    save(private_dir/'compact_trial_stages.csv',rows)
    rng=np.random.default_rng(20261212)
    sites=sorted({r['site'] for r in rows})
    def stats(sample):
        ids=sorted({r['latent_population_id'] for r in sample})
        denom=np.zeros((len(ids),3));replay=denom.copy();det=denom.copy()
        for r in sample:
            i,j=ids.index(r['latent_population_id']),sites.index(r['site']);denom[i,j]=1;replay[i,j]=r['available_postselection'];det[i,j]=r['spatial']
        a=rng.choice(len(ids),(4096,len(ids)));b=rng.choice(3,(4096,3))
        weights=denom[a[:,:,None],b[:,None,:]].sum((1,2))
        out=dict(trials=len(sample),latent_populations=len(ids),sky_backgrounds=len({r['site'] for r in sample}))
        for name,mat in [('blind',det),('postselection',replay)]:
            rates=mat[a[:,:,None],b[:,None,:]].sum((1,2))[weights>0]/weights[weights>0]
            lo,hi=np.percentile(rates,[2.5,97.5])
            out.update({name+'_count':int(mat.sum()),name+'_fraction':mat.sum()/len(sample),name+'_lo':lo,name+'_hi':hi})
        return out
    efficiencies=[]
    for rad in ('3','10','30'):
        for lum in ['all','-3.0','-1.5']:
            rr=[r for r in rows if r['rh_pc']==rad and (lum=='all' or r['expected_MV_proxy']==lum)]
            efficiencies.append(dict(rh_pc=rad,expected_MV_proxy=lum,**stats(rr)))
    save(dest/'compact_efficiency.csv',efficiencies)
    bins=[]
    for lo,hi in [(0,4),(5,9),(10,19),(20,39),(40,9999)]:
        rr=[r for r in rows if lo<=int(r['N_used'])<=hi]
        if rr:bins.append(dict(n_selected_lo=lo,n_selected_hi=hi,**stats(rr)))
    save(dest/'resolved_content.csv',bins)
    # Shared baseline / deeper / PS1 are available from the conditional comparison,
    # which has a different calibration from the blind production endpoint.
    summarize={k:sum(r[k] for r in rows) for k in ['spatial','A_joint','C_joint_DM','numerical','available_postselection']}
    summarize['crossed_interval']=stats(rows)
    summarize['stage_totals']={k:sum(float(r[k]) for r in rows) for k in list(rows[0])[5:12]}
    (dest/'compact_summary.json').write_text(json.dumps(summarize,indent=2)+'\n')
    return summarize
if __name__=='__main__':
    print(make(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3])))

