"""Assemble private evidence and disclose the actual reach of the characterization."""
from pathlib import Path
from collections import Counter
import csv,json,sys
import numpy as np
from scripts.v20_inputs import read,write_json,OLD
from scripts.v20_decide import gate
from scripts.v20_physical import basins


def counts(seq):
    return dict(Counter(seq))

def quantiles(values):
    a=np.array(values,dtype=float)
    a=a[np.isfinite(a)]
    return np.percentile(a,[0,16,50,84,100]).tolist() if len(a) else []

def assemble(out):
    sel=read(out/'selection.json');work=read(out/'inputs.json')
    summaries={p.stem:read(p) for p in (out/'physical').glob('*.json')}
    ext=read(out/'external/measurements.json')
    details={};conv=[];bright=[];ast=[];ess=[];edge=[];masses=[];top=[]
    for k,w in work.items():
        if k not in summaries:continue
        record=summaries[k]
        d=read(out/'convergence'/(k+'.json'))
        if 'bright_score' in d:bright.append([k,record['score'],d['bright_score']])
        if w['kind']=='object':
            c=d.get('refined',d);conv.append([c['median_delta'],c['material_basin_delta']])
            meta=record['ancillary']
            if meta['astrometry'].get('available'):ast.append(meta['astrometry']['n_quality'])
            ess.append(record['posterior_ess']);edge.append(record['fraction_edge']);masses.append(sum(m['mass']>=.1 for m in record['modes']))
            vals={}
            for survey,data in ext.get(k,{}).items():
                vals[survey]={j:data[j] for j in ('status','source','filtered_score','control_n','control_k','control_tail','best_dm','g_limit','dependent_control_apertures') if j in data}
            details[k]=dict(disposition=sel['decisions'][k]['disposition'],evidence=record['score'],quality=record['quality'],
                            astrometry=meta['astrometry'],velocity=meta['velocity'],n_colour=meta['n_colour'],survey=vals,
                            native_grid=d['chosen'],properties=record['properties'],modes=record['modes'],forecast=record['forecast'],
                            convergence=c,posterior_ess=record['posterior_ess'],unrepresented_native_mass=record['native_missing_mass'])
            top.append(record['quality']['after_top3'])
    ctr={}
    for k in ('control-119','control-24','control-28','control-50','control-N140'):
        if k not in summaries:continue
        z=summaries[k]
        ctr[k]=dict(score=z['score'],quality=z['quality'],properties=z.get('properties',{}),
                    checks=gate(z,z),grid=z['source_grid'],outcome=(sel['calibration']['known_controls']|sel['calibration']['structured']).get(k))
    trials=read(OLD.parent/'post_review_analysis_20261210/evidence/injection_population.json') if (OLD.parent/'post_review_analysis_20261210/evidence/injection_population.json').exists() else []
    if not trials:
        trials=[read(p)['input'] for p in sorted((OLD.parent/'post_review_analysis_20261210/evidence/replay').glob('v14_south_response_*-[0-9][0-9].json'))]
    tr=[]
    for t in trials:
        site=t['site'];trial=str(int(t['trial']));sp=t['spatial']=='True'
        path=out/'trials'/site/'physical'/('control-trial'+trial+'.json')
        measured=path.is_file()
        d=dict(site=site,trial=trial,rh_pc=t['rh_pc'],spatial=sp,latent_population_id=t['latent_population_id'],measured=measured)
        if measured:
            z=read(path)
            dm=z['adopt_dm']; folder=out/'trials'/site/'inference'/z['source_grid']
            with np.load(folder/(path.stem+'.npz')) as grid:
                bb=next(b for b in basins(grid['dms'],grid['dm_weight']) if dm in grid['dms'][b])
                mask=np.isin(grid['dm'],grid['dms'][bb]);w=grid['native_importance'][mask];w/=w.sum()
                radius=grid['rh'][mask];order=np.argsort(radius)
                d.update(dm=dm,theta_arcmin=float(np.interp(.5,np.cumsum(w[order]),radius[order])),dm_correct=abs(dm-20)<=.25)
            d.update(score=z['score'],checks=gate(z,z),native_comparison=(z['score']>=sel['calibration']['cutoff'] and all(gate(z,z).values())) if sel['calibration']['cutoff'] is not None else None)
        tr.append(d)
    assert len(tr)==144 and sum(r['spatial'] for r in tr)==39
    brief={}
    for rh in ('all','3','10','30'):
        tt=[r for r in tr if rh=='all' or int(float(r['rh_pc']))==int(rh)]
        c=[r for r in tt if r['measured']]
        brief[rh]=dict(total=len(tt),blind=sum(r['spatial'] for r in tt),replayed=len(c),dm_agreement=sum(r['dm_correct'] for r in c),fitted_rh_pc_at_true_distance=quantiles([r['theta_arcmin']*100*np.pi/10.8 for r in c]),positive_residual=sum(all(r['checks'].values()) for r in c),native_numeric=sum(r.get('native_comparison') is True for r in c))
    write_json(out/'internal_measurements.json',details);write_json(out/'trial_endpoint.json',tr)
    write_json(out/'evidence_summary.json',dict(objects=len(details),controls=ctr,disp=sel['counts'],heldout=sel['calibration']['heldout'],
               control_score=sel['calibration']['cutoff'],gaia_quality_counts=counts(ast),ess=quantiles(ess),edge=quantiles(edge),material_modes=counts(masses),
               median_dm_grid=quantiles([a for a,b in conv]),basin_grid=quantiles([b for a,b in conv]),grid_test_passing=sum(a<=.05 and b<=.02 for a,b in conv),
               bright_limit_checks=bright,external={s:counts(r.get(s,{}).get('status','unavailable') for r in ext.values()) for s in ['sdss','ps1','delve','cadc']},
               native_trial_results=brief,after_top3=quantiles(top)))
    print('physical measurements',len(details),'injections',brief['all'])
if __name__=='__main__':assemble(Path(sys.argv[1]))

