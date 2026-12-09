"""Apply a predeclared physical-radius eligibility rule to saved A peaks."""
import argparse
import json
import math
import os
from pathlib import Path

from ls_satsearch.group_budget import cut, groups
from ls_satsearch.run import read_csv, sha, write_csv, write_json
from ls_satsearch.search import deduplicate
from scripts.v14_closure_controls import peak_path
from scripts.v14_production_benchmarks import separation

ROOT=Path('results/v14')


def read_peaks(phase,field,lo,hi):
    mp=Path(f'regional_v14_{phase}/results/summary/{field}-base/manifest.json')
    scan=json.loads(mp.read_text())
    data=Path(os.environ['LS_SAT_DATA'])
    paths=[peak_path(scan,mp,data,z) for z in (False,True)]
    args=('x','y','dm','ra_deg','dec_deg','rh_arcmin','score')
    files={}
    tables=[]
    for p in paths:
        files[str(p)]=sha(p)
        rows=[]
        for x in read_csv(p):
            if x['method']=='A' and lo<=float(x['dm'])<=hi:
                r={k:float(x[k]) for k in args}
                r.update(method='A',ranking=r['score'],channel='A_base')
                rows.append(r)
        tables.append(rows)
    return float(scan['area_deg2']),tables,{str(mp):sha(mp),**files}


def groups_for(phase,field,dms,radii):
    area,(original,raw),inputs=read_peaks(phase,field,*dms)
    low,high=radii
    reduced=[r for r in raw if low<=1000*10**((r['dm']-10)/5)*
             math.tan(math.radians(r['rh_arcmin']/60))<=high]
    return area,{'baseline_replay':groups(original),'compact_replay':groups(deduplicate(reduced,dms[1]))},inputs


def recover(sets,truth,cutoff):
    ra,dec,dm,theta=(float(truth[k]) for k in ('ra_deg','dec_deg','literature_dm','theta_h_arcmin'))
    radius=max(2.,theta)
    def off(m):
        return separation(ra,dec,m['ra_deg'],m['dec_deg'])
    nearby=[]
    for anchor,members in sets:
        if abs(anchor['dec_deg']-dec)*60<=radius and off(anchor)<=radius:
            nearby.append((anchor,members))
    score=nearby[0][0]['score'] if nearby else None
    passing=[(a,ms) for a,ms in nearby if cutoff is not None and a['score']>=cutoff]
    compatible=[m for a,ms in passing for m in ms if m['score']>=cutoff and
                off(m)<=radius and abs(m['dm']-dm)<=.25]
    best=passing[0][0] if passing else None
    correct=max(compatible,key=lambda m:m['score']) if compatible else None
    return dict(best_spatial_score=score,spatial_pass=bool(passing),compatible_distance_pass=bool(correct),
        blind_dm=best['dm'] if best else None,offset_arcmin=off(best) if best else None,
        offset_over_rh=off(best)/theta if best else None,correct_dm=correct['dm'] if correct else None,
        correct_dm_error=correct['dm']-dm if correct else None)


def main(plan_path,out):
    if not os.getenv('SLURM_JOB_ID'):
        raise RuntimeError('Use an allocated CPU')
    plan=json.loads(plan_path.read_text())
    dms,radii,budget=(plan[k] for k in ('dm_range','rh_range_pc','budget_groups_deg2'))
    inputs={str(plan_path):sha(plan_path)}
    out.mkdir(exist_ok=False,parents=True)
    tables={}
    calibration=[]
    for phase,p in plan['strata'].items():
        area=0
        scores={'baseline_replay':[],'compact_replay':[]}
        for field in p['development']:
            a,g,files=groups_for(phase,field,dms,radii)
            area+=a
            inputs.update(files)
            for arm in scores:
                scores[arm].extend(x[0]['score'] for x in g[arm])
        for arm,values in scores.items():
            cutoff,target=cut(values,area,budget)
            tables[phase,arm]=cutoff
            calibration.append(dict(stratum=phase,arm=arm,dev_fields='|'.join(p['development']),area_deg2=area,
                budget=budget,target=target,cutoff=cutoff,background_groups=sum(s>=cutoff for s in values) if cutoff is not None else 0))
    write_csv(out/'compact_replay_calibration.csv',calibration)
    # Commit the cut points before reading any evaluation-field peak data.
    write_json(out/'compact_replay_development.json',dict(inputs=inputs,calibration=calibration))
    truth={t['name']:t for t in read_csv(ROOT/'census_comparison/known_recovery_summary.csv')}
    rows=[]
    for phase,p in plan['strata'].items():
        for name,field in p['evaluation'].items():
            area,arms,files=groups_for(phase,field,dms,radii)
            inputs.update(files)
            for arm,sets in arms.items():
                cutoff=tables[phase,arm]
                rows.append(dict(name=name,field=field,stratum=phase,arm=arm,area_deg2=area,cutoff=cutoff,
                    review_groups=sum(a['score']>=cutoff for a,_ in sets) if cutoff is not None else 0,
                    **recover(sets,truth[name],cutoff)))
    write_csv(out/'compact_replay_recovery.csv',rows)
    write_json(out/'compact_replay_manifest.json',dict(job=os.environ['SLURM_JOB_ID'],inputs=inputs,
        scope=plan['scope'],settings_sha256=sha(plan_path),code_sha256=sha(Path(__file__))))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('plan_path',type=Path)
    p.add_argument('out',type=Path)
    main(**vars(p.parse_args()))
