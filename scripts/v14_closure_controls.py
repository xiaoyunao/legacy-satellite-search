"""Evaluate frozen DR11 controls against their original production fields."""
import argparse
import json
import os
from pathlib import Path
from time import monotonic, process_time

from ls_satsearch.run import read_csv, sha, write_csv, write_json
from scripts.v14_production_benchmarks import separation

ROOT = Path('results/v14')
TARGETS = ('Balbinot 1', 'BLISS 1', 'DES 3', 'Koposov 1', 'Koposov 2', 'Gemini_I_DELVE_8')


def geometry_inputs():
    accepted=ROOT/'production_integration/masks/post_outside_C_union_acceptance.json'
    proof=json.loads(accepted.read_text())
    path=Path(proof['registration'])
    if sha(path)!=proof['registration_sha256']:
        raise ValueError('Production mask registration changed')
    reg=json.loads(path.read_text())
    ip=Path(reg['output'])/'vector_index.json'
    index=json.loads(ip.read_text())
    frozen=json.loads((ROOT/'census_comparison/manifest.json').read_text())
    if index['registration_sha256']!=sha(path) or sha(ip)!=frozen['inputs'][str(ip)]:
        raise ValueError('Vector index does not match the frozen benchmark audit')
    return reg, index['records'], {str(p):sha(p) for p in (accepted,path,ip)}


def peak_path(scan, manifest, data, raw=False):
    directory=manifest.parent.name
    first=data/'runs/v14'/directory
    fallback=data/'runs'/directory
    paths=([first/'all_template_peaks.csv',fallback/'all_template_peaks.csv'] if raw else
           [data/scan['deduplicated_peaks_path']] if scan.get('deduplicated_peaks_path') else
           [manifest.parent/'deduplicated_peaks.csv',fallback/'deduplicated_peaks.csv'])
    return next((p for p in paths if p.is_file()),None)


def peak_stats(path,truth,threshold):
    if path is None:
        return dict(file_state='unavailable')
    a,d,mu,r=(float(truth[k]) for k in ('ra_deg','dec_deg','literature_dm','theta_h_arcmin'))
    on=[]; near=[]
    for peak in read_csv(path):
        if peak.get('method')!='A' or not 16.5<=float(peak['dm'])<=20.75:
            continue
        b,e=float(peak['ra_deg']),float(peak['dec_deg'])
        if abs(d-e)>10/60:
            continue
        off=separation(a,d,b,e)
        if off<=10:
            row=(float(peak['score']),off,float(peak['dm']),float(peak['rh_arcmin']),peak.get('rank',''))
            near.append(row)
            if off<=max(2,r):
                on.append(row)
    passes=[x for x in on if threshold is not None and x[0]>=threshold]
    result=dict(file_state='available',mode_count_nearby=len(near),spatial_count=len(on),
                spatial_compatible_dm_count=sum(abs(x[2]-mu)<=.25 for x in on),
                passes_cut=len(passes),passing_compatible_dm=sum(abs(x[2]-mu)<=.25 for x in passes))
    for label,rows in [('best_local',near),('best_spatial',on),
                       ('best_spatial_compatible_dm',[x for x in on if abs(x[2]-mu)<=.25])]:
        if rows:
            s,off,dm,rh,rank=max(rows)
            result.update({f'{label}_{k}':v for k,v in dict(score=s,offset_arcmin=off,
                offset_over_rh=off/r,dm=dm,dm_error=dm-mu,rh_arcmin=rh,rank=rank).items()})
    return result


def main(output, targets):
    from scripts.v14_mask_tiles import cache_key
    from scripts.v14_missed_controls import covering, diagnose

    if not os.getenv('SLURM_JOB_ID'):
        raise RuntimeError('Use an allocated CPU')
    start=monotonic()
    reg,vectors,inputs=geometry_inputs()
    fields={cache_key(r,reg):r for r in reg['records']}
    cuts={}
    ledger=ROOT/'production_integration/reconciled/qualified_discovery_records.csv'
    for r in read_csv(ledger):
        cuts.setdefault(r['field'],set()).add(r['cutoff'])
    table=ROOT/'census_comparison/known_recovery_summary.csv'
    data=Path(os.environ['LS_SAT_DATA'])
    cutflow=[]; peaks=[]; timing=[]
    for truth in read_csv(table):
        if truth['name'] not in targets:
            continue
        wall,cpu=monotonic(),process_time()
        for key in covering(reg,vectors,float(truth['ra_deg']),float(truth['dec_deg'])):
            record=fields[key]
            path=Path(record['manifest'])
            scan=json.loads(path.read_text())
            policy=cuts.get(record['field'],set())
            threshold=float(next(iter(policy))) if len(policy)==1 else None
            t=monotonic()
            try:
                rows=diagnose(truth,record,inputs,cuts,cache_only=True)
                cutflow.extend(rows)
                state='cached'
            except FileNotFoundError as error:
                state='cache_missing:'+Path(error.filename or 'unknown').name
            fixed_elapsed=monotonic()-t
            t=monotonic()
            for raw in (True,False):
                pp=peak_path(scan,path,data,raw)
                if pp:
                    inputs[str(pp)]=sha(pp)
                stats=peak_stats(pp,truth,threshold)
                peaks.append(dict(name=truth['name'],field=record['field'],region=record['region'],
                                  stage='A_raw' if raw else 'A_deduplicated',threshold=threshold,**stats))
            timing.append(dict(name=truth['name'],field=record['field'],cache=state,wall=monotonic()-wall,
                               cpu=process_time()-cpu,fixed_seconds=fixed_elapsed,peaks_seconds=monotonic()-t))
            print(timing[-1],flush=True)
    if set(targets)!={x['name'] for x in timing}:
        raise ValueError('Missing registered control coverage')
    inputs.update({str(p):sha(p) for p in (ledger,table)})
    output.mkdir(exist_ok=False,parents=True)
    # Supply the union of columns so fields with no peaks retain their true nulls.
    for name,rows in [('controls_fixed.csv',cutflow),('controls_peaks.csv',peaks),('controls_timing.csv',timing)]:
        if rows:
            write_csv(output/name,rows,keys=list(dict.fromkeys(k for row in rows for k in row)))
    write_json(output/'controls_manifest.json',dict(job=os.environ['SLURM_JOB_ID'],elapsed=monotonic()-start,
        inputs=inputs,code_sha256=sha(Path(__file__)),targets=targets,cache_only=True,
        note='Fixed-position counts and existing blind scan peaks are separate. Deeper fixed counts are not blind deeper detections.'))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--target',action='append',choices=TARGETS)
    args=parser.parse_args()
    main(args.output,args.target or TARGETS)
