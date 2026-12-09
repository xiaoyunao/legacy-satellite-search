"""Bind original production snapshots and inventory C evaluation at every registered seed."""
from collections import Counter, defaultdict
from pathlib import Path
import hashlib,json
from ls_satsearch.run import read_csv, write_csv, write_json, sha
from scripts.v14_post_review import ROOT, QUAL, PRIVATE, DATA, OLD as CLOSURE, read, verify
from scripts.v14_post_review import OUT as OLD
OUT = OLD.parent / 'science_v1_20261209'

def digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True).encode()).hexdigest()

def main():
    dest=OUT/'baseline';dest.mkdir(exist_ok=True)
    term=ROOT/'progress_ab20261120/terminal_acceptance.json'
    geo=ROOT/'production_integration/masks/post_outside_C_union_acceptance.json'
    recon=ROOT/'production_integration/reconciled/manifest.json'
    state=read(term); union=read(geo); rec=read(recon)
    for path,h in state['input_sha256'].items():verify(Path(path),h)
    for path,h in rec['inputs'].items():verify(Path(path),h)
    reg=Path(union['registration']); verify(reg,union['registration_sha256'])
    table=[]; versions={}
    for r in read(reg)['records']:
        if not r.get('qualified_source_tables'):continue
        p=Path(r['manifest']); verify(p,r['manifest_sha256']); s=read(p)
        v=dict(code=s.get('code_sha256'),dependencies=s.get('versions'),config=s.get('config'),template=s.get('model_sha256'),release=s.get('release'),source_release_codes=s.get('source_release_codes'))
        k=digest(v);versions[k]=v
        table.append(dict(field=r['field'],manifest=str(p),sha=r['manifest_sha256'],version=k,raster=r['raster'],classification=r['classification'],sources='|'.join(r['qualified_source_tables']),source_inputs_digest=digest(s.get('inputs')),ownership_digest=digest(s['field'].get('ownership'))))
    write_csv(dest/'scan_versions.csv',table);write_json(dest/'versions.json',versions)
    det={r['detection_id']:r for r in read_csv(QUAL)}
    lookup={(r['input'],r['group_id'],r['field']):d for d,r in det.items()}
    audit={r['detection']:r for r in read_csv(OLD/'record_audit.private.csv')}
    seen={r['unit']:r['batch'] for r in read_csv(OUT/'joined.csv')}
    late=set()
    for p in sorted((PRIVATE/'selected_C').glob('[0-9][0-9][0-9][0-9]/group_review_modes.csv')):
        inp=read(p.parent/'provenance.json')['input']
        for r in read_csv(p):
            if r['fit_status']=='complete':
                late.add((lookup[inp,r['candidate_group_id'],r['field']],float(r['rank']),float(r['seed_dm']),float(r['seed_rh_arcmin']),float(r['discovery_score'])))
    rows=[]; by=defaultdict(list)
    seeds_file=ROOT/'production_integration/C_seed_coverage/seeds.csv'
    for s in read_csv(seeds_file):
        d=lookup[s['input'],s['group_id'],s['field']];a=audit[d]
        key=(d,*[float(s[k]) for k in ('peak_rank','dm','rh_arcmin','score')])
        st='complete_late' if key in late and s['C_seed_state']!='complete' else s['C_seed_state']
        row=dict(**s,detection=d,unit=a['unit'],current=st,any_C=int(a['fits'])>0,joint=a['joint'],reverse=a['reverse'],review=seen.get(a['unit'],a['previous']))
        rows.append(row);by[d].append(row)
    write_csv(OUT/'seed_status.private.csv',rows)
    records=[dict(**a,review=seen.get(a['unit'],a['previous']),exact_complete=sum(s['current'].startswith('complete') for s in by[d]),required=len(by[d])) for d,a in audit.items()]
    write_csv(OUT/'record_status.private.csv',records)
    units=defaultdict(list)
    for r in records:units[r['unit']].append(r)
    write_csv(OUT/'unit_status.private.csv',[dict(unit=k,records=len(rr),any_C=any(int(x['fits']) for x in rr),required=sum(x['required'] for x in rr),exact_complete=sum(x['exact_complete'] for x in rr),review=rr[0]['review']) for k,rr in units.items()])
    counts=Counter(s['current'] for s in rows); yes=sum(int(r['fits'])>0 for r in records)
    policies=Counter((r['cohort'],r['cutoff']) for r in det.values());write_csv(dest/'cuts.csv',[dict(cohort=k[0],cut=k[1],records=n) for k,n in sorted(policies.items())])
    refs=[term,geo,reg,recon,QUAL,seeds_file,ROOT/'production_integration/source_inventory.csv',ROOT/'production_integration/historical_policy_restoration.json',ROOT/'science_closure_20261209/coverage_seam_exact.csv',ROOT/'post_review_20261209/public_summary.json',*dest.glob('*.csv'),dest/'versions.json']
    refs=[p for p in refs if p.exists()]; h={p.name if p.parent==dest else str(p):sha(p) for p in refs}
    summary=dict(tag='dr11-a-discovery-v1',evidence='review-science-v1',analysis_commit='032d0ed156e8bf23a162ed0a1d51493478868904',survey='DR11',dm_scanned=[13.5,22.5,.25],dm_formal=[16.5,20.75],fields=[state[k] for k in ('registered_fields','completed_fields','zero_valid_gr_fields','registered_retries_accepted')],qualified_union_deg2=union['layers']['qualified_production']['union_deg2'],seam_without_cut_deg2=6.189027,qualified_records=len(records),positions=rec['provisional_positions'],any_C=yes,no_C=len(records)-yes,current_modes=sum(int(r['fits']) for r in records),seed_states=dict(counts),required_seeds=len(rows),units=len(units),field_manifests=len(table),source_versions=len(versions),unrecorded_code_hash_scans=sum(not versions[r['version']]['code'] for r in table),inputs=h)
    assert summary['fields']==[6891,6861,30,174] and len(records)==10356 and summary['current_modes']==20394
    write_json(dest/'manifest.json',summary)

if __name__=='__main__':main()

