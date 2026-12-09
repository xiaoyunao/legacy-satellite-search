"""Audit the compact production review pathway using frozen A/C identities."""
import argparse
from collections import Counter, defaultdict
from functools import cache
import json
import math
import os
from pathlib import Path

from ls_satsearch.run import read_csv, sha, write_csv, write_json
from scripts.v14_production_benchmarks import separation

ROOT=Path('results/v14')
PRIVATE=ROOT/'human_review/final_private'
PROD=ROOT/'production_integration'
RULES=Path('configs/v14/tan_review_screen.json')


def physical(row):
    return 1000*10**((float(row['dm'])-10)/5)*math.tan(math.radians(float(row['rh_arcmin'])/60))


def compact(row):
    return row['dm'] and row['rh_arcmin'] and 16.5<=float(row['dm'])<=20.75 and 3<=physical(row)<=30


@cache
def fits(path):
    return read_csv(Path(path))


def fit_row(mode):
    path,line=mode['record_id'].rsplit(':',1)
    row=fits(path)[int(line)-1]
    if (row['candidate_group_id']!=mode['group_id'] or row['field']!=mode['field'] or
        row['membership_sha256']!=mode['membership_sha256']):
        raise ValueError('Changed exact saved C fit row')
    return row


def audit(out):
    frame=PRIVATE/'final_population/frame.csv'
    frame_receipt=json.loads(frame.with_name('registration.json').read_text())
    if sha(frame)!=frame_receipt['frame_sha256']:
        raise ValueError('Frozen administrative review frame changed')
    cross=PRIVATE/'final_assembly/held_context_key.json'
    v4=Path(os.environ['LS_SAT_DATA'])/'runs/v14/human_review/final_private/double_v4/registration.json'
    frozen=json.loads(v4.read_text())
    if sha(cross)!=frozen['sources']['original_key']:
        raise ValueError('Frozen review source key changed')
    identities=json.loads(cross.read_text())['units']
    old_main={identities[r['original_unit_index']]['unit_id']:r['number'] for r in frozen['main']}
    old_screen={identities[r['original_unit_index']]['unit_id']:r['outcome'] for r in frozen['machine']}
    old_records={d:u['unit_id'] for u in identities for d in u['production_record_ids']}
    unit_by_position={p:r for r in read_csv(frame) for p in r['position_ids'].split('|')}
    qualified=PROD/'reconciled/qualified_discovery_records.csv'
    modes=ROOT/'catalogue/candidate_modes.csv'
    ledger=PROD/'C_seed_coverage/seeds.csv'
    addendum=PRIVATE/'selected_C/selected_records.csv'
    rules=json.loads(RULES.read_text())
    detected={r['detection_id']:r for r in read_csv(qualified)}
    a=defaultdict(list)
    fit=defaultdict(list)
    for r in read_csv(modes):
        d=r['detection_id']
        if d not in detected:
            continue
        if (r['source_kind']=='blind_peak' and r['channel']==r['policy']=='A_base'
            and r['role']=='pilot_eval' and float(r['budget'])==.3 and compact(r)
            and float(r['score'])>=float(detected[d]['cutoff'])):
            a[d].append(r)
        if r['source_kind']=='C_followup' and r['fit_status']=='complete':
            fit[d].append(r)
    selected_rows={(r['input'],r['group_id'],r['field']):r['detection_id'] for r in read_csv(addendum)}
    selected={r for r in selected_rows.values()}
    if selected != set(old_records):
        raise ValueError('Selected C scope differs from held review records')
    new_fits=defaultdict(list)
    exact_rows=0
    for folder in sorted(addendum.parent.glob('[0-9][0-9][0-9][0-9]')):
        mode_path=folder/'group_review_modes.csv'
        provenance=folder/'provenance.json'
        if not mode_path.is_file():
            continue
        source=json.loads(provenance.read_text())
        for row in read_csv(mode_path):
            key=(source['input'],row['candidate_group_id'],row['field'])
            if row['fit_status']=='complete' and key in selected_rows:
                exact_rows+=1
                new_fits[selected_rows[key]].append(row)
    keys={(r['input'],r['group_id'],r['field']):d for d,r in detected.items()}
    stale=[]
    for seed in read_csv(ledger):
        # Exact numerical bounds cited in the November triage, nearest physical
        # templates are about 23.49, 26.36 and 29.59 pc.
        if seed['C_seed_state']=='not_attempted' and compact(seed):
            key=tuple(seed[k] for k in ('input','group_id','field'))
            d=keys[key]
            same=any(float(m['seed_dm'])==float(seed['dm']) and
                float(m['seed_rh_arcmin'])==float(seed['rh_arcmin']) and
                float(m['discovery_score'])==float(seed['score']) and
                int(float(m['rank']))==int(float(seed['peak_rank'])) for m in new_fits[d])
            stale.append(dict(detection_id=d,seed_rank=seed['peak_rank'],A_rh_pc=physical(seed),exact_C_after_freeze=same))
    ready=defaultdict(list)
    audit_rows=[]
    for d,modes_a in a.items():
        r=detected[d]
        f=unit_by_position[r['provisional_position_id']]
        uid=f['unit_id']
        if d in old_records and old_records[d]!=uid:
            raise ValueError('Saved unit no longer agrees with its production record')
        c=[m for m in fit[d] if compact(m)]
        stable=[m for m in c if float(m['c_without_top3'] or 0)>=rules['stable_C_without_top3']
                        and float(m['effective_members'] or 0)>=rules['stable_effective_members']]
        context=any(r[k] for k in ('known_system','known_environment_context','extended_galaxy_context')) or (
                    float(r['nearest_known_position_arcmin'] or 999)<=30)
        evidence=[]
        if uid in old_main:
            state='main_or_indexed_alternative'
        elif 'Clear image/catalogue artefact'==old_screen.get(uid):
            state='verified_artefact'
        elif context or 'Known-system environment'==old_screen.get(uid):
            state='context_needs_evidence'
        elif not fit[d] and not new_fits[d]:
            state='C_missing_information_pending'
        else:
            for m in stable:
                if not m['membership_sha256'] or m['image_centre_complete']!='True':
                    continue
                row=fit_row(m)
                # Existing numerical C reduction is joined to its own A seed.
                matches=[x for x in modes_a if float(x['dm'])==float(row['seed_dm'])
                         and float(x['rh_arcmin'])==float(row['seed_rh_arcmin'])
                         and float(x['score'])==float(row['discovery_score'])]
                if not matches:
                    continue
                seed=max(matches,key=lambda x:float(x['score']))
                shift=separation(*(float(x[k]) for x in (seed,m) for k in ('ra_deg','dec_deg')))
                if (int(float(row['cmd_on_snr7'] or 0))>=rules['spatial_cmd_on'] and
                    abs(float(seed['dm'])-float(m['dm']))<=.25 and
                    shift<=max(2.,float(seed['rh_arcmin']))):
                    evidence.append((m,shift,seed))
            state='strong_existing_evidence' if evidence else 'no_joint_augmentation_evidence'
        if evidence:
            m,shift,seed=max(evidence,key=lambda e:(float(e[0]['c_without_top3']),float(e[0]['c_ts'])))
            ready[uid].append(dict(unit_id=uid,record=r,mode=m,fit_shift_arcmin=shift,
                                   A_rh_pc=physical(seed),C_rh_pc=physical(m),
                                   old_screen=old_screen.get(uid,'')))
        audit_rows.append(dict(detection_id=d,unit_id=uid,source_region=f['region'],state=state,
            A_compact_modes=len(modes_a),C_compact_modes=len(c),stable_modes=len(stable),
            post_freeze_C_modes=len(new_fits[d]),prior_main_page=old_main.get(uid),
            prior_machine_state=old_screen.get(uid),original_region_priority=f['certainty_reason'],
            same_record_in_original=d in old_records))
    packet=[max(v,key=lambda r:float(r['mode']['c_without_top3'])) for v in ready.values()]
    packet.sort(key=lambda r:(-float(r['mode']['c_without_top3']), r['unit_id']))
    positions={d:r['provisional_position_id'] for d,r in detected.items()}
    out.mkdir(mode=0o700,parents=True,exist_ok=False)
    write_csv(out/'compact_candidate_route.private.csv',audit_rows)
    write_csv(out/'unattempted_seed_join.private.csv',stale)
    write_json(out/'addition_plan.private.json',packet)
    by_region=Counter((r['source_region'],r['state']) for r in audit_rows)
    write_csv(out/'candidate_route_by_region.csv',[dict(region=k[0],state=k[1],records=v)
        for k,v in sorted(by_region.items())])
    write_json(out/'candidate_audit.json',dict(inputs={str(p):sha(p) for p in
        (frame,cross,v4,qualified,modes,ledger,addendum,RULES)},records=len(audit_rows),
        compact_positions=len({positions[d] for d in a}),compact_units=len({u['unit_id'] for u in audit_rows}),
        previously_saved_exact_selected_modes=exact_rows,
        unattempted_compact_seed_modes=len(stale),unattempted_compact_seed_records=len({s['detection_id'] for s in stale}),
        exact_seed_addendum=sum(s['exact_C_after_freeze'] for s in stale),
        exact_seed_addendum_records=len({s['detection_id'] for s in stale if s['exact_C_after_freeze']}),
        disposition=dict(Counter(r['state'] for r in audit_rows)),strong_addition_units=len(packet),
        rule='Existing inspectable centre image, compact saved C and exact compact A seed; frozen C stability and effective membership thresholds; five S/N>=7 CMD sources, centre and DM agreement. This prioritizes delivery only; contextual and incomplete rows retain pending evidence.'))
    print(dict(compact_records=len(audit_rows),candidate_units=len(packet)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    audit(args.output)
