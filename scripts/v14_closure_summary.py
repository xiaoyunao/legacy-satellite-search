"""Join the six compact controls to frozen formal cuts and summary metrics."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

from ls_satsearch.run import read_csv, sha, write_csv, write_json

ROOT=Path('results/v14')


def main(out):
    table=ROOT/'census_comparison/known_recovery_summary.csv'
    masks=ROOT/'production_integration/masks/post_outside_C_union_acceptance.json'
    truth={r['name']:r for r in read_csv(table)}
    fixed=out/'controls_fixed.csv'
    peak=out/'controls_peaks.csv'
    inputs={str(p):sha(p) for p in (table,masks,fixed,peak)}
    pairs=defaultdict(dict)
    for f in read_csv(fixed):
        if f['dm_role']=='nearest_grid' and float(f['rh_arcmin'])==.5:
            pairs[f['name'],f['field']][f['arm']]=f
    records=[]
    for p in read_csv(peak):
        if p['stage']!='A_deduplicated':
            continue
        name,field=p['name'],p['field']
        cohort=field.removeprefix('v14_').rsplit('_',1)[0]
        block=ROOT/'discovery'/cohort/'main/sky_group_blocks.csv'
        policy=block.with_name('sky_group_policy.json')
        found=[r for r in read_csv(block) if r['field']==field and r['budget']=='0.3'
               and r['policy']=='A_base' and r['role']=='pilot_eval']
        if len(found)!=1:
            raise ValueError('Require exact region, field, analysis role and budget')
        cut=float(found[0]['cutoff'])
        cuts=[r['cutoff'] for r in json.loads(policy.read_text())['thresholds']
              if r['policy']=='A_base' and r['budget']==.3]
        if cuts!=[cut] or (p['threshold'] and float(p['threshold'])!=cut):
            raise ValueError('Frozen policy and block cutoff disagree')
        inputs.update({str(v):sha(v) for v in (block,policy)})
        best=float(p['best_spatial_score']) if p.get('best_spatial_score') else None
        joint=float(p['best_spatial_compatible_dm_score']) if p.get('best_spatial_compatible_dm_score') else None
        base,deep=(pairs[name,field][k] for k in ('baseline','deeper_diagnostic'))
        row=dict(name=name,field=field,literature_dm=truth[name]['literature_dm'],
                 literature_rh_arcmin=truth[name]['theta_h_arcmin'],literature_rh_pc=truth[name]['r_h_pc'],
                 raw_catalogue_in_core=base['raw'],on_fraction=base['on_fraction'],off_fraction=base['off_fraction'],
                 baseline_gr_usable=base['gr_usable'],baseline_psf=base['psf'],
                 baseline_CMD_on=base['cmd_psf_on'],baseline_CMD_nonPSF_on=base['cmd_non_psf_on'],
                 baseline_CMD_background=base['background_expected_on'],baseline_fixed_score=base['fixed_centre_score'],
                 deeper_gr_usable=deep['gr_usable'],deeper_psf=deep['psf'],deeper_CMD_on=deep['cmd_psf_on'],
                 deeper_CMD_nonPSF_on=deep['cmd_non_psf_on'],deeper_CMD_background=deep['background_expected_on'],
                 deeper_fixed_score=deep['fixed_centre_score'],dedup_spatial_peak_max=best,
                 dedup_spatial_and_DM_peak_max=joint,offset_best_spatial_arcmin=p['best_spatial_offset_arcmin'],
                 offset_best_spatial_over_rh=p['best_spatial_offset_over_rh'],dm_error_best_spatial=p['best_spatial_dm_error'],
                 dedup_best_compatible_offset=p.get('best_spatial_compatible_dm_offset_arcmin'),
                 dedup_best_compatible_dm_error=p.get('best_spatial_compatible_dm_dm_error'),
                 cutoff=cut,formal_spatial_recovery=truth[name]['ordinary_spatial_match'],
                 direct_threshold_loss=best is not None and best<cut)
        records.append(row)
    write_csv(out/'six_controls_summary.csv',records)
    known={}
    for lo,hi,label in ((None,None,'all'),(3,30,'3-30pc'),(3,15,'3-15pc')):
        rows=[r for r in truth.values() if r['formal_main_distance']=='True'
              and r['centre_in_qualified_mask']=='True' and
              (lo is None or (r['r_h_pc'] and lo<=float(r['r_h_pc'])<=hi))]
        known[label]=dict(evaluable=len(rows),A_spatial=sum(r['ordinary_spatial_match']=='True' for r in rows),
                          A_and_DM=sum(r['retained_dm_within_0p25']=='True' for r in rows))
    write_json(out/'summary_binding.json',dict(inputs=inputs, known_benchmarks=len(truth),
        recovered=known,scope='Frozen formal recovery denominators and exact block cuts. Forced apertures use 0.5 arcmin and the closest registered distance-template grid point.'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    main(p.parse_args().out)
