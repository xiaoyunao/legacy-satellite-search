"""Assemble a single fixed, author-readable catalog and its numerical supporting evidence."""
from collections import Counter
from pathlib import Path
import shutil,sys
import numpy as np
import matplotlib as mpl
from scripts.v20_inputs import read,write_json
from scripts.v20_selection import read as csvrows,save
from scripts.v20_figures import base,sky
from scripts.v21_figures import injection,populations
from scripts.v21_decisions import science_rows

def deliver(root,mask):
    dest=root/'delivery';dest.mkdir(exist_ok=True);f=dest/'figures';f.mkdir(exist_ok=True)
    supp=dest/'supporting';supp.mkdir(exist_ok=True)
    tab=Path('results/v14/fixed_catalog_20261212')
    rows,modes,draws=science_rows(root)
    save(dest/'DR11_candidates.csv',rows);save(supp/'distance_modes.csv',modes)
    roster=csvrows(tab/'known_recovery.csv')
    known=[r for r in roster if r['eligibility']=='eligible']
    assert len(known)==88 and sum(int(r['position_only']) for r in known)==54 and sum(int(r['position_and_distance']) for r in known)==44
    save(dest/'known_recovery.csv',known);save(supp/'versioned_known_roster.csv',roster)
    for name in ('compact_efficiency.csv','resolved_content.csv','benchmark_summary.json','johnson_v_check.csv','compact_loss_mechanisms.csv'):
        shutil.copy2(tab/name,supp/name)
    for p in (root/'package/figures').iterdir():
        if p.name.startswith('DR11-'):shutil.copy2(p,f/p.name)
    with mpl.rc_context():
        base();sky(f,mask,rows);populations(f,rows,draws);injection(f,tab)
    qa=read(dest/'atlas_qa.json')
    assert qa['ordered_names']==[r['name'] for r in rows]
    stats=dict(candidate_positions=len(rows),native_passed_before=sum(r['previous_native_checks_passed'] for r in rows),
        native_passed_after=sum(r['native_checks_passed'] for r in rows),changed_checks=sum(bool(r['changed_native_checks']) for r in rows),
        recommendations=dict(Counter(r['recommendation'] for r in rows)),size_status=dict(Counter(r['size_status'] for r in rows)),
        light_status=dict(Counter(r['light_status'] for r in rows)),host_neighbours=sum(bool(r['host']) for r in rows),
        galaxy_neighbours=sum(bool(r['background_galaxy']) for r in rows),with_paired_stamps=sum(bool(r['both_band_contributor_stamps']) for r in rows),
        known_spatial=54,known_distance_and_spatial=44,known_eligible=len(known),known_roster=len(roster),pdf_pages=qa['pages'],
        locus_count_changes=read(supp/'locus_count_audit.json'))
    selected=[r for r in rows if r['light_status']=='conditionally_supported']
    stats['measured_ranges']={col:[min(r[col] for r in selected),max(r[col] for r in selected)] for col in ['distance_kpc','rh_pc','MV','muV','living_mass_msun']} if selected else {}
    trials=csvrows(supp/'recovered_injection_structures.csv')
    bias=[]
    for method in ['fixed_dm_free_center','free_distance']:
        for size in [3,10,30]:
            sub=[r for r in trials if r['fit']==method and float(r['true_rh_pc'])==size and r['available']=='True']
            measured=[float(r['rh_pc']) for r in sub];bias.append(dict(fit=method,true_radius_pc=size,n=len(sub),median_fitted_pc=float(np.median(measured)),size_covered=sum(float(r['rh_pc_lo'])<=size<=float(r['rh_pc_hi']) for r in sub),
                 median_MV_minus_realized_proxy=float(np.median([float(r['MV'])-float(r['realized_V_proxy']) for r in sub]))))
    stats['injection_profiles']=bias
    write_json(dest/'summary.json',stats)
    print(stats['recommendations'],stats['light_status'],stats['measured_ranges'],flush=True)
if __name__=='__main__':deliver(*map(Path,sys.argv[1:]))
