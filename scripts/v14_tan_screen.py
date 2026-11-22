"""Conservative, probability-audited triage of the 163 frozen review units."""

from collections import Counter, defaultdict
import json
import math
from pathlib import Path
from secrets import SystemRandom

import numpy as np

from ls_satsearch.run import read_csv, sha, write_json
from ls_satsearch.tan_diagnostic import offsets
from scripts.v14_review_science_batch import INPUT_KEY, name, read
from scripts.v14_tan_review import VERSION

PLAUSIBLE = 'Plausible / requires human review'
KNOWN = 'Known-system environment'
ARTEFACT = 'Clear image/catalogue artefact'
UNCERTAIN = 'Uncertain / insufficient evidence'
CLASSES = (PLAUSIBLE, KNOWN, ARTEFACT, UNCERTAIN)
RECORDS = Path('results/v14/production_integration/reconciled/qualified_discovery_records.csv')
PRIOR_IMAGES = Path('results/v14/shortlist/priority_visual_decisions.csv')
RULES = Path('configs/v14/tan_review_screen.json')


def number(value):
    return float(value or 0)


def mode_screen(run, rules, image_fragment=False, has_galaxy_context=False):
    f, c = run['footprint'],run['C']
    cmd, ext = (run['counts'][k] for k in ('cmd_psf','cmd_extended'))
    contrast, ext_contrast = number(cmd['z']), number(ext['z'])
    fragility = number(c['top3_membership_fraction'])
    stable = number(c['C_refit_TS_without_top3'])
    enough = f['core_good_fraction'] >= rules['adequate_core_area']
    flags = []
    if not enough or f['core_interior_fraction'] < rules['adequate_core_area']:
        flags.append('coverage_or_filter_boundary')
    if f['native_gr_core_fraction'] < rules['adequate_core_area']:
        flags.append('native_single_band_or_gap')
    if f['core_bright_fraction'] >= rules['bright_core_fraction']:
        flags.append('bright_or_saturated_environment')
    if ext_contrast >= rules['extended_contrast']:
        flags.append('coincident_non_psf_excess')
    if has_galaxy_context:
        flags.append('catalogued_galaxy_environment')
    if fragility >= rules['fragile_top3_fraction']:
        flags.append('few_source_dependency')
    if run['fit_shift_arcmin'] > max(2.,1.5*number(c['fit_rh_arcmin'])):
        flags.append('discovery_to_fit_shift')
    d = run['native_brick_g_depth_p10_p90']
    if len(d)==2 and d[1]-d[0]>=rules['depth_variation_mag']:
        flags.append('brick_depth_variation')
    observed = bool(run['native_image_hashes'])
    # A zero-probability row can appear in a nominal top-three list for a
    # near-empty fit. Require three actual contributors for mask coincidence.
    has_contributors = len(run['strong_member_keys'])>=3
    if observed and image_fragment:
        return ARTEFACT, 'native_image_confirmed_deblend_fragments', flags
    if (observed and has_contributors and has_galaxy_context and ext_contrast >= rules['extended_contrast'] and
            run['strongest_sources_galaxy_mask_count']>=2 and ext_contrast>=contrast):
        return ARTEFACT,'galaxy_mask_and_extended_density_coincidence',flags
    if (observed and has_contributors and run['strongest_sources_bright_mask_count']>=2 and
            f['core_bright_fraction']>=rules['bright_core_fraction'] and
            stable<rules['stable_C_without_top3'] and ext_contrast>=rules['extended_contrast']):
        return ARTEFACT,'bright_mask_and_non_psf_excess',flags
    # Areas, coverage, small member counts and low C alone never label a peak an artefact.
    consistent = contrast >= rules['spatial_cmd_contrast'] and cmd['on']>=rules['spatial_cmd_on']
    stable = stable>=rules['stable_C_without_top3'] and number(c['effective_members'])>=rules['stable_effective_members']
    sides=run['boundary'].get('sides_low_high',())
    if number(c['fit_rh_arcmin'])>8:
        wider=run.get('wider_cmd_counts') or {}
        if (sides and np.hypot(*run['boundary']['strongest_offset_arcmin'])<=2*number(c['fit_rh_arcmin'])
                and all(s['native_area_fraction']>.9 for s in sides)
                and sides[1]['production_area_fraction']-sides[0]['production_area_fraction']>.4):
            flags.append('analysis_boundary_inside_broad_fit')
        if not consistent and number(wider.get('z'))<rules['spatial_cmd_contrast']:
            reason = ('wide_C_confounded_by_analysis_boundary' if 'analysis_boundary_inside_broad_fit' in flags
                      else 'broad_C_without_local_or_wider_spatial_CMD')
            return UNCERTAIN,reason,flags
    if enough and (consistent or stable):
        reason = 'robust_C_and_spatial_CMD' if consistent and stable else 'robust_C' if stable else 'local_spatial_CMD'
        return PLAUSIBLE,reason,flags
    return UNCERTAIN,'inconclusive_CMD_or_supported_C',flags


def equivalent(a,b):
    """Coalesce very similar page views. The saved modes themselves stay intact."""
    ra,dec = a['fit_centre']
    separation = np.hypot(*offsets([ra],[dec],b['fit_centre'])[0])
    ca,cb = a['C'],b['C']
    ar,br = (number(c['fit_rh_arcmin']) for c in (ca,cb))
    if (separation>max(.6,.35*min(ar,br)) or
            abs(number(ca['fit_dm'])-number(cb['fit_dm']))>.25 or max(ar,br)>1.45*min(ar,br)):
        return False
    sa,sb = (set(r['strong_member_keys']) for r in (a,b))
    return len(sa&sb)>=.75*len(sa|sb) if (sa or sb) else True


def screen(root):
    source = read(root/'registration.json')
    held = read(INPUT_KEY)
    if sha(INPUT_KEY)!=source['original_key_sha256'] or len(held['units'])!=163:
        raise ValueError('Frozen 163-unit crosswalk required')
    proof = read(root/'pilot_acceptance.json')
    if (proof['rules_sha256']!=sha(RULES) or proof['screen_code_sha256']!=sha(Path(__file__))
            or not proof['visual_checked']):
        raise ValueError('Pilot and machine screen must be frozen before bulk assembly')
    rules = read(RULES)
    by_record = {r['detection_id']:r for r in read_csv(RECORDS)}
    images = {r['case_id']:r for r in read_csv(PRIOR_IMAGES)}
    per_unit = defaultdict(list)
    for pack in source['packs']:
        for field in pack:
            for task in field['views']:
                folder = root/'pack'/name(task)
                m = read(folder/'measurement.json')
                if (m['source_context_sha256'] != task['context_manifest_sha256'] or
                        m['membership_sha256'] != task['membership_sha256'] or
                        m['source_scan_sha256'] != field['scan_sha256'] or
                        m['plot_sha256'] != sha(folder/'tan.png') or
                        not m['membership_integrity']['verified']):
                    raise ValueError('Exact-source membership or image integrity failure')
                per_unit[task['unit']].append((task,m,folder))
    if sum(map(len,per_unit.values()))!=source['views']:
        raise ValueError('Missing preserved alternatives')
    rows = []
    for i, u in enumerate(held['units']):
        records=[by_record[k] for k in u['production_record_ids']]
        contexts=sorted({r[k] for r in records for k in ('known_system','known_environment_context')
                         if r[k].strip()})
        galaxy=sorted({r['extended_galaxy_context'] for r in records if r['extended_galaxy_context'].strip()})
        if 'P007' in u['old_ids'] and images['P007']['decision']=='known_environment_unresolved':
            contexts.append('P007 prior image and Ursa Minor environment audit')
        direct = 'P001' in u['old_ids'] and images['P001']['decision']=='background_favored'
        p001 = read(Path('results/v14/human_review/final_private/prepared75/P001/accepted.json')) if direct else None
        directly_audited = {sha(Path(s['context_manifest'])) for s in p001['mode_status']
                            if int(float(s['seed_rank']))==17} if p001 else set()
        measured = []
        for task,m,folder in per_unit[i]:
            outcome,why,flags = mode_screen(m,rules,task['context_manifest_sha256'] in directly_audited,bool(galaxy))
            measured.append(dict(view=task['view'],measurement=str(folder/'measurement.json'),
                                 measurement_sha256=sha(folder/'measurement.json'),plot=str(folder/'tan.png'),
                                 plot_sha256=m['plot_sha256'],outcome=outcome,reason=why,flags=flags))
        outcomes={m['outcome'] for m in measured}
        anchored_galaxy = any(m['reason']=='native_image_confirmed_deblend_fragments' for m in measured)
        if u['control']:
            outcome = PLAUSIBLE if PLAUSIBLE in outcomes else UNCERTAIN
            why = 'known_weak_control'
        elif contexts:
            outcome,why = KNOWN,'exact_record_stellar_environment'
        elif anchored_galaxy:
            # Preserve a competing coherent mode if it is spatially separate from
            # the verified fragment fit, even when both occur in the same packet.
            suspect = [m for m in measured if m['reason']=='native_image_confirmed_deblend_fragments']
            def separate(m):
                centre = read(Path(m['measurement']))['fit_centre']
                return all(np.hypot(*offsets([centre[0]],[centre[1]],read(Path(s['measurement']))['fit_centre'])[0])
                           >rules['fragment_separation_arcmin'] for s in suspect)
            if any(m['outcome']==PLAUSIBLE and separate(m) for m in measured):
                outcome,why = PLAUSIBLE,'separate_mode_in_fragment_environment'
            else:
                outcome,why = ARTEFACT,'native_image_confirmed_deblend_fragments'
        elif PLAUSIBLE in outcomes:
            outcome,why = PLAUSIBLE,'at_least_one_supported_saved_mode'
        elif outcomes=={ARTEFACT}:
            outcome = ARTEFACT
            why = Counter(m['reason'] for m in measured).most_common(1)[0][0]
        else:
            outcome,why = UNCERTAIN,'no_supported_mode_or_decisive_artifact'
        flags = Counter(f for m in measured for f in m['flags'])
        pollution = ('galaxy' if galaxy or anchored_galaxy or 'coincident_non_psf_excess' in flags else
                     'bright' if 'bright_or_saturated_environment' in flags else
                     'edge' if set(flags)&{'coverage_or_filter_boundary','native_single_band_or_gap',
                                            'analysis_boundary_inside_broad_fit'} else
                     'stellar_context' if contexts else 'other')
        selection = u['selection'] or {}
        row = dict(index=i,unit_id=u['unit_id'],old_ids=u['old_ids'],control=u['control'],region=selection.get('region'),
                   score_quantile=selection.get('score_quantile'),initial_pi=selection.get('inclusion_probability'),
                   outcome=outcome,reason=why,known_environments=contexts,galaxy_environments=galaxy,
                   evidence_flags=dict(flags),pollution=pollution,all_modes=measured)
        rows.append(row)
    return rows


def region_group(region):
    r=(region or '').lower()
    if 'north' in r:
        return 'north'
    if 'ps1' in r:
        return 'south_ps1'
    if ('des' in r or 'delve' in r) and 'outside' not in r:
        return 'south_des_delve'
    return 'south_other'


def select_audits(rows,rules):
    strata = defaultdict(list)
    for r in rows:
        if r['outcome']==PLAUSIBLE or r['control']:
            r.update(included=True,conditional_pi=1.,phase3_stratum='certainty')
        else:
            stratum = '|'.join((region_group(r['region']), 'high' if number(r['score_quantile'])>=.8 else 'lower',
                                r['outcome'], r['pollution']))
            strata[stratum].append(r)
    rng = np.random.default_rng(rules['seed'])
    allocation = []
    for key, group in sorted(strata.items()):
        group.sort(key=lambda r:r['unit_id'])
        n = max(1,math.ceil(len(group)*rules['audit_fraction']))
        selected=set(rng.choice(len(group),n,replace=False))
        allocation.append(dict(stratum=key,population=len(group),drawn=n,conditional_pi=n/len(group)))
        for j,r in enumerate(group):
            r.update(included=j in selected,conditional_pi=n/len(group),phase3_stratum=key)
    return allocation


def assemble(root):
    rows=screen(root)
    rules=read(RULES)
    allocation=select_audits(rows,rules)
    held=read(INPUT_KEY)
    units=[]
    included = [r for r in rows if r['included']]
    SystemRandom().shuffle(included)
    for i,r in enumerate(included,2001):
        alias = f'A{i:04d}'
        r['anonymous_id'] = alias
        r['prior_anonymous_id'] = held['units'][r['index']]['anonymous_id']
        # Decide adjacency and quality only within alternative presentations.
        measurements={m['view']:read(Path(m['measurement'])) for m in r['all_modes']}
        order=sorted(r['all_modes'],key=lambda m:(m['outcome']!=PLAUSIBLE,-number(measurements[m['view']]['C']['ts'])))
        collapsed=[]
        for m in order:
            duplicate=next((k for k in collapsed if equivalent(measurements[k['view']],measurements[m['view']])),None)
            m['display_view']=duplicate['view'] if duplicate else m['view']
            if duplicate is None:
                collapsed.append(m)
        panels=[]
        # Sort by the already-frozen neutral alternative order, independently of score.
        for j,m in enumerate(sorted(collapsed,key=lambda m:m['view']),1):
            panels.append(dict(path=m['plot'],sha256=m['plot_sha256'],alternative_label=f'alternative {j:02d}'))
        units.append(dict(anonymous_id=alias,panels=panels))
    dest=root/'assembly'
    dest.mkdir(exist_ok=False)
    write_json(dest/'anonymous_plan.json',dict(review_version=VERSION,tan_four_panel=True,
        final_population_frozen=True,units=units))
    write_json(dest/'held_automated_screen.json',dict(rules_sha256=sha(RULES),allocation=allocation,
        original_held_key_sha256=sha(INPUT_KEY),unit_audits=rows,
        scientific_records_sha256=sha(RECORDS),prior_image_audit_sha256=sha(PRIOR_IMAGES)))
    public = dict(review_version=VERSION,registered_units=len(rows),
        original_ids_retained=sum(len(r['old_ids']) for r in rows),
        all_modes_preserved=sum(len(r['all_modes']) for r in rows),
        presented_units=len(units), presented_modes=sum(len(u['panels']) for u in units),
        counts={k:sum(r['outcome']==k for r in rows) for k in CLASSES},
        present_by_class={k:sum(r['included'] and r['outcome']==k for r in rows) for k in CLASSES},
        reasons=dict(Counter(r['reason'] for r in rows)),
        observation_flags_by_unit=dict(Counter(f for r in rows for f in r['evidence_flags'])),
        held_automated_screen_sha256=sha(dest/'held_automated_screen.json'),
        screen_rules_sha256=sha(RULES),anonymous_plan_sha256=sha(dest/'anonymous_plan.json'),
        scope='Triage conditional on the frozen review draw. No human grades or physical classification.')
    write_json(dest/'screen_summary.json',public)
    print(json.dumps(public,ensure_ascii=False),flush=True)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    args=p.parse_args()
    if 'final_private' not in args.root.parts:
        raise ValueError('Use private storage')
    assemble(args.root)
