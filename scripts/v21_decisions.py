"""Summarize object-specific evidence without a population-wide publication score cut."""
import csv
import json
from pathlib import Path

import numpy as np

from scripts.v20_decide import gate
from scripts.v20_inputs import read
from scripts.v20_selection import save
from scripts.v21_catalog import previous

def science_rows(out):
    old=previous(out)
    mapping=read(out/'reconciliation.json')['mapping']
    work=read(out/'inputs.json')
    historic=read(old/'internal_measurements.json')
    decisions=read(old/'selection.json')['decisions']
    rows=[]; modes=[]; draws={}
    for k,name in sorted(mapping.items(),key=lambda pair:pair[1]):
        p=read(out/'physical'/(k+'.json'))
        residual=read(out/'residual'/(k+'.json'))
        assert residual['count_hash']==p['count_hash']
        q=residual['quality'];counts=q['counts'];check=gate(p,residual)
        before=decisions[k]['checks']
        changed=[n for n in check if check[n]!=before[n]]
        env=read(out/'environment'/(k+'.json'))
        host=env['host'] or {};gal=env['galaxy'] or {};ct=env['matched']
        host_fit=read(out/'host_models'/(k+'.json')) if host else {}
        hp=host_fit.get('predictions',{}); separate=hp.get('distinct',{})
        host_excess=bool(separate and separate['observed']>max(separate['predicted'])+np.sqrt(max(separate['predicted'])+1))
        n=len(ct);exp=env['matched_median'];on=env['remaining_on']
        x=np.array([v['count']*env['core_area_fraction']/v['coverage'] for v in ct])
        distinct=env['candidate_only_on'];hc=[v['distinct']*env['core_area_fraction']/v['coverage'] for v in ct if v['distinct'] is not None]
        explained_host=bool(host and n>=4 and hc and on<=np.percentile(x,84) and distinct<=np.percentile(hc,84))
        explained_gal=bool(gal and env['galaxy_removed_on']>0 and n>=4 and on<=np.percentile(x,84))
        local_excess=bool(n>=4 and on>np.percentile(x,84))
        clear_host=not host or bool(host_excess and n>=4 and hc and distinct>np.percentile(hc,84) and env['host_gradient_prediction'] is not None and on>env['host_gradient_prediction'])
        dual=sum(all(b in stamp['bands'] for b in 'gr') for stamp in env['stamps'])
        mode=work[k]['binding']['mode']
        older_image=str(mode.get('image_centre_complete','')).lower()=='true'
        image_ok=bool(dual or (older_image and not gal))
        native_ok=all(check.values()) and q['after_top3']>0
        if explained_host or explained_gal:
            rec='explained_by_environment_or_artifact'
        elif native_ok and local_excess and clear_host and image_ok and (not gal or (dual and not env['galaxy_removed_on'])):
            rec='supported'
        else:rec='additional_data_needed'
        native=counts['star']; extended=counts['extended']
        matched=f"{on} selected vs {exp:.1f} median across {n} disjoint comparison apertures" if n else f"{on} selected; no disjoint control matched depth and area"
        why=[matched]
        if host:why.append(f"{host['name']} at {host['elliptical_radius']:.2f} half-light radii; {distinct} candidate-only CMD stars")
        if gal:why.append(f"{gal['name']} at {gal['elliptical_radius']:.2f} isophotal radii; {env['galaxy_removed_on']} suspect contributors removed")
        if not native_ok:why.append('native check: '+', '.join(key for key,value in check.items() if not value))
        if not image_ok:why.append('incomplete g/r image evidence')
        if rec=='supported':why.append(f"{q['after_top3']:.1f} expected native members after omitting three leading stars")
        s=read(out/'structure/targets'/(k+'.json'));fine=s['fixed_dm_free_center'];coarse=s['coarse']
        pr=p['properties'];ms=sorted(p['modes'],key=lambda a:-a['mass'])
        peak=ms[0];dmconv=historic[k]['convergence']
        stable=bool(fine and coarse and abs(np.log10(fine['rh_pc'][1]/coarse['rh_pc'][1]))<=.15 and fine['edge']<.10)
        overlaps=bool(fine and fine['rh_pc'][0]<=pr['rh_pc'][2] and fine['rh_pc'][2]>=pr['rh_pc'][0])
        consistent_light=bool(fine and fine['MV'][0]<=pr['MV'][2] and fine['MV'][2]>=pr['MV'][0])
        basin=peak['mass']>=.68 and p['fraction_edge']<.10 and p['posterior_ess']>=30 and p['native_missing_mass']<.10 and dmconv['median_delta']<=.1 and dmconv['material_basin_delta']<=.1
        size_status=('undetermined' if not fine else 'radius_grid_edge' if fine['edge']>=.10 else 'sensitive_to_grid_or_background' if not stable or not overlaps else 'conditional_distance' if not basin else 'consistent_with_refined_profile')
        light_ok=bool(rec=='supported' and basin and stable and overlaps and consistent_light)
        forecast=p['forecast']
        row=dict(name=name,ra_deg=p['adopt_ra_dec'][0],dec_deg=p['adopt_ra_dec'][1],assessment=1,recommendation=rec,
                 measured_reason='; '.join(why),size_status=size_status,light_status='conditionally_supported' if light_ok else 'model_conditional',
                 discovery_score=mode['discovery_score'],discovery_statistic='-log10 P(Binomial(N_on+N_off,A_on/(A_on+A_off)) >= N_on)',
                 discovery_branch=mode.get('branch'),discovery_scale_arcmin=mode.get('seed_rh_arcmin'),discovery_dm=mode.get('seed_dm'),
                 discovery_seed_C_TS=mode['ts'],discovery_seed_C_TS_drop3=mode['C_refit_TS_without_top3'],
                 native_marginal_log_evidence=p['score'],local_profile_TS=max(0,fine['ts_local']) if fine else None,
                 effective_members=q['neff'],expected_members_after_top3=q['after_top3'],core_area_arcmin2=counts['area_on'],
                 off_area_arcmin2=counts['area_off'],core_coverage=counts['coverage'],on_stars=native['on'],off_stars=native['off'],
                 stellar_excess=native['excess'],extended_excess=extended['excess'],secure_Gaia_exclusions=residual['secure_count'],
                 previous_native_checks_passed=all(before.values()),native_checks_passed=all(check.values()),changed_native_checks=','.join(changed),
                 literature_neighbour_names='|'.join(v['name'] for v in decisions[k]['literature_neighbours']),host=host.get('name'),host_separation_arcmin=host.get('arcmin'),host_elliptical_rh=host.get('elliptical_radius'),host_dm=host.get('dm'),
                 background_galaxy=gal.get('name'),galaxy_separation_arcmin=gal.get('arcmin'),galaxy_isophotal_radius=gal.get('elliptical_radius'),
                 host_profile_status=host_fit.get('status'),host_profile_predictions=json.dumps(hp),same_aperture_host_CMD_count=env['host_on'],distinct_CMD_count=distinct,matched_apertures=n,matched_count_median=exp,
                 matched_rank_fraction=env['matched_rank'],host_gradient_prediction=env['host_gradient_prediction'],remaining_core_on=on,
                 both_band_contributor_stamps=dual,galaxy_contributors_removed=env['galaxy_removed_on'],
                 distance_modes=json.dumps([[a['dm_peak'],round(a['mass'],5)] for a in ms]),adopted_profile_dm=p['adopt']['dm'],dominant_mode_mass=peak['mass'],
                 radius_grid_edge_mass=fine['edge'] if fine else None,DM_grid_edge_mass=p['fraction_edge'],posterior_ESS=p['posterior_ess'],
                 native_missing_mass=p['native_missing_mass'],external_photometry=json.dumps(historic[k]['survey'],ensure_ascii=False),
                 n_Gaia_quality=historic[k]['astrometry'].get('n_quality'),velocity_status=historic[k]['velocity'].get('systemic'),
                 followup_g0_range=json.dumps(forecast['dereddened_native_g_bin']),predicted_additional_members=json.dumps(forecast['predicted_additional']),
                 followup_diameter_arcmin=forecast['proposed_diameter_arcmin'],followup_FWHM_arcsec=forecast['fwhm_arcsec'],
                 followup_priority='host-matched off-field and deeper native-color CMD' if host else 'higher-resolution g/r deblending' if gal else forecast['criterion'])
        for key,values in pr.items():
            row[key+'_lo'],row[key],row[key+'_hi']=values
        for key in ('rh_pc','MV','radius_arcmin','members'):
            row['refined_'+key+'_lo'],row['refined_'+key],row['refined_'+key+'_hi']=fine[key] if fine else [None]*3
        row['radius_bound_type']=''
        row['radius_bound_pc']=None
        if fine and fine.get('lower_edge',0)>=.10 and fine.get('upper_edge',0)<.05:
            row['radius_bound_type']='conditional_95pct_upper';row['radius_bound_pc']=fine['radius_pc_p05_p95'][1]
        elif fine and fine.get('upper_edge',0)>=.10 and fine.get('lower_edge',0)<.05:
            row['radius_bound_type']='conditional_95pct_lower';row['radius_bound_pc']=fine['radius_pc_p05_p95'][0]
        row['coarse_refined_radius_ratio']=coarse['rh_pc'][1]/fine['rh_pc'][1] if coarse and fine else None
        rows.append(row)
        for m in ms:modes.append(dict(name=name,dm_peak=m['dm_peak'],weight=m['mass'],dm_lo=m['range'][0],dm_hi=m['range'][1],properties=json.dumps(m['physical'])))
        with np.load(out/'physical'/(k+'.npz')) as z:
            d=dict(zip(z['columns'],z['draws'].T));d.update(Rgal_kpc=z['galactocentric'],modes=ms);draws[name]=d
    assert len({r['name'] for r in rows})==len(rows) and np.all(np.diff([r['ra_deg'] for r in rows])>=0)
    return rows,modes,draws
