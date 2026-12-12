"""Single author table. Decisions are interpretations of this fixed sample only."""
from collections import Counter
import json,sys,shutil
from pathlib import Path
import numpy as np
YES='photometric system supported'
NO='environment/image explanation supported'
MAY='unresolved with current DR11 evidence'
def decide(name,s,t,m,r):
    # Specific competing hypotheses. Never infer physical identity from a flag alone.
    n=name[-3:];on=m['signal_on'];y=m['counts'];b=m['gradient'];c=m['controls']
    if not m['stress_count'] and m['problem_weight']>.9:
        return MAY,'Known host dominates. Forced or crowded PSF fits confound a separate population.'
    if n=='058' and r['no_suspect'][0]==0:
        return NO,'NGC 3079 residuals and forced PSFs dominate. No localized amplitude after stress removal.'
    if n in ('093','094') and b['amp']<b['amp_error'] and y['star']['excess']<=0:
        return NO,'Sagittarius field matches the core and annulus. No distinct central excess is required.'
    if n=='085':
        return MAY,'Pal 5 track and host CMD account for the broad excess within prediction error.'
    if n=='045':
        return MAY,'Partial mask and SGA extrapolation lead to incompatible central background predictions.'
    if n in ('051','080','114'):
        return MAY,'Only two or three sequence stars. The compact fit depends on individual detections.'
    if n in ('030','055','068'):
        return MAY,'Co-spatial extended excess competes with the resolved peak despite clean point-source fits.'
    if s['native_grid_score']<=0:
        return MAY,'Spatial peak remains compatible with a field CMD or a structured background.'
    if not b or b['amp']<=b['amp_error'] or r['no_suspect'][0]<=0:
        return MAY,'The compact amplitude is not separated from the fitted background or image residuals.'
    expected=max(v for v in (b['pred'],b['flat'],b['outer'],c['median']) if v is not None)
    if m['stress_count']<=expected+np.hypot(b['pred_error'],np.sqrt(expected)) or y['star']['excess']<=0:
        return MAY,'A plausible off-core background or contributor removal absorbs the stellar excess.'
    if n=='092':return YES,'Resolved central excess above the Sagittarius model survives image cuts at a shared CMD.'
    if n=='075':return YES,'Localized resolved excess above the measured NGC 4147 outskirts.'
    if n in ('021','022'):return YES,'Localized peak with its own core members. Physical relation to its neighbor remains open.'
    if n=='083':return YES,'Broad resolved excess above the common-area background. Fit covers only part of the profile.'
    if y['extended']['excess']>y['star']['excess']:
        return YES,'Clean stellar peak remains. Extended counts are compatible with field fluctuations.'
    return YES,'Native CMD and resolved central excess persist against local backgrounds and image cuts.'

def pair(root):
    from scripts.v22_support import read
    a,b=[read(root/f'DR11-{n}-pair.json') for n in ('021','022')]
    maps=[{tuple(k):p for k,p in zip(d['id'],d['p'])} for d in (a,b)]
    shared=set(maps[0])&set(maps[1])
    coord=np.array([read(root/'evidence'/f'DR11-{n}.json')['state']['native'][0]['ra_dec'] for n in ('021','022')])
    from astropy.coordinates import SkyCoord
    sky=SkyCoord(*coord.T,unit='deg')
    return dict(separation_arcmin=sky[0].separation(sky[1]).arcmin,common_fit=len(shared),
        common_core=len(set(map(tuple,a['core']))&set(map(tuple,b['core']))),
        shared_probability_mass=sum(min(v[k] for v in maps) for k in shared),
        both_p_ge_01=sum(min(v[k] for v in maps)>=.1 for k in shared))

def catalog(root):
    from scripts.v22_audit import keys,save
    from scripts.v22_support import read
    from scripts.v20_selection import read as table,save as csv
    from scripts.v22_stress import one as stress
    out=root/'delivery';dest=out/'support';dest.mkdir(exist_ok=True,parents=True)
    prev=root.parent/'candidate_completion_20261212/delivery'
    prior=read(root/'prior.json');old={r['name']:r for r in table(prev/'DR11_candidates.csv')}
    trail=read(root/'lineage.json')
    shutil.copy2(prev/'known_recovery.csv',out)
    shutil.copy2(root/'prior.json',dest);shutil.copy2(root/'radial.csv',dest)
    shutil.copy2('results/v14/science_v1_20261209/baseline/cuts.csv',dest)
    truth=table(out/'figures/radius_recovery.csv')
    compact=[float(v['rh_pc']) for v in truth if float(v['true_rh_pc'])==3 and v['fit']=='fixed_dm_free_center' and v['available']=='True']
    theta=max(compact)*10.8/np.pi/100
    psf=next(v for v in table(out/'figures/point_source_bins.csv') if float(v['rh_pc'])==3 and float(v['g_lo'])==20)
    shift=2.5*np.log10(int(psf['psf'])/int(psf['exposed'])/.9)
    rows=[];modes=[];checks=[];audit=[];controls=[];history={};cross={}
    for k,name in sorted(keys(root).items(),key=lambda x:x[1]):
        p=name+'.json';path=root/'evidence'/p
        if name not in old and not path.exists():continue
        stress((root,k,name))
        ev=read(path);s=ev['state'];u=read(root/'stress'/p)
        g=read(root/'geometry'/p);a=g['comparison']
        assert not g['fit_spurious'] and not g['unexplained']
        for j,(t,m,r) in enumerate(zip(s['native'],ev['measurements'],u,strict=True)):
            assert not m['unchecked']
            c=m['controls'];b=m['gradient'];y=m['counts']
            assert y['star']['on']==m['signal_on']==c['target']['count']
            modes.append(dict(name=name,mode=j,adopted=j==0,dm=t['dm'],radius=t['rh_arcmin'],RA=t['ra_dec'][0],Dec=t['ra_dec'][1],
                weight=t['weight'],ssp=t['ssp'],gmax=t['limits'][0],rmax=t['limits'][1],on=y['star']['on'],off=y['star']['off'],extended_on=y['extended']['on'],
                n=c['n'],median=c['median'],pred=b['pred'],pred_error=b['pred_error'],clean=m['stress_count'],amplitude=r['full'][0],stress_amplitude=r['no_suspect'][0]))
        t=s['native'][0];r=u[0];m=ev['measurements'][0];c=m['controls'];b=m['gradient'];y=m['counts']
        status,reason=decide(name,s,t,m,r)
        facts=dict(name=name,disposition=status,reason=reason,ra_deg=t['ra_dec'][0],dec_deg=t['ra_dec'][1],profile_dm=t['dm'],
            profile_rh_arcmin=t['rh_arcmin'],ssp=t['ssp'],gmax=t['limits'][0],rmax=t['limits'][1],on=m['signal_on'],off=y['star']['off'],
            stress_on=m['stress_count'],core_coverage=y['coverage'],area_on=y['area_on'],area_off=y['area_off'],stellar_excess=y['star']['excess'],
            extended_excess=y['extended']['excess'],pred=b['pred'],pred_error=b['pred_error'],flat=b['flat'],outer=b['outer'],local_gain=b['local_delta'],
            controls=c['n'],empty=c['empty'],background_median=c['median'],at_least_on=c['exceed'],sum_p=t['sum_p'],neff=t['neff'],
            image_fraction=m['exposure_weight'],suspect_fraction=m['problem_weight'],forced_fraction=m['forced_weight'],
            native_grid_before_removal=s['native_grid_score'],fixed_TS=r['full'][1],stress_TS=r['no_suspect'][1],drop3_TS=r['drop3'][1],
            mode_count=len(s['native']),dominant_mass=t['weight'],effective_draws=t['ess'],profile_offset=t['offset'],fit_R=s['fit_R'],
            edge_low=t['low'],edge_high=t['high'],edge_dm=t['limits_hit'],extended_grid=s['refinement']['extended'])
        if name not in old:
            checks.append(facts);save(dest/(name+'.json'),dict(result=ev,stress=u,geometry=g));continue
        hist=old[name];ev['stress_refits']=u;ev['geometry']=g
        qa=read(root/'atlas'/p)
        save(out/'evidence'/name/'evidence.json',ev)
        history[name]=[dict(assessment=(v.get('master') or {}).get('assessment'),**{x:(v.get('master') or {}).get(x) for x in ('notes','nearest','known_offset_arcmin','sga','sga_radius','production_environment','audited_A_environment','drop3','membership_hash')}) for v in trail[name]]
        h=s['refinement'];q=np.asarray(t['quantiles'])
        ratio=t['rh_arcmin']/float(hist['theta_arcmin'])
        issues=[]
        if len(s['native'])>1:issues.append('alternate distances')
        if t['high']>=.05 or t['low']>=.05 or t['limits_hit']>=.05:issues.append('edge')
        if q[3,4]-q[1,4]>2:issues.append('broad light')
        if ratio>2 or ratio<.5:issues.append('radius shift')
        if q[3,3]>3*q[1,3]:issues.append('broad size')
        if q[3,0]-q[1,0]>1:issues.append('broad distance')
        if s['unrepresented']>.05 or t['ess']<100:issues.append('sparse posterior')
        if 1.5*t['rh_arcmin']>s['fit_R']:issues.append('partial profile')
        risk=any(v['quantiles'][1][2]<=theta for v in s['native'])
        if risk:issues.append('compact response')
        vals={f+tag:q[ix,j] for j,f in enumerate('dm distance_kpc theta_arcmin rh_pc MV living_mass_msun muV members bright_members'.split()) for ix,tag in [(1,'_lo'),(2,''),(3,'_hi')]}
        reasons=' | '.join(issues) or 'central intervals'
        bounds='lower limit' if t['high']>=.16 else 'upper limit' if t['low']>=.16 else 'conditional'
        rows.append(dict(**facts,paper_inclusion=status==YES,assessment=hist['assessment'],conflict=status==NO,
            old_recommendation=hist['recommendation'],old_on=hist['on_stars'],old_joint_on=hist['remaining_core_on'],old_controls=hist['matched_apertures'],
            historical_C=hist['discovery_seed_C_TS'],historical_C_drop3=hist['discovery_seed_C_TS_drop3'],discovery_score=hist['discovery_score'],
            host=m['host']['name'] if m['host'] else '',nearest_isophote=m['galaxies'][0]['elliptical_radius'] if m['galaxies'] else None,
            parameter_subset=status==YES and not issues,limitations=reasons,radius_kind=bounds,compact_sensitivity=risk,
            MV_bright_scenario=q[2,4]+shift if risk else None,old_rh_pc=hist['rh_pc'],old_profile_rh_pc=hist['refined_rh_pc'],
            **vals,field_sha256=s['hashes'][0],posterior_sha256=s['hashes'][1],locus_sha256=s['hashes'][2]))
        control=dict(name=name,old=g['archived_n'],replayed=len(a['legacy']),map_n=a['n'],lost=a['star_rule_lost'],zero=a['empty'],new_n=c['n'],new_zero=c['empty'],new_lost=c['star_rule_lost'])
        controls.append(control)
        audit.append(dict(name=name,off_old=g['off_original'],off_extra=g['off_spurious'],pad_extra=g['pad_spurious'],fit_extra=g['fit_spurious'],unexplained=g['unexplained'],
            old_blank=r['old_blank'],old_z_blank=r['old_contrast_blank'],old_saturated=r['old_saturated'],**qa['wide'],**{'reason'+str(i):v for i,v in enumerate(g['stats']['wide']['reason'])}))
    assert [r['name'] for r in rows]==list(old) and len(rows)==136
    paper=[r for r in rows if r['paper_inclusion']]
    csv(out/'DR11_candidates.csv',rows);csv(out/'paper_candidates.csv',paper);csv(dest/'modes.csv',modes);csv(dest/'controls.csv',controls)
    csv(dest/'reference_fields.csv',checks);csv(dest/'area.csv',audit);save(dest/'history.json',history)
    old_group={'supported':YES,'additional_data_needed':MAY,'explained_by_environment_or_artifact':NO}
    names=lambda cond:[r['name'] for r in rows if cond(r)]
    changes=[dict(name=r['name'],old=r['old_recommendation'],now=r['disposition'],reason=r['reason']) for r in rows if r['disposition']!=old_group[r['old_recommendation']]]
    csv(dest/'changes.csv',changes)
    few=[v for v in controls if int(v['old'])<4 and old[v['name']]['recommendation']=='additional_data_needed']
    report=dict(total=len(rows),paper=len(paper),classes=Counter(r['disposition'] for r in rows),transition=Counter(r['old_recommendation']+' → '+r['disposition'] for r in rows),
        extended=sum(v['extended_grid'] for v in rows),profile_issues=Counter(k for r in paper for k in r['limitations'].split(' | ')),
        physical_subset=names(lambda r:r['parameter_subset']),ambiguous=names(lambda r:r['disposition']==MAY),explained=names(lambda r:r['disposition']==NO),
        compact=names(lambda r:r['compact_sensitivity'] and r['paper_inclusion']),compact_theta=theta,bright_shift=shift,
        region_changes=pair(root),controls={k:[sum(x[k] for x in subset) for subset in (controls,few)] for k in controls[0] if k!='name'},
        still_sparse=sum(v['new_n']<4 for v in few),few=len(few),legacy=prior['breakdown'],ref=len(checks),padding=sum(v['pad_extra']>0 for v in audit),
        off_extra=[v['name'] for v in audit if v['off_extra']>0],fit_extra=sum(v['fit_extra'] for v in audit),changed=len(changes))
    save(out/'summary.json',report);print(report['transition'],report['region_changes'],report['controls'],report['ref'])
if __name__=='__main__':catalog(Path(sys.argv[1]))
