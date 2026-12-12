"""Interpret the fixed sample. No discovery or tuning of sample-wide cuts."""
from collections import Counter, defaultdict
from pathlib import Path
from itertools import combinations
import shutil
import sys
import numpy as np
from scripts.v22_author import rows, table, read, write, accounting
from scripts.v22_catalog import YES, MAY, NO

KEYS='dm distance_kpc theta_arcmin rh_pc MV living_mass_msun muV members bright_members'.split()
SPECIAL={
 '045':'SGA 4733459 leaves a residual, sensitive to mask and galaxy extrapolation.',
 '058':'NGC 3079. Removing suspect images leaves five sources and no fitted amplitude.',
 '061':'Mode 5 is weak against the field. Retain its small probability in the mixture.',
 '085':'Projected Pal 5 overlap. Field model competitive. Physical association unproven.',
 '091':'Near solution survives locally but other broad solutions match the field.',
 '093':'Distant core overlaps the Sagittarius sequence. An embedded peak is possible.',
 '100':'Small distant excess competes with broad solutions on a dense field.',
 '115':'Resolved compact core at the distant solution. Broad cores match the field.',
 '075':'Resolved peak above the modeled outskirts of NGC 4147.',
 '092':'A local peak persists above Sagittarius despite the common CMD.',
}


def reason(r):
    n=r['name'][-3:]
    if n in SPECIAL:return SPECIAL[n]
    if n in ('030','055','068'):return 'Extended objects also show a local excess. The origin of the peak is ambiguous.'
    if n in ('021','022'):return 'Distinct centers and core members. A physical relationship remains possible.'
    if n in ('051','080','114'):return 'Individual detections dominate this sparse sequence.'
    if 'fluctuations' in r['reason_v22']:return 'Stellar peak survives image cuts. Extended excess is tabulated separately.'
    return r['reason_v22']


def precision(s,t,theta,risk):
    q=np.array(t['quantiles'])
    return [label for label,bad in [
        ('alternate distances',len(s['native'])>1),
        ('edge',max(t['high'],t['low'],t['limits_hit'])>=.05),
        ('broad light',q[3,4]-q[1,4]>2),
        ('radius shift',not .5<=t['rh_arcmin']/theta<=2),
        ('broad size',q[3,3]>3*q[1,3]),
        ('broad distance',q[3,0]-q[1,0]>1),
        ('sparse posterior',s['unrepresented']>.05 or t['ess']<100),
        ('partial profile',1.5*t['rh_arcmin']>s['fit_R']),
        ('compact response',risk)] if bad]


def update(v,d,j):
    t=d['state']['native'][j]
    r=d['stress_refits'][j]
    m=d['measurements'][j]
    c=m['controls'];b=m['gradient'];y=m['counts']
    q=np.array(t['quantiles'])
    v.update(ra_deg=t['ra_dec'][0],dec_deg=t['ra_dec'][1],profile_dm=t['dm'],
        profile_rh_arcmin=t['rh_arcmin'],ssp=t['ssp'],gmax=t['limits'][0],rmax=t['limits'][1],on=m['signal_on'],off=y['star']['off'],
        stress_on=m['stress_count'],core_coverage=y['coverage'],area_on=y['area_on'],area_off=y['area_off'],stellar_excess=y['star']['excess'],
        extended_excess=y['extended']['excess'],pred=b['pred'],pred_error=b['pred_error'],flat=b['flat'],outer=b['outer'],local_gain=b['local_delta'],
        controls=c['n'],empty=c['empty'],background_median=c['median'],at_least_on=c['exceed'],sum_p=t['sum_p'],neff=t['neff'],
        image_fraction=m['exposure_weight'],suspect_fraction=m['problem_weight'],forced_fraction=m['forced_weight'],
        fixed_TS=r['full'][1],stress_TS=r['no_suspect'][1],drop3_TS=r['drop3'][1],effective_draws=t['ess'],profile_offset=t['offset'],
        edge_low=t['low'],edge_high=t['high'],edge_dm=t['limits_hit'],
        radius_kind='lower limit' if t['high']>=.16 else 'upper limit' if t['low']>=.16 else 'conditional',
        host=m['host']['name'] if m['host'] else '',nearest_isophote=m['galaxies'][0]['elliptical_radius'] if m['galaxies'] else None)
    for k,key in enumerate(KEYS):
        for i,suffix in enumerate(['_lo','','_hi'],1):v[key+suffix]=q[i,k]


def z_pairs(stars):
    # Compare predictions on identical, clean sources only. No evidence update.
    by=defaultdict(dict)
    for s in stars:
        if s['z'] and s['stress']=='False' and float(s['p'])>=.1:
            by[s['name'],int(s['mode'])][s['id']]=s
    for name in sorted({k[0] for k in by}):
        for i,j in combinations(sorted(k for n,k in by if n==name),2):
            l,r=by[name,i],by[name,j]
            ids=sorted(set(l)&set(r))
            if not ids:continue
            def rms(m):return np.sqrt(np.mean([float(m[v]['z_pull'])**2 for v in ids]))
            yield dict(name=name,i=i,j=j,common=len(ids),rms_i=rms(l),rms_j=rms(r),
                        ids=' '.join(ids),median_abs_difference=np.median([abs(float(l[v]['z_pred'])-float(r[v]['z_pred'])) for v in ids]))


def weights(mode):
    w=np.array([float(r['mass']) for r in mode])
    assert np.all(w>0) and w.sum()<=1.000001
    if mode[0]['name']=='DR11-115':w[[0,2]]=0
    return w/w.sum()


def settle(base,out,pub):
    folder=out/'support';folder.mkdir(exist_ok=True,parents=True)
    (out/'paper').mkdir(exist_ok=True)
    table(pub/'cost.csv',accounting(base/'accounting.txt','ls23-'))
    master=rows(base/'DR11_candidates.csv')
    old={r['name']:float(r['theta_arcmin']) for r in rows(base/'legacy.csv')}
    audit=rows(base/'notes/audit.csv')
    stars=rows(base/'notes/diagnostics.csv')
    table(folder/'z_pairs.csv',list(z_pairs(stars)))
    original={v['name'] for v in master if v['paper_inclusion']=='True'}
    y=[r for r in audit if r['name'] in original]
    assert len(original)==109 and len(y)==238 and len(audit)==310
    assert all(float(r['LR'])>0 and float(r['clean_LR'])>0 for r in y)
    assert {(r['name'][-3:],int(r['mode'])) for r in audit if (r['original']==YES)!=(r['name'] in original)}=={('061',5),('091',3),('093',1),('100',2),('115',1)}
    pressure=Counter()
    for i,v in enumerate(master,1):
        name=v['name'];assert name==f'DR11-{i:03d}'
        e=base/'evidence'/name
        dest=out/'evidence'/name;dest.mkdir(exist_ok=True,parents=True)
        d=read(e/'evidence.json');s=d['state']
        for filename in ['members.npz','loci.npz','contributors.csv','qa.json']:
            shutil.copyfile(e/filename,dest/filename)
        shutil.copyfile(base/'cache'/(name+'.npz'),dest/'cached.npz')
        custom=base/'cache'/(name+'.json')
        if custom.exists():d['comparisons']=read(custom)
        if i==45:
            m=d['measurements'][0]
            m['previous_host']={k:m[k] for k in ('profile_shape','gradient')}
            m.update(profile_shape=d['comparisons']['large'],gradient=d['comparisons']['large_profile'])
        j=int(i==115)
        if i in (45,115):update(v,d,j)
        if j:
            sources=rows(e/'contributors.csv')
            qa=read(e/'qa.json')
            center=np.array(s['native'][j]['center'])
            with np.load(e/'members.npz') as z:
                idx={tuple(k):h for h,k in enumerate(z['ids'])}
                core=set(map(tuple,z['core1']))
                obs=z['observed'];p=z['p1']
                for star in sources:
                    key=tuple(int(star[c]) for c in ('release','brickid','objid'))
                    h=idx[key]
                    dx,dy=obs[h,:2]-center
                    star.update(dx=dx,dy=dy,p=p[h],core=key in core)
            qa.update(measured=len(core),final_offset=(center-qa['context_center']).tolist())
            table(dest/'contributors.csv',sources)
            write(dest/'qa.json',qa)
        status={93:MAY,115:YES}.get(i,v['disposition'])
        group=[r for r in audit if r['name']==name]
        ww=weights(group)
        v.update(previous=v['disposition'],disposition=status,paper_inclusion=status==YES,conflict=status==NO,
                 adopted_mode=j,adopted_mass=group[j]['mass'],short_note=reason(group[j]))
        risk=v['compact_sensitivity']=='True'
        issues=precision(s,s['native'][j],old[name],risk)
        assert (status==YES and not issues)==(v['parameter_subset']=='True')
        if status==YES:pressure.update(issues)
        v.update(legacy_theta=old[name],limitations=' | '.join(issues) or 'central intervals')
        if j:v['MV_bright_scenario']=float(v['MV'])+2.5*np.log10((48/117)/.9)
        with np.load(e/'members.npz') as members:
            joint=[]
            for k,(r,w) in enumerate(zip(group,ww,strict=True)):
                assert int(r['mode'])==k
                t=s['native'][k]
                assert np.isclose(float(r['mass']),t['weight'])
                z=members['draws'+str(k)]
                assert z.shape==(192,9) and np.allclose(np.percentile(z,[5,16,50,84,95],axis=0),t['quantiles'])
                joint.append(z)
                if k==j:
                    assert all(np.isclose(float(v[key]),val) for key,val in zip(KEYS,t['quantiles'][2]))
                    assert int(v['on'])==int(r['on'])
                text=reason(r)
                if i==115 and k!=1:text='The broad core is consistent with its field. Excluded conditional on a localized compact system.'
                if i==93 and k==0:text='Sagittarius reproduces this broad mode. The alternative core requires separate assessment.'
                if i==61 and k==5:text='Field-compatible core. No specific contamination demonstrated. Retained as a weak alternative.'
                if i==45:text='Only 66% sampled. SGA 4733459 and 4816362 predict different backgrounds. Extended excess competes.'
                r.update(adopted=k==j,weight=w,interpretation=('field compatible' if not w else 'weak alternative' if i==61 and k==5 else ('representative' if j==k else 'alternative')),
                    note=text,observations=('Core {on}, stress {clean_on}, field {predicted:.2f} +/- {pred_error:.2f}, max {highest:.2f}, '
                    'amp {amp:.2f} +/- {amp_err:.2f}, extended excess {ext_excess:.2f} +/- {ext_noise:.2f}, '
                    'fixed gr log LR {LR:.2f}, stress {clean_LR:.2f}.').format(**{key:float(r[key]) for key in
                    'on clean_on predicted pred_error highest amp amp_err ext_excess ext_noise LR clean_LR'.split()}))
                for col,key in enumerate(KEYS):
                    for h,tag in zip([1,2,3],['16','50','84']):r[key+'_q'+tag]=t['quantiles'][h][col]
                r['grid_cell']=f"{float(r['median_dm']):g} +/- {float(r['grid_step'])/2:g}" if r['resolution']=='grid' else ''
        x=np.array(joint)
        a=group[j]
        def prob(mask):return ww@mask.mean(axis=1)
        material=[r for r in group if float(r['mass'])>=.1 and r['weight']>0]
        def crosses(k,l,h):
            return any(float(r[k])<l for r in material) and any(float(r[k])>h for r in material)
        v.update(reason=v['short_note']+' '+a['observations'],distance_feature=a['feature'],grid_cell_dm=a['grid_cell'],
            retained=a['retained'],omitted=a['omitted'],conditional_removed=sum(float(r['mass']) for r in group if not r['weight']),
            pr_rh_lt15=prob(x[:,:,3]<15),pr_near=prob(x[:,:,1]<35),pr_far=prob(x[:,:,1]>60),
            near_far=crosses('distance',35,60),spans_15pc=crosses('rh_pc',15,15),seeing_g=a['seeing_g'],seeing_r=a['seeing_r'],
            rh_over_g_fwhm=a['rh_over_g_fwhm'],cmd_logLR=a['LR'],stress_logLR=a['clean_LR'],profile_amp=a['amp'],profile_error=a['amp_err'])
        d['interpretation']=dict(mode=j,disposition=status,weights=ww.tolist(),reason=v['reason'])
        write(dest/'evidence.json',d)
    table(folder/'modes.csv',audit)
    table(folder/'diagnostics.csv',stars)
    table(out/'DR11_candidates.csv',master)
    paper=[v for v in master if v['paper_inclusion']]
    table(out/'paper/paper_candidates.csv',paper)
    assert rows(out/'paper/paper_candidates.csv')==[v for v in rows(out/'DR11_candidates.csv') if v['paper_inclusion']=='True']
    assert all(v['assessment']==u['assessment'] for v,u in zip(master,rows(base/'DR11_candidates.csv'),strict=True))
    count=dict(dispositions=dict(Counter(v['disposition'] for v in master)),precision_exclusions=dict(pressure),
        precision=sum(v['parameter_subset']=='True' for v in paper),compact=sum(v['compact_sensitivity']=='True' for v in paper),
        near_far=sum(v['near_far'] for v in paper),spans15=sum(v['spans_15pc'] for v in paper),
        flux_half=len({r['name'] for r in y if float(r['removed_flux'])>.5}),mass_ge1=len({r['name'] for r in y if float(r['removed_mass'])>=1}),
        primary_gaia=sum(int(r['gaia_core'])>0 and r['mode']=='0' for r in y),any_gaia=len({r['name'] for r in y if int(r['gaia_core'])}),
        min_after=min(float(r['LR']) for r in y),min_stress=min(float(r['clean_LR']) for r in y))
    write(pub/'counts.json',count)
    print(count)


if __name__=='__main__':settle(*map(Path,sys.argv[1:]))
