"""Render the original survey63 style from exact saved DR11 C memberships."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path

import numpy as np

from ls_satsearch.data import select
from ls_satsearch.paper_diagnostic import draw, extended_locus
from ls_satsearch.run import field_cache, read_csv, sha, write_json
from ls_satsearch.search import CMD, load_isochrone
from scripts.v14_review_science import saved_members
from scripts.v14_review_science_batch import INPUT_KEY, name, read
from scripts.v14_tan_review import find_pilot
from scripts.v14_tan_presentation import primary_rank

VERSION = 'v14-final-4'
STYLES = {'wide': (1.5, 1.62), 'core': (.5, .5)}
RENDERER = Path('src/ls_satsearch/paper_diagnostic.py')


def frozen_plan(old):
    meta = Path.home()/'projects/legacy-satellite-search/releases/v14-final-3-metadata'
    archive = read(meta/'release_order_archive_receipt.json')
    sources = {
        'registration': old/'registration.json',
        'screen': old/'assembly/held_automated_screen.json',
        'presentation': old/'presentation/held_presentation_key.json',
        'original_key': INPUT_KEY,
        'old_plan': old/'presentation/anonymous_plan.json',
    }
    hashes = {k:sha(v) for k,v in sources.items()}
    for k, proof in (('screen','held_automated_screen_sha256'),
                     ('presentation','held_presentation_key_sha256'),
                     ('original_key','original_held_key_sha256'),
                     ('old_plan','final_anonymous_plan_sha256')):
        if hashes[k]!=archive[proof]:
            raise ValueError(f'Superseded release source changed: {k}')
    reg,screen,pres,held,old_plan = (read(p) for p in sources.values())
    tasks = {(t['unit'],t['view']):dict(t,manifest=f['manifest'],scan_sha256=f['scan_sha256'])
             for pack in reg['packs'] for f in pack for t in f['views']}
    if len(tasks)!=765 or len(held['units'])!=163:
        raise ValueError('Original study must retain all registered units and modes')
    rows = {r['anonymous_id']:r for r in screen['unit_audits'] if r['included']}
    screened = [r for r in screen['unit_audits'] if not r['included']]
    previous_roster = [u['anonymous_id'] for u in old_plan['units']]
    if [v['anonymous_id'] for v in pres['views']]!=previous_roster:
        raise ValueError('Frozen main order changed')
    main, machine = [], []
    for number,p in enumerate(pres['views'],1):
        row = rows[p['anonymous_id']]
        views = p['all_ordered_views']
        if views[0]!=p['primary_view'] or row['index'] not in range(len(held['units'])):
            raise ValueError('Primary mode or source identity differs')
        main.append(dict(number=number,alias=p['anonymous_id'],
                         primary=tasks[row['index'],views[0]],alternatives=[tasks[row['index'],v] for v in views[1:]],
                         original_unit_index=row['index'], conditional_pi=row['conditional_pi'],
                         initial_pi=row.get('initial_pi')))
    for i,row in enumerate(screened,1):
        def rank(m):
            p=Path(m['measurement'])
            if sha(p)!=m['measurement_sha256']:
                raise ValueError('Previously recorded machine evidence changed')
            return primary_rank(row,m,read(p))
        selected=max(row['all_modes'],key=rank)
        machine.append(dict(alias=f'M{i:04d}',primary=tasks[row['index'],selected['view']],
                            original_unit_index=row['index'],outcome=row['outcome'],reason=row['reason'],
                            flags=row['evidence_flags'],measurement_sha256=selected['measurement_sha256'],
                            conditional_pi=row['conditional_pi'],initial_pi=row.get('initial_pi')))
    if (len(main),sum(len(x['alternatives']) for x in main),len(machine))!=(120,451,43):
        raise ValueError('Final sampling or original alternatives changed')
    return dict(version=VERSION,sources=hashes,main=main,machine=machine,
                draw_sha256=sha(RENDERER), driver_sha256=sha(Path(__file__)))


def data_for_scan(path, *, cache_only=False):
    scan=read(path)
    cfg=dict(scan['config'])
    cfg.setdefault('region','south')
    root,data=(Path(os.environ[k]) for k in ('LS_DR11_ROOT','LS_SAT_DATA'))
    template=data/'resources'/cfg['isochrone']
    if scan['status']!='complete' or sha(template)!=scan['model_sha256']:
        raise ValueError('Original scan/template integrity failed')
    field,raw,area,_=field_cache(root,data,scan['field'],cfg,None,cache_only=cache_only)
    sample,_,valid,mags,chosen=select(raw,field,area,cfg)
    return field,area,raw,sample,valid,mags,load_isochrone(template),cfg,raw[['RELEASE','BRICKID','OBJID']][chosen]


def render_mode(dest, data, mode, member, styles):
    field,area,raw,sample,valid,mags,model,cfg,ids=data
    use,prob,proof=saved_members(member,mode,ids)
    centre=field.xy(float(mode['fit_ra_deg']),float(mode['fit_dec_deg']))
    dm,rh=[float(mode[k]) for k in ('fit_dm','fit_rh_arcmin')]
    peak=dict(x=centre[0],y=centre[1],dm=dm,rh_arcmin=rh)
    fit={k:float(mode[k]) for k in ('ts','profile_integral')}
    # Both panels use the identical annulus, saved probabilities and CMD cut.
    pad=45+max(6*rh,4*1.62)+.5
    close=np.max(abs(sample[:,:2]-centre),axis=1)<pad
    star=np.zeros(len(sample),dtype=bool)
    star[close]=CMD.top_hat(sample[close,2:4],sample[close,4:6],dm,model[2])
    gx,gy=field.xy(raw['RA'],raw['DEC'])
    local=valid & (abs(gx-centre[0])<pad) & (abs(gy-centre[1])<pad)
    ext=extended_locus(raw,field,local,mags,model[2]+dm,centre)
    dest.mkdir(parents=True,exist_ok=True)
    plots={}
    for key in styles:
        width,sigma=STYLES[key]
        stem=dest/key
        plot=draw(stem,{'wide':'Wide field','core':'Core field'}[key],
                  field,area,raw,sample,valid,mags,model,cfg,peak,fit,use,prob,width,sigma,
                  selection=(star,ext),formats=('png',),dpi=165,review_display=True)
        plots[key]=dict(plot,sha256=sha(stem.with_suffix('.png')))
    return dict(plots=plots, dm=dm, rh_arcmin=rh, C_ts=fit['ts'],
                fit_domain_source_count=len(use), membership_integrity=proof,
                job=os.environ['SLURM_JOB_ID'], draw_sha256=sha(RENDERER))


def work(job):
    manifest,tasks,dest=job
    if any(t['scan_sha256']!=sha(manifest) for t in tasks):
        raise ValueError('Registered original scan changed')
    data=data_for_scan(manifest)
    for t in tasks:
        p=dest/t.get('label',name(t))
        rec=p/'receipt.json'
        context,member=Path(t['context_manifest']),Path(t['membership'])
        if sha(context)!=t['context_manifest_sha256'] or sha(member)!=t['membership_sha256']:
            raise ValueError('Original C files changed')
        if rec.exists():
            saved=read(rec)
            if (saved['context_sha256']!=t['context_manifest_sha256'] or
                saved['membership_sha256']!=t['membership_sha256'] or
                saved['draw_sha256']!=sha(RENDERER) or
                set(saved['plots'])!=set(t['styles']) or
                any(sha(p/f'{k}.png')!=v['sha256'] for k,v in saved['plots'].items())):
                raise ValueError('Existing render differs from frozen inputs')
            continue
        mode=read(context)['mode']
        result=render_mode(p,data,mode,member,t['styles'])
        write_json(rec,dict(result,context_sha256=sha(context),membership_sha256=sha(member),
                            scan_sha256=t['scan_sha256']))
        print(p.name, 'verified', flush=True)
    return len(tasks)


def pilot(old, root, workers):
    root.mkdir(exist_ok=True)
    choices=find_pilot(read(old/'registration.json'))
    labels={'galaxy_fragment','known_environment','ordinary_L0','wide_1','DELVE_5'}
    jobs=[(Path(f['manifest']),[dict(t,scan_sha256=f['scan_sha256'],styles=list(STYLES))],root/'pilot')
          for f,t in choices if t['label'] in labels]
    with ProcessPoolExecutor(workers) as pool:
        assert sum(pool.map(work,jobs))==5
    table=Path('results/v4/holdout/group_review_modes.csv')
    manifest=Path('../holdout-v4/results/summary/fresh_06-base/manifest.json')
    modes=[r for r in read_csv(table) if r['candidate_group_id']=='fresh_06-A_base-0.3-001'
           and r['fit_status']=='complete']
    mode=max(modes,key=lambda r:float(r['ts']))
    member=Path(os.environ['LS_SAT_DATA'])/'runs/v4/fresh_06-base'/f"membership-main-A-{mode['rank']}.npz"
    p=root/'pilot/Hercules'
    result=render_mode(p,data_for_scan(manifest),mode,member,list(STYLES))
    write_json(p/'receipt.json',dict(result,scan_sha256=sha(manifest),
                                      membership_sha256=sha(member),source_fit_sha256=sha(table)))


def batch(old, root, workers):
    gate=read(root/'pilot_acceptance.json')
    if not gate['passed'] or gate['draw_sha256']!=sha(RENDERER) or gate['driver_sha256']!=sha(Path(__file__)):
        raise ValueError('Real two-view page pilot must pass with this implementation')
    fresh=frozen_plan(old)
    frozen=root/'registration.json'
    if frozen.exists():
        if read(frozen)!=fresh:
            raise ValueError('Frozen delivery plan changed')
    else:
        write_json(frozen,fresh)
    by_field=defaultdict(list)
    for row in fresh['main']+fresh['machine']:
        t=row['primary']
        by_field[Path(t['manifest'])].append(dict(t,styles=list(STYLES)))
        for alt in row.get('alternatives',[]):
            by_field[Path(alt['manifest'])].append(dict(alt,styles=['wide']))
    jobs=[(p,t,root/'renders') for p,t in by_field.items()]
    jobs.sort(key=lambda item:len(item[1]),reverse=True)
    with ProcessPoolExecutor(workers) as pool:
        print(dict(modes=sum(pool.map(work,jobs))),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('pilot','all'))
    p.add_argument('old',type=Path)
    p.add_argument('root',type=Path)
    p.add_argument('--workers',type=int,default=1)
    args=p.parse_args()
    if 'final_private' not in args.root.parts or 'SLURM_JOB_ID' not in os.environ:
        raise ValueError('Use compute CPUs and private storage')
    (pilot if args.action=='pilot' else batch)(args.old,args.root,args.workers)
