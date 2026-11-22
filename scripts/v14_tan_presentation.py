"""Put one representative per frozen anonymous unit ahead of the alternatives."""

import argparse
from pathlib import Path

from ls_satsearch.run import sha, write_json
from scripts.v14_review_science_batch import read
from scripts.v14_tan_screen import ARTEFACT, PLAUSIBLE, number


def primary_rank(unit,m,measurement):
    cmd=measurement['counts']['cmd_psf']
    c=measurement['C']
    if unit['outcome']==ARTEFACT:
        return (m['reason']=='native_image_confirmed_deblend_fragments',
                m['outcome']==ARTEFACT,number(c['ts']))
    return (m['outcome']==PLAUSIBLE,number(c['C_refit_TS_without_top3'])>=4.,
            number(cmd['z']),number(c['C_refit_TS_without_top3']),number(c['ts']))


def assemble(root):
    source=root/'assembly'
    plan_path=source/'anonymous_plan.json'
    held_path=source/'held_automated_screen.json'
    plan,held,summary=map(read,(plan_path,held_path,source/'screen_summary.json'))
    if (summary['anonymous_plan_sha256']!=sha(plan_path) or
            summary['held_automated_screen_sha256']!=sha(held_path)):
        raise ValueError('Frozen source plans or original triage changed')
    lookup={r['anonymous_id']:r for r in held['unit_audits'] if r['included']}
    records=[]
    for u in plan['units']:
        unit=lookup[u['anonymous_id']]
        by_path={m['plot']:m for m in unit['all_modes']}
        def rank(panel):
            m=by_path[panel['path']]
            measure=Path(m['measurement'])
            if sha(measure)!=m['measurement_sha256']:
                raise ValueError('Expected the original signed review evidence')
            return primary_rank(unit,m,read(measure))
        best=max(range(len(u['panels'])),key=lambda i:rank(u['panels'][i]))
        primary=u['panels'].pop(best)
        u['panels'].insert(0,primary)
        for i,p in enumerate(u['panels'],1):
            p['alternative_label']=f'alternative {i:02d}'
        records.append(dict(anonymous_id=u['anonymous_id'],primary_view=by_path[primary['path']]['view'],
            all_ordered_views=[by_path[p['path']]['view'] for p in u['panels']]))
    plan['primary_first']=True
    target=root/'presentation'
    target.mkdir(exist_ok=False)
    path=target/'anonymous_plan.json'
    key=target/'held_presentation_key.json'
    write_json(path,plan)
    write_json(key,dict(previous_plan_sha256=sha(plan_path),held_screen_sha256=sha(held_path),
                        anonymous_plan_sha256=sha(path),views=records))
    summary.update(previous_draft_plan_sha256=summary['anonymous_plan_sha256'],anonymous_plan_sha256=sha(path),
                   primary_pages=len(plan['units']),appendix_pages=summary['presented_modes']-len(plan['units']),
                   held_presentation_key_sha256=sha(key))
    write_json(target/'screen_summary.json',summary)
    print({k:summary[k] for k in ('presented_units','primary_pages','appendix_pages')},flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('private_root',type=Path)
    args=p.parse_args()
    if 'final_private' not in args.private_root.parts:
        raise ValueError('Use a private review archive')
    assemble(args.private_root)
