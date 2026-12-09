"""Assemble a small anonymous addendum from saved same-record C fits."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path

from matplotlib import get_data_path
from ls_satsearch.run import read_csv, sha, write_csv, write_json
from scripts.v14_closure_controls import geometry_inputs
from scripts.v14_closure_review import fit_row
from scripts.v14_double_pdf import make_pdf, verify_pdf
from scripts.v14_double_review import RENDERER, STYLES, data_for_scan, render_mode


def render(args):
    row,record,number,out=args
    mode=row['mode']
    scan=Path(record['manifest'])
    if sha(scan)!=record['manifest_sha256']:
        raise ValueError('Saved production scan changed')
    path=Path(mode['membership_data_path'])
    if not path.is_absolute():
        path=Path(os.environ['LS_SAT_DATA'])/path
    if sha(path)!=mode['membership_sha256']:
        raise ValueError('Original C membership changed')
    alias=f'S{number:02d}'
    raw=fit_row(mode)
    dest=out/'rendered'/alias
    receipt=dest/'receipt.json'
    if receipt.exists():
        material=json.loads(receipt.read_text())
        if (material['draw_sha256']!=sha(RENDERER) or
            [material[k] for k in ('dm','rh_arcmin','C_ts')]!=[float(mode[k]) for k in ('dm','rh_arcmin','c_ts')] or
            any(sha(dest/f'{k}.png')!=material['plots'][k]['sha256'] for k in STYLES)):
            raise ValueError('Previously accepted rendered page no longer matches')
    else:
        material=render_mode(dest,data_for_scan(scan,cache_only=True),raw,path,tuple(STYLES))
        write_json(receipt,material)
    if not material['membership_integrity']['verified']:
        raise ValueError('C member source join failed')
    page=dict(label=f'Candidate {alias}',alias=alias,dm=float(mode['dm']),rh=float(mode['rh_arcmin']),
              ts=float(mode['c_ts']),images=[dict(path=str(dest/f'{k}.png')) for k in STYLES])
    held=dict(number=alias,unit_id=row['unit_id'],detection_id=mode['detection_id'],
              C_record_id=mode['record_id'],membership_sha256=mode['membership_sha256'],
              scan_sha256=record['manifest_sha256'],receipt_sha256=sha(dest/'receipt.json'),
              sampling='discovery-focused supplement, not part of the original probability sample')
    print(f'{alias} verified',flush=True)
    return page,held


def assemble(audit,out,workers,limit,resume=False):
    if not os.getenv('SLURM_JOB_ID'):
        raise RuntimeError('Use allocated CPUs')
    archive=audit/'addition_plan.private.json'
    plan=json.loads(archive.read_text())
    reg,_,_=geometry_inputs()
    scans={}
    for r in reg['records']:
        for source in r.get('qualified_source_tables',[]):
            scans.setdefault((source,r['field']),[]).append(r)
    ready=[]
    unavailable=[]
    for entry in plan:
        r=entry['record']
        choices=scans.get((r['input'],r['field']),[])
        if len(choices)!=1:
            unavailable.append(dict(unit=entry['unit_id'],reason='no_unique_qualified_scan'))
        else:
            ready.append((entry,choices[0]))
    if (out/'addendum_receipt.json').exists():
        raise ValueError('A completed addendum already exists')
    out.mkdir(exist_ok=resume,mode=0o700,parents=True)
    # Numeric publication order is frozen before rendering. Recoverable source
    # packet absence stays in the private ledger, never as a negative grade.
    errors=[]
    results=[]
    remaining=len(ready)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for n in range(0,min(limit,remaining),workers):
            futures=[(n+i+1,r,pool.submit(render,(r,g,n+i+1,out)))
                     for i,(r,g) in enumerate(ready[n:min(n+workers,limit)])]
            for i,row,f in futures:
                try:
                    results.append(f.result())
                except (FileNotFoundError,ValueError) as e:
                    errors.append(dict(number=f'S{i:02d}',unit=row['unit_id'],reason=str(e)))
    held=[x[1] for x in results]
    write_json(out/'addendum_crosswalk.private.json',dict(source_sha256=sha(archive),scope='private',pages=held,
          lacked_bound_scan=unavailable,render_unavailable=errors,
          pending_due_to_presentation_budget=[x[0]['unit_id'] for x in ready[limit:]]))
    report=dict(job=os.environ['SLURM_JOB_ID'],planned=len(plan),render_unavailable=len(errors)+len(unavailable),
                materials_pending=max(0,len(ready)-limit),added=len(results),source_sha256=sha(archive))
    if results:
        pages=[x[0] for x in results]
        pdf=out/'closure_addendum.pdf'
        font=Path(get_data_path())/'fonts/ttf/DejaVuSans.ttf'
        make_pdf(pdf,pages,font)
        report['PDF']=verify_pdf(pdf,pages)
        csv=out/'closure_review.csv'
        write_csv(csv,[dict(number=x['alias'],assessment='',confidence='',notes='') for x in pages])
        report['review_csv_sha256']=sha(csv)
    write_json(out/'addendum_receipt.json',report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('audit',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--limit',type=int,required=True)
    p.add_argument('--resume',action='store_true')
    assemble(**vars(p.parse_args()))
