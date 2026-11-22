"""Release the verified dual-scale review with one numbered blank form."""

import argparse
import csv
import json
from pathlib import Path
import zipfile

from scripts.v14_double_pdf import SIZE, load, save, sha

EXPECTED = {'review_main': (120,240), 'review_supplement': (451,451), 'machine_screened': (43,86)}


def release(package,qa,held_receipt):
    proof=load(held_receipt)
    if not proof['readback_verified'] or proof['main_units']!=120:
        raise ValueError('Need private archived numbering crosswalk')
    if (package/'package_manifest.json').exists():
        raise ValueError('This package has already been released')
    artifacts={}
    review_proofs={}
    for stem,(pages,images) in EXPECTED.items():
        name=f'{stem}.pdf'
        path=package/name
        digest=sha(path)
        exact=qa/f'{stem}_QA.json'
        render=qa/stem/'render_QA.json'
        x,y=load(exact),load(render)
        size=list((SIZE[0],755) if stem=='review_supplement' else SIZE)
        if (x['sha256']!=digest or x['pages']!=pages or x['images']!=images or
            not x['full_pixel_roundtrip'] or not x['anonymous_text_and_bookmarks'] or
            y['pdf_sha256']!=digest or y['pages']!=pages or
            len(y['rendered_pages'])!=pages or any(p['size']!=size for p in y['rendered_pages']) or
            not y['every_page_rendered'] or not y['every_page_text_and_object_bounds_checked']):
            raise ValueError(f'Incomplete PDF verification: {stem}')
        artifacts[name]=digest
        review_proofs[stem]=dict(structural_sha256=sha(exact),render_sha256=sha(render),pages=pages,images=images)
    visual=qa/'visual_QA.json'
    v=load(visual)
    for stem in EXPECTED:
        current=load(qa/stem/'render_QA.json')
        checklist=v['checked_contacts'][stem]
        paths={r['path']:r['sha256'] for r in current['contact_sheets']}
        if checklist!=paths or any(sha(qa/stem/p)!=d for p,d in paths.items()):
            raise ValueError('All visual contact sheets must be inspected')
    with (package/'review.csv').open(newline='') as f:
        rows=list(csv.DictReader(f))
    with (package/'index.csv').open(newline='') as f:
        idx=list(csv.DictReader(f))
    ordinal=[str(i) for i in range(1,121)]
    if ([r['number'] for r in rows]!=ordinal or [r['number'] for r in idx]!=ordinal or
            [r['main_page'] for r in idx]!=ordinal or
            len({r['anonymous_id'] for r in idx})!=120 or
            any(r[k] for r in rows for k in ('assessment','confidence','notes'))):
        raise ValueError('Numbered blank form or main index differs')
    next_page=1
    for row in idx:
        extra=int(row['alternative_count'])
        idx_range=(str(next_page),str(next_page+extra-1)) if extra else ('','')
        if idx_range!=(row['supplement_first_page'],row['supplement_last_page']):
            raise ValueError('Supplement range is broken')
        next_page+=extra
    if next_page!=452:
        raise ValueError('Incomplete supplement navigation')
    for name in ('review.csv','index.csv','README.txt'):
        artifacts[name]=sha(package/name)
    if proof['index_sha256']!=artifacts['index.csv']:
        raise ValueError('Final index differs from durable archived crosswalk')
    meta=dict(review_version='v14-final-4',pilot=False,units=120,primary_pdf='review_main.pdf',
              response_form='review.csv',response_id_column='number',archive='review_bundle.zip',
              artifacts=artifacts,final_ready_for_human_review=True,
              held_crosswalk_receipt_sha256=sha(held_receipt),visual_QA_sha256=sha(visual),pdf_QA=review_proofs,
              note='Machine-screened pages and alternate modes have no independent response rows.')
    bundle=package/meta['archive']
    pending=bundle.with_suffix('.tmp')
    with zipfile.ZipFile(pending,'x',compression=zipfile.ZIP_STORED) as z:
        for name in artifacts:
            z.write(package/name,name)
        z.writestr('manifest.json',json.dumps(meta,indent=2)+'\n')
    with zipfile.ZipFile(pending) as z:
        if set(z.namelist())!=set(artifacts)|{'manifest.json'} or z.testzip():
            raise ValueError('Incorrect isolated release ZIP')
        for name,digest in artifacts.items():
            with z.open(name) as stream:
                from hashlib import file_digest
                if file_digest(stream,'sha256').hexdigest()!=digest:
                    raise ValueError(f'ZIP artifact differs: {name}')
    pending.replace(bundle)
    save(package/'package_manifest.json',dict(meta,zip_sha256=sha(bundle)))
    print(dict(bundle=str(bundle), units=120, main_pages=120, appendix_pages=451, machine_pages=43),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('package','qa','held_receipt'):
        p.add_argument(key,type=Path)
    release(**vars(p.parse_args()))
