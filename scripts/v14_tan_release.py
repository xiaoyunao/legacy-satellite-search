"""Verify and finalize the one-time Tan-format anonymous review archive."""

import argparse
import csv
from hashlib import file_digest
import json
from pathlib import Path
import zipfile

from pypdf import PdfReader

def sha(path):
    with path.open('rb') as stream:
        return file_digest(stream,'sha256').hexdigest()


def load(path):
    return json.loads(path.read_text())


def finalize(package, structural, render, visual, public_screen, held_archive):
    files = dict(structural=structural, render=render, visual=visual,
                 screen=public_screen, held_archive=held_archive)
    s,q,v,screen,held = (load(p) for p in files.values())
    manifest=package/'package_manifest.json'
    meta=load(manifest)
    pdf=package/'anonymous_review.pdf'
    if meta['pilot'] or meta['final_ready_for_human_review']:
        raise ValueError('Require an unreleased production package')
    flags=('every_evidence_page_pixel_roundtrip_verified','neutral_evidence_page_text_verified',
           'standalone_zip_verified','blank_forms_verified')
    if not all(s.get(k) for k in flags) or s['package_manifest_sha256']!=sha(manifest):
        raise ValueError('Require the exact structural QA receipt')
    if (sha(pdf)!=q['pdf_sha256'] or q['pages']!=meta['pages'] or
            not q['every_page_rendered'] or not q['every_page_text_and_object_bounds_checked'] or
            sha(render)!=v['render_QA_sha256'] or v['contact_sheets_inspected']!=q['contact_sheets'] or
            not v['neutral_renderer_annotation_audit_passed']):
        raise ValueError('Complete independent page and privacy QA required')
    if (screen['registered_units']!=163 or screen['original_ids_retained']!=75 or
            screen['all_modes_preserved']!=765 or meta['units']!=screen['presented_units'] or
            meta['pages']!=1+screen['presented_modes'] or
            s['plan_sha256']!=screen['anonymous_plan_sha256'] or
            held['held_automated_screen_sha256']!=screen['held_automated_screen_sha256']):
        raise ValueError('Source population, held context or anonymous plan mismatch')
    if (held['held_presentation_key_sha256']!=screen['held_presentation_key_sha256'] or
            held['final_anonymous_plan_sha256']!=s['plan_sha256'] or
            held['final_structural_QA_sha256']!=sha(structural)):
        raise ValueError('Archive the private crosswalk for this exact page ordering first')

    with (package/'page_index.csv').open() as stream:
        index=list(csv.DictReader(stream))
    start=screen['primary_pages']+2
    for page,row in enumerate(index,2):
        if int(row['first_page'])!=page or int(row['last_page'])!=page:
            raise ValueError('Each unit must have one page in the primary sequence')
        extra=int(row['panels'])-1
        expected=(str(start),str(start+extra-1)) if extra else ('','')
        if expected!=(row['appendix_first_page'],row['appendix_last_page']):
            raise ValueError('Appendix range does not match the held alternatives')
        start+=extra
    if len(index)!=screen['primary_pages'] or start!=meta['pages']+1:
        raise ValueError('Incomplete primary/appendix navigation')
    document=PdfReader(pdf)
    outline=[(dest.title,document.get_destination_page_number(dest)+1) for dest in document.outline]
    if outline!=[(r['anonymous_id'],int(r['first_page'])) for r in index]:
        raise ValueError('Bookmark positions do not match the anonymous index')
    for name,digest in meta['artifacts'].items():
        if Path(name).name!=name or sha(package/name)!=digest:
            raise ValueError('Artifact changed since verification')
    archive=package/'anonymous_review.zip'
    if sha(archive)!=meta['zip_sha256']:
        raise ValueError('Draft ZIP changed')
    with zipfile.ZipFile(archive) as z:
        inner=json.loads(z.read('manifest.json'))
    (package/'package_manifest.preQA.json').write_bytes(manifest.read_bytes())
    inner.update(final_ready_for_human_review=True)
    tmp=archive.with_suffix('.tmp')
    with zipfile.ZipFile(tmp,'x',zipfile.ZIP_DEFLATED) as z:
        for name in meta['artifacts']:
            z.write(package/name,name)
        z.writestr('manifest.json',json.dumps(inner,indent=2)+'\n')
    with zipfile.ZipFile(tmp) as z:
        if set(z.namelist())!=set(meta['artifacts'])|{'manifest.json'} or z.testzip():
            raise ValueError('Final isolated ZIP corrupted')
        for name,digest in meta['artifacts'].items():
            with z.open(name) as stream:
                if file_digest(stream,'sha256').hexdigest()!=digest:
                    raise ValueError('Final ZIP artifact differs')
    tmp.replace(archive)
    meta.update(final_ready_for_human_review=True, zip_sha256=sha(archive),
                scope='Anonymous Tan-format evidence and blank responses. Exact source and environmental crosswalk held until responses are sealed.',
                accepted_qa_sha256={key:sha(path) for key,path in files.items()})
    manifest.write_text(json.dumps(meta,indent=2)+'\n')
    print(dict(pages=meta['pages'],units=meta['units'],zip_sha256=meta['zip_sha256']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('package','structural','render','visual','public_screen','held_archive'):
        p.add_argument(key,type=Path)
    finalize(**vars(p.parse_args()))
