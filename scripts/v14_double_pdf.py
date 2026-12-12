"""Compose and verify paired six-panel anonymous pages and optional ledgers."""

import argparse
import csv
from hashlib import file_digest, sha256
import json
from pathlib import Path

from PIL import Image
from pypdf import PdfReader
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

SIZE = (960,1360)
MANUAL_FORM = ('number','assessment','confidence','notes')


def sha(p):
    with p.open('rb') as stream:
        return file_digest(stream,'sha256').hexdigest()


def load(p):
    return json.loads(p.read_text())


def save(p, payload):
    p.write_text(json.dumps(payload,indent=2,ensure_ascii=False)+'\n')


def csv_output(path, fields, rows):
    with path.open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=fields,lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def material(base, key, t=None, styles=('wide','core')):
    folder=base/key
    d=load(folder/'receipt.json')
    if t and (d['membership_sha256']!=t['membership_sha256'] or
              d['context_sha256']!=t['context_manifest_sha256'] or
              d['scan_sha256']!=t['scan_sha256']):
        raise ValueError('Wrong saved source record')
    if not d['membership_integrity']['verified'] or set(d['plots'])!=set(styles):
        raise ValueError('Missing exact probabilities or render')
    imgs=[]
    for style in styles:
        p=folder/f'{style}.png'
        if sha(p)!=d['plots'][style]['sha256']:
            raise ValueError('Changed rendered figure')
        imgs.append(dict(path=str(p),sha256=sha(p)))
    return dict(images=imgs,dm=d['dm'],rh=d['rh_arcmin'],ts=d['C_ts'],
                area={k:dict(map=v['map_valid_fraction'],on=v['area_on_arcmin2'],
                             off=v['area_off_arcmin2']) for k,v in d['plots'].items()})


def alternative_code(i):
    code=''
    while i:
        i,r=divmod(i-1,26)
        code=chr(97+r)+code
    return code


def plan(root):
    d=load(root/'registration.json')
    base=root/'renders'
    pages={k:[] for k in ('review_main','review_supplement','machine_screened')}
    index=[]
    def key(t):
        return f"unit_{t['unit']:04d}_view_{t['view']:03d}"
    for u in d['main']:
        n=u['number']
        p=material(base,key(u['primary']),u['primary'])
        pages['review_main'].append(dict(p,label=f'Candidate {n}',alias=u['alias']))
        start=len(pages['review_supplement'])+1
        for j,t in enumerate(u['alternatives'],1):
            q=material(base,key(t),t,styles=('wide',))
            label=f'{n}-{alternative_code(j)}'
            pages['review_supplement'].append(dict(q,label=f'Candidate {label}',alias=u['alias']))
        end=len(pages['review_supplement'])
        index.append(dict(number=n,anonymous_id=u['alias'],main_page=n,
                          supplement_first_page=start if end>=start else '',
                          supplement_last_page=end if end>=start else '',
                          alternative_count=len(u['alternatives'])))
    for u in d['machine']:
        label=u['alias']
        p=material(base,key(u['primary']),u['primary'])
        flags=sorted(u['flags'],key=lambda k:(-u['flags'][k],k))[:2]
        note='   |   '.join([u['outcome'],*(f.replace('_',' ') for f in flags)])
        pages['machine_screened'].append(dict(p,label=label,alias=label,note=note))
    return pages,index


def make_pdf(path,pages,font,*,subject='Legacy Surveys DR11 anonymous review'):
    width,height=SIZE if any(len(p['images'])==2 for p in pages) else (SIZE[0],755)
    pdfmetrics.registerFont(TTFont('ReviewSans',str(font)))
    doc=canvas.Canvas(str(path),pagesize=(width,height),pageCompression=1)
    doc.setAuthor('')
    doc.setTitle(path.stem.replace('_',' '))
    doc.setSubject(subject)
    for i,p in enumerate(pages,1):
        doc.bookmarkPage(p['label'])
        doc.addOutlineEntry(p['label'],p['label'])
        doc.setFont('ReviewSans',24)
        doc.drawString(27,height-38,p['label'])
        doc.setFont('ReviewSans',13)
        title=p['parameter_line'] if 'parameter_line' in p else f"Anonymous ID {p['alias']}   |   μ = {p['dm']:.2f} mag   |   rₕ = {p['rh']:.2f}′   |   Fixed C TS = {p['ts']:.2f}"
        doc.drawString(29,height-60,title)
        if p.get('note'):
            doc.setFont('ReviewSans',11)
            doc.drawString(29,26,p['note'])
        top=height-83
        for j,img in enumerate(p['images']):
            heading=('1.5° × 1.5°, Gaussian σ = 1.62′','0.5° × 0.5°, Gaussian σ = 0.5′')[j]
            doc.setFont('ReviewSans',12)
            doc.drawString(29,top,heading)
            with Image.open(img['path']) as im:
                rgb=im.convert('RGB')
                w=904
                h=w*rgb.height/rgb.width
                bottom=top-9-h
                doc.drawImage(ImageReader(rgb),(width-w)/2,bottom,w,h)
            top=bottom-17
        if bottom < 37:
            raise ValueError('Insufficient page margin for both groups')
        doc.setFont('ReviewSans',10)
        doc.drawRightString(width-27,21,str(i))
        doc.showPage()
    doc.save()


def verify_pdf(path,pages):
    doc=PdfReader(path)
    if (doc.is_encrypted or doc.attachments or doc.metadata.get('/Author')!=''
        or any(k in doc.trailer['/Root'] for k in ('/OpenAction','/AA','/AcroForm'))):
        raise ValueError('Unexpected PDF payload')
    outline=[(x.title,doc.get_destination_page_number(x)+1) for x in doc.outline]
    if len(doc.pages)!=len(pages) or outline!=[(p['label'],i) for i,p in enumerate(pages,1)]:
        raise ValueError('Page or bookmark order differs')
    for i,(expected,page) in enumerate(zip(pages,doc.pages,strict=True),1):
        size=SIZE if len(expected['images'])==2 else (SIZE[0],755)
        if (float(page.mediabox.width),float(page.mediabox.height)) != size:
            raise ValueError(f'Unexpected portrait/landscape page size: {i}')
        images=[page.images[args[0]] for args,op in page.get_contents().operations if op==b'Do']
        if page.get('/Annots') or page.get('/AA') or len(images)!=len(expected['images']):
            raise ValueError(f'Unexpected page content: {i}')
        for image,ref in zip(images,expected['images'],strict=True):
            with Image.open(ref['path']) as im:
                original=im.convert('RGB')
                embedded=image.image.convert('RGB')
                if original.size!=embedded.size or sha256(original.tobytes()).digest()!=sha256(embedded.tobytes()).digest():
                    raise ValueError(f'Embedded image bytes differ on page {i}')
        output=page.extract_text()
        title=expected['parameter_line'] if 'parameter_line' in expected else f"Anonymous ID {expected['alias']}   |   μ = {expected['dm']:.2f} mag   |   rₕ = {expected['rh']:.2f}′   |   Fixed C TS = {expected['ts']:.2f}"
        text=[line.strip() for line in output.splitlines() if line.strip()]
        lines=[expected['label'],title]
        if expected.get('note'):
            lines.append(expected['note'])
        lines+=['1.5° × 1.5°, Gaussian σ = 1.62′']
        if len(images)==2:
            lines.append('0.5° × 0.5°, Gaussian σ = 0.5′')
        lines.append(str(i))
        if text!=lines:
            raise ValueError(f'Unexpected text on anonymous page {i}: {text!r}')
    return dict(pages=len(doc.pages),images=sum(len(p['images']) for p in pages),
                sha256=sha(path),full_pixel_roundtrip=True,anonymous_text_and_bookmarks=True)


def pilot(root,output,font):
    pages=[]
    for n,key in enumerate(('Hercules','DELVE_5','galaxy_fragment','known_environment','ordinary_L0','wide_1'),1):
        p=material(root/'pilot',key)
        pages.append(dict(p,label=f'Candidate {n}',alias=f'PILOT-{n}'))
    make_pdf(output,pages,font)
    print(verify_pdf(output,pages),flush=True)


def prepare(root,output):
    output.mkdir(exist_ok=False)
    pages,index=plan(root)
    save(output/'assembly.json',pages)
    csv_output(output/'index.csv',tuple(index[0]),index)
    csv_output(output/'review.csv',MANUAL_FORM,[dict(number=r['number']) for r in index])
    (output/'README.txt').write_text(
        'Legacy Satellite Search v14-final-4\n\n'
        'Start with review_main.pdf. Each candidate has a wide and core six-panel plot on one page.\n'
        'Record one judgement per candidate in review.csv. index.csv links to optional alternatives.\n'
        'The machine-screened document has no rows in the response table.\n'
        'Allowed assessments: follow_up, uncertain, artefact_or_background, unassessable.\n',
        encoding='utf-8')
    difficulties=[]
    for r in pages['review_main']:
        # Limit the shortlist to tangible coverage defects in the displayed map.
        a=r['area']
        if a['core']['map']<.60 or a['wide']['map']<.60 or a['wide']['off']==0 or r['rh']>=15:
            difficulties.append(dict(number=int(r['label'].split()[-1]),wide=a['wide']['map'],
                                core=a['core']['map'],missing_annulus=a['wide']['off']==0,
                                rh_reaches_core_edge=r['rh']>=15))
    save(output/'coverage_limits.json',difficulties)


def build(output,name,font):
    pages=load(output/'assembly.json')[name]
    path=output/f'{name}.pdf'
    make_pdf(path,pages,font)
    d=verify_pdf(path,pages)
    save(output/f'{name}_QA.json',d)
    print(name,d,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('pilot','prepare','build'))
    p.add_argument('root',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--font',type=Path)
    p.add_argument('--name',choices=('review_main','review_supplement','machine_screened'))
    a=p.parse_args()
    if a.action=='pilot':
        pilot(a.root,a.output,a.font)
    elif a.action=='prepare':
        prepare(a.root,a.output)
    else:
        build(a.output,a.name,a.font)
