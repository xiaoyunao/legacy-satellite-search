"""Reuse the approved paired plates and rebuild the registered image appendix."""
from pathlib import Path
import sys
import numpy as np
from PIL import Image
from pypdf import PdfReader, PdfWriter
from matplotlib.font_manager import findfont
from reportlab import rl_config
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from scripts.v14_double_pdf import canvas, SIZE, ImageReader
from scripts.v22_author import rows, read, write, digest


def panels(im):
    # v22 rendered north-up already. Only reverse x *within* the four tiles.
    v=np.asarray(im)
    assert v.shape[1]%4==0
    return Image.fromarray(np.concatenate([a[:,::-1] for a in np.split(v,4,axis=1)],axis=1))


def prep(base,old):
    target=base/'reuse'
    target.mkdir(exist_ok=True)
    reader=PdfReader(old/'DR11_candidates.pdf')
    for i,page in enumerate(reader.pages[:136],1):
        name=f'DR11-{i:03d}'
        assert page.extract_text().splitlines()[0]==name
        assert reader.outline[i-1].title==name and reader.get_destination_page_number(reader.outline[i-1])==i-1
        keys=[a[0] for a,op in page.get_contents().operations if op==b'Do']
        assert len(keys)==2
        for scale,key in zip(('wide','core'),keys):
            path=target/f'{name}-{scale}.jpg'
            if path.exists():continue
            obj=page['/Resources']['/XObject'][key]
            image=Image.frombytes('RGB',(obj['/Width'],obj['/Height']),obj.get_data())
            image.save(path,quality=91,subsampling=0,optimize=True)
    print('reused 272 panels')


def appendix(doc,base,master):
    for i in range(0,len(master),4):
        doc.setFont('ReviewSans',20)
        doc.drawString(30,1317,'Native DR11 contributors')
        doc.setFont('ReviewSans',13)
        doc.drawString(30,1289,'Top row g, bottom r      •      Data                         Model                     Residual               Inverse variance')
        for j,row in enumerate(master[i:i+4]):
            name=row['name']
            folder=base/'evidence'/name
            q=read(folder/'qa.json')
            y=972-j*291
            doc.setFont('ReviewSans',15)
            doc.drawString(30,y+243,name)
            with Image.open(folder/'context.png') as im:
                doc.drawImage(ImageReader(panels(im)),172,y,554,277)
            doc.setFont('ReviewSans',12)
            for h,line in enumerate([f"±{q['half_arcmin']:.2f}′",f"{q['n']} indexed",f"{row['on']} CMD stars",f"{row['stress_on']} in stress test"]):
                doc.drawString(30,y+212-h*20,line)
            doc.drawString(745,y+244,'Highest weights')
            stars=rows(folder/'contributors.csv')
            if int(row['adopted_mode']):
                with np.load(folder/'members.npz') as z:
                    probs=dict(zip(map(tuple,z['ids']),z['p'+row['adopted_mode']]))
                for v in stars:v['p']=probs[tuple(int(v[k]) for k in ('release','brickid','objid'))]
            for no,r in enumerate(sorted(stars,key=lambda r:-float(r['p']))[:3]):
                k=int(r['serial'])-1
                t=k%180
                with Image.open(folder/f'stars-{k//180*180+1:05d}.png') as im:
                    x=134*(t%6)+1
                    yy=68*(t//6)+1
                    tile=panels(im.crop((x,yy,x+132,yy+66)))
                    doc.drawImage(ImageReader(tile),746,y+161-74*no,132,66)
                doc.drawString(885,y+191-74*no,f'#{k+1}')
        doc.setFont('ReviewSans',11)
        for j,line in enumerate(['North up, east left. Data, model and residual in pixel noise units with asinh stretch, clipped at ±30.',
            'Rightmost tile in each band: square-root inverse variance relative to the field or stamp maximum. Black IV is invalid.',
            'Stamps are 8.65″ across. Serial numbers use the contributor index in the original field frame.']):
            doc.drawString(30,70-17*j,line)
        doc.showPage()


def book(base,old,out):
    master=rows(out/'DR11_candidates.csv')
    prep(base,old)
    pdfmetrics.registerFont(TTFont('ReviewSans',findfont('DejaVu Sans')))
    rl_config.useA85=0
    doc=canvas.Canvas(str(base/'body.pdf'),pagesize=SIZE,pageCompression=1)
    refs=[]
    for i,v in enumerate(master,1):
        n=v['name']
        assert n==f'DR11-{i:03d}'
        doc.bookmarkPage(n)
        doc.addOutlineEntry(n,n)
        doc.setFont('ReviewSans',24)
        doc.drawString(27,1322,n)
        doc.setFont('ReviewSans',13)
        doc.drawString(29,1300,f"ICRS   {float(v['ra_deg']):.6f}°, {float(v['dec_deg']):+.6f}°   |   μ = {float(v['profile_dm']):.4f} mag   |   rₕ = {float(v['profile_rh_arcmin']):.4f}′   |   {v['ssp']}   |   {v['on']} core stars")
        note=v['disposition'][0].upper()+v['disposition'][1:]+'   •   '+v['short_note']
        assert pdfmetrics.stringWidth(note,'ReviewSans',11)<904,n
        doc.setFont('ReviewSans',11)
        doc.drawString(29,26,note)
        top=1277
        for scale,title in [('wide','1.5° × 1.5°, Gaussian σ = 1.62′'),('core','0.5° × 0.5°, Gaussian σ = 0.5′')]:
            src=base/'reuse'/f'{n}-{scale}.jpg'
            if v['adopted_mode']!='0':
                src=base/'panels'/f'{n}-{scale}.png'
                assert read(base/'panels'/(n+'.json'))[scale]['core']==int(v['on'])
            with Image.open(src) as im:h=904*im.height/im.width
            doc.setFont('ReviewSans',12)
            doc.drawString(29,top,title)
            bottom=top-9-h
            doc.drawImage(str(src),28,bottom,904,h)
            top=bottom-17
            refs.append(dict(name=n,mode=v['adopted_mode'],scale=scale,sha256=digest(src)))
        assert bottom>37
        doc.showPage()
    doc.save()
    doc=canvas.Canvas(str(base/'images.pdf'),pagesize=SIZE,pageCompression=1)
    appendix(doc,base,master)
    doc.save()
    writer=PdfWriter()
    writer.append(base/'body.pdf')
    writer.append(old/'DR11_candidates.pdf',pages=(136,138),import_outline=False)
    writer.append(base/'images.pdf')
    writer.write(out/'DR11_candidates.pdf')
    writer.close()
    final=PdfReader(out/'DR11_candidates.pdf')
    assert len(final.pages)==172 and len(final.outline)==136
    for i,row in enumerate(master):
        page=final.pages[i]
        assert final.outline[i].title==row['name'] and final.get_destination_page_number(final.outline[i])==i
        assert f"{row['on']} core stars" in page.extract_text() and f"{float(row['profile_dm']):.4f}" in page.extract_text()
        keys=[a[0] for a,op in page.get_contents().operations if op==b'Do']
        assert len(keys)==2
        for k,ref in zip(keys,refs[2*i:2*i+2]):
            x=page['/Resources']['/XObject'][k]
            if ref['mode']=='0':
                import hashlib
                assert hashlib.sha256(x._data).hexdigest()==ref['sha256']
            else:
                with Image.open(base/'panels'/(ref['name']+'-'+ref['scale']+'.png')) as im:
                    assert x.get_data()==im.convert('RGB').tobytes()
        extra=final.pages[138+i//4]
        assert row['name'] in extra.extract_text()
        with Image.open(base/'evidence'/row['name']/'context.png') as im:
            assert any(panels(im).tobytes()==obj.get_object().get_data() for obj in extra['/Resources']['/XObject'].values() if obj.get_object()['/Width']==im.width)
    write(out/'support/atlas.json',dict(plates=refs,pages=len(final.pages),coverage=[137,138],appendix=[139,172],sha256=digest(out/'DR11_candidates.pdf')))


if __name__=='__main__':
    (prep if len(sys.argv)==3 else book)(*map(Path,sys.argv[1:]))
