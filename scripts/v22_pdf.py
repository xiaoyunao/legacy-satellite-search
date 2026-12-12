"""One ordered DR11 atlas. Audit the exact embedded pixels before attaching evidence."""
from pathlib import Path
import io,sys,csv,json
import numpy as np
from PIL import Image
from matplotlib.font_manager import findfont
from pypdf import PdfWriter,PdfReader
from scripts.v14_double_pdf import make_pdf,verify_pdf,sha,SIZE,canvas,ImageReader
from scripts.v22_audit import save
from scripts.v20_inputs import read

def comparison(root,doc,names):
    from matplotlib import colormaps
    for pair in [names[:3],names[3:]]:
        doc.setFont('ReviewSans',21);doc.drawString(33,1315,'Support in the 1.5° field')
        doc.setFont('ReviewSans',13)
        for j,s in enumerate(['Original density','Native kernel estimate','Why a pixel was excluded']):doc.drawString(34+310*j,1275,s)
        for row,name in enumerate(pair):
            y=965-row*385
            planes=[]
            prev=root.parent/'candidate_completion_20261212/package/atlas'/(name+'-wide-values.npz')
            for f in [prev,root/'atlas'/(name+'-wide.npz')]:
                with np.load(f) as z:planes.append(z['stars_density'])
            top=max(.02,np.nanquantile(planes,.995))
            for j,v in enumerate(planes):
                a=colormaps['Greys'](np.clip(v/top,0,1),bytes=True)[...,:3]
                a[~np.isfinite(v)]=[217,213,207]
                doc.drawImage(ImageReader(Image.fromarray(a[::-1,::-1])),34+310*j,y,288,288)
            with np.load(root/'geometry'/(name+'.npz')) as z:a=z['reason']
            g=read(root/'geometry'/(name+'.json'))
            with np.load(root/'maps'/(name+'.npz')) as z:
                cell=read(root/'maps'/(name+'.json'))['cell']
                c=read(root/'maps'/(name+'.json'))['origin']
                old=g['old_state']
                a=a[np.ix_(abs((z['y']+.5)*cell-g['field_limit']-old['y'])<45,abs((z['x']+.5)*cell-g['field_limit']-old['x'])<45)] if 'field_limit' in g else a[(len(a)-1080)//2:(len(a)-1080)//2+1080,(a.shape[1]-1080)//2:(a.shape[1]-1080)//2+1080]
            colors=np.array([[249,249,247],[62,68,78],[62,68,78],[62,68,78],[38,101,143],[0,115,125],[217,179,135],[150,123,158],[62,68,78],[150,123,158],[150,123,158],[240,0,0],[0,0,0]],np.uint8)
            doc.drawImage(ImageReader(Image.fromarray(colors[a[::-1,::-1]])),654,y,288,288)
            d=np.array(g['stats']['wide']['reason'])*100/g['stats']['wide']['pixels']
            doc.setFont('ReviewSans',14);doc.drawString(34,y-21,f"{name}     No joint exposure / WCS {sum(d[1:6]):.1f}%     Optical veto {d[6]:.1f}%     Survey partition {sum(d[[7,9,10]]):.1f}%")
            qa=read(root/'atlas'/(name+'.json'))['wide']
            doc.setFont('ReviewSans',12);doc.drawString(34,y-41,f"Unmeasured density   {100*np.isnan(planes[0]).mean():.1f}%  →  {100*qa['blank_density']:.1f}%      Kernel estimate above a raw hole   {100*qa['kernel_over_hole']:.1f}%")
        doc.setFont('ReviewSans',12)
        for j,line in enumerate(['North up, east left. Pairwise common intensity scale. The new fit may also change the center and CMD selection.',
            'Support at the input field center. Dark gray: missing, blue: no g, teal: no r, sand: optical mask, purple: survey cuts.',
            'Fractions refer to the archived 90′ square. Native smoothed densities use at least half the Gaussian kernel area.']):
            doc.drawString(34,79-18*j,line)
        doc.showPage()

def appendix(root,doc,rows):
    comparison(root,doc,['DR11-'+i for i in ('076','007','131','045','114','083')])
    for i in range(0,len(rows),4):
        doc.setFont('ReviewSans',20);doc.drawString(30,1317,'Native DR11 contributors')
        doc.setFont('ReviewSans',13)
        doc.drawString(30,1289,'Top row g, bottom r      •      Data                         Model                     Residual               Inverse variance')
        for j,row in enumerate(rows[i:i+4]):
            n=row['name'];folder=root/'delivery/evidence'/n;v=read(folder/'qa.json')
            y=972-j*291;doc.setFont('ReviewSans',15);doc.drawString(30,y+243,n)
            doc.drawImage(str(folder/'context.png'),172,y,554,277)
            doc.setFont('ReviewSans',12)
            for h,text in enumerate([f"±{v['half_arcmin']:.2f}′",f"{v['n']} inspected",f"{row['on']} CMD stars",f"{row['stress_on']} in stress test"]):doc.drawString(30,y+212-h*20,text)
            doc.drawString(745,y+244,'Highest weights')
            pic=[]
            for r in sorted(csv.DictReader((folder/'contributors.csv').open()),key=lambda r:-float(r['p']))[:3]:
                k=int(r['serial'])-1;t=k%180;stamp=folder/f'stars-{k//180*180+1:05d}.png'
                with Image.open(stamp) as image:
                    x0=134*(t%6);y0=68*(t//6);im=image.crop((x0,y0,x0+134,y0+68))
                    doc.drawImage(ImageReader(im),745,y+160-74*len(pic),134,68)
                doc.drawString(885,y+191-74*len(pic),f'#{k+1}');pic.append(k)
        doc.setFont('ReviewSans',11)
        for j,t in enumerate(['North up, east left. Black is positive. Data, model and residual in pixel noise units with asinh stretch, clipped at ±30.',
            'Right column in each set: square-root inverse variance relative to the field or stamp maximum. Black IV pixels are invalid.',
            'Stamps are 8.65″ across. Serial numbers refer to contributors.csv. The electronic plates include every indexed source.']):
            doc.drawString(30,70-17*j,t)
        doc.showPage()

def main(root):
    out=root/'delivery';rows=list(csv.DictReader((out/'DR11_candidates.csv').open()))
    pages=[];assert len(rows)==136
    for i,r in enumerate(rows,1):
        n=r['name'];assert n==f'DR11-{i:03d}'
        assert all(read(root/'atlas'/(n+'.json'))[s]['core']==int(r['on']) for s in ('wide','core'))
        pages.append(dict(label=n,parameter_line=f"ICRS   {float(r['ra_deg']):.6f}°, {float(r['dec_deg']):+.6f}°   |   μ = {float(r['profile_dm']):.4f} mag   |   rₕ = {float(r['profile_rh_arcmin']):.4f}′   |   {r['ssp']}   |   {r['on']} core stars",
            note=r['disposition'].capitalize()+'   •   '+r['reason'],images=[dict(path=str(root/'atlas'/f'{n}-{s}.png')) for s in ('wide','core')]))
    main=root/'paired.pdf';extra=root/'appendix.pdf';pdf=out/'DR11_candidates.pdf'
    make_pdf(main,pages,Path(findfont('DejaVu Sans')),subject='Native DR11 stellar concentrations')
    print('composed',flush=True)
    qa=verify_pdf(main,pages)
    doc=canvas.Canvas(str(extra),pagesize=SIZE,pageCompression=1);appendix(root,doc,rows);doc.save()
    w=PdfWriter();w.append(str(main));w.append(str(extra));w.write(str(pdf));w.close()
    p=PdfReader(pdf)
    assert [b.title for b in p.outline]==[r['name'] for r in rows] and len(p.pages)==172
    for i,page in enumerate(p.pages):
        assert len(page.extract_text())>60
        if i<136:assert p.get_destination_page_number(p.outline[i])==i
    save(out/'atlas_qa.json',dict(main=qa,pages=len(p.pages),sha256=sha(pdf)))
if __name__=='__main__':main(Path(sys.argv[1]))
