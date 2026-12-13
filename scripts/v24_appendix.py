"""Selectable AASTeX continuation sheets and vector review pages."""
from pathlib import Path
import re
import subprocess
from io import BytesIO
import sys
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import mm
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from matplotlib.font_manager import findfont,FontProperties
from pypdf import PdfReader, PdfWriter, Transformation
from scripts.v24_population import OUT,rows

HEAD=r"""\documentclass{aastex631}
\setlength{\textwidth}{7.25in}
\setlength{\oddsidemargin}{-0.15in}
\setlength{\evensidemargin}{-0.15in}
\setlength{\textheight}{9.6in}
\setlength{\topmargin}{-0.45in}
\pagestyle{empty}
\begin{document}
\pagestyle{empty}
"""
COLS=r"""
\par\smallskip\setlength{\parindent}{0pt}
\fontsize{9}{11}\selectfont
\setlength{\tabcolsep}{2.1pt}
\renewcommand{\arraystretch}{1.62}
\noindent\hspace*{-51.45pt}\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrrrl@{}}
\hline\hline
ID & R.A. & Decl. & $D_\odot$ & $r_h$ & $M_V$ & $\log_{10} M_\star$ & $w$ & Notes \\
 & (deg) & (deg) & (kpc) & (pc) & (mag) & ($M_\odot$) & & \\
\hline
"""
FOOT=r"""\hline
\end{tabular*}
\par\medskip
\noindent\begin{minipage}{\linewidth}
\fontsize{9}{11.5}\selectfont
\textit{Notes.} Coordinates are ICRS. Entries give medians and offsets to the 16th and 84th percentiles
in the adopted distance basin. Radii are projected. The mass is the living stellar mass.
The weight $w$ is the adopted basin's share of the retained native $gr$ solution.
Population statistics propagate the mixture, conditioning DR11-115 on the distant component ($w=0.338$).
\par\smallskip\setlength{\parindent}{0pt}
A indicates an alternative with at least 0.10 native weight, C compact-response sensitivity,
P membership in the precision subset and H host context. G marks a grid-limited distance bound.
A dot in an error position denotes a coincident sample quantile, not exact distance.
The accompanying CSV gives the grid cells, mode sensitivities and conditional tidal,
relaxation and velocity predictions. None is a measured dynamical mass.
\end{minipage}
"""


def texrow(row):
    grid=bool(row['grid_cell_dm'])
    def estimate(k,nd):
        nonlocal grid
        a,v,b=[float(row[k+s]) for s in ('_lo','','_hi')]
        def number(x,s):
            nonlocal grid
            if x==0:
                if k=='distance_kpc':grid=True
                return r'\cdot'
            return s+format(x,f'.{nd}f' if x>=.5*10**-nd else '.2g')
        return '$'+format(v,f'.{nd}f')+'^{'+number(b-v,'+')+'}_{'+number(v-a,'-')+'}$'
    cols=[row['name'],f"{float(row['ra_deg']):.4f}",f"\u0024{float(row['dec_deg']):+.4f}\u0024",
          estimate('distance_kpc',1),estimate('rh_pc',1),estimate('MV',2),estimate('logM',2),
          f"{float(row['native_weight']):.3f}"]
    flags=''.join(v for v,key in [('A','other_mode_ge10'),('C','compact_sensitivity'),('P','parameter_subset')]
                  if row[key]=='True')+('G' if grid else '')+('H' if row['host'] else '')
    return ' & '.join(cols+[flags or '---'])+r' \\'


def appendix(tmp):
    catalog=rows(OUT/'DR11_candidates.csv')
    tex=HEAD
    for i in range(0,110,22):
        if i:tex+=r'\clearpage'+'\n'
        tex+=r'\noindent\textbf{Table A1.} Photometric stellar-system candidates in DR11'+(' (continued)' if i else '')
        tex+=rf'\hfill {i//22+1} of 5'+COLS
        tex+='\n'.join(texrow(r) for r in catalog[i:i+22])+'\n'+FOOT
    p=OUT/'tables/Table_A1.tex'
    p.write_text(tex+r'\end{document}'+'\n')
    subprocess.run(['tectonic','-X','compile','--only-cached','--keep-logs','-o',str(tmp),str(p)],check=True)
    pdf=PdfReader(tmp/'Table_A1.pdf')
    expected=[r['name'] for r in catalog]
    assert len(pdf.pages)==5,len(pdf.pages)
    for j,page in enumerate(pdf.pages):
        s=page.extract_text()
        ids=re.findall(r'DR11-\d\d\d',s)
        assert ids[:22]==expected[22*j:22*(j+1)],ids[:22]
    return pdf


def combine(tmp,append,count=7):
    writer=PdfWriter()
    for bold in (False,True):
        path=findfont(FontProperties(family='DejaVu Sans',weight='bold' if bold else 'normal'))
        pdfmetrics.registerFont(TTFont('DVB' if bold else 'DV',path))
    caps=(OUT/'figures/CAPTIONS.md').read_text().strip().split('\n\n')
    plates=sorted((OUT/'figures').glob('*.pdf'))
    assert len(caps)==len(plates)==count
    for j,(f,cap) in enumerate(zip(plates,caps),1):
        title,body=cap.split('\n',1)
        buf=BytesIO()
        c=Canvas(buf,pagesize=letter)
        width=178*mm
        x=(letter[0]-width)/2
        page=PdfReader(f).pages[0]
        assert abs(float(page.mediabox.width)-width)<.05
        bottom=letter[1]-51-float(page.mediabox.height)
        c.setFont('DVB',10)
        c.drawString(x,bottom-22,title[3:])
        p=Paragraph(body,ParagraphStyle('cap',fontName='DV',fontSize=9,leading=13))
        h=p.wrap(width,450)[1]
        assert bottom-h-33>37
        p.drawOn(c,x,bottom-h-33)
        c.setFont('DV',8)
        c.drawRightString(x+width,24,f'{j}')
        c.save()
        result=writer.add_page(PdfReader(buf).pages[0])
        result.merge_transformed_page(page,Transformation().translate(x,bottom))
        writer.add_outline_item(title[3:],j-1)
    for page in append.pages:writer.add_page(page)
    writer.add_outline_item('Table A1. DR11 candidates',count)
    writer.add_metadata({'/Title':'DR11 | Stellar populations and Galactic tides'})
    writer.write(OUT/'DR11_physics_figures.pdf')


if __name__=='__main__':
    tmp=Path(sys.argv[1])
    pdf=appendix(tmp)
    if len(sys.argv)==2:combine(tmp,pdf)
