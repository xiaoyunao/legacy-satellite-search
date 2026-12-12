"""Bind the approved dual-scale pages to the frozen right-ascension order."""
from pathlib import Path
import csv, json, sys
from matplotlib.font_manager import findfont
from scripts.v14_double_pdf import make_pdf, verify_pdf, sha

def main(out):
    rows=list(csv.DictReader((out/'measurements_checkpoint.csv').open()))
    pages=[]
    for i,row in enumerate(rows,1):
        name=row['name']
        assert name==f'DR11-{i:03d}'
        pages.append(dict(label=name,parameter_line=f"Adopted center (ICRS)   {float(row['ra_deg']):.5f}°, {float(row['dec_deg']):+.5f}°   |   Native DR11 photometric membership",
            images=[dict(path=str(out/'package/atlas'/f'{name}-{s}.png')) for s in ('wide','core')]))
    dest=out/'delivery';dest.mkdir(exist_ok=True)
    pdf=dest/'DR11_candidates.pdf';make_pdf(pdf,pages,Path(findfont('DejaVu Sans')),subject='DR11 reviewed stellar concentrations')
    verify_pdf(pdf,pages)
    (dest/'atlas_qa.json').write_text(json.dumps(dict(pages=len(pages),ordered_names=[r['name'] for r in rows],sha256=sha(pdf),images_matched=2*len(rows))))
if __name__=='__main__':main(Path(sys.argv[1]))
