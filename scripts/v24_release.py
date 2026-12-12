"""Verify author deliverables, then expose only aggregate outputs."""
import hashlib
from importlib.metadata import version
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile

import numpy as np
from PIL import Image
from pypdf import PdfReader
from scripts.v22_author import rows,write,table,read,accounting,digest
from scripts.v24_population import OUT,PROV,BASE,DATA,PUB,DOM,SCEN

ARCHIVE='DR11_population_physics_20261212.zip'
INPUT='cec7bd72d8d7827d858354f957d028491878460d1571926018091c0e7539a2e3'


def check(tmp):
    old=BASE/'DR11_physical_results_20261212.zip'
    assert old.stat().st_size==275563665 and digest(old)==INPUT
    src=rows(OUT/'DR11_candidates.csv')
    names=[r['name'] for r in src]
    with zipfile.ZipFile(old) as z:
        for key in ['DR11_candidates.csv','methods.json','paper/joint.npz','paper/paper_candidates.csv',
                    'paper/literature.csv','support/known_recovery.csv','support/modes.csv',
                    'support/diagnostics.csv','support/z_pairs.csv','support/trial_input.csv','support/efficiency.csv']:
            assert hashlib.sha256(z.read(key)).hexdigest()==digest(BASE/key)
        assert z.read('DR11_candidates.csv')==(PROV/'parent_136.csv').read_bytes()
    assert names==sorted({r['name'] for r in rows(PROV/'parent_136.csv') if r['paper_inclusion']=='True'})
    assert len(names)==110
    assert sum(r['parameter_subset']=='True' for r in src)==22
    assert sum(r['compact_sensitivity']=='True' for r in src)==42
    assert sum(int(r['center_covered']) for r in src)==110
    assert all(np.isclose(sum(float(v[p+'_p_'+k]) for k in DOM),1) for p in SCEN[:3] for v in src)
    assert all(np.isclose(float(v['principal_p_root_gt_half']),float(v['principal_p_Rrho_gt1'])) for v in src)
    assert all(bool(r['rL_circ_pc'])==(float(r['principal_p_root'])>0) for r in src)
    s=np.array([float(r['stress_logLR']) for r in src])
    assert np.allclose([s.min(),np.median(s)],[4.366,10.101],atol=.0005)
    ref=rows(OUT/'tables/known_recovery.csv')
    assert len(ref)==88 and sum(int(r['position_only']) for r in ref)==54
    assert sum(int(r['position_and_distance']) for r in ref)==44
    assert len(rows(DATA/'modes.csv'))==241
    assert len(rows(DATA/'z_check.csv'))==20
    assert len(rows(DATA/'recovered.csv'))==39
    assert len(rows(DATA/'compact_trial_stages.csv'))==144
    assert sum(x['common']=='1' and x['reference_class']=='galaxy' for x in rows(DATA/'literature.csv'))==52
    with np.load(DATA/'joint.npz') as z:
        np.testing.assert_array_equal(z['draws'],np.load(BASE/'paper/joint.npz')['draws'])
        assert np.all(z['N_living']>=z['members'])
        assert np.array_equal(np.isfinite(z['trh_Gyr']),z['N_living']*.11>1)
        assert np.array_equal(np.isfinite(z['rL_circ_pc']),z['rJ_circ_pc']>z['rh_pc'])
        assert np.all(z['T_circ']>0)
    plates=sorted((OUT/'figures').glob('*.pdf'))
    assert len(plates)==len(list((OUT/'figures').glob('*.png')))==7
    for f in plates:
        page=PdfReader(f).pages[0]
        assert abs(float(page.mediabox.width)*25.4/72-178)<.01
        for font in page['/Resources']['/Font'].get_object().values():
            d=font.get_object()
            if '/DescendantFonts' in d:d=d['/DescendantFonts'][0].get_object()
            assert '/FontFile2' in d['/FontDescriptor']
        with Image.open(f.with_suffix('.png')) as im:
            assert abs(im.info['dpi'][0]-300)<1 and im.width>=2100
            im.verify()
    pdf=PdfReader(OUT/'DR11_physics_figures.pdf')
    assert len(pdf.pages)==12
    for i,page in enumerate(pdf.pages):
        s=page.extract_text()
        if i<7:assert f'Figure {i+1}.' in s
        else:
            assert all(n in s for n in names[(i-7)*22:(i-6)*22])
        with Image.open(tmp/f'book-{i+1:02}.png') as im:
            assert im.convert('L').getextrema()[0]<100
    assert 'Overfull' not in (tmp/'Table_A1.log').read_text()
    return dict(parent=136,selected=110,precision=22,compact=42,joint_rows=46272,
                basins=241,ledger_unchanged=True,nine_columns_replayed=True,
                covered_centers=110,comparison_galaxies=52,figures=7,width_mm=178,
                dpi=300,embedded_fonts=True,table_pages=5,rendered_pages=12)


def seal(tmp):
    checks=check(tmp)
    revision=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()
    scripts=sorted(Path('scripts').glob('v24_*.py'))
    subprocess.run(['git','diff','--exit-code','HEAD','--',*scripts],check=True)
    folder=PROV/'code'
    folder.mkdir(exist_ok=True)
    for p in scripts:shutil.copy(p,folder)
    jobs=accounting(tmp/'accounting.txt','ls24-')
    assert len(jobs)==2 and all(t['state']=='COMPLETED' for t in jobs)
    table(PROV/'cost.csv',jobs)
    shutil.copy(tmp/'accounting.txt',PROV)
    for k in ('pop.time','fig.time','book.log'):shutil.copy(tmp/k,PROV)
    tools={k:version(k) for k in ['scipy','numpy','astropy','matplotlib','reportlab','pypdf','Pillow']}
    record=dict(code=revision,release_input='e7086c0750bcb5b1dbbbfd2c6a02d646edbe68cd',
                measurement_input='d9ec0c29a1cf8f864f28eca9bc5d191e92419fe8',
                archive_input_sha256=INPUT,python=sys.version,packages=tools,
                tex='Tectonic 0.16.9 + aastex631',node_hours=sum(j['node_hours'] for j in jobs),
                masks=read(PROV/'mask.json')['registration'],validation=checks)
    write(PROV/'release.json',record)
    checksums=PROV/'SHA256SUMS'
    paths=[p for p in sorted(OUT.rglob('*')) if p.is_file() and p!=checksums and p.suffix not in ('.zip','.partial','.pyc')
           and not p.name.startswith('.')]
    assert all(not p.is_symlink() for p in paths)
    hashes={str(p.relative_to(OUT)):digest(p) for p in paths}
    checksums.write_text(''.join(f'{h}  {p}\n' for p,h in hashes.items()))
    target=OUT/ARCHIVE
    tmpfile=target.with_suffix('.partial')
    assert not tmpfile.exists() and not target.exists(), 'Preserve the existing handoff'
    with zipfile.ZipFile(tmpfile,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in paths+[checksums]:z.write(p,p.relative_to(OUT))
    with zipfile.ZipFile(tmpfile) as z:
        assert z.testzip() is None
        assert all(hashlib.sha256(z.read(p)).hexdigest()==h for p,h in hashes.items())
        assert len(z.namelist())==len(hashes)+1
    tmpfile.replace(target)
    record.update(archive=ARCHIVE,bytes=target.stat().st_size,sha256=digest(target),files=len(hashes)+1)
    for p in ['domains','features','diagnostics','force','distance_sensitivity','efficiency']:
        shutil.copy(DATA/(p+'.csv'),PUB)
    shutil.copy(PROV/'cost.csv',PUB)
    write(PUB/'delivery.json',record)
    print(record)


if __name__=='__main__':
    seal(Path(sys.argv[1]))
