"""Assemble the private author package. Publish only aggregate checks and population support."""
import hashlib
from importlib.metadata import version
import shutil
from pathlib import Path
import subprocess
import sys
import zipfile
import numpy as np
from PIL import Image
from pypdf import PdfReader
from scripts.v22_author import accounting, read, rows, table, write, digest
from scripts.v24_population import OUT, DATA, BASE, PROV
from scripts.v25_budget import NEW, B, CASES, MODELS, FORCES, REPS, SEEDS, IFMR

ARCHIVE='DR11_stellar_mass_budget_20261213.zip'
INPUT=OUT/'DR11_population_physics_20261212.zip'
SOURCE='c0e2c41c8daddd74b779403749a7b40b3d15d7ce16bea1b362878ade37e7b7d9'
PUB=Path('results/v14/stellar_mass_budget_20261213')
TRACE=NEW/'provenance'


def cases():
    modes=rows(B/'case_evidence.csv')
    data={(t['name'],t['weight'],t['force']):t for t in rows(B/'scenarios.csv')}
    reasons={s.split(' | ')[0]:s.split(' | ')[1] for s in (NEW/'RESULTS.md').read_text().splitlines()
             if s.startswith('DR11-') and ' | ' in s}
    parent={t['name']:t for t in rows(PROV/'parent_136.csv')}
    records=[]
    for n in CASES:
        p=parent[n]
        allm=[t for t in modes if t['name']==n]
        e=next(t for t in allm if t['mode']==p['adopted_mode'])
        rec=dict(name=n,source='data/budget/case_evidence.csv + provenance/parent_136.csv',
                 solutions_mode_kpc_raw_weight=' | '.join('/'.join(t[k] for k in ('mode','distance','mass')) for t in allm))
        rec.update({k:p[k] for k in 'adopted_mode host nearest_isophote core_coverage image_fraction suspect_fraction limitations short_note'.split()})
        rec.update({k:e[k] for k in ('score_grid LR clean_LR on clean_on predicted pred_error flat outer controls median '
                                    'highest amp amp_err star_excess ext_excess ext_noise').split()})
        rec['interpretation']=reasons[n]
        for f in FORCES:
            a=data[n,'mixture',f]
            for k in ['required','residual_all_inside']+(['live_h','delta','mass_WD','mass_NS','mass_BH','mass_all'] if f=='circular' else []):
                for suf in ('_16','','_84'):rec[f+'_'+k+suf]=a[k+suf]
            for m in MODELS:rec[f+'_p_'+m]=a['p_'+m]
        records.append(rec)
    table(B/'cases.csv',records)


def check(tmp):
    assert digest(INPUT)==SOURCE
    with zipfile.ZipFile(INPUT) as z:
        for k in z.namelist():
            if k.startswith(('data/','tables/','figures/')) or k in ('DR11_candidates.csv','DR11_physics_figures.pdf','provenance/parent_136.csv'):
                assert hashlib.sha256(z.read(k)).hexdigest()==digest(OUT/k)
    src=rows(OUT/'DR11_candidates.csv')
    new=rows(NEW/'DR11_candidates.csv')
    assert len(new)==len(src)==110
    assert len(src[0])==186 and list(new[0])[:186]==list(src[0])
    for a,b in zip(src,new):
        assert all(a[k]==b[k] for k in a)
        assert np.isclose(float(b['mix_circ_p_living']),float(a['mixture_p_Rrho_gt1']))
    ids=[a['name'] for a in src]
    pp=rows(PROV/'parent_136.csv')
    assert [p['name'] for p in pp if p['paper_inclusion']=='True']==ids
    assert len({p['name'] for p in pp})==136
    for p in pp:
        if p['name'] not in ids:continue
        b=max(float(p[k]) for k in ['pred','flat','outer','background_median'] if p[k])
        assert float(p['native_grid_before_removal'])>0 and float(p['stellar_excess'])>0
        assert float(p['profile_amp'])>float(p['profile_error'])>0
        assert float(p['stress_on'])>b+np.hypot(float(p['pred_error']),np.sqrt(b))
    known=rows(OUT/'tables/known_recovery.csv')
    assert len(known)==88 and sum(int(p['position_only']) for p in known)==54
    assert sum(int(p['position_and_distance']) for p in known)==44
    plates=sorted((NEW/'figures').glob('*.pdf'))
    assert len(plates)==8
    for i,path in enumerate(plates,1):
        p=PdfReader(path).pages[0]
        if i not in (4,8):
            for f in [path,path.with_suffix('.png')]:assert digest(f)==digest(OUT/'figures'/f.name)
        assert abs(float(p.mediabox.width)*25.4/72-178)<.01
        if i==8:assert abs(float(p.mediabox.height)*25.4/72-108)<.01
        for font in p['/Resources']['/Font'].get_object().values():
            desc=font.get_object()
            if '/DescendantFonts' in desc:desc=desc['/DescendantFonts'][0].get_object()
            assert '/FontFile2' in desc['/FontDescriptor']
        with Image.open(path.with_suffix('.png')) as im:
            assert abs(im.info['dpi'][0]-300)<1 and im.width>=2100
            im.verify()
    pdf=PdfReader(NEW/'DR11_physics_figures.pdf')
    assert len(pdf.pages)==13
    old=PdfReader(OUT/'DR11_physics_figures.pdf')
    for i,page in enumerate(pdf.pages):
        s=page.extract_text()
        if i<8:assert f'Figure {i+1}.' in s
        else:
            assert s==old.pages[i-1].extract_text()
            assert all(n in s for n in ids[(i-8)*22:(i-7)*22])
        with Image.open(tmp/f'book-{i+1:02}.png') as im:assert im.convert('L').getextrema()[0]<100
    assert 'Confirmed literature galaxies' in pdf.pages[3].extract_text()
    assert all(n in pdf.pages[7].extract_text() for n in CASES)
    print('PASS',len(new[0]),len(pdf.pages))


def seal(tmp):
    assert not (NEW/ARCHIVE).exists()
    check(tmp)
    cases()
    TRACE.mkdir(exist_ok=True)
    revision=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()
    paths=[p for p in Path('scripts').glob('v2[45]_*.py')]+[Path('scripts/v23_figures.py')]
    (TRACE/'code').mkdir(exist_ok=True)
    for p in paths:
        assert subprocess.check_output(['git','show',revision+':'+str(p)])==p.read_bytes()
        shutil.copy(p,TRACE/'code')
    for k in ['data','tables']:shutil.copytree(OUT/k,NEW/k,dirs_exist_ok=True)
    for k in ['input_methods.json','parent_136.csv','mask.json']:shutil.copy(PROV/k,TRACE)
    shutil.copy(OUT/'RESULTS.md',TRACE/'prior_population_notes.md')
    for k in ['seed_check.csv','tensor.npz','tensor.json']:shutil.copy(tmp/k,B)
    for p in tmp.glob('*.dat.npz'):shutil.copy(p,B)
    shutil.copytree(tmp/'norm',B/'norm',dirs_exist_ok=True)
    assert len(list((B/'norm').glob('*.npz')))==110
    shutil.copy(tmp/'accounting.txt',TRACE)
    jobs=accounting(tmp/'accounting.txt','ls25-')
    assert len(jobs)==2 and all(t['state']=='COMPLETED' for t in jobs)
    table(TRACE/'cost.csv',jobs)
    runtime={}
    for k in ('mc','catalog','tensor','summ','plates'):
        lines=(tmp/(k+'.log')).read_text().splitlines()
        runtime[k]=dict(elapsed_s=float(next(s.split()[0] for s in lines if ' real ' in s)),
                        rss_bytes=int(next(s.split()[0] for s in lines if 'maximum resident' in s)))
    checks=rows(B/'seed_check.csv')
    delta=max(float(r['abs_diff']) for r in checks)
    assert delta<.02 and digest(tmp/'ifmr.py')==IFMR
    old=read(PROV/'release.json')
    record=dict(code=revision,release_input='225962ba683d442d53915c7e2eb2ff0078dec7c7',
                computation_input=old['code'],measurement_input=old['measurement_input'],archive_input_sha256=SOURCE,
                parent_sha256=digest(PROV/'parent_136.csv'),joint_sha256=digest(DATA/'joint.npz'),
                prior_catalog_sha256=digest(OUT/'DR11_candidates.csv'),prior_mode_evidence_sha256=digest(BASE/'support/modes.csv'),
                python=sys.version,packages={k:version(k) for k in [*old['packages'],'galpy']},
                local_single_worker=runtime,slurm=jobs,node_hours=sum(t['node_hours'] for t in jobs),
                cases=CASES,models=MODELS,forces=FORCES,seeds=SEEDS,reps_per_row=REPS,
                imf='Chabrier 2001 Table 1 IMF2. log10 mean -1, sigma .627, live W=sum clipped gradient, upper limit 100 Msun',
                imf_source='https://arxiv.org/abs/astro-ph/0107018',templates=rows(B/'templates.csv'),
                ifmr='https://github.com/astropy/SPISEA/blob/8c0da04e6797173bb77b5e99e74b0ac8fce0b0b9/spisea/ifmr.py',
                ifmr_sha256=IFMR,ifmr_model='IFMR_Spera15, Kalirai below 7. Fixed Z. See RESULTS.md',
                potential='https://github.com/jobovy/galpy/blob/47f049f392c54b0df0efb8b5873a5503a6ebae21/galpy/potential/McMillan17.py',
                tests=dict(max_probability_change=delta,tensor=read(tmp/'tensor.json'),old_columns=186,
                           rows=46272,retained=110,figures=8,appendix_pages=5,rendered=13))
    write(TRACE/'release.json',record)
    sums=TRACE/'SHA256SUMS'
    files=[p for p in sorted(NEW.rglob('*')) if p.is_file() and not p.name.startswith('.') and p!=sums]
    assert not any(p.is_symlink() or p.suffix in ('.partial','.pyc','.zip') for p in files)
    sums.write_text(''.join(f'{digest(p)}  {p.relative_to(NEW)}\n' for p in files))
    target=NEW/ARCHIVE
    temp=target.with_suffix('.partial')
    with zipfile.ZipFile(temp,'x',zipfile.ZIP_DEFLATED) as z:
        for p in files+[sums]:z.write(p,p.relative_to(NEW))
    with zipfile.ZipFile(temp) as z:
        assert z.testzip() is None and len(z.namelist())==len(files)+1
        for p in files+[sums]:assert hashlib.sha256(z.read(str(p.relative_to(NEW)))).hexdigest()==digest(p)
    temp.replace(target)
    PUB.mkdir(exist_ok=True,parents=True)
    for p in [TRACE/'cost.csv',B/'population.csv']:shutil.copy(p,PUB)
    summary={k:record[k] for k in ['code','release_input','archive_input_sha256','node_hours','tests']}
    summary.update(archive=ARCHIVE,files=len(files)+1,bytes=target.stat().st_size,sha256=digest(target))
    write(PUB/'delivery.json',summary)
    print(summary)


if __name__=='__main__':
    (check if sys.argv[-1]=='check' else seal)(Path(sys.argv[1]))
