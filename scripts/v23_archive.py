"""Cross-check the private author files. Ship no data to the remote code repository."""
from collections import Counter
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import hashlib,json,shutil,subprocess,sys
import numpy as np
from pypdf import PdfReader,PdfWriter
from scripts.v22_author import digest,read,write,rows,table
from scripts.v23_figures import curve

SOURCE='b760f7a098b099ec9fa1176edbcde1f92e7125c86b8e1455e0b6bb2034c48dc4'
PARENT='1823858a04117c905e6b732fbe6041156fbf7b7f'


def verify(base,out,pub):
    old=out.parent/'fixed_sample_closeout_20261212'
    assert digest(old/'DR11_fixed_sample_closeout_20261212.zip')==SOURCE
    support=out/'support'
    for key,h in read(base/'checksums.json').items():
        f=base/key
        if f.is_file():assert digest(f)==h,key
    for name in ['history.json','reference_fields.csv','area.csv','cuts.csv','archive.json','controls.csv']:
        shutil.copyfile(base/'support'/name,support/name)
    for name in ['known_recovery.csv','radial.csv']:
        shutil.copyfile(base/name,support/name)
    for name in ['trial_input.csv','efficiency.csv']:
        shutil.copyfile(base/'figures'/name,support/name)
    for name in ['cost.csv','counts.json','range.json']:shutil.copyfile(pub/name,support/name)
    shutil.copyfile(base/'panels/axes.json',support/'axes.json')
    labels=out.parent/'post_review_analysis_20261210/labels/authorized.csv'
    auth=rows(labels)
    assert len(auth)==48 and all(r['assessment']=='1' for r in auth)
    assert set(r['number'] for r in auth)==set(r['number'] for r in rows(out.parent/'dr11-candidate-catalog-v1/remaining_assessment.csv'))
    hist=Path('results/v14')
    baseline=read(hist/'science_v1_20261209/baseline/manifest.json')
    assert baseline['fields']==[6891,6861,30,174] and baseline['qualified_records']==10356
    assert read(hist/'confirmation_20261211/summary.json')['objects']==139
    prior=(hist/'candidate_completion_20261212/SCIENCE.md').read_text()
    assert all(k in prior for k in ['Draco III','Muñoz 1','UNIONS 2'])
    known=[v for v in rows(base/'known_recovery.csv') if v['eligibility']=='eligible']
    assert len(known)==88 and sum(int(v['position_and_distance']) for v in known)==44
    assert sum(int(v['position_only']) for v in known)==54
    area=rows(support/'area.csv')
    assert [sum(float(r[k])>0 for r in area) for k in ('off_extra','pad_extra','fit_extra')]==[5,28,0]
    axes=read(support/'axes.json')
    master=rows(out/'DR11_candidates.csv')
    assert len(axes)==len(master)==136 and all(min(q['east_deg'],q['north_deg'],q['up'],q['left'])>0 for q in axes)
    assert rows(out/'paper/paper_candidates.csv')==[r for r in master if r['paper_inclusion']=='True']
    assert read(support/'atlas.json')['sha256']==digest(out/'DR11_candidates.pdf')
    joint=np.load(out/'paper/joint.npz')
    assert list(joint['names'])==[r['name'] for r in master if r['paper_inclusion']=='True']
    ix={n:i for i,n in enumerate(joint['names'])}
    joint=joint['draws']
    count=0;branches=0;maximum=0.;mode_count=0
    exclusions=[];pair=[]
    for v,orig in zip(master,rows(base/'DR11_candidates.csv'),strict=True):
        name=v['name'];e=out/'evidence'/name
        assert [v[k] for k in ('name','assessment','field_sha256','posterior_sha256','locus_sha256')]==[orig[k] for k in ('name','assessment','field_sha256','posterior_sha256','locus_sha256')]
        d=read(e/'evidence.json')
        idx=int(v['adopted_mode'])
        with np.load(e/'members.npz') as m,np.load(e/'loci.npz') as loci,np.load(e/'cached.npz') as cache:
            ids={tuple(k):i for i,k in enumerate(m['ids'])}
            assert len(ids)==len(m['ids'])
            core=set(map(tuple,m['core'+str(idx)]));p=m['p'+str(idx)]
            assert len(core)==int(v['on'])==read(e/'qa.json')['measured']
            if name in ('DR11-021','DR11-022'):pair.append((core,dict(zip(ids,p))))
            for star in rows(e/'contributors.csv'):
                k=tuple(int(star[h]) for h in ('release','brickid','objid'))
                assert np.isclose(float(star['p']),p[ids[k]]) and (k in core)==(star['core']=='True')
                count+=1
            for k in [str(i) for i in range(10) if 'segments'+str(i) in loci]:
                assert str(cache['mass'+k])=='M_act'
                edges=json.loads(str(loci['segments'+k]))
                assert set(edges['rgb_hb_handoffs'])<=set(edges['native_starts'])
                for seg in curve(loci,dict(template=int(k),dm=0.)):
                    maximum=max(maximum,float(np.linalg.norm(np.diff(seg,axis=0),axis=1).max(initial=0)))
                    branches+=1
            for j,t in enumerate(d['state']['native']):
                mode_count+=1
                if name in ix:
                    part=joint[(joint[:,0]==ix[name])&(joint[:,1]==j)]
                    assert np.array_equal(part[:,5:],m['draws'+str(j)])
                    assert np.isclose(part[:,3].sum(),d['interpretation']['weights'][j])
                op=cache['p'][j];obs=m['observed'];g=10**(-.4*(obs[:,2]-20.))
                for key,why in d['excluded']:
                    if tuple(key) not in ids:continue
                    h=ids[tuple(key)]
                    assert m['p'+str(j)][h]==0
                    exclusions.append(dict(name=name,mode=j,uid='-'.join(map(str,key)),cause=why,p_before=op[h],
                        marginal=cache['marginal'][h],p_flux_share=op[h]*g[h]/max(1e-30,op@g),g0=obs[h,2],r0=obs[h,3]))
    assert count==9768 and mode_count==310 and maximum<.01501
    table(support/'excluded.csv',exclusions)
    (x,p),(y,q)=pair
    assert not x&y and len(p.keys()&q.keys())==10 and max(min(p[k],q[k]) for k in p.keys()&q.keys())<.1
    for pdf in (out/'paper').glob('*.pdf'):
        page=PdfReader(pdf).pages[0]
        assert abs(float(page.mediabox.width)*25.4/72-178)<.01
        for font in page['/Resources']['/Font'].values():
            ref=font.get_object()
            assert ref['/Subtype']=='/Type0' and '/FontFile2' in ref['/DescendantFonts'][0].get_object()['/FontDescriptor']
    stats=dict(positions=len(master),n_paper=len(ix),modes=mode_count,contributors=count,segments=branches,max_locus_step=maximum,
        wcs_offsets=len(axes),prior_labels=195,final_keep=len(auth),literature_associations=3,comparisons=5,
        paper_pdf=5,atlas_pages=172,baseline=baseline['tag'],tag_area=baseline['qualified_union_deg2'])
    write(pub/'validation.json',stats)
    print(stats)


def pack(base,out,pub):
    git=lambda *args:subprocess.check_output(['git',*args],text=True).strip()
    revision=git('log','-1','--format=%H','--','scripts/v23_archive.py','scripts/v23_*.py','scripts/v22_*.py','scripts/v20_native.py')
    code=list(Path('scripts').glob('v23_*.py'))+list(Path('scripts').glob('v22_*.py'))+[Path('scripts/v20_native.py')]
    assert not git('status','--porcelain','--',*map(str,code))
    methods=read(base/'methods.json')
    methods.update(version='DR11 physical results 20261212',parent=PARENT,code_revision=revision,prior_author_zip_sha256=SOURCE,
        input_sha256={str(p.relative_to(base)):digest(p) for p in [base/'DR11_candidates.csv',base/'legacy.csv',base/'checksums.json',base/'radial.csv']},
        code_sha256={str(p):digest(p) for p in sorted(code)},evidence='support/modes.csv and support/diagnostics.csv',
        prior_archive='support/archive.json describes the previous private images and maps',
        conditioning='support/MEASUREMENTS.md',plotted_data='paper/CAPTIONS.md')
    methods['light']['histogram']='8192 realizations, seed 2912. See paper/distributions.csv for draw losses and paper/joint.npz for exact weights.'
    write(out/'methods.json',methods)
    for f in ['AUTHOR_README.md','support/MEASUREMENTS.md','paper/CAPTIONS.md']:assert (out/f).is_file()
    files=sorted(p for p in out.rglob('*') if p.is_file() and p.suffix!='.zip' and p.name not in ['.DS_Store','checksums.json'])
    hashes={p.relative_to(out).as_posix():digest(p) for p in files}
    write(out/'checksums.json',hashes)
    files.append(out/'checksums.json')
    zpath=out/'DR11_physical_results_20261212.zip'
    with ZipFile(zpath,'w',compression=ZIP_DEFLATED,compresslevel=5) as z:
        for f in files:z.write(f,f.relative_to(out).as_posix())
    with ZipFile(zpath) as z:
        assert z.testzip() is None
        for f,h in hashes.items():
            with z.open(f) as src:assert hashlib.file_digest(src,'sha256').hexdigest()==h
    excerpt=PdfWriter()
    excerpt.append(out/'DR11_candidates.pdf',pages=(136,172),import_outline=False)
    excerpt.write(base/'appendix.pdf')
    small=out/'DR11_transfer_subset.zip'
    with ZipFile(small,'w',compression=ZIP_DEFLATED) as z:
        for key in ['DR11_candidates.csv','AUTHOR_README.md','support/MEASUREMENTS.md']:z.write(out/key,key)
        z.write(base/'appendix.pdf','appendix.pdf')
    with ZipFile(small) as z:assert z.testzip() is None
    delivery=dict(revision=revision,parent=PARENT,input=SOURCE,files=len(files),products={p.name:dict(bytes=p.stat().st_size,sha256=digest(p))
        for p in (out/'DR11_candidates.csv',out/'DR11_candidates.pdf',zpath,small,out/'checksums.json')})
    write(pub/'delivery.json',delivery)
    print(delivery)


if __name__=='__main__':
    (pack if sys.argv[1]=='pack' else verify)(*map(Path,sys.argv[2:]))
