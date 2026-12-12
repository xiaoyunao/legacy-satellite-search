"""Validate a staged handoff, link to its immutable pixels and package it locally."""
import csv, json, hashlib, sys, re, zipfile, shutil
from pathlib import Path
from collections import Counter
import numpy as np
from PIL import Image

def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):return json.loads(p.read_text())
def rows(p):
    with p.open() as f:return list(csv.DictReader(f))
def write(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
def table(p,x):
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=x[0],lineterminator='\n')
        w.writeheader();w.writerows(x)

def accounting(p, prefix='ls22-'):
    tasks=list(csv.reader(p.open(),delimiter='|'))
    jobs=[]
    for job,name,elapsed,tres,state,cpu,ram,limit,allocated,qos in tasks:
        if not (job.isnumeric() and name.startswith(prefix)):continue
        billing=int(dict(k.split('=') for k in tres.split(',') if '=' in k).get('billing',0))
        rss=[int(r[6][:-1]) for r in tasks if r[0].startswith(job+'.') and r[6].endswith('K')]
        assert state not in ['PENDING','RUNNING'] and (billing or elapsed=='0')
        jobs.append(dict(job_id=job,name=name,state=state.split()[0],elapsed_seconds=elapsed,qos=qos,total_cpu=cpu,
            billing=billing,allocated_cpus=allocated,peak_step_KiB=max(rss) if rss else None,
            node_hours=round(int(elapsed)*billing/921600,9)))
    assert jobs and len({r['job_id'] for r in jobs})==len(jobs)
    return jobs

def diagnostics(base,tmp):
    # Stellar and extended excesses are on very different count scales.
    # Compare the two on/off measurements with their own sampling uncertainty.
    results=[];fields=Counter();n=0
    for r in rows(base/'DR11_candidates.csv'):
        name=r['name'];path=tmp/'evidence'/name
        d=read(path/'evidence.json');q=read(path/'qa.json')
        t=d['state']['native'];m=d['measurements'][0]
        y=m['counts'];alpha=y['area_on']/y['area_off']
        item=dict(name=name,field=r['field_sha256'],limit_g=t[0]['limits'][0],limit_r=t[0]['limits'][1])
        for key in ('star','extended'):
            a=y[key];item[key+'_on']=a['on'];item[key+'_off']=a['off']
            item[key+'_excess']=a['excess']
            item[key+'_count_noise']=np.sqrt(a['on']+alpha**2*a['off'])
        with np.load(path/'members.npz') as z:
            assert np.isclose(z['p0'].sum(),float(r['sum_p']))
            assert np.allclose(np.percentile(z['draws0'][:,4],[16,50,84]),[float(r[v]) for v in ('MV_lo','MV','MV_hi')])
            fitids={tuple(v) for v in z['ids']}
            assert len(set(map(tuple,z['core0'])))==int(r['on'])
            sources=rows(path/'contributors.csv')
            assert len(sources)==q['n']
            assert all(tuple(int(row[k]) for k in ['release','brickid','objid']) in fitids for row in sources)
            n+=q['n']
        for pic in path.glob('*.png'):
            with Image.open(pic) as img:img.verify()
        for v in d['measurements']:
            c=v['controls'];pos=np.asarray([c['target']['xy']]+[u['xy'] for u in c['apertures']])
            if len(pos)>1:
                dd=np.linalg.norm(pos[:,None]-pos,axis=-1);np.fill_diagonal(dd,np.inf)
                assert dd.min()+1.e-6>=2.1*1.5*t[d['measurements'].index(v)]['rh_arcmin']
        item.update(dm_outside_search=not 16.5<=float(r['profile_dm'])<=20.75,selected=r['paper_inclusion'],
                    transfer_bright_shift_mag=read(base/'summary.json')['bright_shift'] if r['compact_sensitivity']=='True' else None)
        results.append(item)
    assert n==9768
    table(base/'support/contrasts.csv',results)
    summary=read(base/'summary.json')
    assert [v for v in rows(base/'DR11_candidates.csv') if v['paper_inclusion']=='True']==rows(base/'paper_candidates.csv')
    assert summary['ref']==5 and len(results)==136
    assert len(rows(base/'figures/size_light.csv'))==sum(int(r['mode_count']) for r in rows(base/'paper_candidates.csv'))
    with np.load(base/'figures/observed_light.npz') as z:
        assert list(z['names'])==[r['name'] for r in rows(base/'paper_candidates.csv')]
        assert (z['histograms'][0].sum(1)==(z['samples']<37.49).sum(0)).all()
    return n

def package(tmp,dest):
    base=tmp/'pack';support=base/'support'
    receipt=read(tmp/'receipt.json')
    files={str(f.relative_to(base)):f for f in base.rglob('*') if f.is_file() and not f.name.startswith('.')}
    for row in rows(base/'DR11_candidates.csv'):
        for f in (tmp/'evidence'/row['name']).iterdir():
            if f.is_file():files[str(f.relative_to(tmp))]=f
    files['DR11_candidates.pdf']=dest/'DR11_candidates.pdf'
    for path,h in receipt['delivery'].items():
        assert digest(files[path.removeprefix('delivery/')])==h,path
    for path,h in read(support/'code_sha256.json').items():assert digest(Path(path))==h,path
    diagnostics(base,tmp)
    jobs=accounting(tmp/'accounting.txt');table(support/'cost.csv',jobs)
    write(support/'archive.json',{k:v for k,v in receipt.items() if k!='delivery'})
    for f in [support/'archive.json',support/'cost.csv',support/'contrasts.csv']:
        files[str(f.relative_to(base))]=f
    for name in ['DR11_candidates.csv','paper_candidates.csv','READ_ME.md','summary.json']:
        shutil.copy2(base/name,dest/name)
    for f in (base/'figures').glob('*.pdf'):
        (dest/'figures').mkdir(exist_ok=True)
        shutil.copy2(f,dest/'figures'/f.name)
    archive=dest/'DR11_fixed_sample_closeout_20261212.zip'
    hashes={k:digest(f) for k,f in files.items()}
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=4) as z:
        for k,p in sorted(files.items()):z.write(p,k)
        z.writestr('checksums.json',json.dumps(hashes,indent=2))
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None and len(z.namelist())==len(hashes)+1
    write(dest/'integrity.json',dict(sha256=digest(archive),pdf=hashes['DR11_candidates.pdf'],csv=hashes['DR11_candidates.csv'],
         paper=hashes['paper_candidates.csv'],archive_bytes=archive.stat().st_size,files=len(files)+1,node_hours=sum(v['node_hours'] for v in jobs)))
    print((dest/'integrity.json').read_text())
if __name__=='__main__':package(*map(Path,sys.argv[1:3]))
