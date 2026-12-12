"""Release verification. Hash the private numerical archive and its linked parent inputs."""
import hashlib,sys,shutil,json
from pathlib import Path
import numpy as np
from scripts.v20_selection import read as rows,save as csv
from scripts.v22_audit import save,keys
from scripts.v22_support import read
from ls_satsearch.run import sha

def seal(root):
    out=root/'delivery';dest=out/'support'
    records=rows(out/'DR11_candidates.csv')
    assert len(records)==136 and [r['name'] for r in records]==[f'DR11-{i:03d}' for i in range(1,137)]
    assert [r for r in records if r['paper_inclusion']=='True']==rows(out/'paper_candidates.csv')
    assert all(r['assessment']=='1' for r in records)
    assert len(rows(dest/'reference_fields.csv'))==5 and len(rows(out/'known_recovery.csv'))==88
    assert len(rows(out/'figures/trial_input.csv'))==144
    assert sha(out/'DR11_candidates.pdf')==read(out/'atlas_qa.json')['sha256']
    qa=[];affected=[];cfs=Path('/global/cfs/cdirs/desicollab/users/yunao/legacy-satellite-search/private')/root.name
    cfs.mkdir(mode=0o700,exist_ok=True)
    sources=[*Path('scripts').glob('v22*.py'),Path('scripts/v20_native.py'),Path('src/ls_satsearch/paper_diagnostic.py')]
    for src in sources:
        target=cfs/'code'/src
        target.parent.mkdir(exist_ok=True,parents=True)
        shutil.copy2(src,target)
    save(dest/'code_sha256.json',{str(p):sha(p) for p in sources})
    for r in records:
        name=r['name'];p=name+'.json';d=out/'evidence'/name
        v=read(d/'evidence.json');q=read(d/'qa.json');st=v['state']['native'][0]
        assert not any(q['missed']) and q['measured']==int(r['on'])
        assert st['ra_dec']==list(map(float,[r['ra_deg'],r['dec_deg']]))
        assert st['rh_arcmin']==float(r['profile_rh_arcmin']) and st['dm']==float(r['profile_dm'])
        assert sha(d/'loci.npz')==r['locus_sha256'] or np.load(d/'loci.npz')['signature']==np.load(root.parent/'candidate_completion_20261212/loci'/(next(k for k,n in keys(root).items() if n==name)+'.npz'))['signature']
        with np.load(d/'members.npz') as f:
            ids=f['ids'];core=f['core0']
            assert len(set(map(tuple,ids)))==len(ids) and len(core)==int(r['on'])
            for i,m in enumerate(v['measurements']):
                assert len(f['core'+str(i)])==m['signal_on']
                p0=f['p'+str(i)]
                assert (p0>=0).all() and (p0<=1).all() and len(p0)==len(ids)
            assert np.allclose(np.percentile(f['draws0'],[5,16,50,84,95],axis=0),st['quantiles'])
        n=rows(d/'contributors.csv')
        assert q['n']==len(n)
        for i,star in enumerate(n,1):assert int(star['serial'])==i
        prev=read(root/'maps'/p);assert not prev['reconstruction_delta'] and not prev['frozen_without_depth']
        assert not v['geometry']['unexplained'] and not v['geometry']['fit_spurious']
        ax=read(root/'atlas'/p)
        for scale in ('core','wide'):
            assert ax[scale]['core']==int(r['on'])
        qa.append(dict(name=name,n=len(n),core=len(core),fit=len(ids),modes=len(v['measurements']),flagged=sum(t['residual']=='True' for t in n),
                       clipped_border=prev['missing_ids'],coverage_mismatch=prev['reconstruction_delta'],unexplained=v['geometry']['unexplained']))
    csv(dest/'validation.csv',qa)
    print('validated',len(qa),sum(x['n'] for x in qa),sum(x['modes'] for x in qa),flush=True)
    # Archive the masks, gr/model/IV arrays and fits once, separate from author views.
    files=[]
    for folder in ('images','maps','geometry','refine','inference','states','evidence','stress','atlas','delivery'):
        files.extend(f for f in (root/folder).rglob('*') if f.is_file() and (folder!='atlas' or f.suffix!='.png'))
    files.extend(p for p in root.iterdir() if p.is_file() and p.suffix in ('.json','.log','.csv','.ecsv'))
    digests={}
    for f in files:
        rel=str(f.relative_to(root));o=cfs/rel
        o.parent.mkdir(exist_ok=True,parents=True)
        if not o.exists() or o.stat().st_size!=f.stat().st_size or o.stat().st_mtime_ns!=f.stat().st_mtime_ns:
            shutil.copy2(f,o)
        digests[rel]=sha(f)
        assert sha(o)==digests[rel],rel
    save(cfs/'manifest.json',digests)
    save(root/'receipt.json',dict(path=str(cfs),objects=len(qa),contributors=sum(x['n'] for x in qa),hypotheses=sum(x['modes'] for x in qa),
        sha256=sha(cfs/'manifest.json'),files=len(digests),bytes=sum(f.stat().st_size for f in files),delivery={k:v for k,v in digests.items() if k.startswith('delivery/')}))
    print('sealed',len(digests))
if __name__=='__main__':seal(Path(sys.argv[1]))
