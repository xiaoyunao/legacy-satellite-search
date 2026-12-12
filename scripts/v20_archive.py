"""Verify the durable private release before releasing scratch space."""
from pathlib import Path
from hashlib import sha256
import json,os,shutil,sys

from scripts.v20_inputs import OLD,read,write_json
from ls_satsearch.run import sha

def archive(out):
    if out.name!='fixed_20261212' or not os.getenv('SLURM_JOB_ID'):raise ValueError('wrong run')
    dest=OLD.parent/out.name
    dest.mkdir(exist_ok=True,mode=0o700)
    receipt=out/'archive_receipt.json'
    if receipt.exists() and (dest/'private_manifest.json').is_file() and read(receipt)['private_manifest_sha256']==sha(dest/'private_manifest.json'):
        print(read(receipt));return
    decision=read(out/'selection.json')
    evidence=read(out/'evidence_summary.json')
    if evidence['objects']!=139 or evidence['native_trial_results']['all']['replayed']!=39:
        raise ValueError('incomplete evidence')
    work=read(out/'inputs.json');chosen={k:read(out/'physical'/(k+'.json'))['source_grid'] for k in work}
    entries=[];other=[];codes=[]
    def verified(p,q):
        digest=sha(p);q.parent.mkdir(parents=True,exist_ok=True)
        if not q.exists() or sha(q)!=digest:
            part=q.with_suffix(q.suffix+'.partial')
            shutil.copyfile(p,part)
            if sha(part)!=digest:raise ValueError(str(q))
            part.replace(q)
        return digest
    for p in sorted(out.rglob('*')):
        rel=p.relative_to(out)
        if p.is_symlink() or not p.is_file() or rel.parts[0].startswith('tmp') or p.suffix in ('.log','.tmp'):continue
        if rel.parts[0]=='inference' and p.suffix=='.npz' and chosen.get(p.stem)!=rel.parts[1]:
            # Released only after all comparisons and all non-reproducible evidence are sealed.
            other.append(p);continue
        if p.name=='archive_receipt.json':continue
        sig=verified(p,dest/rel)
        entries.append(dict(path=str(rel),sha256=sig,bytes=p.stat().st_size))
    for pattern in ['scripts/v20_*.py','scripts/v18_external.py','scripts/v19_phot.py','scripts/v19_motion.py','src/ls_satsearch/counterparts.py','src/ls_satsearch/paper_diagnostic.py','scripts/v14_double_pdf.py','scripts/v14_closure_cpu.sh']:
        for p in sorted(Path('.').glob(pattern)):
            codes.append(dict(path=str(p),sha256=verified(p,dest/'code'/p)))
    excluded=[]
    for p in other:
        key=p.stem
        if not (dest/'inference'/chosen[key]/p.name).is_file():raise ValueError('no accepted-grid copy')
        if not (dest/'convergence'/(key+'.json')).is_file():raise ValueError('no convergence record')
        excluded.append(dict(path=str(p.relative_to(out)),bytes=p.stat().st_size,sha256=sha(p)))
    write_json(dest/'private_manifest.json',dict(entries=entries,code=codes,regenerable=excluded))
    # Only remove non-adopted quadrature draws. Their recipe, exact hash, fit evidence
    # and convergence measures are retained. The adopted joint posterior survives in full.
    for p in other:p.unlink()
    receipt=dict(archived_files=len(entries),verified_bytes=sum(v['bytes'] for v in entries),
                 freed_bytes=sum(v['bytes'] for v in excluded),regenerable_count=len(excluded),
                 archive=str(dest),private_manifest_sha256=sha(dest/'private_manifest.json'))
    write_json(out/'archive_receipt.json',receipt)
    print(receipt)
if __name__=='__main__':archive(Path(sys.argv[1]))
