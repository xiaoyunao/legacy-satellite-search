"""Resolve newly loaded contributor sets before rendering."""
import sys,shutil
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from scripts.v22_support import jobs,read
from scripts.v22_evidence import analyze
from scripts.v22_images import one as image
from scripts.v22_atlas import render
from scripts.v22_plates import make
from scripts.v22_snapshot import snapshot

def item(job):
    import traceback
    root,k,n=job
    try:
        f=root/'evidence'/(n+'.json')
        if not f.exists():return
        if any(v['unchecked'] for v in read(f)['measurements']):
            old=root/'superseded';old.mkdir(exist_ok=True)
            f.rename(old/f.name)
            for ext in ('.npz','.json'):
                (root/'images'/(n+ext)).rename(old/(n+'-image'+ext))
            f.with_suffix('.npz').rename(old/f.with_suffix('.npz').name)
            image(job);analyze(job)
        assert all(v['unchecked']==0 for v in read(f)['measurements'])
        if n.startswith('DR11'):
            make(job);render(job)
        return True
    except Exception:
        print(n,traceback.format_exc(),flush=True)
        return False
if __name__=='__main__':
    root=Path(sys.argv[1])
    with ProcessPoolExecutor(int(sys.argv[3])) as p:ok=list(p.map(item,jobs(root,sys.argv[2])))
    snapshot(root)
    print('rendered / not ready / failed',ok.count(True),ok.count(None),ok.count(False))
    assert False not in ok
