"""Resume from completed, individually validated objects, never wait for files inside a job."""
import sys,traceback
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scripts.v22_support import jobs
from scripts.v22_geometry import one as geometry
from scripts.v22_images import one as images
from scripts.v22_evidence import analyze
from scripts.v22_atlas import render

def work(input):
    task,mode=input
    root,k,name=task
    try:
        if mode=='photos':
            images(task)
        elif mode=='measure':
            images(task)
            geometry(task)
            analyze(task)
        elif mode=='atlas':
            render(task)
        elif mode=='plates':
            from scripts.v22_plates import make
            make(task)
        elif mode=='support':
            from scripts.v22_support import one
            one(task)
        return True
    except Exception:
        print(name,traceback.format_exc(),flush=True)
        return False
def main():
    root=Path(sys.argv[1]);stage,mode,workers=sys.argv[2:]
    prereq={'photos':['states'],'measure':['states','maps'],'plates':['evidence'],'atlas':['evidence'],'support':[]}[mode]
    target={'photos':'images','measure':'evidence','plates':'plates','atlas':'atlas','support':'maps'}[mode]
    (root/target).mkdir(exist_ok=True)
    selected=[(job,mode) for job in jobs(root,stage) if not (root/target/(job[2]+'.json')).exists() and all((root/d/(job[2]+'.json')).exists() for d in prereq)]
    print(mode,len(selected),flush=True)
    with ProcessPoolExecutor(int(workers)) as pool:ok=list(pool.map(work,selected))
    if mode in ['measure','atlas']:
        from scripts.v22_snapshot import snapshot
        snapshot(root)
    if not all(ok):raise RuntimeError('see individual exception traces')
if __name__=='__main__':main()
