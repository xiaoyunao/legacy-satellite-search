"""Recompute only quantities downstream of the corrected locus on fixed caches."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
from scripts.v20_inputs import read
from scripts.v20_physical import run
from scripts.v20_residual import checkpoint
from scripts.v20_atlas import render
from scripts.v21_catalog import previous

def one(job):
    out,old,k,name,representative=job
    meta=read(old/'physical'/(k+'.json'))
    run(out,k,out/'inference'/meta['source_grid'])
    if k.startswith('DR11-'):checkpoint((out,k))
    if name:
        folder=out/'package/atlas'; expected=folder/(name+'-core.png')
        render(out,k,name,folder,representative)

def main(out,stage,n):
    old=previous(out)
    (out/'residual').mkdir(exist_ok=True)
    mapping=read(out/'reconciliation.json')['mapping']
    work=read(out/'inputs.json')
    pilot={'control-24','control-119','DR11-C001'}
    tasks=[]
    for k,v in work.items():
        if stage=='pilot' and k not in pilot:continue
        if stage=='all' and k in pilot:continue
        if stage=='trials':continue
        tasks.append((out,old,k,mapping.get(k) or {'control-24':'DELVE 5','control-119':'DELVE 4'}.get(k),k in pilot or k in ('DR11-C038','DR11-C127')))
    if stage=='trials':
        for site in sorted((old/'trials').iterdir()):
            d=out/'trials'/site.name;d.mkdir(parents=True,exist_ok=True)
            for f in ('inputs.json','fields','inference'):
                if not (d/f).exists():(d/f).symlink_to(site/f)
            for k in read(d/'inputs.json'):tasks.append((d,site,k,None,False))
    with ProcessPoolExecutor(n) as pool:
        for job,_ in zip(tasks,pool.map(one,tasks)):print(job[2],'ok',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
