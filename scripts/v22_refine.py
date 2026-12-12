"""Extend truncated native joint grids only. Reuse original grids for the other fields."""
from pathlib import Path
import json,csv
import numpy as np
from scripts.v22_support import run
from scripts.v22_audit import save
from scripts.v20_inputs import read
from scripts.v20_native import fit
def one(job):
    root,k,name=job
    prev=root.parent/'candidate_completion_20261212'
    p=read(prev/'physical'/(k+'.json'))
    path=prev/'inference'/p['source_grid']/(k+'.npz')
    with np.load(path) as z:
        w=z['native_importance'];w=w/w.sum()
        r=z['rh'];edge=[w[r==i].sum() for i in [r.min(),r.max()]]
    fine=prev/'structure/targets'/(k+'.json')
    anchor=read(fine).get('free_distance') if fine.exists() else None
    cross=anchor and (anchor['radius_arcmin'][0]<=r.min() or anchor['radius_arcmin'][2]>=r.max())
    need=max(edge)>=.05 or cross or p.get('fraction_edge',0)>.05
    if need:
        fit(root,k,.0625,draws=1536,extended=True)
        path=root/'inference/extended-0.0625-0'/(k+'.npz')
    save(root/'refine'/(name+'.json'),dict(path=str(path),extended=bool(need),old_limits=[min(r),max(r)],edge=edge,profile=anchor))
    print(name,bool(need),flush=True)
if __name__=='__main__':run(one,'refine')
