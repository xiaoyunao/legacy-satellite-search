"""Pilot, remaining formerly uncached positions and pair audit."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
import numpy as np
from scripts.v22_support import jobs,read
from scripts.v22_audit import save,replay
from scripts.v22_production import work
from scripts.v22_snapshot import snapshot

def main(root):
    replay(root)
    with ProcessPoolExecutor(6) as pool:
        proof=list(pool.map(work,[(t,'atlas') for t in jobs(root,'test') if t[2] not in ('Fornax','Sculptor','NGC288')]))
        print('pilot',proof,flush=True)
        results=list(pool.map(work,[(t,'measure') for t in jobs(root,'DR11-034,DR11-065,DR11-127')]))
    snapshot(root)
    assert all(proof+results)
if __name__=='__main__':
    root=Path(sys.argv[1]);(root/'atlas').mkdir(exist_ok=True);main(root)
