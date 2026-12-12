"""Harvest existing selected control caches before scheduled historical-window restores."""
from pathlib import Path
import hashlib,json,sys
from concurrent.futures import ProcessPoolExecutor
from scripts.v20_inputs import read,DATA,extract
from ls_satsearch.data import Field

def main(out):
    work=read(out/'inputs.json');todo=[]
    for k,v in work.items():
        if not k.startswith('control-') or (out/'fields'/(k+'.npz')).exists():continue
        scan=read(v['binding']['scan']);spec=scan['field'];cfg=scan['config']
        f=Field(spec['ra'],spec['dec'],spec['width'],min(cfg['radii_arcmin'])/3,buffer=spec.get('buffer_arcmin',102))
        reg=cfg.get('region','south');pr=spec.get('native_primary',cfg.get('regional_primary',reg=='north'))
        tag={a:scan['inputs'][a] for a in ('geometry','mask','subdivision','census','root')}
        if reg!='south' or pr:tag.update(region=reg,regional_primary=pr)
        folder=DATA/'cache'/(spec['id']+'-'+hashlib.sha256(json.dumps(tag).encode()).hexdigest()[:12])
        if (folder/'catalog.npy').is_file() and (folder/'coverage.npy').is_file():todo.append((out,k,v))
    print('Available distinct control extractions',len(todo),flush=True)
    with ProcessPoolExecutor(4) as pool:
        for x in pool.map(extract,todo):print(*x,flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))

