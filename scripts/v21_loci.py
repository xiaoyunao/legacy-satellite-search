"""Migrate a saved native field to the canonical PARSEC interpolation without re-reading sky images."""
from pathlib import Path
import hashlib,json
import numpy as np
from ls_satsearch.run import sha
from ls_satsearch.search import load_isochrone
from scripts.v20_inputs import DATA,ARCHIVE

def field_loci(out,key):
    field=out/'fields'/(key+'.npz')
    directory=out/'loci';directory.mkdir(exist_ok=True)
    cache=directory/(key+'.npz')
    with np.load(field) as f:
        cfg=json.loads(str(f['config']))
        names=[str(f[k]) for k in sorted(f.files) if k.startswith('template')]
        paths=[DATA/'resources'/cfg['isochrone']]+[ARCHIVE/'templates'/n for n in names[1:]]
        inputs=[sha(field),*[sha(p) for p in paths]]
        for path in [Path('src/ls_satsearch/search.py'),Path('scripts/v20_physical.py'),Path('scripts/v20_residual.py'),Path(__file__)]:
            inputs.append(sha(path))
        signature=hashlib.sha256('|'.join(inputs).encode()).hexdigest()
        if cache.exists():
            with np.load(cache) as z:
                if str(z['signature'])==signature:return [z[f'locus{j}'] for j in range(len(names))],signature
        result=[];pack=dict(signature=signature,inputs=np.array(inputs))
        for i,p in enumerate(paths):
            raw,_,locus,segments=load_isochrone(p,return_segments=True)
            if not np.array_equal(raw,f[f'model{i}'][:,:2]):raise ValueError(f'wrong native template {p}')
            if f'locus{i}' in f and not np.array_equal(f[f'locus{i}'],locus):raise ValueError('persisted canonical locus differs')
            result.append(locus);pack[f'locus{i}']=locus;pack[f'segments{i}']=json.dumps(segments)
    temp=cache.with_suffix('.tmp.npz');np.savez_compressed(temp,**pack);temp.replace(cache)
    return result,signature
