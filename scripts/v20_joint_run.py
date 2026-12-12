"""Complete only missing native fits. Quantify and refine grid-sensitive probabilities."""
import sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scripts.v20_native import fit,read,write_json
from scripts.v20_physical import basins,run
def med(x,p):
    return float(np.interp(.5,np.cumsum(p)-.5*p,x))
def compare(a,b):
    with np.load(a) as x,np.load(b) as y:
        grid,m=x['dms'],x['dm_weight'];g,n=y['dms'],y['dm_weight'];bs=basins(g,n);bounds=[g[v[-1]]+.5*(g[1]-g[0]) for v in bs[:-1]]
        def cdf(t,v):
            dx=t[1]-t[0];return np.interp(bounds,np.r_[t[0]-dx/2,t+dx/2],np.r_[0,np.cumsum(v)])
        aa=np.diff(np.r_[0,cdf(grid,m),1]);bb=np.diff(np.r_[0,cdf(g,n),1])
        return dict(median_delta=abs(med(grid,m)-med(g,n)),material_basin_delta=float(np.max(np.abs(aa-bb)[(aa>.03)|(bb>.03)])))
def worker(task):
    out,key,ispilot=task
    try:
        fit(out,key,.0625,0,1536);fit(out,key,.03125,0,1536)
        def path(dx):return out/'inference'/f'{dx:g}-0'/(key+'.npz')
        diag=compare(path(.0625),path(.03125));chosen=.03125
        if diag['median_delta']>.05 or diag['material_basin_delta']>.02:
            fit(out,key,.015625,0,1536);diag['refined']=compare(path(.03125),path(.015625));chosen=.015625
        if ispilot:
            fit(out,key,.125,0,1024);fit(out,key,.0625,.35,1024)
            diag['coarse']=compare(path(.125),path(.0625))
            diag['bright_score']=read(out/'inference/0.0625-0.35'/(key+'.json'))['score']
        diag['chosen']=chosen
        run(out,key,path(chosen).parent)
        dest=out/'convergence';dest.mkdir(exist_ok=True);write_json(dest/(key+'.json'),diag)
        return key,'ok'
    except Exception:
        import traceback
        return key,traceback.format_exc()
def main(out,workers,first=0,last=999):
    work=read(out/'inputs.json');pilot={'DR11-C014','DR11-C049','DR11-C075','DR11-C076','DR11-C086','DR11-C093','DR11-C096','DR11-C127','control-28','control-50','control-N140'}
    tasks=[(out,k,(k in pilot or v['kind']=='positive')) for k,v in sorted(work.items(),key=lambda kv:(kv[1]['kind']=='object',kv[0])) if (first==0 or (v['kind']=='object' and first<=int(k.removeprefix('DR11-C'))<=last)) and (out/'fields'/(k+'.npz')).exists() and not (out/'convergence'/(k+'.json')).exists()]
    print('ready',len(tasks),flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for item in pool.map(worker,tasks):print(*item,flush=True)
if __name__=='__main__':
    if sys.argv[2]=='--one':
        key,result=worker((Path(sys.argv[1]),sys.argv[3],False))
        print(key,result);sys.exit(result!='ok')
    main(Path(sys.argv[1]),int(sys.argv[2]),*map(int,sys.argv[3:]))
