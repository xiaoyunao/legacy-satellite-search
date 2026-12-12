"""Reconcile retained DR11 concentrations before any scientific quality decision."""
from pathlib import Path
from itertools import combinations
import csv, json, sys
import numpy as np
from scripts.v20_inputs import read,write_json
from scripts.v20_literature import angle
from ls_satsearch.run import write_csv

def previous(out):
    return out.parent/'fixed_20261212'

def reconcile(out):
    old=previous(out)
    work=read(out/'inputs.json')
    sel=read(old/'selection.json')['decisions']
    props={k:read(old/'physical'/(k+'.json')) for k in sel}
    members={}
    for k in props:
        with np.load(old/'physical'/(k+'.npz')) as z:
            members[k]=set(map(tuple,z['source_id'][z['p_mem']>=.2]))
    edges={};parents={k:{k} for k in props}
    for a,b in combinations(sorted(props),2):
        p,q=props[a],props[b]
        sep=angle(*p['adopt_ra_dec'],*q['adopt_ra_dec'])
        if sep>max(1.,p['adopt']['rh_arcmin'],q['adopt']['rh_arcmin']):continue
        common=len(members[a]&members[b])
        if common>=4 and common>=.5*min(len(members[a]),len(members[b])):
            edges[a,b]=(common,float(sep))
    for (a,b),v in sorted(edges.items(),key=lambda item:-item[1][0]):
        x,y=parents[a],parents[b]
        if x==y:continue
        if all(tuple(sorted((i,j))) in edges for i in x for j in y):
            group=x|y
            for i in group:parents[i]=group
    groups={tuple(sorted(g)) for g in parents.values()}
    unique=[]; removed={}
    for g in groups:
        names={sel[k]['published_name'] for k in g if sel[k]['published_name']}
        if len(names)>1:raise ValueError('inconsistent published identities')
        if names:removed[next(iter(names))]=list(g);continue
        anchor=max(g,key=lambda k:(props[k]['score'],k))
        unique.append((anchor,g))
    unique.sort(key=lambda t:props[t[0]]['adopt_ra_dec'])
    mapping={k:f'DR11-{i:03d}' for i,(k,_) in enumerate(unique,1)}
    data=dict(mapping=mapping,groups={k:list(g) for k,g in unique},published=removed,
              edges=[dict(a=a,b=b,shared=v[0],arcmin=v[1]) for (a,b),v in edges.items()])
    path=out/'reconciliation.json'
    if path.exists() and read(path)!=data:raise ValueError('identifier binding changed')
    write_json(path,data)
    rows=[]
    for k,name in mapping.items():
        p=props[k];ra,dec=p['adopt_ra_dec'];q=p['quality'];b=work[k]['binding']
        row=dict(name=name,ra_deg=ra,dec_deg=dec,assessment=1,discovery_score=b['mode']['discovery_score'],
                 native_log_evidence=p['score'],core_valid_fraction=q['counts']['coverage'],
                 distance_modes=json.dumps([[m['dm_peak'],m['mass']] for m in p['modes']]))
        for col,values in p['properties'].items():
            if len(values)==3:row[col+'_lo'],row[col],row[col+'_hi']=values
        rows.append(row)
    write_csv(out/'measurements_checkpoint.csv',rows)
    print('reconciled',len(rows),'from',len(props),'published',len(removed),'edges',len(edges),flush=True)

if __name__=='__main__':reconcile(Path(sys.argv[1]))
