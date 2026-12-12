"""Compact view of local alternatives, keeping missing evidence visible."""
import sys
from pathlib import Path
import json
from scripts.v20_selection import save

def snapshot(root):
    rows=[]
    prior=json.loads((root/'prior.json').read_text())['evidence']
    for path in sorted((root/'evidence').glob('*.json')):
        d=json.loads(path.read_text());name=path.stem
        s=d['state'];t=s['native'][0];m=d['measurements'][0];b=m['gradient'] or {}
        c=m['controls'];y=m['counts'];g=m['galaxies'];h=m['hosts']
        rows.append(dict(id=name.replace('DR11-',''),old=prior.get(name,{}).get('recommendation','-')[0],
            modes=len(s['native']),weight=t['weight'],dm=t['dm'],rh=t['rh_arcmin'],neff=t['neff'],sc=s['native_grid_score'],area=y['coverage'],
            on=m['signal_on'],ex=y['star']['excess'],gx=y['extended']['excess'],clean=m['stress_count'],image=m['exposure_weight'],
            problem=m['problem_weight'],rm=m['removed'],n=c['n'],med=c['median'],high=c['exceed'],pred=b.get('pred'),amp=b.get('amp'),delta=b.get('local_delta'),
            unseen=sum(v['unchecked'] for v in d['measurements']),gal=g[0]['elliptical_radius'] if g else None,host=h[0]['name'] if h else None))
    save(root/'snapshot.csv',[{k:round(v,3) if type(v)==float else v for k,v in r.items()} for r in rows])
    print(len(rows))
if __name__=='__main__':snapshot(Path(sys.argv[1]))
