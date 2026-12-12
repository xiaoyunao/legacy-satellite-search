"""Attribute the saved endpoint loss and measure its actual stellar inputs."""
from pathlib import Path
import csv,json,sys
import numpy as np
from collections import Counter
from scripts.v20_selection import read,save
def compare(folder,latent,out):
    rows=read(latent);why={};records=[]
    for p in sorted(folder.glob('v14_south_response_*-*.json')):
        j=json.loads(p.read_text());eligible=[m for m in j['modes'] if m['in_domain'] and m.get('truth_position_match',True)]
        if not eligible:eligible=[m for m in j['modes'] if m['in_domain']]
        reasons=[{k for k,v in m['criteria'].items() if not v} for m in eligible]
        # A trial can fail different cuts in different admissible modes.
        failed=set().union(*reasons)
        if reasons:why[(j['input']['site'],j['input']['trial'])]='+'.join(sorted(failed))
    assert len(why)==11
    for r in rows:
        reason=why.get((r['site'],r['trial']))
        if not reason:reason='retained' if int(r['available_postselection']) else 'no_spatial_response'
        records.append(dict(reason=reason,**r))
    report=[]
    for typ in sorted(set(v['reason'] for v in records)):
        g=[r for r in records if r['reason']==typ];row=dict(reason=typ,trials=len(g))
        for name in ('N_rendered','N_exposed','N_final','N_psf','N_used','N_cmd_at_truth_dm','L_proxy_exposed','L_proxy_detected','L_proxy_PSF','L_proxy_CMD'):
            row[name+'_median']=float(np.median([float(r[name]) for r in g]))
        report.append(row)
    save(out/'compact_loss_mechanisms.csv',report)
    print([(r['reason'],r['trials']) for r in report])
if __name__=='__main__':compare(*map(Path,sys.argv[1:]))

