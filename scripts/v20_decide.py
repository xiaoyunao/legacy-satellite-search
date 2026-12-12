"""Apply the registered rule, keep an auditable decision for every concentration."""
import csv,json,sys
from collections import Counter
from pathlib import Path
from scipy.stats import beta
import numpy as np
from scripts.v20_inputs import read,write_json
from scripts.v20_literature import angle

def gate(f,q):
    m=q['quality'];c=m['counts']
    s=c['star']['excess'];e=c['extended']['excess']
    return dict(positive_evidence=f['score']>0,effective_members=m['neff']>=4,
                aperture_support=c['coverage']>=.75,positive_stellar_excess=s is not None and s>0,
                survives_extended=s is not None and e is not None and s>e)
def rate(k,n):
    return dict(k=k,n=n,fraction=k/n if n else None,interval=[float(beta.ppf(.025,k,n-k+1)) if k else 0,
                float(beta.ppf(.975,k+1,n-k)) if k<n else 1] if n else [])
def main(out):
    if (out/'previous_selection.json').exists():
        from scripts.v21_catalog import reconcile
        return reconcile(out)
    work=read(out/'inputs.json');identity=read(out/'identity_candidates.json')
    matches={k:x[0]['name'] for k,x in identity.items() if x and x[0]['name'] in ['UNIONS 2','Munoz 1','Draco III']}
    dr=read(out/'draco.json')['members'];assert sum(v.get('in_native_selected',False) and (v.get('max_archived_p') or 0)>.2 for v in dr)>=3
    values={}
    for k in work:
        path=out/'physical'/(k+'.json')
        if not path.exists():continue
        q=read(path);values[k]=dict(score=q['score'],checks=gate(q,q))
    split={s:[k for k,v in work.items() if v.get('null_sample')==s] for s in ['calibration','validation']}
    # Analyze distinct central apertures. Spatial coordinates are retained privately.
    accepted=[]
    for s,keys in split.items():
        kept=[]
        for k in keys:
            v=work[k]
            if any(angle(v['ra'],v['dec'],work[j]['ra'],work[j]['dec'])<30 for j in accepted):continue
            kept.append(k);accepted.append(k)
        split[s]=kept
    sufficient=all(all(k in values for k in ks) and len(ks)>=15 for ks in split.values())
    cutoff=None
    if sufficient:cutoff=float(max(0,np.quantile([values[k]['score'] for k in split['calibration']],.9,method='higher')))
    from scripts.v20_residual import residual
    # An unavailable ancillary source never vetoes a native-only detection.
    # Cache each separate, evidence-based residual check by its chosen fit.
    if cutoff is not None:
        directory=out/'residual';directory.mkdir(exist_ok=True)
        for key,val in values.items():
            if work[key]['kind']!='object' and (val['score']<cutoff or not all(val['checks'].values())):continue
            meta=read(out/'physical'/(key+'.json'));path=directory/(key+'.json')
            if path.exists() and meta.get('count_hash') and read(path).get('count_hash')==meta['count_hash'] and read(path).get('source_grid')==meta['source_grid']:
                rec=read(path)
            else:
                rec,q=residual(out,key,meta)
                rec.update(source_grid=meta['source_grid'],count_hash=meta['count_hash'],quality=q)
                write_json(path,rec)
            val['original_checks']=val['checks'];val['secure_foreground_count']=rec['secure_count']
            val['checks']=gate(meta,rec)
    def pass_rule(k):
        if k not in values or cutoff is None:return None
        return bool(values[k]['score']>=cutoff and all(values[k]['checks'].values()))
    pos=[k for k,v in work.items() if v['kind']=='positive']
    neg=['control-28','control-50','control-N140']
    valid=[pass_rule(k) for k in split['validation'] if pass_rule(k) is not None]
    valrate=rate(sum(valid),len(valid))
    approved=bool(sufficient and valid and valrate['fraction']<=.2 and any(pass_rule(k) for k in pos) and all(k in values for k in neg) and any(pass_rule(k) is False for k in neg))
    objects=[k for k,v in work.items() if v['kind']=='object']
    complete=all(k in values for k in objects)
    decisions={}
    for k in objects:
        if k in matches:state='published_identity'
        elif k not in values:state='unmeasured'
        elif not all(values[k]['checks'].values()):state='residual_native_criteria_failed'
        elif not approved:state='calibration_limited'
        elif not pass_rule(k):state='below_calibrated_evidence'
        elif identity[k]:state='unresolved_environment'
        else:state='eligible_new'
        decisions[k]=dict(disposition=state,published_name=matches.get(k),literature_neighbours=identity.get(k,[]),**values.get(k,{}))
    selected=sorted((k for k,v in decisions.items() if v['disposition']=='eligible_new'),key=lambda k:read(out/'physical'/(k+'.json'))['adopt_ra_dec'])
    # Use the original native-source association rule on revised centers and members.
    props={k:read(out/'physical'/(k+'.json')) for k in selected}
    parent={k:k for k in selected};edges=[]
    def leader(k):
        while parent[k]!=k:k=parent[k]
        return k
    def ids(k):
        with np.load(out/'physical'/(k+'.npz')) as f:
            return set(map(tuple,f['source_id'][f['p_mem']>=.2]))
    for j,k in enumerate(selected):
        for other in selected[:j]:
            sep=angle(*props[k]['adopt_ra_dec'],*props[other]['adopt_ra_dec'])
            if sep>max(1,props[k]['adopt']['rh_arcmin'],props[other]['adopt']['rh_arcmin']):continue
            a,b=ids(k),ids(other);shared=len(a&b)
            if shared>=4 and shared>=.5*min(len(a),len(b)):
                ka,kb=leader(k),leader(other)
                if ka!=kb:
                    first,second=sorted((ka,kb),key=lambda v:(-values[v]['score'],v));parent[second]=first
                edges.append(dict(a=k,b=other,shared=shared,arcmin=sep))
    for k in selected:
        if leader(k)!=k:decisions[k].update(disposition='physical_duplicate',parent=leader(k))
    selected=[k for k in selected if leader(k)==k]
    calibrated=dict(calibration_count=len(split['calibration']),validation_count=len(split['validation']),complete=sufficient,
                    cutoff=cutoff,heldout=valrate,random_nulls=split,known_controls={k:pass_rule(k) for k in pos},structured={k:pass_rule(k) for k in neg},
                    approved=approved,measured_objects=sum(k in values for k in objects),object_count=len(objects))
    # Stable names are assigned only after resolving all object dispositions.
    frozen=complete and approved
    mapping={k:f'DR11-{i:03d}' for i,k in enumerate(selected,1)} if frozen else {}
    dest=out/'selection.json'
    if dest.exists() and read(dest).get('frozen') and read(dest)['mapping']!=mapping:raise RuntimeError('frozen public IDs differ')
    write_json(dest,dict(frozen=frozen,mapping=mapping,calibration=calibrated,association_edges=edges,decisions=decisions,counts=dict(Counter(v['disposition'] for v in decisions.values()))))
    print('calibration',calibrated['cutoff'],valrate,'positive',calibrated['known_controls'],'structured',calibrated['structured'],'frozen',frozen,'measured',calibrated['measured_objects'],flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
