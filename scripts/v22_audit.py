"""Replay the exact v21 branches and index the frozen assessment lineage."""
import csv,sys,json,inspect,hashlib
from collections import Counter
from pathlib import Path
import numpy as np
from scripts.v20_inputs import read,bindings,MASTER,OLD
from scripts.v20_decide import gate
from scripts.v21_decisions import science_rows

TEST=[7,26,33,38,40,101,119,120,121,129,136]
CONTROLS={'control-119':'DELVE4','control-24':'DELVE5','control-1':'NGC288','control-47':'Fornax','control-48':'Sculptor'}
def save(path,obj):
    path.write_text(json.dumps(obj,default=lambda v:v.tolist() if hasattr(v,'tolist') else str(v),ensure_ascii=False,allow_nan=False))
def keys(root):
    return {**read(root.parent/'candidate_completion_20261212/reconciliation.json')['mapping'],**CONTROLS}
def replay(root):
    out=root.parent/'candidate_completion_20261212'
    work=read(out/'inputs.json')
    rows={r['name']:r for r in csv.DictReader(open(out/'delivery/DR11_candidates.csv'))}
    index=bindings()
    recs={r['number']:r for r in csv.DictReader(open(MASTER))}
    trail={};audit={};reasons=Counter();cross=Counter()
    for k,name in keys(root).items():
        trail[name]=[dict(id=i,original=index.get(i),master=recs.get(i)) for i in work[k]['aliases']]
        if k in CONTROLS:continue
        r=rows[name];p=read(out/'physical'/(k+'.json'));res=read(out/'residual'/(k+'.json'))
        assert res['count_hash']==p['count_hash']
        q=res['quality'];check=gate(p,res)
        env=read(out/'environment'/(k+'.json'));ct=env['matched'];host=env['host'];gal=env['galaxy']
        hp=read(out/'host_models'/(k+'.json')).get('predictions',{}) if host else {}
        sep=hp.get('distinct',{})
        hx=bool(sep and sep['observed']>max(sep['predicted'])+np.sqrt(max(sep['predicted'])+1))
        n=len(ct);on=env['remaining_on'];d=env['candidate_only_on']
        x=[v['count']*env['core_area_fraction']/v['coverage'] for v in ct]
        hc=[v['distinct']*env['core_area_fraction']/v['coverage'] for v in ct if v['distinct'] is not None]
        eh=bool(host and n>=4 and hc and on<=np.percentile(x,84) and d<=np.percentile(hc,84))
        eg=bool(gal and env['galaxy_removed_on']>0 and n>=4 and on<=np.percentile(x,84))
        local=bool(n>=4 and on>np.percentile(x,84))
        clear=not host or bool(hx and n>=4 and hc and d>np.percentile(hc,84) and env['host_gradient_prediction'] is not None and on>env['host_gradient_prediction'])
        dual=sum(all(b in s['bands'] for b in 'gr') for s in env['stamps'])
        mode=work[k]['binding']['mode']
        older=str(mode.get('image_centre_complete','')).lower()=='true'
        image=bool(dual or (older and not gal))
        native=all(check.values()) and q['after_top3']>0
        gc=not gal or bool(dual and not env['galaxy_removed_on'])
        answer='explained_by_environment_or_artifact' if eh or eg else 'supported' if native and local and clear and image and gc else 'additional_data_needed'
        assert answer==r['recommendation'] and n==int(r['matched_apertures']) and int(r['assessment'])==1
        gates=dict(**check,after_top3=q['after_top3']>0,native=native,four=n>=4,local=local,clear_host=clear,image=image,galaxy_clear=gc)
        failed=tuple(key for key,v in gates.items() if not v)
        cross[answer+'|'+','.join(failed)]+=1
        if answer=='additional_data_needed':
            reasons[('few' if n<4 else 'contrast') if native else next(key for key,v in check.items() if not v)]+=1
        audit[name]=dict(recommendation=answer,checks=gates,explained_host=eh,explained_gal=eg,host_excess=hx,older=older,dual=dual,env=env,score=p['score'],quality=q,host_predictions=hp,x=x,hc=hc,C=mode)
    save(root/'lineage.json',trail)
    save(root/'prior.json',dict(evidence=audit,intersections=cross,breakdown=reasons,rule=inspect.getsource(gate)+inspect.getsource(science_rows)))
    few=[v for v in rows.values() if v['recommendation']=='additional_data_needed' and int(v['matched_apertures'])<4]
    diff=[v for v in rows.values() if v['on_stars']!=v['remaining_core_on']]
    print(reasons,cross,len(few),sum(v['matched_apertures']=='0' for v in few),len(diff),sum(int(v['on_stars'])<int(v['remaining_core_on']) for v in diff),sum(v['recommendation']=='supported' for v in diff))
    assert reasons==dict(few=27,contrast=9,positive_evidence=11,survives_extended=7,aperture_support=1)
    for k in ('DR11-C001','control-119','control-1'):
        p=read(out/'physical'/(k+'.json'));print(k,p.keys(),p.get('adopt'),work[k]['aliases'])
        with np.load(out/'fields'/(k+'.npz')) as h:print(h['field'],h['shape'],h['stars'].shape)
if __name__=='__main__':replay(Path(sys.argv[1]))
