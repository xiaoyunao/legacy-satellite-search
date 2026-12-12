"""Count the actual affected native sources and test control profiles against known inputs."""
from pathlib import Path
import json,sys
import numpy as np
from scipy.spatial import cKDTree
from scripts.v21_catalog import previous
from scripts.v20_inputs import read,write_json
from scripts.v20_residual import checkpoint
from scripts.v20_decide import gate
from scripts.v20_selection import save
from ls_satsearch.search import CMD
from ls_satsearch.data import Field

def retired(model):
    # Reproduce the former interpolation solely to identify changed source membership.
    pieces=[]
    for phase in np.unique(model[:,5]):
        node=model[model[:,5]==phase,:2]
        s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(node,axis=0),axis=1))]
        grid=np.linspace(0,s[-1],max(1,int(np.ceil(s[-1]/.015))+1))
        pieces.append(np.stack([np.interp(grid,s,v) for v in node.T],axis=1))
    return np.concatenate(pieces)

def audit(out):
    dest=out/'delivery/supporting';dest.mkdir(parents=True,exist_ok=True)
    names=read(out/'reconciliation.json')['mapping']
    old=previous(out);fixed=[]
    for p in sorted((old/'residual').glob('control*.json')):
        checkpoint((out,p.stem))
    counts=[]
    for scope in [out,*sorted((out/'trials').iterdir())]:
        past=old if scope==out else old/'trials'/scope.name
        for file in (scope/'physical').glob('*.json'):
            k=file.stem;before=read(past/'physical'/file.name);after=read(file)
            a=before['quality']['counts'];b=after['quality']['counts']
            group='candidate' if k in names else ('injection' if scope!=out else 'control_or_known')
            counts.append(dict(group=group,stellar_on_delta=b['star']['on']-a['star']['on'],stellar_off_delta=b['star']['off']-a['star']['off'],
                extended_on_delta=b['extended']['on']-a['extended']['on'],extended_off_delta=b['extended']['off']-a['extended']['off'],
                changed=gate(before,before)!=gate(after,after)))
    write_json(dest/'locus_count_audit.json',{g:dict(n=len(rows),on_change=sum(r['stellar_on_delta']!=0 for r in rows),
        native_checks_changed=sum(r['changed'] for r in rows),net_changes={v:sum(r[v] for r in rows) for v in rows[0] if v.endswith('delta')})
        for g in sorted({r['group'] for r in counts}) for rows in [[r for r in counts if r['group']==g]]})
    for k in ['DR11-C001','control-24','control-119']:
        p=read(out/'physical'/(k+'.json'));a=p['adopt'];i=a['template']
        with np.load(out/'loci'/(k+'.npz')) as z:
            native=z[f'locus{i}'];segments=json.loads(str(z[f'segments{i}']))
        with np.load(out/'fields'/(k+'.npz')) as h:
            previous_points=retired(h[f'model{i}']);one=h['stars'];f=Field(**json.loads(str(h['field'])))
            area=np.unpackbits(h['area'])[:np.prod(h['shape'])].reshape(h['shape'])
            g=(np.arange(len(area))+.5)*2*f.limit/len(area)-f.limit
            ctr=[a['x'],a['y']]
            if k.startswith('control'):
                published=(222.104,17.468) if k=='control-24' else (230.775,27.395)
                ctr=f.xy(*published)
            d=np.linalg.norm(one[:,:2]-ctr,axis=1);lim=read(out/'inference'/p['source_grid']/(k+'.json'))['limits']
            ix=(d<=max(6,1.5*a['rh_arcmin']))&(one[:,2:4]>=14).all(1)&(one[:,2:4]<=lim).all(1)
            off=CMD.top_hat(one[ix,2:4],one[ix,4:6],a['dm'],previous_points)
            on=CMD.top_hat(one[ix,2:4],one[ix,4:6],a['dm'],native)
            far=cKDTree(native).query(previous_points)[0]
            row=dict(name=names.get(k,{'control-24':'DELVE 5','control-119':'DELVE 4'}.get(k)),
                segments=len(segments['locus_starts']),former_points_over_0p1mag=int((far>.1).sum()),largest_old_point_distance_mag=float(far.max()),
                former_only_stars=int((off&~on).sum()),corrected_only_stars=int((on&~off).sum()))
            if k.startswith('control'):
                dm=17.97 if k=='control-24' else 18.28
                with np.load(out/'physical'/(k+'.npz')) as z:
                    jj=z['indices_native'];prob=z['p_mem'];rr=d[jj];sel=rr>2;mag=one[jj,2];cc=CMD.top_hat(one[jj,2:4],one[jj,4:6],dm,native)
                    row.update(outer_sum_p=float(prob[sel].sum()),outer_sum_p_on_sequence=float(prob[sel&cc].sum()),outer_sum_p_g_fainter_22=float(prob[sel&(mag>22)].sum()),inner_sum_p=float(prob[~sel].sum()))
                outer=(d>2)&(d<=6);back=(d>=8)&(d<15);mag=(one[:,2:4]>=14).all(1)&(one[:,2:4]<=lim).all(1)
                rr2=(g[:,None]-ctr[1])**2+(g[None,:]-ctr[0])**2
                cuts=[mag&outer,mag&back];num=[int(CMD.top_hat(one[m,2:4],one[m,4:6],dm,native).sum()) for m in cuts]
                areas=[int((area.astype(bool)&(rr2>lo**2)&(rr2<=hi**2)).sum()) for lo,hi in [(2,6),(8,15)]]
                row.update(outer_on_2to6=num[0],outer_expected_2to6=num[1]*areas[0]/areas[1] if areas[1] else None,
                           structural_test=read(out/'structure/targets'/(k+'.json')))
            fixed.append(row)
    write_json(dest/'weak_controls_and_locus.json',fixed)
    trial={(v['site'],int(v['trial'])):v for v in read(out/'injection_population.json')}
    truth=[]
    for path in (out/'structure').glob('v14*/*.json'):
        site=path.parent.name;t=int(path.stem.split('trial')[1]);v=trial[site,t];res=read(path)
        for which in ['fixed_dm_free_center','free_distance','fixed_center','alternate_background','coarse']:
            fit=res[which];rad=float(v['rh_pc']);mv=float(v['realized_MV_proxy'])
            base=dict(site=site,trial=t,population_id=v['latent_population_id'],true_rh_pc=rad,realized_V_proxy=mv,fit=which,available=bool(fit))
            for field in ['dm','rh_pc','MV','edge']:
                value=fit[field] if fit else None
                if field in ['rh_pc','MV']:
                    base[field+'_lo'],base[field],base[field+'_hi']=value or [None]*3
                else:base[field]=value
            truth.append(base)
    assert len(truth)==195
    save(dest/'recovered_injection_structures.csv',truth)
    stress=[]
    for path in sorted((out/'environment').glob('control-*.json')):
        rec=read(path);stress.append(dict(host=(rec['host'] or {}).get('name'),host_elliptical_rh=(rec['host'] or {}).get('elliptical_radius'),
           host_dm=(rec['host'] or {}).get('dm'),core=rec['core_on'],host_sequence=rec['host_on'],candidate_only=rec['candidate_only_on'],
           disjoint_apertures=len(rec['matched']),expected=rec['matched_median'],host_gradient=rec['host_gradient_prediction']))
    write_json(dest/'host_control_test.json',stress)
if __name__=='__main__':audit(Path(sys.argv[1]))
