"""Same-state, same-support checks. A disjoint comparison is a local diagnostic."""
import json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scripts.v22_support import read,run
from scripts.v22_geometry import load,maskdata,sequence
from scripts.v22_audit import save
from scripts.v22_controls import match
from scripts.v22_host import profile,neighbors,track,elliptical
from scripts.v22_states import marked,posterior
from scripts.v20_physical import local_counts
from scripts.v22_images import contributors

def field_data(job):
    root,k,name=job
    h=load(*job)
    with np.load(root/'geometry'/(name+'.npz')) as z:h.update(dict(z))
    return h

def analyze(job):
    root,k,name=job;prev=root.parent/'candidate_completion_20261212'
    dest=root/'evidence'/name
    if dest.with_suffix('.json').exists():return
    h=field_data(job);f=h['f'];s=h['stars'];e=h['ext'];ids=h['ids']
    uid={tuple(v):i for i,v in enumerate(ids)}
    state=read(root/'states'/(name+'.json'))
    with np.load(root/'states'/(name+'.npz')) as d:vec=dict(d)
    env=read(prev/'environment'/(k+'.json'))
    with np.load(root/'images'/(name+'.npz')) as z:
        indices=np.asarray([uid[tuple(v)] for v in z['ids']],int)
        metrics=z['metrics'];near=z['nearest_arcsec'] if len(indices) else []
    oldbad={tuple(v['id']) for v in env['stamps'] if v['suspect']}
    bad=marked(prev,k)
    quality=np.zeros(len(s),bool);suspect=np.zeros(len(s),bool);tested=np.zeros(len(s),bool)
    tested[indices]=True
    quality[indices]=(metrics[:,:,0]>=12).all(0)
    suspect[indices]=((metrics[:,:,1]>2)&(metrics[:,:,2]>.5)).all(0)
    # A poor residual by itself is a sensitivity flag, not a veto.
    removed=set(oldbad)
    if env['galaxy']:
        g=env['galaxy']
        ing=elliptical(s[:,:2],g['center'],g['pa'],g['ba'])[0]<g['major_arcmin']
        removed.update(map(tuple,ids[ing&suspect]))
    if removed:
        state,vec=posterior(*job,remove=removed)
        bad.update({v:'SGA isophote and two-band model residual' for v in removed})
    nc=np.asarray([uid[tuple(v)] for v in vec['ids']],int)
    clean=np.array([tuple(v) not in bad for v in ids])
    science=maskdata(h,s);ext=maskdata(h,e)
    assert science[nc].all()
    cell=h['pix'];meas=h['science'];start=h['start']
    area=np.zeros((round(2*f.limit/cell),)*2,bool);area[np.ix_(h['y'],h['x'])]=meas
    y,x=np.where(meas);grid=start+(np.column_stack([x,y])+.5)*cell
    dep=h['depth'][:,y,x].astype(float).min(0)
    saved={};measurements=[]
    for i,st in enumerate(state['native']):
        c=np.asarray(st['center']);rh=st['rh_arcmin'];dm=st['dm'];lim=st['limits']
        with np.load(prev/'loci'/(k+'.npz')) as z:
            locus=z['locus'+str(st['template'])]
        p=np.zeros(len(s));p[nc]=vec['p'][i]
        assert not p[~clean].any()
        seq=sequence(s,lim,dm,locus,science&clean)
        ex=sequence(e,lim,dm,locus,ext)
        r=np.linalg.norm(s[:,:2]-c,axis=1);on=seq&(r<=1.5*rh)
        relevant=contributors(p,s[:,2]);ii=np.flatnonzero(relevant)
        flags=h.get('FITBITS',np.zeros(len(s),int))
        blended=h.get('FRACFLUX_G',np.zeros(len(s)))+h.get('FRACFLUX_R',np.zeros(len(s)))>1
        off=seq&(r>=3.5*rh)&(r<=6*rh)
        counts=local_counts(f,area,s[science],e[ext],c,dm,rh,locus,lim,~clean[science])
        assert counts['star']['on']==on.sum() and counts['star']['off']==off.sum()
        hosts,gals=neighbors(f,c,h['meta']['region'],name)
        host=hosts[0] if hosts and hosts[0]['arcmin']<=max(3*hosts[0]['major'],6*rh+hosts[0]['major']) else None
        if name in ('DR11-085','DR11-075') and hosts:
            host=next((v for v in hosts if 40<v['arcmin']<48),host)
        shape=host
        if name in ('DR11-058','DR11-045') and gals:
            shape=gals[0]
        comp=match(s[science],seq[science],c,rh,host,meas,h['depth'],start,cell)
        assert comp['target']['count']==on.sum()
        line=track(root,f,c) if name=='DR11-085' else None
        outer=np.max(abs(grid-c),axis=1)<=min(56,max(13,6*rh+1))
        prof=profile(s[seq,:2],grid[outer],dep[outer],cell**2,c,rh,shape,line)
        stress=suspect|(tested&~quality)|((flags&1)>0)|blended
        unaffected=on&~stress
        eff=p*on;dual=quality&on
        def weighted(b):return p[b].sum()/max(1e-15,p.sum())
        info=dict(counts=counts,controls=comp,gradient=prof,profile_shape=shape,hosts=hosts,galaxies=gals,host=host,
            removed=len(removed),residual_count=int((on&suspect).sum()),usable_count=dual.sum(),stress_count=unaffected.sum(),
            exposure_weight=weighted(quality),problem_weight=weighted(stress),forced_weight=weighted((flags&1)>0),
            signal_members=int(relevant.sum()),unchecked=int((relevant&~tested).sum()),signal_on=on.sum(),
            measured_core_members=eff.sum(),core_effective=eff.sum()**2/max(1.e-15,eff@eff),
            center_nearest_arcsec=min(r[seq],default=-1)*60)
        if host and host['dm'] is not None:
            common=sequence(s,lim,host['dm'],locus,science&clean)
            info['common_core']=int((on&common).sum())
            info['common_bg']=int((off&common).sum())
        if line is not None:
            d=cKDTree(line).query(s[:,:2])[0]
            info.update(track_offset_arcmin=cKDTree(line).query(c)[0],track_xy=line)
            dd=cKDTree(line).query(grid)[0];rg=np.linalg.norm(grid-c,axis=1)
            info['tail_zones']=[dict(width=w,n=int((seq&(r>1.5*rh)&(d<w)).sum()),area=float(((rg>1.5*rh)&(dd<w)).sum()*cell**2)) for w in (4,8,16)]
        saved['core'+str(i)]=ids[on];saved['seq'+str(i)]=ids[seq];saved['p'+str(i)]=p[nc]
        saved['draws'+str(i)]=vec['draws'+str(i)]
        saved['indices'+str(i)]=vec['indices'+str(i)]
        measurements.append(info)
    np.savez_compressed(dest.with_suffix('.npz'),**saved,ids=ids[nc],observed=s[nc],membership_index=nc,flags=h.get('FITBITS',np.full(len(s),-1))[nc],
        masks=h['MASKBITS'][nc],isolated=~blended[nc],problem=suspect[nc],clean=clean[nc],tested=tested[nc],quality=quality[nc])
    save(dest.with_suffix('.json'),dict(state=state,measurements=measurements,excluded=[(i,w) for i,w in bad.items()]))
    print(name,measurements[0]['signal_on'],measurements[0]['controls']['n'],measurements[0]['unchecked'],flush=True)
if __name__=='__main__':run(analyze,'evidence')
