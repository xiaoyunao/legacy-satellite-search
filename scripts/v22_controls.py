"""Disjoint local comparisons. Depth is coadd PSF inverse variance in both bands."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

def positions(c,rad,host):
    if host:
        r=host['major']*host['elliptical_radius']
        steps=int(np.clip(np.ceil(2*np.pi*r/max(.25,rad/2)),72,8192))
        t=2*np.pi*np.arange(steps)/steps+host['theta'];a=np.deg2rad(host['pa']);q=host['q']
        return host['center']+r*np.column_stack([np.cos(t)*np.sin(a)+q*np.sin(t)*np.cos(a),np.cos(t)*np.cos(a)-q*np.sin(t)*np.sin(a)])
    t=np.arange(72)*2*np.pi/72
    return c+max(3*rad,4.)*np.column_stack([np.cos(t),np.sin(t)])

def match(stars,seq,c,rh,host,area,depth,start,pixel,old=False):
    rad=max(.35,1.5*rh) if old else 1.5*rh
    tree=cKDTree(stars[:,:2]);ax=((np.arange(51)+.5)/51*2-1)*rad
    offset=np.stack(np.meshgrid(ax,ax),axis=-1).reshape(-1,2)
    offset=offset[np.linalg.norm(offset,axis=1)<rad]
    def sample(pos):
        x,y=np.floor((offset+pos-start)/pixel).astype(int).T
        good=(x>=0)&(x<area.shape[1])&(y>=0)&(y<area.shape[0])
        x,y=x[good],y[good];ok=area[y,x]
        v=depth[:,y[ok],x[ok]].astype(float)
        valid=(v>0).all(0)
        mag=np.median(v[:,valid],axis=1) if valid.sum()>=max(1,.9*len(valid)) else None
        idx=np.asarray(tree.query_ball_point(pos,rad),int)
        sub=stars[idx];faint=sub[(sub[:,2]>21)&(sub[:,2]<23)&(sub[:,4:6]>0).all(1)]
        prev=np.median(faint[:,2:4]-2.5*np.log10(5*faint[:,4:6]/1.085736),axis=0) if len(faint)>=3 else None
        return dict(xy=pos,coverage=ok.sum()/len(good),depth=mag,legacy=prev,nf=len(faint),count=int(seq[idx].sum()))
    target=sample(c);chosen=[];legacy=[];common=[];cv=target['coverage']
    def depth_ok(v,key):
        return v[key] is not None and target[key] is not None and abs(v[key]-target[key]).max()<=.45
    def isolated(pos,rows):return all(np.linalg.norm(pos-v['xy'])>=2.1*rad for v in rows)
    for pos in positions(c,rad,host):
        if np.linalg.norm(pos-c)<2.1*rad or np.any(abs(pos-c)>45):continue
        a=isolated(pos,chosen);b=isolated(pos,legacy) if old else False
        if not (a or b):continue
        v=sample(pos)
        if cv<=0 or v['coverage']<.65 or abs(v['coverage']-cv)>.12:continue
        if a and depth_ok(v,'depth'):chosen.append(v)
        if b and depth_ok(v,'legacy'):legacy.append(v)
    scaled=[v['count']*cv/v['coverage'] for v in chosen]
    return dict(target=target,apertures=chosen,legacy=legacy,area_scaled=scaled,
                star_rule_lost=sum(v['nf']<3 or target['nf']<3 for v in chosen),
                empty=sum(v['count']==0 for v in chosen),median=np.median(scaled) if scaled else None,
                exceed=sum(v>=target['count'] for v in scaled),n=len(chosen))
