"""Fixed survey63 page with native-context density and frozen science panels."""
from pathlib import Path
import numpy as np
import matplotlib as mpl
from ls_satsearch.paper_diagnostic import draw
from scripts.v22_evidence import field_data,read,maskdata,sequence,save
from scripts.v22_support import run

def render(job, *, mode=0, folder=None):
    root,k,name=job
    if folder is None:
        if mode:raise ValueError("Alternative basins require a separate destination")
        folder=root/"atlas"
    if (folder/(name+'.json')).exists():return
    h=field_data(job)
    result=read(root/'evidence'/(name+'.json'))
    st=result['state']['native'][mode];c=st['center'];cfg=h['cfg'];lim=st['limits'];f=h['f']
    with np.load(root.parent/'candidate_completion_20261212/loci'/(k+'.npz')) as z:
        locus=z['locus'+str(st['template'])]
    with np.load(root/'evidence'/(name+'.npz')) as z:
        ix=z['membership_index'];prob=z[f'p{mode}'];core=z[f'core{mode}']
        assert np.array_equal(h['ids'][ix],z['ids'])
    bad=set(tuple(v[0]) for v in result['excluded'])
    s=h['stars'];e=h['ext'];clean=np.array([tuple(i) not in bad for i in h['ids']])
    star=sequence(s,lim,st['dm'],locus,clean)
    ext=sequence(e,lim,st['dm'],locus,np.ones(len(e),bool))
    select=maskdata(h,s)&clean&(s[:,2:4]>=14).all(1)&(s[:,2:4]<=lim).all(1)
    valid=select[ix];ix=ix[valid];prob=prob[valid]
    ids=h['ids'][select&star&(np.linalg.norm(s[:,:2]-c,axis=1)<=1.5*st['rh_arcmin'])]
    assert np.array_equal(core,ids)
    ix=np.cumsum(select)[ix]-1
    cfg.update(g_max=round(lim[0],3),r_max=round(lim[1],3))
    y,x=np.where(h['display']);step=h['pix']
    context=dict(pixels=h['start']+(np.column_stack([x,y])+.5)*step-c,stars=s[star&maskdata(h,s,'display'),:2]-c,extended=e[ext&maskdata(h,e,'display'),:2]-c)
    area=np.zeros((round(2*f.limit/step),)*2,bool);area[np.ix_(h['y'],h['x'])]=h['science']
    sel=(star[select],e[ext&maskdata(h,e),:2]-c)
    metrics={}
    with mpl.rc_context(rc=mpl.rcParamsDefault):
        mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.linewidth':.8})
        for scale,width,sigma in [('wide',1.5,1.62),('core',.5,.5)]:
            stem=folder/(name+'-'+scale);source=stem.with_suffix('.npz')
            info=draw(stem,name,f,area,None,s[select],None,None,(None,None,locus),cfg,st,dict(profile_integral=st['integral'],ts=0),
                ix,prob,width,sigma,selection=sel,formats=('png',),dpi=165,review_display=True,membership_label=r'$p_{\rm mem}$',
                fit_label='Native gr membership  ·  density contours: native edge (gray), survey boundary (blue)',
                plotted_data=source,context=context)
            assert info['core_cmd_star_count']==len(core)
            with np.load(source) as z:
                den=z['stars_density'];raw=z['context_area']<.5*.25**2;part=z['science_area']<.5*.25**2
                good=np.isfinite(den);contrast=z['nominal_z']
                metrics[scale]=dict(core=len(core),blank_density=(~good).mean(),raw_hole=raw.mean(),partition=(~raw&part).mean(),
                                    kernel_over_hole=(raw&good).mean(),contrast_blank=(~np.isfinite(contrast)).mean(),contrast_saturated=(abs(contrast)>=4).mean())
    save(folder/(name+'.json'),metrics)
    print(name,metrics['wide']['core'],flush=True)
if __name__=='__main__':run(render,'atlas')
