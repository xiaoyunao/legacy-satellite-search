"""Render the approved wide/core source diagnostics for qualified public names."""
from pathlib import Path
import json,sys
import numpy as np
import matplotlib as mpl
from ls_satsearch.data import Field
from ls_satsearch.search import CMD
from ls_satsearch.paper_diagnostic import draw
from scripts.v21_loci import field_loci
from scripts.v20_inputs import read,write_json

def render(out,key,name,folder,representative=False, publication_only=False):
    p=read(out/'physical'/(key+'.json'));ad=p['adopt']
    with np.load(out/'fields'/(key+'.npz')) as f:
        field=Field(**json.loads(str(f['field'])));cfg=json.loads(str(f['config']))
        area=np.unpackbits(f['area'])[:np.prod(f['shape'])].reshape(f['shape']).astype(bool)
        stars=f['stars'];ids=f['ids'];ext=f['ext'];model=f['model'+str(ad['template'])]
    with np.load(out/'physical'/(key+'.npz')) as d:
        ix=d['indices_native'];prob=d['p_mem']
        assert np.array_equal(ids[ix],d['source_id']) and ((prob>=0)&(prob<=1)).all()
    limits=np.asarray(read(out/'inference'/p['source_grid']/(key+'.json'))['limits'])
    def in_sample(cat):
        return ((cat[:,2:4]>=14)&(cat[:,2:4]<=limits)).all(axis=1)
    keep=in_sample(stars)
    if not keep[ix].all():raise ValueError('membership outside registered fit sample')
    ix=np.cumsum(keep)[ix]-1
    stars=stars[keep];ext=ext[in_sample(ext)]
    cfg.update(g_max=round(float(limits[0]),3),r_max=round(float(limits[1]),3))
    fit={'profile_integral':ad['integral'],'ts':0}
    iso=field_loci(out,key)[0][ad['template']]
    use=CMD.top_hat(stars[:,2:4],stars[:,4:6],ad['dm'],iso)
    good=CMD.top_hat(ext[:,2:4],ext[:,4:6],ad['dm'],iso) if len(ext) else []
    xy=ext[good,:2]-[ad['x'],ad['y']]
    folder.mkdir(parents=True,exist_ok=True)
    with mpl.rc_context(rc=mpl.rcParamsDefault):
        mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.linewidth':.8})
        for scale,width,sigma in [('wide',1.5,1.62),('core',.5,.5)]:
            if publication_only:continue
            stem=folder/(name+'-'+scale)
            draw(stem,name,field,area,None,stars,None,None,(None,None,iso),cfg,ad,fit,ix,prob,width,sigma,selection=(use,xy),
                 formats=('png',),dpi=165,review_display=True,membership_label=r'$p_{\rm mem}$',fit_label='Native photometric membership',
                 plotted_data=folder/(stem.name+'-values.npz'))
        if representative:
            with mpl.rc_context({'font.size':8,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'axes.titlesize':10,'axes.linewidth':.7}):
                folder=folder.parent/'figures';folder.mkdir(exist_ok=True)
                draw(folder/name,name,field,area,None,stars,None,None,(None,None,iso),cfg,ad,fit,ix,prob,.5,.5,selection=(use,xy),
                     formats=('png','pdf'),dpi=300,review_display=True,membership_label=r'$p_{\rm mem}$',fit_label='Native photometric membership',figure_size=(7.1,4.7),plotted_data=folder/(name+'-values.npz'))
if __name__=='__main__':
    out=Path(sys.argv[1])
    if sys.argv[2:]==['publication']:
        names=read(out/'reconciliation.json')['mapping']
        for k in ('DR11-C001','DR11-C038','DR11-C127'):
            render(out,k,names[k],out/'package/atlas',True,True)
        sys.exit(0)
    if sys.argv[2:]==['controls']:
        for key,label in [('control-119','DELVE 4'),('control-24','DELVE 5')]:
            render(out,key,label,out/'package/validation/atlas',True)
        sys.exit(0)
    d=read(out/'selection.json');mapping=d['mapping']
    if not d['frozen']:raise ValueError('candidate release is not frozen')
    props={k:read(out/'physical'/(k+'.json')) for k in mapping}
    reps=set()
    if mapping:
        reps.update([min(mapping,key=lambda k:props[k]['properties']['rh_pc'][1]),max(mapping,key=lambda k:props[k]['properties']['rh_pc'][1]),max(mapping,key=lambda k:len(props[k]['modes']))])
    for k,n in mapping.items():render(out,k,n,out/'package/atlas',k in reps)

