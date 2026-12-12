"""Cross population and sky resampling for the existing 100 kpc sample."""
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from scripts.v20_figures import export,base,BLUE,TEAL
from scripts.v20_selection import read,save,selected
from scripts.v22_audit import save as dump

def responses(root,folder):
    base();folder.mkdir(exist_ok=True,parents=True)
    stats=root.parent/'candidate_completion_20261212/delivery/supporting'
    trial=read(stats/'recovered_injection_structures.csv')
    stages=selected(read(Path('results/v14/repeat_full/statistics/all_trial_diagnostics.csv')))
    radial=read(root/'radial.csv')
    eff=read(stats/'compact_efficiency.csv')
    fig,ax=plt.subplots(2,2,figsize=(7.1,5.95),layout='constrained')
    for j,m in enumerate([-3.,-1.5]):
        a=ax[0,j];rows=sorted([r for r in eff if r['expected_MV_proxy']!='all' and float(r['expected_MV_proxy'])==m],key=lambda v:float(v['rh_pc']))
        for q,(e,col,symbol,text) in enumerate([('blind',BLUE,'o','Position'),('postselection',TEAL,'s','Automatic endpoint')]):
            for i,row in enumerate(rows):
                v,lo,hi=[float(row[e+'_'+f]) for f in ('fraction','lo','hi')]
                x=i+(q-.5)*.18
                a.scatter(x,v,s=19,color=col,marker=symbol,label=text if i==0 else None)
                if hi>lo:a.errorbar(x,v,[[v-lo],[hi-v]],fmt='none',color=col,lw=1,capsize=2)
                if not q and m==-1.5:a.text(i,.055,'0/24',ha='center',fontsize=8)
        a.set(xticks=[0,1,2],xticklabels=['3','10','30'],xlabel='Input half-light radius (pc)',ylabel='Recovery fraction',xlim=(-.4,2.4),ylim=(-.065,1.11))
        a.set_title(f'Input $M_V$ proxy = {m:g} mag')
    ax[0,1].legend(frameon=False,loc='center')
    a=ax[1,0];psf=read(Path('results/v14/repeat_full/statistics/bright_cell_neighbour_diagnostic.csv'))
    stageplot=[]
    for rad,col,mark in [(3,BLUE,'o'),(10,TEAL,'s'),(30,'.45','^')]:
        ss=[v for v in psf if v['background_neighbour_stratum']=='all' and float(v['rh_pc'])==rad]
        x=[.5*(float(v['g_lo'])+float(v['g_hi'])) for v in ss]
        vals=[int(v['psf'])/int(v['exposed']) for v in ss];stageplot.extend(ss)
        a.plot(x,vals,color=col,label=str(rad)+' pc',marker=mark,ms=3)
    a.legend(frameon=False);a.set(xlabel='Injected g (mag)',ylabel='PSF / exposed',ylim=(-.04,1.07))
    save(folder/'point_source_bins.csv',stageplot)
    a=ax[1,1];a.loglog([.6,180],[.6,180],ls='--',c='.6',lw=1)
    for j,(tag,col,marker,label) in enumerate([('fixed_dm_free_center',BLUE,'o','Fixed distance'),('free_distance',TEAL,'s','Free distance')]):
        ss=[v for v in trial if v['fit']==tag and v['available']=='True']
        assert len(ss)==39
        for i,v in enumerate(ss):
            xx=float(v['true_rh_pc'])*np.exp((j-.5)*.17+.012*((i%11)-5))
            y=float(v['rh_pc']);lo=float(v['rh_pc_lo']);hi=float(v['rh_pc_hi'])
            a.errorbar(xx,y,yerr=[[y-lo],[hi-y]],fmt=marker,ms=2.3,lw=1,color=col,alpha=.58,label=label if i==0 else None)
    a.set(xlim=(1.7,60),xticks=[3,10,30],xticklabels=['3','10','30'],xlabel='Input half-light radius (pc)',ylabel='Fitted half-light radius (pc)')
    a.legend(loc='lower right',frameon=False)
    from matplotlib.ticker import NullFormatter
    ax[1,1].xaxis.set_minor_formatter(NullFormatter())
    ax[1,0].set_xlim(20.4,24.3)
    ax[1,0].set_ylim(-.04,1.13)
    ax[1,0].set_xticks([21,22,23,24])
    for tag,a in zip('abcd',ax.flat):a.text(.04,.95,tag,va='top',transform=a.transAxes,fontsize=10,fontweight='bold',bbox=dict(facecolor='white',edgecolor='none',pad=1))
    export(fig,folder,'compact_response')
    rng=np.random.default_rng(2212);radrows=[]
    for rh in [3,10,30]:
        for cell in (0,1,2,4):
            for g in ('all','20-22'):
                sub=[v for v in radial if float(v['radius'])==rh and float(v['brightness'])==-3 and int(v['r_over_rh_lo'])==cell and v['g']==g]
                sites=sorted(set(v['site'] for v in sub));ids=sorted(set(v['population'] for v in sub))
                assert len(sub)==24 and len(sites)==3 and len(ids)==8
                fields=['rendered','exposed','assigned','psf','selected'];counts=np.zeros((8,3,5))
                for v in sub:counts[ids.index(v['population']),sites.index(v['site'])]=[int(v[f]) for f in fields]
                d=counts[rng.integers(8,size=(4096,8,1)),rng.integers(3,size=(4096,1,3))].sum((1,2));d=d[d[:,1]>0]
                limits=np.quantile(d[:,3]/d[:,1],[.025,.975]) if len(d) else [None,None]
                radrows.append(dict(rh=rh,r_over_rh_lo=cell,g=g,**dict(zip(fields,counts.sum((0,1)))),lo=limits[0],hi=limits[1]))
    save(folder/'radial_transfer.csv',radrows)
    save(folder/'trial_input.csv',stages)
    save(folder/'paired_radius.csv',selected(read(Path('results/v14/paired_radius/full_stage_pairs.csv'))))
    save(folder/'efficiency.csv',eff);save(folder/'radius_recovery.csv',trial)
if __name__=='__main__':
    root=Path(sys.argv[1]);responses(root,root/'delivery/figures')
