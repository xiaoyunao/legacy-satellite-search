"""Publication figures from the measured catalog and registered CCD experiments."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scripts.v20_figures import BLUE,TEAL,base,export
from scripts.v20_selection import read,save

def injection(root,stats):
    rows=read(stats/'compact_efficiency.csv')
    fig,axes=plt.subplots(1,2,figsize=(7.1,3.2),sharey=True,layout='constrained')
    for i,(a,mag) in enumerate(zip(axes,['-3.0','-1.5'])):
        sub=[v for v in rows if v['expected_MV_proxy']==mag]
        for endpoint,col,shift,mark,label in [('blind',BLUE,-.08,'o','Spatial recovery'),('postselection',TEAL,.08,'s','Automatic selection')]:
            x=np.array([0.,1.,2.])+shift;y=np.array([float(v[endpoint+'_fraction']) for v in sub])
            a.scatter(x,y,color=col,marker=mark,s=24,label=label,zorder=3)
            for j,(v,mid) in enumerate(zip(sub,y)):
                lo,hi=float(v[endpoint+'_lo']),float(v[endpoint+'_hi'])
                if i==0:
                    a.annotate(f"{v[endpoint+'_count']}/24",(x[j],mid),xytext=(-3 if shift<0 else 3,4),textcoords='offset points',ha='right' if shift<0 else 'left',fontsize=8,color=col)
                if hi>lo:a.errorbar(x[j],mid,yerr=[[max(0,mid-lo)],[max(0,hi-mid)]],fmt='none',color=col,capsize=2,lw=1)
            if i==1 and endpoint=='blind':
                for j in range(3):a.text(j,.07,'0/24',ha='center',color='.28',fontsize=8)
        a.set(xlim=(-.52,2.52),ylim=(-.06,1.08),xticks=[0,1,2],xticklabels=['3 (6.2″)','10 (20.6″)','30 (61.9″)'],xlabel=r'Injected $r_h$ in pc (angular size)')
        a.set_title(r'Target $V$ proxy = '+mag,pad=6)
        a.text(.025,.97,'ab'[i],transform=a.transAxes,va='top',fontsize=10,fontweight='bold')
    axes[0].set_ylabel('Fraction recovered at 100 kpc');axes[1].legend(loc='center',frameon=False)
    export(fig,root,'measured_selection')
    src=Path('results/v14/repeat_full/statistics/bright_cell_neighbour_diagnostic.csv')
    rr=[v for v in read(src) if v['background_neighbour_stratum']=='all']
    fig,a=plt.subplots(figsize=(4.8,3.0),layout='constrained')
    for rad,col,mark in [('3',BLUE,'o'),('10',TEAL,'s'),('30','.45','^')]:
        ss=[v for v in rr if v['rh_pc']==rad];xx=[.5*(float(v['g_lo'])+float(v['g_hi'])) for v in ss]
        for v in ss:v['psf_per_exposed']=int(v['psf'])/int(v['exposed'])
        a.plot(xx,[v['psf_per_exposed'] for v in ss],color=col,marker=mark,label=rad+' pc')
    a.legend(frameon=False);a.set(xlabel='Injected native g (mag)',ylabel='Recovered point sources / exposed stars',ylim=(0,1.04))
    save(root/'point_source_retention.csv',rr);export(fig,root,'point_source_retention')

def populations(root,rows,data):
    from scripts.v20_figures import views
    refs=read(Path('references/census_comparison/lvdb_20261212.csv'))
    views(root,rows,data,refs)
    selected=[v for v in rows if v['light_status']=='conditionally_supported']
    all_draw=[data[r['name']]['MV'] for r in selected]
    lo=min((v.min() for v in all_draw),default=-4);hi=max((v.max() for v in all_draw),default=1)
    bins=np.arange(np.floor(lo)-.5,np.ceil(hi)+1,.5)
    mat=np.array([np.histogram(v,bins)[0]/len(v) for v in all_draw])
    mass=mat.sum(0) if len(selected) else np.zeros(len(bins)-1)
    assert np.isclose(mass.sum(),len(selected))
    save(root/'observed_luminosity_bins.csv',[dict(MV_lo=l,MV_hi=h,posterior_expected_objects=n,sample_objects=len(selected)) for l,h,n in zip(bins,bins[1:],mass)])
    fig,ax=plt.subplots(figsize=(4.8,3),layout='constrained')
    ax.stairs(mass,bins,color=BLUE,fill=True,alpha=.65);ax.set(xlabel=r'$M_V$ (mag)',ylabel='Observed objects per 0.5 mag')
    ax.text(.05,.94,f'{len(selected)} supported objects with stable light',transform=ax.transAxes,va='top')
    export(fig,root,'observed_luminosity')
