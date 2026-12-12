"""Export observed physical distributions with their exact numeric plotting data."""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
from astropy_healpix import HEALPix
from astropy import units as u
from scripts.v20_selection import read,save
BLUE='#26658f'; TEAL='#00737d'
def export(fig,root,name):
    fig.savefig(root/(name+'.pdf'))
    fig.savefig(root/(name+'.png'),dpi=300)
    plt.close(fig)
def base():
    plt.rcParams.update(plt.rcParamsDefault)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':9,'axes.titlesize':10,'axes.linewidth':.7,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'pdf.fonttype':42,'lines.linewidth':1.3,'savefig.facecolor':'white'})
def sky(root,mask,rows):
    with np.load(mask) as f:bits=f['bits']
    hp=HEALPix(nside=int(np.sqrt(len(bits)/12)),order='ring',frame='galactic')
    # Rasterize the accepted HEALPix display at Galactic pixel centres.
    x=np.linspace(-np.pi,np.pi,721);y=np.linspace(-np.pi/2,np.pi/2,361)
    xx,yy=np.meshgrid((x[1:]+x[:-1])/2,(y[1:]+y[:-1])/2)
    pix=hp.lonlat_to_healpix(-xx*u.rad,yy*u.rad); footprint=bits[pix]>0
    fig,ax=plt.subplots(figsize=(7.1,3.8),subplot_kw={'projection':'aitoff'},layout='constrained')
    from matplotlib.colors import ListedColormap
    ax.pcolormesh(x,y,footprint.astype(int),cmap=ListedColormap(['white','#c8c8c8']),vmin=0,vmax=1,rasterized=True,shading='flat')
    ax.grid(color='.75',lw=.45);ax.set_xticks(np.deg2rad([-120,-60,0,60,120]),labels=['120°','60°','0°','300°','240°']);ax.set(xlabel='Galactic longitude',ylabel='Galactic latitude')
    if rows:
        s=SkyCoord([float(r['ra_deg']) for r in rows],[float(r['dec_deg']) for r in rows],unit='deg').galactic
        ax.scatter(-s.l.wrap_at(180*u.deg).rad,s.b.rad,s=17,c=BLUE,edgecolors='white',linewidths=.3,label='DR11 candidates')
        ax.legend(loc='upper right',frameon=False)
    np.savez_compressed(root/'qualified_sky_values.npz',longitude_east_edges_rad=-x,latitude_edges_rad=y,qualified=footprint)
    export(fig,root,'qualified_sky')
def views(root,rows,draws,known):
    fig,axes=plt.subplots(2,2,figsize=(7.1,6.),layout='constrained')
    specs=[('MV','rh_pc',r'$M_V$ (mag)',r'$r_h$ (pc)'),('MV','distance_kpc',r'$M_V$ (mag)','$D$ (kpc)'),('MV','muV',r'$M_V$ (mag)',r'$\langle\mu_V\rangle_h$ (mag arcsec$^{-2}$)'),('rh_pc','Rgal_kpc',r'$r_h$ (pc)',r'$R_{\rm GC}$ (kpc)')]
    points=[]
    for i,(a,(ab,ord,xlabel,ylabel)) in enumerate(zip(axes.ravel(),specs)):
        for group,marker,col,title in [('dwarf_mw','o','.68','Satellites'),('gc_harris','^','.48','Globular clusters'),('gc_ambiguous','s','.77','Compact systems'),('gc_mw_new','x','.55','Other clusters')]:
            pp=[]
            for r in known:
                if r['class_source']!=group or not all(r[k] for k in ['M_V','r_h_pc','D_kpc']):continue
                mv,rr,dd=map(float,(r['M_V'],r['r_h_pc'],r['D_kpc']))
                if min(rr,dd)<=0:continue
                s=SkyCoord(float(r['ra_deg']),float(r['dec_deg']),unit='deg').galactic
                rg=np.sqrt((8.122-dd*np.cos(s.b.rad)*np.cos(s.l.rad))**2+(dd*np.cos(s.b.rad)*np.sin(s.l.rad))**2+(.0208+dd*np.sin(s.b.rad))**2)
                vv=dict(MV=mv,rh_pc=rr,distance_kpc=dd,muV=mv+21.572+2.5*np.log10(2*np.pi*rr**2),Rgal_kpc=rg)
                pp.append((vv[ab],vv[ord]));points.append(dict(panel=i+1,name=r['name'],group=group,x=vv[ab],y=vv[ord],weight=''))
            if pp:a.scatter(*np.array(pp).T,s=8,marker=marker,color=col,alpha=.65,label=title,linewidths=.4,rasterized=True)
        for r in rows:
            d=draws[r['name']];xx=d[ab];yy=d[ord]
            for j,m in enumerate(d['modes']):
                k=(d['dm']>=m['range'][0])&(d['dm']<=m['range'][1])
                if m['mass']<.1 or not k.any():continue
                q=np.percentile(xx[k],[16,50,84]);v=np.percentile(yy[k],[16,50,84])
                rec=r.get('recommendation','supported');status=r.get('size_status','consistent_with_refined_profile')
                col={'supported':BLUE,'additional_data_needed':TEAL,'explained_by_environment_or_artifact':'.5'}[rec]
                solid=j==0 and rec=='supported' and status=='consistent_with_refined_profile'
                marker='v' if status=='radius_grid_edge' else 'o' if j==0 else 'D'
                bound=r.get('radius_bound_type') if j==0 else None
                arrows={}
                if bound and 'rh_pc' in (ab,ord):
                    length=r['radius_bound_pc'];upper=bound.endswith('upper')
                    radius=np.array([length*.75,length,length*1.25])
                    if ab=='rh_pc':
                        q=radius;arrows['xuplims' if upper else 'xlolims']=True
                    else:
                        v=radius;arrows['uplims' if upper else 'lolims']=True
                a.errorbar(q[1],v[1],**arrows,xerr=[[q[1]-q[0]],[q[2]-q[1]]],yerr=[[v[1]-v[0]],[v[2]-v[1]]],color=col,fmt=marker,mfc=col if solid else 'white',ms=2+1.7*m['mass'],lw=.45,alpha=.68 if rec=='supported' else .42)
                points.append(dict(panel=i+1,name=r['name'],group='DR11 '+rec+' '+status,x=q[1],y=v[1],weight=m['mass']))
        if ab=='rh_pc':a.set_xscale('log')
        if ord!='muV':a.set_yscale('log')
        else:a.invert_yaxis()
        a.set(xlabel=xlabel,ylabel=ylabel);a.text(.025,.97,'abcd'[i],transform=a.transAxes,va='top',fontsize=10,fontweight='bold')
        if i==0:a.legend(frameon=False,fontsize=8,ncol=2)
        if i==1 and rows:
            from matplotlib.lines import Line2D
            a.legend(handles=[Line2D([],[],marker='o',linestyle='none',color=c,markerfacecolor=fc,label=lab,markersize=4) for c,fc,lab in [(BLUE,BLUE,'Supported'),(TEAL,'white','Needs data'),('.5','white','Environment')]],frameon=False,fontsize=8)
    save(root/'physical_context_values.csv',points);export(fig,root,'physical_context')
def selection(root,rows,draws,stats,complete):
    fig,axes=plt.subplots(1,3 if complete else 2,figsize=(7.1,2.8),layout='constrained')
    if complete:
        a=axes[0];vs=np.concatenate([draws[r['name']]['MV'] for r in rows]) if rows else np.array([0.])
        bins=np.arange(np.floor(vs.min())-.5,np.ceil(vs.max())+1.5,.5);h=np.zeros(len(bins)-1)
        for r in rows:h+=np.histogram(draws[r['name']]['MV'],bins)[0]/len(draws[r['name']]['MV'])
        assert np.isclose(h.sum(),len(rows));a.stairs(h,bins,color=BLUE)
        save(root/'observed_luminosity_values.csv',[dict(MV_lo=b,MV_hi=e,expected_objects=n) for b,e,n in zip(bins,bins[1:],h)])
        a.set(xlabel=r'$M_V$ (mag)',ylabel='Observed candidates / 0.5 mag')
    a,b=axes[-2:];ts=read(stats/'compact_efficiency.csv');cs=read(stats/'resolved_content.csv')
    for k,shift,c,marker,label in [('blind',-.05,'.42','s','Spatial'),('postselection',.05,TEAL,'o','Automatic')]:
        for ax,sub,x in [(a,[r for r in ts if r['expected_MV_proxy']=='all'],np.array([3.,10.,30.])*(1+shift)),(b,cs,np.arange(len(cs))+shift)]:
            y=np.array([float(r[k+'_fraction']) for r in sub]);lo=np.array([float(r[k+'_lo']) for r in sub]);hi=np.array([float(r[k+'_hi']) for r in sub])
            ax.errorbar(x,y,yerr=np.maximum(0,[y-lo,hi-y]),fmt=marker,color=c,ms=4,lw=1.2,capsize=2,label=label)
    from matplotlib.ticker import NullFormatter
    a.set_xscale('log');a.xaxis.set_minor_formatter(NullFormatter());a.set_xticks([3,10,30],labels=['3','10','30']);a.set(xlabel=r'Injected $r_h$ (pc)',ylabel='Recovery fraction',ylim=(-.045,1.05));b.set(xlabel='Selected injected stars',ylim=(-.045,1.05))
    b.set_xticks(range(len(cs)),labels=[f"{r['n_selected_lo']}–{r['n_selected_hi']}" for r in cs],rotation=24)
    a.legend(frameon=False);[ax.text(.48,.97,'abc'[i],ha='center',va='top',transform=ax.transAxes,fontsize=10) for i,ax in enumerate(axes)]
    export(fig,root,'luminosity_selection' if complete else 'measured_selection')

def controls(root, evidence, control_rows):
    """Show test performance and the scale calibration with named weak systems."""
    fig,axes=plt.subplots(1,2,figsize=(7.1,3.25),layout='constrained')
    a,b=axes
    data=[];size=[]
    for group,style,col in [('calibration','-','.28'),('validation','--','.58')]:
        v=np.sort([r['score'] for r in control_rows if r['cohort']==group])
        y=np.arange(1,len(v)+1)/len(v)
        a.step(v,y,where='post',color=col,linestyle=style,label=f'{group.capitalize()} ({len(v)})')
        data.extend(dict(cohort=group,score=x,empirical_fraction=h) for x,h in zip(v,y))
    a.axvline(evidence['control_score'],color='k',ls=':',lw=1.1,label='Registered threshold')
    for name,key,lit,mark,lev in [('DELVE 4','control-119',4.7716,'o',.14),('DELVE 5','control-24',4.7018,'s',.24)]:
        v=evidence['controls'][key];x=v['score'];lo,med,hi=v['properties']['rh_pc']
        a.plot(x,lev,mark,color=TEAL,ms=4);a.annotate(name,(x,lev),xytext=(3,-6),textcoords='offset points',fontsize=7)
        j=len(size);b.errorbar(med,j,xerr=[[med-lo],[hi-med]],fmt=mark,ms=5,color=TEAL,lw=1.2,label='Native fit, 68%' if j==0 else None)
        b.plot(lit,j,'x',color='k',ms=6,label='Published size' if j==0 else None)
        size.append(dict(name=name,score=x,published_rh_pc=lit,rh_pc=med,lo=lo,hi=hi))
    a.set(xscale='symlog',xlabel='Native log evidence ratio',ylabel='Fraction of selected control peaks',ylim=(-.02,1.04))
    a.legend(fontsize=6.5,frameon=False,loc='upper left')
    b.set(xlabel=r'Circularized $r_h$ (pc)',yticks=[0,1],yticklabels=['DELVE 4','DELVE 5'],ylim=(-.65,1.75))
    b.legend(fontsize=7,frameon=False,loc='upper right')
    for label,ax in zip('ab',axes):ax.text(.97,.04,label,transform=ax.transAxes,ha='right',fontsize=10,fontweight='bold')
    save(root/'control_score_values.csv',data);save(root/'weak_control_values.csv',size)
    export(fig,root,'weak_control_calibration')
