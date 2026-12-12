"""Physical plates for the fixed DR11 master, including exact plotted inputs."""
from pathlib import Path
import sys,json,shutil
import numpy as np
from scipy.stats import chi2
from matplotlib import pyplot as plt, ticker
from matplotlib.patches import Ellipse,Circle
from scripts.v22_author import read,write,rows,table

BLUE,TEAL,ALT,GRAY='#26658F','#00737D','#D17A22','#8A8A8A'
STYLE={'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','font.size':9,
       'axes.labelsize':9,'axes.titlesize':9,'axes.linewidth':.7,'lines.linewidth':1.3,
       'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'legend.frameon':False,
       'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
       'pdf.fonttype':42,'savefig.facecolor':'white','axes.titlepad':5}


def sheet(h):
    return plt.figure(figsize=(178/25.4,h/25.4),layout='constrained')


def export(fig,panels,folder,stem):
    for j,a in enumerate(panels):
        a.text(.035,.965,chr(97+j),fontsize=10,transform=a.transAxes,va='top',
               bbox=dict(facecolor='white',edgecolor='none',pad=.8,alpha=.85),zorder=12)
    for ext in ['pdf','png']:fig.savefig(folder/(stem+'.'+ext),dpi=300)
    plt.close(fig)


def profile(a,g,ghost=None):
    edges=np.array(g['bin_edges'])
    x=np.sqrt(.5*(edges[1:]**2+edges[:-1]**2))
    area=np.array(g['area']);area[area<=0]=np.nan
    if ghost:
        assert np.allclose(ghost['area'],g['area'])
        a.scatter(x,np.array(ghost['n'])/area,facecolor='none',edgecolor=ALT,s=22,label='Before image cuts')
    for key,color,style,label in [('field',GRAY,'--','Field'),('plus',BLUE,'-','Field + localized component')]:
        y=np.array(g[key])/area;err=np.array(g[key+'_error'])/area
        a.plot(x,y,color=color,ls=style,label=label)
        a.fill_between(x,y-err,y+err,color=color,alpha=.14,lw=0)
    y=np.array(g['n'])
    lo=y-.5*chi2.ppf(.15865,2*np.maximum(y,1))*(y>0)
    hi=.5*chi2.ppf(.84135,2*(y+1))-y
    a.errorbar(x,y/area,yerr=np.array([lo,hi])/area,fmt='o',ms=2.5,color='black',lw=.7)
    a.set(xscale='log',xlabel='Radius (arcmin)',ylabel=r'Stars (arcmin$^{-2}$)')
    a.xaxis.set_major_locator(ticker.FixedLocator([v for v in (.1,.3,1,3,10,30) if x.min()*.94<=v<=x.max()*1.05]))
    a.xaxis.set_major_formatter(ticker.FuncFormatter(lambda v,_:f'{v:g}'))
    a.xaxis.set_minor_formatter(ticker.NullFormatter())
    a.margins(x=.09,y=.14)


def curve(loc,t):
    k=str(t['template'])
    c=loc['locus'+k]+t['dm']
    starts=json.loads(str(loc['segments'+k]))['locus_starts']
    return np.split(c,starts[1:])


def examples(base,out,paper):
    fig=sheet(175)
    axes=fig.subplots(4,3,gridspec_kw={'width_ratios':[1,1.26,1.22]})
    for i,n in enumerate(['007','002','013','092']):
        name='DR11-'+n
        e=out/'evidence'/name
        d=read(e/'evidence.json')
        assert d['interpretation']['mode']==0 and d['interpretation']['disposition'].startswith('photometric')
        t=d['state']['native'][0]
        src=base/'panels'/('density'+n+'.npz' if n!='013' else name+'-core.npz')
        with np.load(src) as z:
            den=z['stars_density'];area=z['science_area'];native=z['context_area']
        a=axes[i,0]
        a.set_facecolor('#dedbd6')
        a.imshow(den,origin='lower',extent=[-15,15]*2,cmap='Greys',vmin=0,vmax=max(.03,np.nanquantile(den,.999)),interpolation='nearest')
        for layer,color in [(area,BLUE),(native,GRAY)]:
            if layer.min()<.03125:
                a.contour(np.arange(-14.875,15,.25),np.arange(-14.875,15,.25),layer,levels=[.03125],colors=color,linewidths=.34,alpha=.7)
        a.set(xlim=(15,-15),ylabel='North (′)',title=name)
        a=axes[i,1]
        with np.load(e/'members.npz') as z:
            stars=z['observed'];p=z['p0']
            core=np.linalg.norm(stars[:,:2]-t['center'],axis=1)<=1.5*t['rh_arcmin']
        idx=np.where(core)[0];idx=idx[p[idx].argsort()]
        g,r,eg,er=stars[idx,2:6].T
        np.savez_compressed(paper/f'native-{n}.npz',indices=idx,stars=stars[idx],p=p[idx],density=den,area=area,native=native)
        a.errorbar(g-r,g,xerr=np.hypot(eg,er),yerr=eg,fmt='none',ecolor='.71',lw=.5,alpha=.6,rasterized=True)
        a.scatter(g-r,g,color='.67',s=5,lw=0,rasterized=True)
        keep=p[idx]>.02
        im=a.scatter((g-r)[keep],g[keep],c=p[idx][keep],s=10,cmap='viridis',vmin=0,vmax=1,lw=0,rasterized=True,zorder=4)
        with np.load(e/'loci.npz') as z:
            for j,v in enumerate(d['state']['native']):
                for seg in curve(z,v):
                    a.plot(seg[:,0]-seg[:,1],seg[:,0],color=[TEAL,ALT,GRAY][j],ls=['-','--',':'][j],lw=1)
        a.set(xlim=(-.49,1.22),ylim=(24,15.1),ylabel=r'$g_0$')
        if n=='013':a.set_title('  /  '.join(f'{w:.2f}' for w in d['interpretation']['weights']))
        a=axes[i,2];profile(a,d['measurements'][0]['gradient'])
        a.set_xlabel('')
    for a,s in zip(axes[-1],['East (′)',r'$(g-r)_0$','Radius (arcmin)']):a.set_xlabel(s)
    fig.colorbar(im,ax=axes[:,1],orientation='horizontal',fraction=.025,pad=.012,aspect=26,label='Membership weight')
    axes[0,1].set_title('Native photometry')
    axes[0,2].set_title('Radial density')
    export(fig,axes.flat,paper,'fig1_populations')


def environments(base,out,paper):
    fig=sheet(136);axes=fig.subplots(2,2,gridspec_kw={'width_ratios':[1,1.38]})
    for i,(n,title) in enumerate([('058','NGC 3079'),('092','Sagittarius')]):
        e=out/'evidence'/('DR11-'+n)
        d=read(e/'evidence.json');t=d['state']['native'][0];m=d['measurements'][0]
        with np.load(base/f'figures/host-{n}.npz') as z:host=dict(z)
        a=axes[i,0]
        r,iv,ext,ctr=[host[k] for k in ['r','iv','half','center']]
        assert np.allclose(t['center']-host['origin'],ctr)
        a.set_facecolor('#dedbd6')
        a.imshow(np.where(iv>0,np.arcsinh(r*np.sqrt(np.maximum(iv,0))/2),np.nan),origin='lower',
                 extent=[-ext,ext]*2,cmap='Greys',vmin=-1.6,vmax=4 if not i else 2)
        dx,dy,major,q,pa=host['geometry']
        if i:major*=m['profile_shape']['elliptical_radius']
        a.add_patch(Ellipse((dx,dy),major*2,major*2*q,angle=90-pa,fill=False,ec=TEAL,lw=1.1))
        a.add_patch(Circle(ctr,1.5*t['rh_arcmin'],fill=False,ec=BLUE,ls='--'))
        with np.load(e/'members.npz') as z:
            idx=np.argsort(-z['p0'])[:20]
            pts=z['observed'][idx,:2]-host['origin']
        a.scatter(*pts.T,s=18,facecolor='none',edgecolor=BLUE,lw=.75)
        a.set(xlim=(ext,-ext),ylim=(-ext,ext),title='DR11-'+n+'   /   '+title,xlabel='East (arcmin)',ylabel='North (arcmin)')
        np.savez_compressed(paper/f'host-{n}.npz',**host,contributors=pts,indices=idx)
        a=axes[i,1]
        pre=m['gradient']
        profile(a,pre if i else d['comparisons']['cleaned'],None if i else pre)
        a.legend(loc='upper right',handlelength=1.35)
        a.set_title('CMD-selected sources' if i else 'After image cuts')
    export(fig,axes.flat,paper,'fig5_environments')


def response(pub,paper):
    fig=sheet(130)
    gs=fig.add_gridspec(2,2,height_ratios=[1,.84])
    a,b,c=[fig.add_subplot(g) for g in (gs[0,0],gs[0,1],gs[1,:])]
    for i,(r,col,marker) in enumerate(zip([3,10,30],[BLUE,TEAL,ALT],['o','s','^'])):
        sub=[v for v in rows(pub/'radial_transfer.csv') if v['g']=='20-22' and int(v['rh'])==r][:3]
        f=lambda k:np.array([float(v[k]) for v in sub])
        x=np.arange(3)+.10*(i-1);y=f('psf')/f('exposed')
        a.plot(x,y,marker=marker,ms=4,c=col,label=f'{r} pc')
        a.vlines(x,f('lo'),f('hi'),color=col,lw=.85)
        for j,v in enumerate(f('exposed')):
            a.text(j,1.42-i*.126,f'{r} pc   {int(v)}' if not j else str(int(v)),ha='center',color=col,fontsize=8)
        fit=[v for v in rows(pub/'recovered.csv') if float(v['true_rh_pc'])==r]
        x=r*np.geomspace(.84,1.19,len(fit))
        c.vlines(x,[float(v['rh_pc_lo']) for v in fit],[float(v['rh_pc_hi']) for v in fit],lw=.85,color=col)
        c.scatter(x,[float(v['rh_pc']) for v in fit],marker=marker,s=12,color=col)
        c.text(r,.041,str(len(fit))+'/24',transform=c.get_xaxis_transform(),ha='center',fontsize=8,color=col)
    a.set(ylim=(-.06,1.55),xlim=(-.48,2.4),ylabel='PSF / exposed',title='Central loss   •   20 ≤ g < 22',xlabel=r'Projected radius  $R/r_h$')
    a.set_yticks([0,.25,.5,.75,1])
    a.set_xticks(range(3),['0–1','1–2','2–4'])
    a.axhline(1.12,c='.75',lw=.5)
    c.plot([1,70],[1,70],'--',c=GRAY,lw=.9,zorder=0)
    c.set(xscale='log',yscale='log',xlim=(1.7,56),ylim=(.9,85),xlabel='Input radius (pc)',ylabel='Fitted radius (pc)',title='Spatial recoveries at 100 kpc')
    c.set_xticks([3,10,30],['3','10','30'])
    c.set_yticks([1,3,10,30],['1','3','10','30'])
    for axis in [c.xaxis,c.yaxis]:axis.set_minor_formatter(ticker.NullFormatter())
    pairs=rows(pub/'paired.csv')
    ids=sorted({v['latent_population_id'] for v in pairs},key=int)
    sites=sorted({v['site'] for v in pairs})
    for j,v in enumerate(ids):
        group=sorted([u for u in pairs if u['latent_population_id']==v],key=lambda u:u['site'])
        if j%2==0:b.axvspan(j-.5,j+.5,fc='.96',lw=0)
        for k,r in enumerate(group):
            x=j+(sites.index(r['site'])-1)*.25
            z=[float(r['paired3_'+q])/float(r['parent10_'+q]) for q in ['N_psf','N_cmd']]
            b.plot([x-.04,x+.04],z,color='.64',lw=.8)
            for ii,m in enumerate(['o','s']):
                b.scatter(x+(ii-.5)*.08,z[ii],marker=m,s=14,c=[BLUE,TEAL][ii],label=['PSF','CMD'][ii] if not j and not k else None,zorder=3)
    b.axhline(1,ls='--',c=GRAY,lw=.8)
    b.set(ylim=(-.04,1.24),xlim=(-.5,7.5),ylabel='Count ratio  (3 pc / 10 pc)',title='Paired radii on the same sky',xlabel='Realization (three sites each)')
    b.set_xticks(range(8),[str(i+1) for i in range(8)])
    b.legend(ncol=2,loc='upper right',borderaxespad=.22)
    export(fig,[a,b,c],paper,'fig3_compact')


def sizes(paper):
    sample=rows(paper/'paper_candidates.csv')
    lit=[r for r in rows(Path('references/census_comparison/lvdb_20261212.csv')) if r['r_h_pc'] and r['M_V'] and float(r['r_h_pc'])>0]
    table(paper/'literature.csv',lit)
    fig=sheet(135)
    a,b=fig.subplots(1,2,sharey=False,gridspec_kw={'width_ratios':[1.9,1]})
    z=np.load(paper/'joint.npz')
    data=z['draws']
    for dwarf,sym,title in [(True,'^','MW dwarf sample'),(False,'x','Cluster / ambiguous')]:
        rr=[r for r in lit if (r['class_source']=='dwarf_mw')==dwarf]
        a.scatter([float(r['r_h_pc']) for r in rr],[float(r['M_V']) for r in rr],marker=sym,s=12,c=GRAY,lw=.65,alpha=.68,label=title)
    a.axvline(15,ls='--',lw=.8,color='.46',label='Tan census convention')
    a.scatter([],[],s=16,facecolor='none',edgecolor=BLUE,label='Other solutions')
    a.scatter([],[],s=16,c=TEAL,label='Precision subset')
    for k,r in enumerate(sample):
        name=r['name']
        assert z['names'][k]==name
        use=data[(data[:,0]==k)&(data[:,3]>0)&(data[:,9]<37.49)]
        col=TEAL if z['precision'][k] else BLUE
        a.scatter(use[:,8],use[:,9],s=2,c=col,alpha=.045*192*use[:,3],lw=0,rasterized=True,zorder=1)
        xy=np.array([np.median(use[use[:,1]==j,8:10],axis=0) for j in sorted(set(use[:,1]))])
        a.plot(*xy.T,color=col,lw=.45,alpha=.44)
        a.scatter(*xy.T,s=14,facecolor=col if z['precision'][k] else 'white',edgecolor=col,lw=.8,zorder=3)
        if z['compact'][k]:
            dy=float(r['MV_bright_scenario'])-float(r['MV'])
            b.vlines(xy[:,0],xy[:,1],xy[:,1]+dy,color='.6',lw=.55)
            b.scatter(*xy.T,s=11,facecolor='none',edgecolor=BLUE,lw=.75)
            b.scatter(xy[:,0],xy[:,1]+dy,s=9,c=ALT,lw=0)
    for ax in (a,b):
        ax.set(xscale='log',xlabel=r'Half-light radius (pc)')
    a.set(ylim=(7,-19),ylabel=r'$M_V$ (mag)',title='Observed candidates and published systems')
    b.set(title='Compact sensitivity',ylim=(6,-9))
    a.legend(loc='upper left',bbox_to_anchor=(.06,1),handletextpad=.4,frameon=True,framealpha=.92,edgecolor='none')
    for c,t,fc in [(BLUE,'Baseline','none'),(ALT,'−0.85 mag',ALT)]:
        b.scatter([],[],s=14,facecolor=fc,edgecolor=c,label=t)
    b.legend(loc='upper right')
    export(fig,[a,b],paper,'fig2_sizes')


def distributions(paper):
    fig=sheet(122)
    ax=fig.subplots(2,2,sharex='col',sharey='col')
    records=rows(paper/'distributions.csv')
    for j,(key,label) in enumerate([('MV',r'$M_V$ (mag)'),('distance','Heliocentric distance (kpc)')]):
        for i in range(2):
            a=ax[i,j]
            a.set_ylabel('Observed candidates')
            if i:a.set_xlabel(label)
            for scenario,col,text in [('mixture',BLUE,'All modes'),('precision',TEAL,'Precision subset')] if not i else [
                ('mixture',BLUE,'All modes'),('representative',TEAL,'Representative only'),
                ('compact_light',ALT,'Compact light shift') if not j else ('native',ALT,'All native modes')]:
                rr=[r for r in records if r['scenario']==scenario and r['feature']==key]
                f=lambda k:np.array([float(v[k]) for v in rr])
                edges=np.append(f('lo'),f('hi')[-1])
                a.stairs(f('mean'),edges,color=col,label=text,ls='--' if col==ALT else '-')
                if not i:a.stairs(f('p84'),edges,baseline=f('p16'),color=col,fill=True,alpha=.16)
            a.set_xlim((-7,10) if not j else (0,410))
            a.set_ylim(bottom=0)
            a.legend(loc='upper right',handlelength=1.45)
        ax[0,j].set_title(['Light per 0.5 mag','Distance per 10 kpc'][j])
        ax[0,j].set_ylim(top=ax[0,j].get_ylim()[1]*(1.47 if not j else 1.20))
    export(fig,ax.flat,paper,'fig4_observed')


if __name__=='__main__':
    base,out,pub=map(Path,sys.argv[1:])
    plt.rcParams.update(STYLE)
    paper=out/'paper'
    sizes(paper)
    distributions(paper)
    examples(base,out,paper)
    environments(base,out,paper)
    response(pub,paper)
    for path in pub.glob('*.csv'):
        if path.stem!='cost':shutil.copyfile(path,paper/path.name)
