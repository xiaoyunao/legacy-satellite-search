"""Seven plates drawn from the same fixed membership and joint states."""
import sys
import json
import shutil
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt,ticker
from matplotlib.patches import Circle,Ellipse

from scripts.v23_figures import STYLE,BLUE,TEAL,GRAY,ALT,profile,sheet,curve,export
from scripts.v24_population import OUT,BASE,DATA,P,rows,read,table,write
from scripts.v24_gravity import field,G

FIG=OUT/'figures'
GREY='#E8E8E8'
MODE=rows(DATA/'modes.csv')
CAT=rows(OUT/'DR11_candidates.csv')


def numbers(rr,key):
    return np.array([float(t[key]) if t[key]!='' else np.nan for t in rr])


def state(n):
    name='DR11-'+n
    e=BASE/'evidence'/name
    d=read(e/'evidence.json')
    j=d['interpretation']['mode']
    if n!='058':
        row=next(t for t in CAT if t['name']==name)
        assert int(row['adopted_mode'])==j
    return e,d,j,d['state']['native'][j],d['measurements'][j]


def native(n,ax,compare=False):
    e,d,j,t,m=state(n)
    with np.load(e/'members.npz') as z:
        stars=z['observed']
        core=np.linalg.norm(stars[:,:2]-t['center'],axis=1)<=1.5*t['rh_arcmin']
        p=z[f'p{j}']
        clean=z['clean']
    # All recorded clean core stars underneath, one symbol per plotted source.
    ix=np.flatnonzero(core&clean)
    ix=ix[np.argsort(p[ix])]
    g,r,eg,er=stars[ix,2:6].T
    field=stars[clean&~core&(np.linalg.norm(stars[:,:2]-t['center'],axis=1)<=4*t['rh_arcmin']),2:4]
    ax.scatter(field[:,0]-field[:,1],field[:,0],s=5,color='.75',lw=0,alpha=.55,rasterized=True)
    back=(p[ix]<=.02) | compare
    ax.scatter((g-r)[back],g[back],s=7,color=GRAY,alpha=.65,lw=0,rasterized=True)
    im=ax.scatter((g-r)[~back],g[~back],s=14,c=p[ix][~back],cmap='viridis',vmin=0,vmax=1,lw=.2,
                  edgecolor='.2',zorder=4,rasterized=True)
    source=dict(field=field,idx=ix,gr=stars[ix,2:6],p=p[ix],center=t['center'],theta=t['rh_arcmin'])
    with np.load(e/'loci.npz') as loc:
        modes=d['state']['native']
        for k in ([0,1] if compare else [j]):
            md=next(x for x in MODE if x['name']=='DR11-'+n and int(x['mode'])==k)
            label=f"{float(md['distance_kpc']):.1f} kpc   ({float(md['native_weight']):.3f})"
            for h,seg in enumerate(curve(loc,modes[k])):
                source[f'branch{k}_{h}']=seg
                ax.plot(seg[:,0]-seg[:,1],seg[:,0],c=ALT if compare and k==1 else BLUE,
                        lw=1.15,ls='--' if compare and k==1 else '-',label=label if h==0 else None)
    if compare:ax.legend(loc='upper left',bbox_to_anchor=(.0,.87),fontsize=7.5,handlelength=1.9)
    else:
        errs=[]
        for level in [18,20.5,22.8]:
            s=stars[np.argsort(abs(stars[:,2]-level))[:15]]
            x,y=np.median(s[:,4:6],axis=0)
            ax.errorbar(1.04,level,xerr=np.hypot(x,y),yerr=x,ecolor='.25',capsize=1.7,lw=.85)
            errs.append([level,x,y])
        source['err']=errs
    np.savez_compressed(DATA/f'cmd{n}.npz',**source)
    ax.set(xlim=(-.48,1.33),ylim=(24,15.1),ylabel=r'$g_0$ (mag)')
    return im


def populations(tmp):
    fig=sheet(175)
    axes=fig.subplots(3,3,gridspec_kw={'width_ratios':[1,1.05,1.19]})
    for i,n in enumerate(['007','002','115']):
        e,d,j,t,m=state(n)
        a,b,c=axes[i]
        rh=t['rh_arcmin']
        half=min(max(2,4*rh),15)
        with np.load(tmp/f'DR11-{n}-core.npz') as z:
            density=z['stars_density'].copy()
            if n!='115':
                with np.load(P/f'native-{n}.npz') as old:
                    assert np.allclose(density,old['density'],equal_nan=True)
            else:
                assert j==1
            density[z['context_area']<.5*.25**2]=np.nan
            points=z['xy_stars']
            points=points[(abs(points)<half).all(1)]
            np.savez_compressed(DATA/f'map{n}.npz',density=density,area=z['context_area'],science=z['science_area'],xy=points,half=half)
        a.set_facecolor(GREY)
        im=a.imshow(density,extent=[-15,15]*2,origin='lower',interpolation='nearest',cmap='Greys',vmin=0,vmax=5)
        a.scatter(*points.T,s=4,fc=BLUE,ec='white',lw=.2,alpha=.76,rasterized=True)
        a.add_patch(Circle((0,0),rh,ec=ALT,fill=False,lw=1.1))
        a.plot(0,0,'+',ms=7,c=ALT)
        a.set(xlim=(half,-half),ylim=(-half,half),ylabel='North (′)',title='DR11-'+n)
        a.xaxis.set_major_locator(ticker.MaxNLocator(5))
        cm=native(n,b)
        row=next(v for v in CAT if v['name']=='DR11-'+n)
        l,y,h=[float(row['distance_kpc'+k]) for k in ['_lo','','_hi']]
        b.set_title(fr'$D_\odot={y:.1f}^{{+{h-y:.1f}}}_{{-{y-l:.1f}}}$ kpc')
        g=m['gradient']
        profile(c,g)
        write(DATA/f'profile{n}.json',g)
        c.set_xlabel('')
        if i==0:c.set_title('Radial profile')
    for a,s in zip(axes[-1],['East (′)',r'$(g-r)_0$ (mag)','Radius (arcmin)']):a.set_xlabel(s)
    for a,image,label in zip([0,1],[im,cm],[r'Stars (arcmin$^{-2}$)','Membership weight']):
        fig.colorbar(image,ax=axes[:,a],orientation='horizontal',fraction=.028,pad=.02,aspect=28,label=label)
    export(fig,axes.flat,FIG,'01_populations')


def distances():
    fig=sheet(91)
    a,b=fig.subplots(1,2)
    native('013',a,True)
    a.set(xlabel=r'$(g-r)_0$ (mag)',title='DR11-013')
    checks=rows(BASE/'support/diagnostics.csv')
    pairs=rows(BASE/'support/z_pairs.csv')
    src=[]
    for n in ['013','115']:
        pair=next(x for x in pairs if x['name']=='DR11-'+n and x['i']=='0' and x['j']=='1')
        for j in [0,1]:
            data={x['id']:x for x in checks if x['name']==pair['name'] and int(x['mode'])==j}
            stars=[data[k] for k in pair['ids'].split()]
            y=numbers(stars,'z_pull')
            x=numbers(stars,'g')
            assert len(x)==(6 if n=='013' else 4)
            np.testing.assert_allclose(y,(numbers(stars,'z')-numbers(stars,'z_pred'))/numbers(stars,'z_error'))
            assert np.isclose(np.sqrt(np.mean(y*y)),float(pair['rms_j' if j else 'rms_i']))
            for s in stars:
                src.append({k:s[k] for k in 'name mode id g r z z_pred z_error z_pull'.split()})
            if n=='013':
                if j==0:
                    a.scatter(x-numbers(stars,'r'),x,s=30,fc='none',ec='.15',lw=.8,zorder=5)
                if j:
                    np.testing.assert_array_equal(x,x0)
                    b.vlines(x,y0,y,color=GRAY,lw=.9,zorder=1)
                else:x0,y0=x,y
                b.scatter(x,y,c=[BLUE,ALT][j],s=24,marker=['o','D'][j],zorder=2,
                          label=['Nearby','Distant'][j])
    table(DATA/'z_check.csv',src)
    b.axhspan(-1,1,color='.95',zorder=-2)
    b.axhline(0,color=GRAY,lw=.7)
    b.set(xlabel=r'$g_0$ (mag)',ylabel=r'$(z_0-z_{\rm pred})/\sigma_{\rm pred}$',title='Six shared stars')
    b.margins(x=.12,y=.19)
    b.legend(ncol=2,loc='upper right')
    export(fig,[a,b],FIG,'02_distances')


def points(a,k,v,errors=False,flags=False):
    x=numbers(CAT,k);y=numbers(CAT,v)
    assert np.all(np.isfinite(x*y))
    if k=='rh_pc':assert np.all((x>=.5)&(x<=400)&(y>=-8)&(y<=6))
    if errors:
        a.vlines(x,numbers(CAT,v+'_lo'),numbers(CAT,v+'_hi'),lw=.52,color=BLUE,alpha=.35)
        a.hlines(y,numbers(CAT,k+'_lo'),numbers(CAT,k+'_hi'),lw=.52,color=BLUE,alpha=.35)
    prec=np.array([r['parameter_subset']=='True' for r in CAT])
    for take,col,fc,lab in [(~prec,BLUE,'white','Other candidates'),(prec,TEAL,TEAL,'Precision subset')]:
        a.scatter(x[take],y[take],s=19,ec=col,fc=fc,lw=.9,label=lab,zorder=4)
    if flags:
        f=np.array([r['compact_sensitivity']=='True' for r in CAT])
        a.scatter(x[f],y[f],s=48,ec='.25',marker='s',fc='none',lw=.55,label='Compact response',zorder=5)


def alternatives(a,k,v,offsets):
    for n,j,dx in [('013','1',offsets[0]),('115','0',offsets[1])]:
        r=next(t for t in CAT if t['name']=='DR11-'+n)
        other=next(t for t in MODE if t['name']==r['name'] and t['mode']==j)
        a.plot(numbers([r,other],k),numbers([r,other],v),ls='--',lw=1,c=ALT,zorder=3)
        a.scatter(float(other[k]),float(other[v]),c=ALT,s=30,marker='x',zorder=6)
        a.annotate(r['name'],(float(other[k]),float(other[v])),xytext=dx,textcoords='offset points',
                   fontsize=7.6,color='#964D05',arrowprops=dict(arrowstyle='-',color=ALT,lw=.6),zorder=8,
                   bbox=dict(fc='white',ec='none',pad=.3,alpha=.82))


def sizes():
    fig=sheet(116)
    a=fig.subplots()
    lit=rows(DATA/'literature.csv')
    for cls,m,label in [('cluster','+','Clusters'),('ambiguous','^','Ambiguous'),('galaxy','D','Galaxies')]:
        rr=[x for x in lit if x['reference_class']==cls]
        a.scatter(numbers(rr,'r_h_pc'),numbers(rr,'M_V'),marker=m,c=GRAY,alpha=.57,s=14,lw=.6,label=label)
    r=np.geomspace(.5,400)
    for mu in (26,28,30):
        f=lambda r:mu-21.572-2.5*np.log10(2*np.pi*r*r)
        a.plot(r,f(r),':',color='.65',lw=.8,zorder=0)
        a.text(1.48 if mu==30 else .61,f(1.48 if mu==30 else .61)-.13,str(mu),color='.33',fontsize=8)
    a.axvline(15,ls='--',lw=.8,c='.55')
    a.set(xscale='log',xlim=(.5,400),ylim=(6,-8),ylabel=r'$M_V$ (mag)',xlabel=r'Projected $r_h$ (pc)')
    points(a,'rh_pc','MV',True)
    alternatives(a,'rh_pc','MV',[(-73,56),(31,-13)])
    a.legend(ncol=3,loc='lower right',columnspacing=.7,handletextpad=.25)
    export(fig,[],FIG,'03_sizes')


def luminosity(reference='Published galaxies'):
    fig=sheet(149)
    gs=fig.add_gridspec(2,2,height_ratios=[1,.79])
    a,b,c=[fig.add_subplot(x) for x in (gs[0,0],gs[0,1],gs[1,:])]
    src=[r for r in rows(DATA/'luminosity.csv') if r['scenario']=='mixture' and r['width']=='1.0']
    for i,(domain,color,label) in enumerate(zip(['full','tan','compact','faint','rest'],[BLUE,TEAL,ALT,GRAY,'.2'],
                                                  ['All','Census','Compact','Fainter','Other'])):
        sub=[r for r in src if r['domain']==domain]
        x=numbers(sub,'right')
        bins=np.r_[x[0]-1,x]
        if i==0:a.stairs(numbers(sub,'p84'),bins,baseline=numbers(sub,'p16'),fill=True,color=BLUE,alpha=.17)
        a.stairs(numbers(sub,'count'),bins,color=color,lw=1.45 if not i else 1.1,ls=':' if i==4 else '-',label=label)
        if i<2:
            b.fill_between(x,numbers(sub,'cum16'),numbers(sub,'cum84'),color=color,step='post',alpha=.14,lw=0)
            b.step(x,numbers(sub,'cum'),where='post',color=color,label=label)
        if i==1:
            c.fill_between(x,numbers(sub,'known'),numbers(sub,'plus'),step='post',color=ALT,alpha=.25,label='Classification scenarios')
            c.step(x,numbers(sub,'known'),where='post',color='.3',label=reference)
            c.step(x,numbers(sub,'plus'),where='post',color=ALT,label='Including all census candidates')
    for p in [a,b,c]:
        p.axvline(0,c='.65',lw=.7,ls='--')
        p.set(xlim=(-7,7) if p!=c else (-19,.5),xlabel=r'$M_V$ (mag)')
        p.set_ylim(bottom=0)
    a.set(ylabel=r'$N_{\rm cand}$ per mag',ylim=(0,36))
    b.set(ylabel=r'$N_{\rm cand}(<M_V)$',ylim=(0,120))
    c.set(ylabel=r'$N(<M_V)$',ylim=(0,92))
    a.legend(ncol=2,loc='upper center',handlelength=1.2,columnspacing=.8)
    b.legend(loc='upper left',bbox_to_anchor=(.06,1))
    c.legend(loc='upper left',bbox_to_anchor=(.07,1))
    export(fig,[a,b,c],FIG,'04_luminosity')


def dynamics():
    fig=sheet(108)
    a,b=fig.subplots(1,2)
    R=np.geomspace(7,370,300)
    g=np.load(DATA/'monopole.npz')
    rho=[3*field(g,R,h)/(4*np.pi*G) for h in (.9,1,1.1)]
    a.fill_between(R,rho[0],rho[2],color=ALT,alpha=.32,lw=0)
    a.plot(R,rho[1],c=ALT,label='Circular tide')
    points(a,'Rgc_kpc','rho_living',True,True)
    points(b,'trh_Gyr','Rrho_circ',True,True)
    a.set(xscale='log',yscale='log',xlim=(7,370),ylim=(1.4e-5,35),
          xlabel=r'$R_{\rm GC}$ (kpc)',ylabel=r'$\bar{\rho}_{\star,1/2}$ ($M_\odot$ pc$^{-3}$)')
    b.axhline(1,c=GRAY,lw=1,ls='--')
    b.axvspan(10,12,color='.87',zorder=-1)
    b.set(xscale='log',yscale='log',xlim=(.009,1300),ylim=(.008,2400),
          xlabel=r'$t_{\rm rh}$ (Gyr)',ylabel=r'$\bar{\rho}_{\star,1/2}/\rho_{\rm tide,circ}$')
    b.text(11,1300,'10–12 Gyr',ha='center',fontsize=8)
    alternatives(b,'trh_Gyr','Rrho_circ',[(36,28),(-74,3)])
    a.legend(loc='upper right',ncol=2,columnspacing=.6,handlelength=1.4,handletextpad=.45)
    for p in [a,b]:
        for axis in (p.xaxis,p.yaxis):
            axis.set_major_locator(ticker.LogLocator(base=10,numticks=9))
            axis.set_minor_locator(ticker.LogLocator(base=10,subs=[2,5],numticks=10))
            axis.set_minor_formatter(ticker.NullFormatter())
    export(fig,[a,b],FIG,'05_gravity')


def response():
    fig=sheet(124)
    gs=fig.add_gridspec(2,2,height_ratios=[1,.84])
    a,b,c=[fig.add_subplot(g) for g in (gs[0,0],gs[0,1],gs[1,:])]
    for i,(r,col,marker) in enumerate(zip([3,10,30],[BLUE,TEAL,ALT],['o','s','^'])):
        sub=[v for v in rows(DATA/'radial_transfer.csv') if v['g']=='20-22' and int(v['rh'])==r][:3]
        x=np.arange(3)+.1*(i-1)
        a.plot(x,numbers(sub,'psf')/numbers(sub,'exposed'),marker=marker,ms=4,c=col,label=f'{r} pc')
        a.vlines(x,numbers(sub,'lo'),numbers(sub,'hi'),color=col,lw=.9)
        fit=[v for v in rows(DATA/'recovered.csv') if float(v['true_rh_pc'])==r]
        x=r*np.geomspace(.84,1.19,len(fit))
        c.vlines(x,numbers(fit,'rh_pc_lo'),numbers(fit,'rh_pc_hi'),lw=.85,color=col)
        c.scatter(x,numbers(fit,'rh_pc'),marker=marker,s=13,color=col)
        c.text(r,.05,str(len(fit))+'/24',transform=c.get_xaxis_transform(),ha='center',fontsize=8,color=col)
    a.set(ylim=(-.06,1.29),xlim=(-.48,2.4),ylabel='PSF / exposed',xlabel=r'Projected radius  $R/r_h$')
    a.set_yticks([0,.25,.5,.75,1])
    a.set_xticks(range(3),['0–1','1–2','2–4'])
    a.legend(ncol=3,loc='upper right',handlelength=1,columnspacing=.8)
    c.plot([1,70],[1,70],'--',c=GRAY,lw=.9,zorder=0)
    c.set(xscale='log',yscale='log',xlim=(1.7,56),ylim=(.9,85),xlabel='Input radius (pc)',ylabel='Fitted radius (pc)')
    c.set_xticks([3,10,30],['3','10','30'])
    c.set_yticks([1,3,10,30],['1','3','10','30'])
    for axis in [c.xaxis,c.yaxis]:axis.set_minor_formatter(ticker.NullFormatter())
    pairs=rows(DATA/'paired.csv')
    for j,(key,col) in enumerate([('N_psf',BLUE),('N_cmd',TEAL)]):
        ratio=numbers(pairs,'paired3_'+key)/numbers(pairs,'parent10_'+key)
        b.scatter(j+np.random.default_rng(86).uniform(-.28,.28,len(pairs)),ratio,c=col,alpha=.32,s=12,lw=0)
        s=next(r for r in rows(DATA/'ratios.csv') if r['quantity']==key)
        b.vlines(j,float(s['lo']),float(s['hi']),color=col,lw=3)
        b.scatter(j,float(s['ratio']),marker='D',c=col,s=32,ec='white',lw=.6,zorder=4)
    b.axhline(1,ls='--',c=GRAY,lw=.8)
    b.set(ylim=(-.04,1.19),xlim=(-.55,1.55),ylabel='Count ratio  (3 pc / 10 pc)')
    b.set_xticks([0,1],['PSF','CMD'])
    export(fig,[a,b,c],FIG,'06_response')


def hosts():
    fig=sheet(141)
    axes=fig.subplots(2,2,gridspec_kw={'width_ratios':[1,1.34]})
    for i,(n,title) in enumerate([('058','NGC 3079'),('092','Sagittarius')]):
        e,d,j,t,m=state(n)
        src=P/f'host-{n}.npz'
        shutil.copy(src,DATA)
        with np.load(src) as z:host=dict(z)
        a,b=axes[i]
        r,iv,ext,ctr=[host[k] for k in ['r','iv','half','center']]
        assert np.allclose(t['center']-host['origin'],ctr)
        a.set_facecolor(GREY)
        a.imshow(np.where(iv>0,np.arcsinh(r*np.sqrt(np.maximum(iv,0))/2),np.nan),origin='lower',
                 extent=[-ext,ext]*2,cmap='Greys',vmin=-1.6,vmax=4 if not i else 2)
        dx,dy,major,q,pa=host['geometry']
        if i:major*=m['profile_shape']['elliptical_radius']
        a.add_patch(Ellipse((dx,dy),major*2,major*2*q,angle=90-pa,fill=False,ec=TEAL,lw=1.1))
        a.add_patch(Circle(ctr,1.5*t['rh_arcmin'],fill=False,ec=BLUE,ls='--'))
        a.scatter(*host['contributors'][:6].T,s=21,facecolor='none',edgecolor=BLUE,lw=.8)
        a.set(xlim=(ext,-ext),ylim=(-ext,ext),title='DR11-'+n+'   /   '+title,xlabel='East (arcmin)',ylabel='North (arcmin)')
        pre=m['gradient']
        g=pre if i else d['comparisons']['cleaned']
        write(DATA/f'profile{n}.json',dict(model=g,original=pre,major=float(major),aperture=1.5*t['rh_arcmin']))
        profile(b,g,None if i else pre)
        b.set_title('Resolved excess above Sagittarius' if i else 'Core counts   34 before, 5 after cleaning')
        b.legend(loc='upper right',handlelength=1.35)
    export(fig,axes.flat,FIG,'07_environments')


if __name__=='__main__':
    plt.rcParams.update(STYLE)
    populations(Path(sys.argv[1]))
    distances()
    sizes()
    luminosity()
    dynamics()
    response()
    hosts()
