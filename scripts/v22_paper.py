"""Paper figures. All new-source points flow from the author table inclusion flag."""
from pathlib import Path
import sys,json
import numpy as np
from scipy.stats import chi2
from matplotlib.patches import Ellipse
from scripts.v20_figures import BLUE,TEAL,base,export,plt
from scripts.v20_selection import read,save
from scripts.v22_response import responses
from scripts.v22_audit import save as dump

def labels(ax):
    for i,a in enumerate(ax.flat):
        a.text(.035,.96,'abcdefghijklm'[i],transform=a.transAxes,va='top',fontsize=10,bbox=dict(facecolor='white',edgecolor='none',pad=1))

def data(out,n):
    name='DR11-'+n
    d=out/'evidence'/name
    result=json.loads((d/'evidence.json').read_text())
    return d,result['state']['native'][0],result['measurements'][0]

def profile(a,m,minus=False):
    g=m['gradient'];edges=np.asarray(g['bin_edges']);x=np.sqrt(.5*(edges[1:]**2+edges[:-1]**2))
    ok=np.asarray(g['area'])>0
    y=np.array(g['n']);area=np.where(ok,g['area'],np.nan)
    b=np.array(g['field']) if minus else 0.
    lo=y-.5*chi2.ppf(.15865,2*np.maximum(y,1))*(y>0)
    hi=.5*chi2.ppf(.84135,2*(y+1))-y
    for key,col,label in [('field','.42','Field'),('plus',BLUE,'Field + system')]:
        val=(np.array(g[key])-b)/area;err=np.array(g[key+'_error'])/area
        a.plot(x,val,c=col,label=label,ls='--' if key=='field' else '-')
        a.fill_between(x,val-err,val+err,color=col,alpha=.15,linewidth=0)
    a.errorbar(x,(y-b)/area,yerr=np.array([lo,hi])/area,fmt='o',ms=2.4,lw=.8,color='black',zorder=5)
    a.set(xscale='log',xlabel='Radius (arcmin)',ylabel=('Excess' if minus else 'Density')+r' (arcmin$^{-2}$)')
    from matplotlib.ticker import NullFormatter,FixedLocator,FuncFormatter
    a.xaxis.set_minor_formatter(NullFormatter())
    a.xaxis.set_major_locator(FixedLocator([v for v in (.1,.3,1,3,10,30,100) if x.min()*.94<=v<=x.max()*1.05]))
    a.xaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:g}'))
    a.margins(x=.09,y=.14)
    a.legend(frameon=False,loc='upper right',handlelength=1.3)

def examples(root,out,folder,rows):
    names=['007','092'];assert all('DR11-'+n in rows for n in names)
    fig,ax=plt.subplots(2,3,figsize=(7.1,5.15),layout='constrained')
    for i,n in enumerate(names):
        d,t,m=data(out,n)
        with np.load(d/'members.npz') as z:
            p=z['p0'];stars=z['observed'];keep=np.linalg.norm(stars[:,:2]-t['center'],axis=1)<=1.5*t['rh_arcmin']
        with np.load(d/'loci.npz') as z:
            k=str(t['template']);curve=z['locus'+k]+t['dm'];starts=json.loads(str(z['segments'+k]))['locus_starts']
        with np.load(root/'atlas'/('DR11-'+n+'-core.npz')) as z:den=z['stars_density'];area=z['science_area']
        a=ax[i,0];a.set_facecolor('#d9d5cf')
        a.imshow(den,origin='lower',extent=[-15,15]*2,cmap='Greys',vmin=0,vmax=max(.03,np.nanquantile(den,.999)),interpolation='nearest')
        if np.any(area<.03125):a.contour(np.arange(-14.875,15,.25),np.arange(-14.875,15,.25),area,levels=[.03125],colors=[TEAL],linewidths=.5)
        a.set(xlim=(15,-15),xlabel='East (arcmin)',ylabel='North (arcmin)',title='DR11-'+n)
        a=ax[i,1]
        for seg in np.split(curve,starts[1:]):
            a.plot(seg[:,0]-seg[:,1],seg[:,0],c=TEAL,lw=1.1)
        idx=np.where(keep)[0];idx=idx[p[idx].argsort()];g,r,eg,er=stars[idx,2:6].T
        a.errorbar(g-r,g,xerr=np.hypot(eg,er),yerr=eg,fmt='none',ecolor='.65',lw=.55,alpha=.58)
        im=a.scatter(g-r,g,c=p[idx],s=8,cmap='viridis',vmin=0,vmax=1,lw=0,rasterized=True)
        a.set(xlim=(-.45,1.45),ylim=(23.65,14),xlabel=r'$(g-r)_0$ (mag)',ylabel=r'$g_0$ (mag)')
        cb=a.inset_axes([.62,.84,.31,.034])
        fig.colorbar(im,cax=cb,orientation='horizontal',ticks=[0,1])
        cb.set_title(r'$p_{\rm mem}$',fontsize=8,pad=1)
        profile(ax[i,2],m,True)
        np.savez_compressed(folder/f'CMD-{n}.npz',gr=stars[idx],p=p[idx],curve=curve,starts=starts,density=den,mask_area=area)
        dump(folder/f'profile-{n}.json',m['gradient'])
    labels(ax);export(fig,folder,'native_populations')

def host(root,out,folder):
    fig,ax=plt.subplots(3,2,figsize=(7.1,7.35),layout='constrained',gridspec_kw={'width_ratios':[1,1.4]})
    for i,(n,title) in enumerate([('058','NGC 3079'),('085','Palomar 5'),('092','Sagittarius')]):
        d,t,m=data(out,n);a=ax[i,0]
        with np.load(root/'images'/('DR11-'+n+'.npz')) as v:
            im,model,iv=v['context'][1];ext=v['axis'][-1]
        origin=np.array(json.loads((d/'qa.json').read_text())['context_center'])
        b=m['profile_shape'];dx,dy=b['center']-origin
        q=b['q'];pa=b['pa'];r=b['major'];ctr=t['center']-origin
        z=np.arcsinh(im*np.sqrt(np.maximum(iv,0))/2)
        a.set_facecolor('#d9d5cf')
        a.imshow(np.where(iv>0,z,np.nan),origin='lower',extent=[-ext,ext]*2,cmap='Greys',vmin=-1.6,vmax=4 if i==0 else 2)
        if n=='058':
            a.add_patch(Ellipse((dx,dy),2*r,2*r*q,angle=90-pa,fill=False,ec=TEAL,lw=1.1))
        elif n=='085':
            line=np.array(m['track_xy'])-origin;a.plot(*line.T,c=TEAL,lw=1.3)
        else:
            a.add_patch(Ellipse((dx,dy),2*r*b['elliptical_radius'],2*r*b['elliptical_radius']*q,angle=90-pa,fill=False,ec=TEAL,lw=1.1))
        a.plot(*ctr,'+',ms=8,c=BLUE);a.set(xlim=(ext,-ext),ylim=(-ext,ext),title='DR11-'+n+'   /   '+title,xlabel='East (arcmin)',ylabel='North (arcmin)')
        profile(ax[i,1],m)
        dump(folder/f'profile-{n}.json',m['gradient'])
        np.savez_compressed(folder/f'host-{n}.npz',r=im,iv=iv,half=ext,origin=origin,center=ctr,geometry=[dx,dy,r,q,pa],track=m.get('track_xy',[]))
    labels(ax);export(fig,folder,'local_environments')

def physical(out,folder,rows):
    literature=read(Path('references/census_comparison/lvdb_20261212.csv'))
    points=[dict(name=r['name'],rh=float(r['r_h_pc']),MV=float(r['M_V'])) for r in literature if r['r_h_pc'] and r['M_V'] and float(r['r_h_pc'])>0]
    save(folder/'literature.csv',points)
    fig,ax=plt.subplots(figsize=(7.1,4.0),layout='constrained')
    ax.scatter([p['rh'] for p in points],[p['MV'] for p in points],s=7,c='.77',lw=0,label='Published systems')
    bins=np.arange(-20,20.1,.5);rng=np.random.default_rng(20261212)
    hist=np.zeros((2,4096,len(bins)-1));samples=[];sizes=[]
    for j,(name,r) in enumerate(rows.items()):
        d=out/'evidence'/name;ev=json.loads((d/'evidence.json').read_text());m=ev['state']['native']
        w=np.array([v['weight'] for v in m]);w/=w.sum()
        k=rng.choice(len(w),size=4096,p=w)
        with np.load(d/'members.npz') as z:
            mv=np.empty(len(k))
            for i,t in enumerate(m):
                dr=z['draws'+str(i)]
                mv[k==i]=rng.choice(dr[:,4],size=(k==i).sum())
                q=np.array(t['quantiles']);x,y=q[2,3:5];err=np.abs(q[[1,3],3:5]-[x,y])
                alt=i>0
                sizes.append(dict(name=name,mode=i,weight=w[i],rh=x,r_lo=q[1,3],r_hi=q[3,3],MV=y,MV_lo=q[1,4],MV_hi=q[3,4],status=r['limitations']))
                ax.errorbar(x,y,xerr=err[:,0,None],yerr=err[:,1,None],fmt='o',c=BLUE,mfc='white' if alt else BLUE,ms=3.3 if alt else 4.2,
                    lw=1,alpha=.38 if alt else .68,label=('Primary distance' if not alt else 'Other distance') if (not j or not any(s['mode']>0 for s in sizes[:-1]) and alt) else None)
        b=np.searchsorted(bins,mv,side='right')-1
        finite=mv<37.49  # V flux floor in physical(), no surviving light in a draw
        assert ((b[finite]>=0)&(b[finite]<len(bins)-1)).all()
        hist[0,np.flatnonzero(finite),b[finite]]+=1
        if r['parameter_subset']=='True':hist[1,np.flatnonzero(finite),b[finite]]+=1
        samples.append(mv)
    ax.set(xscale='log',xlabel='Circularized half-light radius (pc)',ylabel=r'$M_V$ (mag)');ax.invert_yaxis()
    h,l=ax.get_legend_handles_labels();unique=dict(zip(l,h));ax.legend(unique.values(),unique.keys(),frameon=False)
    export(fig,folder,'size_light');save(folder/'size_light.csv',sizes)
    fig,ax=plt.subplots(figsize=(7.1,3.15),layout='constrained')
    for x,c,l in zip(hist,[BLUE,TEAL],['Photometric candidates','Restricted parameters']):
        lo,hi=np.percentile(x,[16,84],axis=0)
        ax.stairs(x.mean(0),bins,color=c,label=l,lw=1.3);ax.stairs(hi,bins,baseline=lo,color=c,fill=True,alpha=.16)
    use=np.flatnonzero(hist.sum((0,1)))
    ax.set(xlim=(bins[min(use)]-.5,bins[max(use)+1]+.5),ylim=(0,None),xlabel=r'$M_V$ (mag)',ylabel='Objects per 0.5 mag')
    ax.legend(frameon=False);export(fig,folder,'observed_light')
    np.savez_compressed(folder/'observed_light.npz',names=list(rows),samples=samples,bins=bins,histograms=hist.astype('i2'))
if __name__=='__main__':
    root=Path(sys.argv[1]);out=root/'delivery';folder=out/'figures'
    from scripts.v22_catalog import catalog
    catalog(root)
    base();rows={r['name']:r for r in read(out/'DR11_candidates.csv') if r['paper_inclusion']=='True'}
    examples(root,out,folder,rows);host(root,out,folder);physical(out,folder,rows);responses(root,folder)
