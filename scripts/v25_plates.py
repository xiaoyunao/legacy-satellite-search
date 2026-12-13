"""Retain six plates and all Table A1 sheets, clarify the roster, add one budget plot."""
import shutil
import sys
from types import SimpleNamespace
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, NullFormatter
import numpy as np
from pypdf import PdfReader
from scripts import v24_appendix, v24_figures
from scripts.v23_figures import STYLE, sheet, export, GRAY, BLUE, TEAL, ALT
from scripts.v25_budget import B, NEW, OUT, CASES, rows

FIG=NEW/'figures'
# Labels use unused plotting space. Anchors stay on the measured median.
LABELS={'002':(1060,34000),'007':(28,.56),'115':(3800,2.7),'083':(710,260000),
        '031':(23,80000),'103':(.86,46000),'117':(.44,17600),'118':(.44,5360),
        '024':(.44,1590),'104':(.44,325),'108':(.44,72)}


def xy(r,key):
    return np.array([float(r[key+q]) for q in ('_16','','_84')])


def budget():
    fig=sheet(108)
    grid=fig.add_gridspec(2,2,height_ratios=[1,.135])
    left=fig.add_subplot(grid[0,0])
    right=fig.add_subplot(grid[0,1],sharex=left,sharey=left)
    leg=fig.add_subplot(grid[1,:])
    leg.axis('off')
    right.tick_params(labelleft=False)
    src=[r for r in rows(B/'scenarios.csv') if r['force']=='circular']
    mix={r['name']:r for r in src if r['weight']=='mixture'}
    near=next(r for r in src if r['name']=='DR11-115' and r['weight']=='mode0')
    assert len(mix)==110
    for ax,case,title in [(left,'co','Co-spatial remnants'),(right,'inside','All retained remnants inside $h$')]:
        key='available_WD_'+case
        x,y=np.array([(float(r[key]),float(r['required'])) for r in mix.values()]).T
        limits=(.23,6e5)
        ax.set(xscale='log',yscale='log',xlim=limits,ylim=limits,title=title,
               xlabel=r'$M_{\rm available}(<h)$  ($M_\odot$)')
        ax.set_aspect('equal',adjustable='box')
        for axis in (ax.xaxis,ax.yaxis):
            axis.set_major_locator(LogLocator(base=10,numticks=9))
            axis.set_minor_locator(LogLocator(base=10,subs=[2,5],numticks=10))
            axis.set_minor_formatter(NullFormatter())
        ax.plot(limits,limits,'--',c=GRAY,lw=.85,zorder=0)
        ax.scatter(x,y,facecolors='none',edgecolors='.74',s=10,lw=.55,zorder=1)
        adopted=mix['DR11-115']
        xx,yy=float(near[key]),float(near['required'])
        ax.plot([xx,float(adopted[key])],[yy,float(adopted['required'])],ls='--',lw=.65,c=ALT,zorder=2)
        for name in CASES:
            c,marker=(TEAL,'D') if name in CASES[-2:] else (BLUE,'o')
            r=mix[name]
            X,Y=xy(r,key),xy(r,'required')
            x,y=X[1],Y[1]
            assert min(X[0],Y[0])>limits[0] and max(X[2],Y[2])<limits[1]
            bar=ax.errorbar(x,y,xerr=[[x-X[0]],[X[2]-x]],yerr=[[y-Y[0]],[Y[2]-y]],
                            fmt='none',ecolor=c,elinewidth=.65,capsize=1.35,capthick=.6,alpha=.68,zorder=3)
            l,u=float(r['live_h']),float(r['available_all_'+case])
            ax.plot([l,x],[y,y],lw=.65,c=c,zorder=4)
            ax.plot(l,y,marker,ms=3.2,mec=c,mew=.7,mfc='white',zorder=5)
            ax.plot(x,y,marker,ms=4.5,mec=c,mfc=c,zorder=6)
            ax.plot([x,u],[y,y],lw=1.55,solid_capstyle='butt',c=ALT,zorder=7)
            if (ax==left)==(name[-3:] in {'103','118','108','031','007'}):
                ax.annotate(name,xy=(x,y),xytext=LABELS[name[-3:]],ha='left',va='center',
                            fontsize=8,color=c,arrowprops=dict(arrowstyle='-',color=c,shrinkB=3,
                            shrinkA=1,lw=.45),zorder=8)
        ax.plot(xx,yy,'x',color=ALT,ms=6,mew=1.1,zorder=9)
    left.set_ylabel(r'$M_{\rm required,circ}(<h)$  ($M_\odot$)')
    handles=[Line2D([],[],marker=m,ms=4.5,lw=0,mfc=fc,mec=c) for m,fc,c in
             [('o',BLUE,BLUE),('D',TEAL,TEAL),('o','white',BLUE),('x',ALT,ALT)]]
    handles.extend([bar,Line2D([],[],color=ALT,lw=1.55)])
    leg.legend(handles,['WDs, low $Q$','WDs, controls','Living only','DR11-115 nearby','16th–84th percentiles',
                        'WD to all remnants'],loc='center',ncol=3,handlelength=1.55,columnspacing=2)
    export(fig,[left,right],FIG,'08_mass_budget')


def main(tmp):
    FIG.mkdir(exist_ok=True)
    for p in (OUT/'figures').iterdir():
        if p.suffix in ('.pdf','.png') and not p.name.startswith('04_'):shutil.copy2(p,FIG)
    v24_figures.FIG=FIG
    with plt.rc_context(STYLE):
        v24_figures.luminosity('Confirmed literature galaxies')
        budget()
    caps=(OUT/'figures/CAPTIONS.md').read_text().strip().split('\n\n')
    caps[3]+=' The common mask and cuts yield 52 confirmed literature galaxies or 62 with the Tan roster. The separately selected 52-galaxy sample modeled by Tan et al. has different selection criteria.'
    caps.append("""## Figure 8.  Can stellar remnants supply the enclosed mass?
At the deprojected half-light radius h, the circular reference requires a mass proportional to h³. Points above the dashed equality line require more enclosed mass than the stellar model provides. Gray circles show all 110 candidates with white dwarfs retained. Labels are split across panels. The nine low-Q cases and two controls show medians and marginal intervals from the same paired draws. Small hollow symbols show living stars alone. Short orange lines join the white-dwarf and all-remnant medians. Most spans are narrower than the symbols. Panel a encloses half the retained mass and panel b encloses it all. DR11-115 uses the distant solution (native weight 0.338, adopted weight 1). The dashed orange link leads to the nearby solution (0.580, adopted weight 0). The remaining mode has native weight 0.082. Four draws without light have no force ratio. All plotted medians are positive. The reference describes a local force comparison and gives no orbital lifetime.""")
    (FIG/'CAPTIONS.md').write_text('\n\n'.join(caps)+'\n')
    src=PdfReader(OUT/'DR11_physics_figures.pdf')
    assert len(src.pages)==12
    v24_appendix.OUT=NEW
    v24_appendix.combine(tmp,SimpleNamespace(pages=list(src.pages)[7:]),count=8)


if __name__=='__main__':
    main(Path(sys.argv[1]))
