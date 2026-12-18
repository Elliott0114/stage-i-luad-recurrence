"""Journal-width vector figures. Coordinates given in millimetres from the top left."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.font_manager import findfont

import os
root=Path(os.environ["RUN_FIGURES"])
tab=Path(os.environ["RUN_TABLES"])
work=Path(os.environ["RUN_WORK"])
inputs=Path(os.environ["STUDY_INPUTS"])
size=184
coh=['BD','BV','NYU','TX']
cnames=['Boston D','Boston V','NYU','TRACERx']
studies=dict(zip(coh,cnames))
ink='#192D3D'; blue='#145C90'; red='#B2491F'; teal='#00756D'; gold='#BD790C'
plum='#855785'; dim='#586E7A'; grey='#A0AFB4'; pale='#DDE5E6'; neutral='#F1F4F5'
series_col=[blue,'#8CB4CF',teal,plum]
riskcol=[blue,gold,red]
div=LinearSegmentedColormap.from_list("mRNA",['#24638A','#86BDCB','#F7F6EE','#EBA563','#A23622'])
font='Arial' if 'arial' in Path(findfont('Arial')).name.lower() else 'Liberation Sans'
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':[font,"DejaVu Sans"],'font.size':8,
     'mathtext.fontset':'dejavusans','pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
     'axes.labelcolor':ink,'axes.edgecolor':dim,'axes.linewidth':.65,'axes.spines.top':False,
     'axes.spines.right':False,'axes.labelsize':8,'xtick.labelsize':7.1,'ytick.labelsize':7.1,
     'xtick.color':ink,'ytick.color':ink,'text.color':ink,'xtick.major.size':2.4,'ytick.major.size':2.4,
     'xtick.major.width':.6,'ytick.major.width':.6,'axes.axisbelow':True,'xtick.major.pad':2.3,
     'ytick.major.pad':2.3,'axes.labelpad':3.0,'legend.fontsize':7.4,'legend.frameon':False,
     'savefig.facecolor':'white','axes.facecolor':'white','axes.unicode_minus':True,'lines.solid_capstyle':'round'})
def T(n): return pd.read_table(tab/(n+'.tsv'))
def take(df,**filters):
    w=np.ones(len(df),bool)
    for k,v in filters.items():w &= df[k].eq(v).to_numpy()
    assert w.sum()==1,(filters,w.sum())
    return df.loc[w].iloc[0]
def frame():
    return pd.read_table(work/'plot_frame.tsv')
def val(r,d=2,key='HR'):
    return f'{r[key]:.{d}f} ({r.lower:.{d}f}–{r.upper:.{d}f})'
def canvas(h):
    fig=plt.figure(figsize=(size/25.4,h/25.4))
    fig.H=h
    return fig
def axm(fig,x,y,w,h):
    return fig.add_axes([x/size,1-(y+h)/fig.H,w/size,h/fig.H])
def txt(fig,x,y,s,sz=7.5,c=ink,b=False,ha='left',**kw):
    return fig.text(x/size,1-y/fig.H,s,ha=ha,va='center',size=sz,color=c,weight='bold' if b else 'normal',**kw)
def panel(fig,x,y,lab,title):
    txt(fig,x,y,lab,12.3,ink,True)
    txt(fig,x+7.8,y+.1,title,9.65,ink,True)
def key(fig,x,y,label,color,mark='s',sz=5.6,fs=7.1,empty=False):
    fig.add_artist(Line2D([x/size],[1-y/fig.H],transform=fig.transFigure,marker=mark,ms=sz,mew=.75,
          linestyle='none',color=color,mfc='white' if empty else color))
    txt(fig,x+2.8,y,label,fs)
def segment(fig,x,y,w,col=pale,lw=.6):
    fig.add_artist(Line2D([x/size,(x+w)/size],[1-y/fig.H]*2,lw=lw,color=col,transform=fig.transFigure))
def block(fig,x,y,w,h,color):
    fig.add_artist(Rectangle((x/size,1-(y+h)/fig.H),w/size,h/fig.H,transform=fig.transFigure,
                             facecolor=color,lw=0,zorder=-1))
def finish(fig,name):
    path=root/name
    for item in fig.findobj(mpl.text.Text):
        item.set_fontfamily(font)
        if item.get_weight() == 'bold' and mpl.colors.to_hex(item.get_color()) in (ink.lower(),dim.lower()):
            item.set_color('black')
    for ax in fig.axes:
        ax.title.set_color('black')
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    # Catch labels outside the submitted physical page.
    for item in fig.findobj(mpl.text.Text):
        if not item.get_visible() or not item.get_text():continue
        box=item.get_window_extent(renderer)
        if box.x1==box.x0 or box.y1==box.y0: continue
        if min(box.x0,box.y0,fig.bbox.width-box.x1,fig.bbox.height-box.y1)<-1:
            raise ValueError((name,'Outside figure',item.get_text()))
    fig.savefig(path.with_suffix('.pdf'),dpi=600,metadata={'Creator':'Matplotlib','CreationDate':None})
    plt.close(fig)
def grid(ax,which="y"):
    ax.grid(axis=which,c=pale,linewidth=.52,zorder=-2)
def forest(fig,y,rows,x=2,w=180,dy=6.0,limits=(.38,3.2),ticks=(.5,1,2,3),
           size_label=7.6,labels=('Model','n / events','HR (95% CI)'),caption='Hazard ratio per SD',digits=2):
    # Each row is a label, n/event string, object with HR and confidence limits, and ink.
    lx=x+.501*w; rx=x+.764*w
    yy=y+dy
    txt(fig,x+.7,y,labels[0],7.35,dim,True)
    txt(fig,x+.475*w,y,labels[1],7.35,dim,True,'right')
    txt(fig,x+w-2,y,labels[2],7.35,dim,True,'right')
    segment(fig,x,y+dy*.5,w,grey)
    xax=axm(fig,lx,y+dy*.5,rx-lx,dy*len(rows))
    xax.set_xscale('log')
    xax.set_xlim(*limits)
    xax.set_ylim(len(rows)-.5,-.5)
    xax.set_yticks([])
    xax.set_xticks(ticks,[str(i) for i in ticks])
    xax.xaxis.set_minor_locator(NullLocator())
    xax.spines['left'].set_visible(False)
    xax.patch.set_alpha(0)
    xax.axvline(1,c=dim,lw=.72,ls=(0,(3,2.5)))
    for i,(label,n,obj,col) in enumerate(rows):
        cy=yy+dy*i
        if obj is None:
            block(fig,x,y+dy*(i+.5),w,dy,neutral)
            txt(fig,x+.7,cy,label,size_label,ink,True)
            continue
        bold=col==red
        if i%2 and not bold:segment(fig,x,cy+dy*.49,w,pale,.35)
        if bold: block(fig,x,y+dy*(i+.5),w,dy,'#FBF1EA')
        txt(fig,x+.7,cy,label,size_label,ink,bold)
        txt(fig,x+.475*w,cy,n,size_label,ink,False,'right')
        txt(fig,x+w-2,cy,val(obj,digits),size_label,ink,bold,'right')
        assert obj.lower>=limits[0] and obj.upper<=limits[1],(label,obj.lower,obj.upper)
        xax.plot([obj.lower,obj.upper],[i,i],lw=1.25,solid_capstyle='butt',color=col)
        xax.plot(obj.HR,i,marker='D' if bold else 'o',ms=4.45 if bold else 4.1,markeredgecolor='white',
                mew=.44,c=col)
    xax.set_xlabel(caption)
    return xax
def cif(fig,axpos,selection,keycol,levels,labs,colors,lim=38,end=5,label=True):
    x,y,w,h=axpos
    ax=axm(fig,x,y,w,h)
    ticks=np.arange(0,end+1) if end==5 else np.arange(0,2.01,.5)
    for i,(u,v,c) in enumerate(zip(levels,labs,colors)):
        d=selection[(selection[keycol]==u)&(selection.year<=end)].sort_values('day')
        assert d.year.max()==end
        ax.step(d.year,100*d.cif,where="post",lw=1.5,c=c,ls=['-','--','-.'][i],label=v)
        a=d[d.year.isin(ticks)]
        py=y+h+13.6+4.45*i
        txt(fig,x-4.9,py,v,6.8,c,True,'right')
        for tt,n in zip(a.year,a.at_risk):
            txt(fig,x+w*(tt/end),py,str(n),7,ink,False,'center')
    ax.set_xlim(0,end)
    ax.set_ylim(0,lim)
    ax.set_xticks(ticks)
    ax.set_yticks(np.arange(0,lim+.1,10 if lim>25 else 5))
    if label:ax.set_ylabel('Cumulative incidence (%)')
    ax.set_xlabel('Years of follow-up')
    ax.legend(loc='upper left',handlelength=2.15,borderpad=.12,labelspacing=.32,handletextpad=.6)
    grid(ax)
    if end==5: ax.axvline(2,c=grey,lw=.75,ls=(0,(1.5,2.3)),zorder=-1)
    txt(fig,x-4.9,y+h+9.25,'At risk',6.85,dim,True,'right')
    return ax

def sg(n):
    return f'{n:+.3f}'.replace('-', '−')
