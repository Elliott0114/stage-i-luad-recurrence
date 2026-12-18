"""Cross-study concordance. Use estimates before rounding for every contrast."""
from plots import *

perf=T('panel_performance')
ci=T('panel_intervals')
gains=T('heldout_intervals')


def concordance():
    fig=canvas(158)
    panel(fig,1,4,'A','Two-year concordance in the same 222 patients')
    key(fig,111,4,'Without RNA',dim,'o',5,7.5,True)
    key(fig,149,4,'With RNA',blue,'D',5,7.5)
    txt(fig,2,15,'Clinical findings',7.8,dim,True)
    txt(fig,181,15,'Change in C (95% CI)',7.8,dim,True,'right')
    segment(fig,2,19,180)
    ax=axm(fig,54,19,80,49)
    ax.set(xlim=(.535,.725),ylim=(3.5,-.5),xticks=[.55,.60,.65,.70],yticks=[])
    ax.set_xlabel('Harrell’s C')
    ax.spines['left'].set_visible(False)
    grid(ax,'x')
    levels=[('Stage','Substage'),('Grade','Substage and high grade'),
            ('Points','Substage and points'),('Count','Substage, points and count')]
    for j,(k,name) in enumerate(levels):
        y=19+49*(j+.5)/4
        txt(fig,2,y,name,8.1,ink,j==3)
        u,v=[take(perf,test='Pooled',baseline=k,marker=m).C for m in ['base','replication']]
        r=take(ci,test='Pooled',baseline=k,marker='replication')
        assert np.isclose(v-u,r.delta)
        txt(fig,181,y,f'{sg(r.delta)} ({sg(r.lower)} to {sg(r.upper)})',7.6,ink,j==3,'right')
        ax.plot([u,v],[j,j],lw=1.9,c='#91AABD',zorder=2)
        for value,mk,c in [(u,'o',dim),(v,'D',blue)]:
            left=value==min(u,v)
            ax.plot(value,j,marker=mk,ms=6.3,mew=1.2 if mk=='o' else .65,
                    mec=c if mk=='o' else 'white',mfc='white' if mk=='o' else c,zorder=4)
            ax.annotate(f'{value:.3f}',(value,j),xytext=(-6 if left else 6,0),
                        textcoords='offset points',va='center',ha='right' if left else 'left',
                        fontsize=8,weight='bold',color=c)

    y=87
    held=T('heldout')
    panel(fig,1,y,'B','Gain from RNA by test study')
    key(fig,2.8,y+9,'Without mitotic count',blue,'o',5.1,7.7)
    key(fig,47,y+9,'With mitotic count',red,'s',5,7.7,True)
    txt(fig,181,y+9,'Paired difference (95% CI)',7.8,dim,True,'right')
    segment(fig,2,y+13,180)
    ax=axm(fig,54,y+13,80,45)
    ax.set(xlim=(-.205,.245),ylim=(2.5,-.5),xticks=[-.20,-.10,0,.10,.20],yticks=[])
    ax.set_xlabel('Change in Harrell’s C after adding RNA')
    ax.spines['left'].set_visible(False)
    grid(ax,'x')
    ax.axvline(0,c=dim,lw=.82,ls=(0,(3,2.5)))
    for j,name in enumerate(['Boston','TRACERx','Pooled']):
        q=take(gains,grade='Rebuilt',test=name,comparison='contrast')
        r=take(held,grade='Rebuilt',test=name)
        assert abs((r.with_count-r.without_count)-q.estimate)<1e-8
        assert q.n==r.n and q.events==r.events and q.valid==948
        cy=y+13+(j+.5)*15
        txt(fig,2,cy-2.3,name,8.25,ink,True)
        txt(fig,2,cy+2.1,f'{int(q.events)} events in {int(q.n)} patients',7.5,dim)
        if j<2: segment(fig,2,cy+7.5,180,pale,.5)
        for k,(m,c,mk) in enumerate([('without_count',blue,'o'),('with_count',red,'s')]):
            u=take(gains,grade='Rebuilt',test=name,comparison=m)
            assert abs(u.estimate-r[m])<1e-8 and u.lower>-.205 and u.upper<.245
            yy=j+(k-.5)*.37
            ax.errorbar(u.estimate,yy,xerr=[[u.estimate-u.lower],[u.upper-u.estimate]],fmt=mk,ms=5,
                    color=c,mec=c,mfc=c if k==0 else 'white',mew=1.0,elinewidth=1.0,capsize=2.2)
            assert u.valid==q.valid and u.lower<=u.estimate<=u.upper
            txt(fig,50.5,cy+(k-.5)*.37*15,sg(u.estimate),7.75,c,True,'right')
        txt(fig,181,cy,f'{sg(q.estimate)} ({sg(q.lower)} to {sg(q.upper)})',7.6,ink,j==2,'right')
    finish(fig,'Fig3')


def measures():
    markers=['replication','CCP','E2F','G2M','MKI67','ORACLE']
    labels=['DNA replication','CCP proxy','E2F targets','G2M checkpoint','MKI67 RNA','ORACLE proxy']
    coords=np.array([0,1,2,3,4,5.28])
    h=T('panel_association')
    c=T('panel_intervals').query("test=='Pooled'")
    a,b=[h[h.model.eq(m)].set_index('term').loc[markers] for m in ('Profile','Joint')]
    p,q,d=[c[c.baseline.eq(m)].set_index('marker').loc[markers] for m in ('Points','Count','Count-Points')]
    assert (a.n==222).all() and (a.events==27).all()
    assert np.allclose(q.delta-p.delta,d.delta)
    fig=canvas(153)

    def label(x,y,name,size=9,color=ink,bold=False,align='left'):
        fig.text(x/184,1-y/fig.H,name,fontsize=size,ha=align,va='center',color=color,weight='bold' if bold else 'normal')
    def axis(y):
        ax=axm(fig,18,y,163,49)
        ax.set(xlim=(-.665,5.945))
        ax.tick_params(width=.8)
        ax.set_xticks(coords,labels)
        ax.axvline(4.64,color='#9cafbc',linestyle=(0,(2,2.5)),lw=.7,zorder=0)
        ax.tick_params(axis='x',pad=4,length=0,labelsize=8.45)
        ax.tick_params(axis='y',labelsize=8.2,pad=3,length=2.7)
        return ax
    def paired(ax,dat1,dat2,col):
        for j,(z,clr,mrk) in enumerate([(dat1,blue,'o'),(dat2,red,'s')]):
            val=z[col].values
            assert (z.lower<=val).all() and (z.upper>=val).all()
            bottom,top=ax.get_ylim()
            assert z.lower.min()>bottom and z.upper.max()<top
            x=coords+(-.112 if j==0 else .112)
            ax.errorbar(x,val,yerr=[val-z.lower.values,z.upper.values-val],ls='none',
              fmt=mrk,color=clr,mfc='white' if j else clr,mec=clr,ms=5.7 if not j else 5.1,
              mew=1.13,elinewidth=1.12,capsize=3,zorder=3)
            for i,t in zip(x,val):
                num=f'{t:.2f}' if col=='HR' else f'{t:+.3f}'.replace('-','−')
                offset=0 if col=='HR' or abs(t)>=.018 else (5.2 if t>0 else -5.2)
                ax.annotate(num,(i,t),xytext=((-5.0 if not j else 5.0),offset),textcoords='offset points',
                             ha='right' if not j else 'left',va='center',fontsize=7.7 if col=='HR' else 7.45,color=clr,
                             bbox=dict(fc='white',pad=.4,ec='none'))
    def heading(y,letter,head):
        label(1.4,y,letter,12.3,ink,True)
        label(9.2,y+.2,head,10.3,ink,True)
    legend=[Line2D([0],[0],marker='o',mfc=blue,mec=blue,color=blue,lw=0,ms=6),
            Line2D([0],[0],marker='s',mfc='white',mec=red,mew=1.15,color=red,lw=0,ms=5.3)]
    fig.legend(legend,['Without mitotic count','With mitotic count'],loc='center',bbox_to_anchor=(.53,1-5.4/fig.H),
               frameon=False,ncol=2,handlelength=1.05,columnspacing=3,handletextpad=.42,fontsize=9.2)
    heading(15.25,'A','Recurrence within pathology profiles in the first two years')
    ax=axis(23)
    ax.set_yscale('log',base=2)
    ax.set_ylim(.5,5)
    ax.set_yticks([.5,1,2,4],['0.5','1','2','4'])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_ylabel('Hazard ratio per SD (log scale)',labelpad=5.8,fontsize=9)
    ax.axhline(1,color=dim,linestyle=(0,(4,3)),linewidth=.85,zorder=1)
    paired(ax,a,b,'HR')
    heading(85,'B','Change in two-year concordance after adding RNA')
    ax=axis(93)
    ax.set_ylim(-.16,.25)
    ax.set_yticks([-.1,0,.1,.2],['−0.10','0','+0.10','+0.20'])
    ax.set_ylabel('Change in Harrell’s C',labelpad=5.8,fontsize=9)
    ax.axhline(0,color=dim,ls=(0,(4,3)),lw=.85,zorder=1)
    paired(ax,p,q,'delta')
    finish(fig,'Fig4')


concordance()
measures()
