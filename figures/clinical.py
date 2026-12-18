from plots import *
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyArrowPatch

a=frame()
a['exact']=a[['cohort','stage','high','stas','lvi','vpi']].astype(str).agg('_'.join,axis=1)
q=a[a.r2==1].sort_values(['cohort','points','replication'])
comp=[]
for _,v in q.iterrows():
    rem=a[(a.exact==v.exact)&(a.days>=v.days)&a.id.ne(v.id)]
    comp.append(dict(cohort=v.cohort,stage=v.stage,high=v.high,stas=v.stas,vpi=v.vpi,lvi=v.lvi,
                     points=v.points,n=len(rem),case=v.replication,
                     pmin=rem.replication.min(),pmax=rem.replication.max(),median=rem.replication.median(),
                     rank=np.mean(rem.replication<v.replication),others=','.join(map(str,rem.replication))))
comp=pd.DataFrame(comp)
assert (comp.n>0).sum()==35 and (comp['rank']>.5).sum()==22
curve=T('curves')
assert (a.high==a.hg20).all()

cur=curve.query("panel=='marker'")
tr=T('continuous_time').query("grade=='Rebuilt' and 0.5<=year<=5")
p=take(T('profile_estimates'),sample='All',population='Pooled',grade='Rebuilt',years=2,adjustment='Profile',model='Separate')
pair=take(T('profile_estimates'),sample='Paired',population='Pooled',grade='Rebuilt',years=2,adjustment='Profile',model='Separate',term='replication')
assert (p.n,p.events,p.informative,p.above)==(345,37,35,22)
assert (pair.n,pair.events,pair.informative)==(222,27,26)
sizes=a.groupby('cohort').size().reindex(coh)
paired=a.loc[a.mitotic.notna()].groupby('cohort').size().reindex(coh,fill_value=0)
assert sizes.tolist()==[93,55,122,75] and sizes.sum()==p.n
assert paired.tolist()==[93,55,0,74] and paired.sum()==pair.n


def risksets(y):
    v=comp.copy()
    v=v[v.n>0].copy()
    v['order']=v.cohort.map(dict(zip(coh,range(4))))
    v=v.sort_values(['order','case']).reset_index(drop=True)
    n=len(v)
    assert n==35 and v.case.between(-1.95,3.95).all()
    assert sum(np.mean(np.array(s.others.split(','),float)<s.case)>.5 for s in v.itertuples())==22
    x0,w=26,155
    ax=axm(fig,x0,y+12,w,35)
    ax.set_xlim(-.5,n-.5)
    ax.set_ylim(-2,4)
    ax.set_ylabel('RNA score (SD)')
    ax.set_yticks([-2,-1,0,1,2,3,4])
    grid(ax)
    ax.set_xticks([])
    ax.spines['bottom'].set_visible(False)
    rng=np.random.default_rng(221)
    for i,s in v.iterrows():
        control=np.array(list(map(float,s.others.split(','))))
        assert len(control)==s.n and control.min()>-1.95 and control.max()<3.95
        ax.plot([i,i],[s.pmin,s.pmax],color='#ACBFCB',lw=.85,zorder=0)
        xj=i+rng.uniform(-.19,.19,len(control))
        ax.scatter(xj,control,s=6.3,alpha=.70,facecolor=blue,edgecolor='white',lw=.19)
        ax.scatter(i,s.case,s=17,marker='D',edgecolor='white',lw=.45,facecolor=red,zorder=3)
        txt(fig,x0+w*(i+.5)/n,y+51,str(s.n),6.9,ha='center')
    txt(fig,x0-2,y+51,'Others at risk',7.1,dim,False,'right')
    ax2=axm(fig,x0,y+54,w,18)
    rows=[v.stage.map({'IA':'#DFE7ED','IB':'#577995','I_unspecified':'#C6A56A'})]
    rows+=[np.where(v[k],ink,pale) for k in ['high','stas','vpi','lvi']]
    cc=np.stack([np.array([to_rgb(i) for i in r]) for r in rows])
    ax2.imshow(cc,aspect='auto',interpolation='none')
    ax2.set_yticks(np.arange(5),['Substage','High grade','STAS','VPI','LVI'])
    ax2.set_xticks([])
    ax2.tick_params(length=0)
    for z in ax2.spines.values():z.set_visible(False)
    for j in range(n+1):ax2.axvline(j-.5,c='white',lw=.47)
    for i in range(6):ax2.axhline(i-.5,c='white',lw=.6)
    for j,k in enumerate(coh):
        z=v[v.cohort==k]
        x=x0+w*z.index[0]/n
        width=w*len(z)/n
        segment(fig,x+.65,y+10,width-1.3,series_col[j],1.6)
        txt(fig,x+width/2,y+7,studies[k]+'  ('+str(len(z))+' events)',7.1,ink,True,'center')
        if j>0:
            ax.axvline(z.index[0]-.5,c=grey,lw=.65)
            ax2.axvline(z.index[0]-.5,c='white',lw=1.6)
    for xx,lab,clr in [(32,'IA','#DFE7ED'),(45,'IB','#577995'),(58,'Unspecified','#C6A56A'),(91,'Present',ink),(115,'Absent',pale)]:
        key(fig,xx,y+77,lab,clr,fs=7.1)


def flow():
    panel(fig,1,4,'A',f'{p.n} patients with resected stage I lung adenocarcinoma')
    ax=axm(fig,2,9,98,40)
    ax.set(xlim=(0,98),ylim=(40,0))
    ax.axis('off')
    unit=98/p.n

    def group(left,n,name,col,top):
        y=0 if top else 29
        w=n*unit
        fill=.84+.16*np.array(to_rgb(col))
        ax.add_patch(Rectangle((left+.2,y),w-.4,11,fc=fill,lw=0))
        ax.plot([left+.2,left+w-.2],[.32 if top else 39.68]*2,c=col,lw=1.6,solid_capstyle='butt')
        ax.text(left+w/2,y+(3.65 if top else 3.15),name,ha='center',va='center',size=7.65)
        ax.text(left+w/2,y+(8.2 if top else 7.7),str(n),ha='center',va='center',size=8.9,weight='bold')

    # Only tumours with manual counts connect to the lower row. Both rows use the same scale.
    x=0
    offset=unit*(p.n-pair.n)/2
    z=offset
    t=np.linspace(0,1,61)
    for name,n,m,col in zip(cnames,sizes,paired,series_col):
        group(x,n,name,col,True)
        if m:
            left=x+(z-x)*t*t*(3-2*t)
            ax.fill_betweenx(11+18*t,left+.2,left+m*unit-.2,color=col,alpha=.28,lw=0)
            z+=m*unit
        x+=n*unit
    boston=paired.BD+paired.BV
    group(offset,boston,'Boston',blue,False)
    group(offset+boston*unit,paired.TX,'TRACERx',plum,False)

    for y,start,col,title,events in [
        (14.5,101.2,blue,'RNA and recurrence within pathology strata',f'All {p.n} patients  ·  {p.events} recurrences by 2 years'),
        (43.5,3.2+z,teal,'RNA and manual mitotic counts',f'{pair.n} of {p.n} patients  ·  {pair.events} recurrences by 2 years')]:
        fig.add_artist(FancyArrowPatch((start/size,1-y/fig.H),(107/size,1-y/fig.H),
                 transform=fig.transFigure,arrowstyle='-|>',color=dim,
                 mutation_scale=8,lw=.8,shrinkA=0,shrinkB=0))
        txt(fig,109,y-3,title,9.25,ink,True)
        txt(fig,109,y+3,events,8.25,ink,True)


def riskpanel(y):
    panel(fig,1,y,'B',f'{p.informative} of {p.events} early recurrences had a comparator')
    key(fig,104,y,'Patient with recurrence',red,'D',4.6,7.45)
    key(fig,151,y,'Still at risk',blue,'o',4.5,7.45)
    risksets(y)
    segment(fig,2,y+82,180)
    txt(fig,92,y+86.6,f'Two-year HR per SD of RNA score   {p.HR:.2f}  (95% CI {p.lower:.2f}–{p.upper:.2f})',8.35,blue,True,'center')


def crude(x,y):
    panel(fig,x,y,'C','Unadjusted recurrence by RNA score')
    xx=x+17
    ax=cif(fig,[xx,y+8.5,68,32],cur,'rep_hi',[1,0],['Above','At/below'],[red,blue],lim=25)
    handles,_=ax.get_legend_handles_labels()
    ax.legend(handles,['Above median','At or below median'],loc='upper left',
          handlelength=2,borderpad=.1,frameon=False,fontsize=7.0)
    for lev,col in [(1,red),(0,blue)]:
        r=take(cur,year=2,rep_hi=lev)
        ax.plot(2,100*r.cif,'o' if lev else 's',ms=5.2,mec='white',mew=.6,color=col,zorder=4)
    segment(fig,x+1,y+62.5,86)
    txt(fig,x+1,y+67.7,'2 yr, % (95% CI)',7.65,dim,True)
    for i,(lev,col) in enumerate([(1,red),(0,blue)]):
        r=take(cur,year=2,rep_hi=lev)
        txt(fig,x+29+32*i,y+67.7,f'{100*r.cif:.1f} ({100*r.lower:.1f}–{100*r.upper:.1f})',7.55,col,True)


def timed(y):
    left=95
    panel(fig,left,y,'D','Association over follow-up')
    ax=axm(fig,left+17.5,y+8.5,69,32)
    ax.fill_between(tr.year,tr.lower,tr.upper,facecolor='#D9EAF3')
    ax.plot(tr.year,tr.HR,color=blue,lw=1.65)
    ax.axhline(1,color=dim,ls='--',lw=.8)
    ax.set_yscale('log')
    ax.set(xlim=(.5,5),ylim=(.18,7),xlabel='Years of follow-up',ylabel='Instantaneous HR per SD')
    ax.set_yticks([.25,.5,1,2,4],['0.25','0.5','1','2','4'])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xticks([.5,1,2,3,4,5],['0.5','1','2','3','4','5'])
    u=tr.iloc[0]
    v=take(tr,year=2)
    ax.plot(2,v.HR,'o',color=blue,ms=4.9,mec='white',mew=.6)
    for j,(label,value) in enumerate([('Instantaneous HR at year 2',val(v)),
                 ('HR ratio per doubling of follow-up',f'{u.doubling:.2f} ({u.doubling_low:.2f}–{u.doubling_high:.2f})')]):
        txt(fig,96,y+55.6+j*8.3,label,7.7,dim)
        txt(fig,182,y+55.6+j*8.3,value,7.9,blue,True,'right')


fig=canvas(223)
flow()
riskpanel(57)
crude(1,151)
timed(151)
finish(fig,'Fig1')
