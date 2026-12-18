"""Manual and automated mitotic counts in the two study settings."""
from plots import *


def manual():
    fig=canvas(213)
    panel(fig,1,4,'A','RNA and manual mitotic counts in 222 tumours')
    key(fig,99,4,'Recurrence by 2 years',red,'D',4.55,7.4)
    key(fig,149,4,'Other patients',teal,'o',4.2,7.4)
    a=frame()
    rs=T('assay_correlations')
    for j,(k,lab) in enumerate(zip(['BD','BV','TX'],['Boston discovery','Boston validation','TRACERx'])):
        series=a.loc[a.cohort==k]
        d=series.dropna(subset=['mitoses'])
        cx=series.replication.median()
        cy=np.log2(d.mitoses.median()+1)
        assert (d.replication.gt(cx)==d.rep_hi).all() and d.mitoses.median()==3
        x=10+j*60
        ax=axm(fig,x,19,50,41)
        y=np.log2(d.mitoses+1)
        ax.axvline(cx,ls=(0,(3,3)),lw=.75,c=dim)
        ax.axhline(cy,ls=(0,(3,3)),lw=.75,c=dim)
        for outcome,mk,col,area in [(0,'o',teal,15),(1,'D',red,25)]:
            idx=d.r2==outcome
            ax.scatter(d.replication[idx],y[idx],s=area,c=col,marker=mk,edgecolor='white',
                       lw=.42,alpha=.94 if outcome else .72,zorder=3+outcome)
        ax.set(xlim=(-1.9,3.95),xticks=[-1,0,1,2,3],ylim=(-.33,6.45))
        ax.set_yticks(range(7),[0,1,3,7,15,31,63])
        txt(fig,x+25,10.7,f'{lab}  (n = {len(d)})',8,ink,True,'center')
        txt(fig,x+25,15.2,'Mitoses per 2.4 mm²' if j==2 else 'Mitoses per 10 HPF',7.5,dim,False,'center')
        r=take(rs,cohort=k,marker='mitoses')
        ax.text(.04,.95,f'ρ = {r.rho:.2f}',va='top',transform=ax.transAxes,color=ink,fontsize=7.6,
                bbox=dict(fc='white',ec='none',pad=1))
        grid(ax)
    txt(fig,95,69,'DNA replication RNA score (SD)',8.3,ha='center')
    panel(fig,1,78,'B','Unadjusted recurrence by RNA score and mitotic count')
    s=T('paired_discordance').query("study=='Combined'")
    curves=pd.read_table(work/'paired_curves.tsv')
    assert s.patients.sum()==222 and s.events.sum()==27
    dis=s.loc[s.rep_hi!=s.above]
    assert dis.patients.sum()==53 and dis.events.sum()==6
    groups=[(1,'Higher RNA',red,'-'),(0,'Lower RNA',blue,(0,(4,2.2)))]
    for j,(_,label,col,style) in enumerate(groups):
        x=121+33*j
        fig.add_artist(Line2D([x/size,(x+7)/size],[1-78/fig.H]*2,lw=1.4,ls=style,color=col,transform=fig.transFigure))
        txt(fig,x+9,78,label,7.6,col)
    for j,label in enumerate(['Mitotic count ≤3','Mitotic count >3']):
        x=94*j
        f=curves[curves.above==j]
        n=int(s.loc[s.above==j,'patients'].sum())
        txt(fig,x+46,86,f'{label}  (n = {n})',8.25,ink,True,'center')
        ax=axm(fig,x+14,91,73,32.5)
        ax.set(xlim=(0,24),xticks=range(0,25,6),ylim=(0,23),yticks=range(0,21,5))
        ax.set_ylabel('Cumulative incidence (%)',size=7.5)
        ax.set_xlabel('Months of follow-up',size=7.45,labelpad=1.6)
        grid(ax)
        months=np.arange(0,25,6)
        tickpos=x+np.arange(20,54,7.5)
        txt(fig,x+1,137.5,'At risk (mo)',7.05,dim,True)
        for tx,t in zip(tickpos,months):
            txt(fig,tx,137.5,str(t),7.05,dim,True,'center')
        txt(fig,x+59,137.5,'Events',7.05,dim,True,'center')
        txt(fig,x+89,137.5,'2 yr, % (95% CI)',7.05,dim,True,'right')
        segment(fig,x+1,140.2,88,grey,.5)
        for k,(i,lab,col,style) in enumerate(groups):
            z=take(s,rep_hi=i,above=j)
            d=f[f.rep_hi==i].sort_values('day')
            u=take(d,year=2)
            assert u.n==z.patients and u.recurrence==z.events and np.isclose(u.cif,z.incidence)
            ax.step(d.year*12,100*d.cif,where='post',lw=1.55 if i else 1.4,c=col,ls=style)
            at=d[d.year.isin(months/12)].at_risk
            assert len(at)==5 and at.iloc[0]==u.n
            y=143.3+k*5.05
            txt(fig,x+1,y,lab,7.05,col,True)
            for tx,num in zip(tickpos,at):
                txt(fig,tx,y,str(int(num)),7.2,ink,False,'center')
            txt(fig,x+59,y,str(int(u.recurrence)),7.2,ink,False,'center')
            txt(fig,x+89,y,f'{u.cif*100:.1f} ({u.lower*100:.1f}–{u.upper*100:.1f})',7.2,ink,False,'right')
    panel(fig,1,158,'C','Two-year recurrence within the same pathology profile')
    est=T('profile_estimates').query("sample=='Paired' and years==2 and adjustment=='Profile'")
    rows=[]
    for term,label,c,extra in [('replication','RNA score',blue,'Mitotic count'),('mitotic','Mitotic count',teal,'RNA score')]:
        for m in ['Separate','Joint']:
            r=take(est,population='Pooled',grade='Rebuilt',model=m,term=term)
            rows.append((label,extra if m=='Joint' else 'None',r,c))
    forest(fig,166,rows,dy=7.4,limits=(.45,5),ticks=(.5,1,2,3,4,5),
           labels=('Marker','Additional adjustment','HR (95% CI)'),size_label=8)
    finish(fig,'Fig2')


def slides():
    fig=canvas(216.5)
    panel(fig,1,4,'A','Automated mitotic counts and RNA in 251 stage I tumours')
    a=pd.read_table(work/'scatter.tsv')
    for j,(m,t) in enumerate([('HSC','Hotspot, 3 mm²'),('WSC','Whole slide')]):
        ax=axm(fig,16+92*j,16,71,45)
        ax.set_ylabel('Mitoses in hotspot' if not j else 'Mitoses on whole slide',size=7.5)
        r=take(T('tcga_rho'),sample='All',RNA='replication',measure=m)
        ax.scatter(a.replication,np.log2(1+a[m]),s=13,c=teal if not j else blue,alpha=.78,edgecolor='white',lw=.28,zorder=2)
        assert len(a)==251 and a[m].min()>=1 and a.replication.between(-2.55,3.55).all()
        ticks=[1,3,5,7,9,11,13] if j else range(1,9)
        assert np.log2(1+a[m]).max()<ticks[-1]+.5
        ax.set_title(t,size=8.2,pad=4,weight='bold')
        ax.set(xlim=(-2.6,3.63),xticks=[-2,-1,0,1,2,3],ylim=(.3,ticks[-1]+.5))
        ax.set_yticks(ticks,[2**k-1 for k in ticks])
        grid(ax)
        ax.text(.03,.945,f'ρ = {r.rho:.2f}  ({r.lower:.2f}–{r.upper:.2f})',ha='left',va='top',
            transform=ax.transAxes,fontsize=7.6,bbox=dict(fc='white',ec='none',pad=.9,alpha=.85))
    txt(fig,95,70,'DNA replication RNA score (SD)',8.1,ha='center')
    q=take(T('tcga_hotspot'),n=251,measure='difference')
    txt(fig,95,76.5,f'Hotspot minus whole slide     Δρ = +{q.estimate:.2f}  (95% CI {q.lower:.2f}–{q.upper:.2f})',8.1,ink,True,'center')
    t=take(T('tcga_characteristics'),group='Documented')
    fup=pd.read_table(work/'external_check.tsv')
    panel(fig,1,86,'B',f'Follow-up from diagnosis in {len(fup)} TCGA patients')
    assert len(fup)==t.n and fup.t2.max()==730.5
    times=np.unique(np.r_[0,fup.t2])
    # The last time includes administrative censoring at the two-year horizon.
    rec=np.searchsorted(np.sort(fup.loc[fup.r2==1,'t2']),times,side='right')
    exits=np.searchsorted(np.sort(fup.loc[(fup.r2==0)&(fup.t2<730.5),'t2']),times,side='right')
    assert (rec[-1],exits[-1],t.n-rec[-1]-exits[-1])==(t.recurrence2,t.exits_before2,t.at_two_years)
    ax=axm(fig,14,92,101,34)
    ax.set(xlim=(0,24),ylim=(0,t.n),xticks=range(0,25,6),yticks=[0,50,100,150,188])
    ax.set_ylabel('Patients')
    ax.set_xlabel('Months from diagnosis',labelpad=1.8)
    prior=0
    for label,count,color,fill in [('Recurrence',rec,red,'#CD7551'),('Follow-up ended',exits,dim,'#D2DBDE'),
                                   ('Still at risk',t.n-rec-exits,teal,'#599F98')]:
        ax.fill_between(times*12/365.25,prior,prior+count,step='post',fc=fill,lw=0)
        if label!='Still at risk':
            ax.step(times*12/365.25,prior+count,where='post',c='white',lw=.65,zorder=2)
        mid=126-34*((prior+count/2)[-1]/t.n)
        n=count[-1]
        txt(fig,119,mid,label,7.85,color,True)
        txt(fig,181,mid,f'{n}  ({n/t.n:.1%})',7.85,ink,False,'right')
        prior=prior+count
    txt(fig,119,90,'Status at 24 months',7.55,dim,True)
    txt(fig,181,90,'n  (%)',7.55,dim,True,'right')
    segment(fig,119,93,62,grey,.55)
    panel(fig,1,143,'C','Change in concordance after adding RNA')
    t=T('common_baselines').query("baseline=='stage_ib' and test in ['Pooled','TCGA']")
    key(fig,91,143,'Substage alone',blue,'o',4.8)
    key(fig,129,143,'Substage and count',red,'s',4.8,7.1,True)
    for j,(test,title) in enumerate([('Pooled','Manual counts  (n = 222)'),('TCGA','Automated hotspots  (n = 188)')]):
        ax=axm(fig,32+j*78,156,69,42)
        ax.axvline(0,c=dim,ls='--',lw=.7)
        ax.set_title(title,size=8.15,weight='bold')
        for i,m in enumerate(['replication','E2F','G2M','MKI67']):
            r=take(t,test=test,marker=m)
            v=[r.delta_RNA,r.delta_RNA_after_count]
            ax.plot(v,[i,i],lw=1.25,c=grey)
            for a0,mk,col in zip(v,['o','s'],[blue,red]):
                ax.plot(a0,i,marker=mk,mfc=col if mk=='o' else 'white',ms=5.1 if not i else 4.5,mec=col,mew=1.0)
                ax.text(a0,i-.255,sg(a0),ha='center',va='center',size=7.3,color=col,
                        bbox=dict(fc='white',ec='none',pad=.32))
        ax.set(xlim=(-.043,.156),ylim=(3.45,-.57),yticks=[],xticks=[0,.05,.1,.15])
        ax.spines['left'].set_visible(False)
        ax.set_xlabel('Change in Harrell’s C')
        if not j:
            for i,l in enumerate(['Replication','E2F targets','G2M checkpoint','MKI67 RNA']):
                txt(fig,29,156+42*(i+.57)/4.02,l,7.4,ink,i==0,'right')
        dataset='Documented' if j else 'Source studies'
        r=take(T('stage_gains'),sample=dataset,measure='both minus count')
        txt(fig,66.5+j*78,213,f'DNA replication    {sg(r.estimate)} ({sg(r.lower)} to {sg(r.upper)})',7.55,ink,True,'center')
    finish(fig,'Fig5')


manual()
slides()
