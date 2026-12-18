"""Participant flow, series contributions and recurrence according to pathological burden."""
from plots import *

def flow_table(fig,y,names,measures,headers):
    cols=[50,74,96,118,141,171] if len(headers)==6 else [61,86,112,141,171]
    txt(fig,2,y,'Series',7.45,dim,True)
    for x,k in zip(cols,headers):txt(fig,x,y,k,7.25,dim,True,'center')
    segment(fig,2,y+3.4,179,grey)
    for i,l in enumerate(names+['Total']):
        py=y+(i+1)*6.7
        if i==4:block(fig,2,py-3.35,179,6.7,neutral)
        txt(fig,2.5,py,l,7.5,ink,i==4)
        for xx,c in zip(cols,measures):
            num=c.iloc[i] if i<4 else c.sum()
            txt(fig,xx,py,f'{num:,}',7.65,teal if xx==141 else ink,i==4 or xx==141,'center')
    segment(fig,2,y+36.9,179,grey)

def flow():
    fig=canvas(186)
    f=T('eligibility').set_index('cohort').loc[coh]
    panel(fig,1,4,'A','Selection of the RNA sequencing series')
    flow_table(fig,12,cnames,[f.source_rows,f.screened_subset,f.eligible,f.with_RNA,f.included,f.two_year],
                 ['Source rows','Passed screen','Eligible','Usable RNA','Analysed','Events'])
    panel(fig,1,57,'B','Selection of the external microarray series')
    a=T('array_flow')
    flow_table(fig,65,['Japan    GSE31210','Canada    GSE50081','Sweden    GSE37745','France    GSE30219'],
                [a.profiles,a.adenocarcinoma,a.stage_eligible,a.analysed,a.early],
                ['Arrays','LUAD','Stage subset','Analysed','Events'])
    panel(fig,1,111,'C','Two-year recurrence in external transcriptome series')
    x=T('external')
    s=T('external_summary')
    select=x.query("model=='stage' & window=='0-2'")
    groups=['GSE31210','GSE50081','GSE37745','GSE30219']
    names=['Japan','Canada','Sweden','France']
    rows=[]
    for k,name in zip(groups,names):
        r=take(select,population=k,term='replication')
        rows.append((name+'   '+k+('   (T1N0M0)' if k=='GSE30219' else ''),f'{r.n} / {r.events}',r,blue))
    for mth,title,c in [('common','Common effect',teal),('random_DL','Random effects',red)]:
        r=take(s,set='all_arrays',method=mth,term='replication',window='0-2')
        if mth=='random_DL':title+=f'    (I² = {r.I2:.1%})'
        rows.append((title,'355 / 46',r,c))
    forest(fig,119,rows,dy=7.55,limits=(.39,4.5),ticks=(.5,1,2,4),
           labels=('Series','n / events','HR (95% CI)'),caption='Hazard ratio per SD of DNA replication')
    finish(fig,'FigS1')

def subgroups():
    fig=canvas(199)
    cur=T('curves')
    for i,(k,label) in enumerate(zip(['Low','Intermediate','High'],['No points','1–2 points','3–5 points'])):
        xpos=2+i*61
        panel(fig,xpos,4,'ABC'[i],label)
        qq=cur.query("panel=='within' & risk==@k")
        ax=cif(fig,[xpos+18,12,39.5,43],qq,'rep_hi',[1,0],['Above','At/below'],[red,blue],lim=42,label=i==0)
        ax.get_legend().remove()
        if i==0:ax.legend(loc='upper right',fontsize=6.95,handlelength=1.6,labelspacing=.3,borderpad=.2)
    panel(fig,2,82,'D','Two-year recurrence per SD of RNA score within clinical subgroups')
    sub=T('subgroups')
    rows=[]
    for k,label in [('Intermediate','1–2 points'),('High','3–5 points'),('IA','Stage IA'),('IB','Stage IB'),
                    ('Grade_1_2','High-grade growth <20%'),('Grade_3','High-grade growth ≥20%')]:
        r=take(sub,model='stage_strata',population=k)
        rows.append((label,f'{r.n} / {r.events}',r,blue))
    forest(fig,91,rows,dy=6.65,limits=(.46,3.4),ticks=(.5,1,1.5,2,2.5),
           labels=('Subgroup','n / events','HR (95% CI)'),caption='Hazard ratio per SD')

    panel(fig,1,155,'E','RNA and recurrence within pathology profiles as follow-up lengthens')
    d=T('profile_estimates').query("sample=='All' and population=='Pooled'")
    for x,t in [(20,'Follow-up'),(51,'Recurrences'),(96,'High-grade growth ≥20%'),(153,'Recorded grade')]:
        txt(fig,x,162,t,7.6,dim,True,'center')
    segment(fig,2,165,180,grey)
    for i in range(5):
        y=169+6*i
        if i%2:block(fig,2,y-3,180,6,neutral)
        txt(fig,20,y,str(i+1)+(' year' if not i else ' years'),7.5,ink,False,'center')
        for x,g in [(96,'Rebuilt'),(153,'Recorded')]:
            r=take(d,grade=g,years=i+1)
            if x==96:txt(fig,51,y,str(r.events),7.5,ink,False,'center')
            txt(fig,x,y,f'{r.HR:.2f} ({r.lower:.2f}–{r.upper:.2f})',7.5,ink,False,'center')
    finish(fig,'FigS2')

if __name__=='__main__':
    flow()
    subgroups()
