"""Region and donor plots with the original GEO section in its native orientation."""
import gzip
import json
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from plots import *


def regions():
    fig=canvas(202)
    panel(fig,1,4,'A','Regional RNA scores in 57 TRACERx tumours with a mitotic count')
    reg=pd.read_table(work/'regional.tsv')
    med=reg.groupby('id').replication.median()
    assert len(med)==75 and len(reg)==156
    cut=med.median()
    counts=frame().query("cohort=='TX'").set_index('id').mitoses
    assert set(counts.index)==set(med.index) and counts.median()==3
    use=reg.groupby('id').size().gt(1)&counts.notna()
    discord=(med>cut)!=(counts>counts.median())
    key(fig,18,12,'Same side of median',blue,'o',4.5)
    key(fig,68,12,'Regions on both sides',red,'D',4.4)
    for i,(label,x,w) in enumerate([('Concordant',15,108),('Discordant',130,50)]):
        chosen=med[use & discord.eq(bool(i))].sort_values()
        ax=axm(fig,x,24,w,39)
        ax.axhline(0,ls=(0,(3,2)),c=dim,lw=.8)
        cross=0
        for j,uid in enumerate(chosen.index):
            y=(reg.loc[reg.id==uid,'replication']-cut)/med.std()
            both=y.min()<=0<y.max()
            cross+=int(both)
            c=red if both else blue
            ax.plot([j,j],[min(y),max(y)],color=c,lw=.85)
            ax.scatter([j]*len(y),y,marker='D' if both else 'o',c=c,s=10,edgecolor='white',lw=.25,zorder=3)
            assert y.min()>-2.4 and y.max()<3.65
        assert (len(chosen),cross)==[(39,6),(18,10)][i]
        ax.set(xlim=(-.7,len(chosen)-.3),ylim=(-2.4,3.65),xticks=[],yticks=range(-2,4))
        ax.set_title(f'{label} RNA and count  (n = {len(chosen)})',fontsize=7.7,pad=3,weight='bold')
        if not i:ax.set_ylabel('RNA relative to median (SD)')
        else:ax.set_yticklabels([])
        grid(ax)
        ax.spines['bottom'].set_visible(False)
        q=take(T('regional_pairs'),status=label)
        assert np.isclose(q.median_distance,(chosen-cut).abs().median()/med.std())
        txt(fig,x+w/2,68,f'Crossed the median   {cross}/{len(chosen)}',7.65,red,True,'center')
        txt(fig,x+w/2,73,f'Median distance   {q.median_distance:.2f} SD',7.25,dim,False,'center')
    panel(fig,1,82,'B','Regional agreement')
    a=T('regional').iloc[0]
    txt(fig,2,94,f'{int(a.regions)} regions from {int(a.patients)} tumours',8,ink,True)
    txt(fig,2,102,f'Intraclass correlation   {a.ICC:.2f}',8,blue,True)
    txt(fig,2,115,'Region pairs spanning the median',7.9,ink,True)
    for i,label in enumerate(['Concordant','Discordant']):
        q=take(T('regional_pairs'),status=label)
        txt(fig,2,123+i*7,f'{label}  (n = {int(q.patients)})',7.6)
        txt(fig,63,123+i*7,f'{q.pair_disagreement:.1%}',7.9,ink,True,'right')
    panel(fig,78,82,'C','Tumour spots and bulk RNA in Boston')
    z=pd.read_table(work/'spatial_scores.tsv').query("region=='Tumour'")
    ax=axm(fig,101,89,76,35)
    ax.scatter(z.bulk,z.ssGSEA,s=28,color=teal,edgecolor='white',lw=.5)
    ax.set(xticks=[-1.5,-.75,0,.75,1.5],yticks=np.arange(800,2100,300),ylim=(800,2120),xlim=(-1.71,1.72),
           xlabel='Bulk RNA (SD)',ylabel='Tumour ssGSEA')
    ax.text(.035,.965,f"ρ = {z.bulk.corr(z.ssGSEA,method='spearman'):.2f}  (n = {len(z)})",va='top',transform=ax.transAxes,size=7.5)
    grid(ax)
    panel(fig,1,142,'D','Boston H&E section')
    panel(fig,63,142,'E','Tissue annotation')
    panel(fig,125,142,'F','DNA replication')
    prefix='GSM8427434_LM_SD_5_'
    with gzip.open(inputs/(prefix+'tissue_hires_image.png.gz'),'rb') as f:
        slide=plt.imread(f,format='png')
    with gzip.open(inputs/(prefix+'scalefactors_json.json.gz'),'rt') as f:
        scale=json.load(f)
    assert slide.shape[:2]==(1866,2000)
    sf=scale['tissue_hires_scalef']
    d=pd.read_table(work/'section.tsv').sort_values(['row','col'])
    diff=d.groupby('row')[['x','y','col']].diff()
    pitch=np.hypot(diff.x,diff.y)/(diff.col/2)
    assert pitch.std()/pitch.mean()<.01 and len(d)==3229
    names=['Tumour','Stroma','Lymphoid','Other']
    cols=[blue,gold,plum,'#CAD5DD']
    norm=Normalize(0,.06,clip=True)
    cmap=plt.get_cmap('viridis')
    w=48
    for i,x in enumerate([5,67,129]):
        ax=axm(fig,x,146,w,w*1866/2000)
        if i==0:
            ax.imshow(slide,extent=(0,2000,1866,0),interpolation='none')
        else:
            colors=d.region.map(dict(zip(names,cols))) if i==1 else cmap(norm(d.score))
            diam=72/25.4*w/2000*sf*scale['spot_diameter_fullres']*1.5
            ax.scatter(d.x*sf,d.y*sf,c=colors,s=diam**2,marker='o',lw=0)
        ax.set(xlim=(0,2000),ylim=(1866,0),aspect='equal')
        ax.set_axis_off()
    segment(fig,6,195,w*10*pitch.mean()*sf/2000,ink,1.6)
    txt(fig,15,195,'1 mm',7.1)
    for j,(label,c) in enumerate(zip(names,cols)):
        key(fig,69+(j%2)*25,193+(j//2)*5,label,c,sz=5.1,fs=7.1)
    txt(fig,126,194,'UCell',7.3)
    cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=axm(fig,140,192,36,2.4),orientation='horizontal')
    cb.set_ticks([0,.02,.04,.06],labels=['0','0.02','0.04','≥0.06'])
    cb.ax.tick_params(labelsize=7,length=1.4,pad=1)
    cb.outline.set_visible(False)
    finish(fig,'FigS3')


def tissue():
    fig=canvas(167)
    panel(fig,1,4,'A','Ki-67 in TRACERx')
    panel(fig,90,4,'B','Matched proteins in CPTAC')
    d=frame().query("cohort=='TX'").dropna(subset=['ki67'])
    r=take(T('assay_correlations'),cohort='TX',marker='ki67')
    assert len(d)==r.n==66
    ax=axm(fig,15,16,65,44)
    ax.scatter(d.replication,d.ki67,s=16,color=plum,edgecolor='white',lw=.35)
    ax.set(xlim=(-1.85,4.05),xticks=[-1,0,1,2,3],ylim=(-2,73),yticks=[0,20,40,60],
           xlabel='DNA replication RNA score (SD)',ylabel='Ki-67 staining (%)')
    txt(fig,15,11,f'ρ = {r.rho:.2f}   (n = {len(d)})',7.6,dim,True)
    grid(ax)
    cp=pd.read_table(work/'proteomics.tsv')
    ax=axm(fig,103,16,75,44)
    for mask,c,mar in [(cp.stage!='I',grey,'s'),(cp.stage=='I',teal,'o')]:
        q=cp[mask]
        ax.scatter(q.RNA_replication_matched,q.protein_replication_matched,c=c,s=15,
              marker=mar,edgecolor='white',lw=.34,alpha=.9)
    ax.set(xlim=(-2.52,2.58),ylim=(-2.52,2.62),xticks=[-2,-1,0,1,2],yticks=[-2,-1,0,1,2],
           xlabel='RNA, 34 genes (SD)',ylabel='Protein, 34 genes (SD)')
    for y,label,d in [(.95,'All',cp),(.83,'Stage I',cp.loc[cp.stage=='I'])]:
        rho=d.RNA_replication_matched.corr(d.protein_replication_matched,method='spearman')
        ax.text(.04,y,f'{label} (n = {len(d)})   ρ = {rho:.2f}',va='top',transform=ax.transAxes,size=7.3)
    key(fig,105,11,'Stage I',teal,'o',4.5)
    key(fig,127,11,'Other / unknown',grey,'s',4.5)
    grid(ax)
    panel(fig,1,81,'C','Contributions to captured transcripts by donor')
    types=['Epithelial','Myeloid','T_NK','B_plasma','Cycling_lymphoid','Stromal','Endothelial','Mast']
    labs=['Epithelial','Myeloid','T / NK','B / plasma','Cycling lymphoid','Stromal','Endothelial','Mast']
    col=[teal,'#A2C6D4',blue,plum,'#D399BE',gold,'#AD613A','#CBD4D8']
    for j,(label,c) in enumerate(zip(labs,col)):
        key(fig,[4,25,44,60,82.5,113,132,156][j],90,label,c,sz=5.1,fs=7.0)
    donors=pd.read_table(work/'single_donor.tsv')
    for j,(nm,lab,x,w) in enumerate([('KR','KNUCH',21,104),('Kim','GSE131907',129,52)]):
        q=pd.read_table(inputs/f'{nm}.tsv')
        for col0,counts in [('RNA_fraction','total_UMI'),('rep_fraction','rep_UMI')]:
            q[col0]=q[counts]/q.groupby('donor_code')[counts].transform('sum')
        d=donors[donors.dataset.eq(nm)].sort_values('epi_umi')
        txt(fig,x+w/2,97,f'{lab}  ({len(d)} donors)',7.6,ink,True,'center')
        for i,(item,title) in enumerate([('RNA_fraction','All genes'),('rep_fraction','Set genes')]):
            pp=q.pivot(index='donor_code',columns='lineage',values=item).reindex(index=d.donor,columns=types).fillna(0)
            assert np.allclose(pp.sum(axis=1),1)
            ax=axm(fig,x,101+31*i,w,27)
            xx=np.arange(len(d))
            b=0
            for k,c in zip(types,col):
                ax.bar(xx,100*pp[k],bottom=b,width=.88,color=c,lw=0)
                b=b+100*pp[k]
            ax.set(ylim=(0,100),xlim=(-.5,len(d)-.5),yticks=[] if j else [0,50,100])
            if not j:ax.set_ylabel(title+' (%)')
            ax.set_xticks([] if i==0 else xx)
            if i:ax.set_xticklabels(xx+1,fontsize=7.0)
            ax.tick_params(length=0,pad=2)
            ax.spines['bottom'].set_visible(False)
    finish(fig,'FigS4')


regions()
tissue()
