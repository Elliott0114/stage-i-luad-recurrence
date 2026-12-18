"""Build the reader-facing supplement from aggregate estimates."""
import os
from functools import lru_cache
from pathlib import Path
from datetime import datetime
import pandas as pd
import numpy as np
import xlsxwriter

tab = Path(os.environ['RUN_TABLES'])
def read(name):
    return pd.read_table(tab / (name + '.tsv'))

sheets=[]
def add(title,note,headers,rows,widths):
    data = pd.DataFrame(rows, columns=headers)
    assert len(widths)==len(headers) and not data.empty and not data.duplicated().any(),title
    sheets.append((title,note,data,widths))

def pick(data,**filters):
    for k,v in filters.items():
        data=data[data[k]==v]
    assert len(data)==1,filters
    return data.iloc[0]

def interval(r,field="HR"):
    if field=="HR":
        return f'{r.HR:.2f} ({r.lower:.2f}–{r.upper:.2f})'
    return f'{getattr(r,field):+.3f} ({r.lower:+.3f} to {r.upper:+.3f})'.replace("-","−")

prof=read('profile_estimates').query("adjustment=='Profile' and years==2")
names={'replication':'DNA replication','CCP':'CCP proxy','E2F':'E2F targets','G2M':'G2M checkpoint',
       'MKI67':'MKI67 RNA','ORACLE':'ORACLE proxy','immune':'Immune score','stroma':'Stromal score'}
terms={'replication':'RNA','mitotic':'Mitotic count','Ki67':'Ki-67'}
rows=[]
def hr(r,description,adjustment,term=None):
    rows.append([description,adjustment,term or terms[r.term],r.n,r.events,r.HR,r.lower,r.upper])

for r in prof.query("grade=='Recorded' and population=='Pooled'").itertuples():
    hr(r,'Recorded grade, '+('paired' if r.sample=='Paired' else 'all'),'Profile, '+r.model.lower())
for r in read('restrictions').query("sample=='All' and grade=='Rebuilt'").itertuples():
    desc={'Percentage':'Adjust for high-grade percentage','CompleteSum':'Patterns sum to 100%',
          'ExcludeTreated':'Omit documented adjuvant therapy','ConcordantGrade':'Grades agree'}
    hr(r,desc[r.population],'Profile')
hr(pick(read('restrictions'),population='ConcordantGrade',sample='All',grade='Recorded'),
   'High-grade status agrees','Profile')
for r in read('all_counts').query("grade=='Rebuilt' and model=='Profile'").itertuples():
    hr(r,{'All':'All with counts','No_RNA':'No usable RNA','Paired':'With RNA'}.get(r.population,r.population),'Profile')
for r in read('profile_weighted').query("grade=='Rebuilt' and model=='Joint'").itertuples():
    hr(r,'Weighted for RNA availability','Profile, joint')
for m,desc in [('main','Substage and points'),('components','Substage and four findings'),
               ('clinical','Add age, sex and size'),('immune_stroma','Add immune and stromal scores')]:
    hr(pick(read('clinical'),model=m,window='0-2'),desc,'Covariates')
hr(pick(read('time_contrast'),term='late_over_early'),'HR ratio, years 2–5 vs 0–2','Substage and points','RNA')
for r in read('paired_markers').query("population!='Paired' and model=='joint' and marker in ['replication','mitotic']").itertuples():
    hr(r,terms[r.marker]+' and Ki-67 staining','Substage and points')
for population,label in [('OmitBoston','Boston'),('OmitNYU','NYU'),('OmitTX','TRACERx')]:
    hr(pick(prof,sample='All',grade='Rebuilt',population=population,term='replication'),
       'Omit '+label,'Profile')
fg=pick(read('competing'),censor_second=0)
rows.append(['Fine–Gray regression','Substage and points','RNA (sHR)',fg.n,fg.events,fg.sHR,fg.lower,fg.upper])
add('Grade, RNA availability and sensitivity analyses',
    'Two-year HRs per SD. Profiles hold series, substage, high-grade status, STAS, VPI and LVI constant. Counts use 330 patients for scaling in count-only analyses and 222 in Table 2. We omitted five TRACERx patients with recorded adjuvant therapy and retained those with unknown treatment status in the treatment sensitivity analysis. sHR, subdistribution HR stratified by series.',
    ['Analysis','Adjustment','Marker','Patients','Events','HR or ratio','Lower 95%','Upper 95%'],rows,[40,23,17,11,11,13,13,13])

rows=[]
for r in prof.query("grade=='Rebuilt' and population in ['Boston','NYU','TRACERx']").itertuples():
    if r.population=='Boston' and r.sample=='Paired' and r.term=='replication' and r.model=='Separate':continue
    rows.append([r.population,'Full series' if r.sample=='All' else 'Paired',
                 terms[r.term]+', '+r.model.lower(),r.n,r.events,int(r.informative),interval(r)])
between=read('between_studies').query("grade=='Rebuilt' and adjustment=='Profile' and term=='replication'")
q=pick(between,sample='All',model='Separate')
ratio=pick(between,sample='Paired',model='Joint')
all_rna=pick(prof,population='Pooled',sample='All',grade='Rebuilt',model='Separate',term='replication')
paired=pick(prof,population='Pooled',sample='Paired',grade='Rebuilt',model='Joint',term='replication')
rows.append(['All studies','Heterogeneity','RNA HRs across studies',all_rna.n,all_rna.events,int(all_rna.informative),
             f'Q = {q.Q:.2f} (df = {q.df:.0f}), P = {q.p:.2f}'])
rows.append(['Paired','Ratio of RNA HRs','TRACERx vs Boston, joint',paired.n,paired.events,int(paired.informative),
             f'{ratio.ratio:.2f} ({ratio.lower:.2f}–{ratio.upper:.2f})'])
for r in read('paired_changes').query("grade=='Rebuilt'").itertuples():
    name={'rna':'RNA','count':'Count','difference':'RNA minus count'}[r.comparison]
    rows.append(['Pooled','Log HR change',name,222,27,26,interval(r,'delta')])
for r in read('heldout_intervals').query("grade=='Rebuilt' and test!='Pooled' and comparison in ['without_count','with_count']").itertuples():
    rows.append([r.test,'Change in C','RNA '+('after count' if r.comparison=='with_count' else 'before count'),
                 148 if r.test=='Boston' else 74,17 if r.test=='Boston' else 10,'—',interval(r,'estimate')])
for r in read('heldout_intervals').query("test=='Pooled' and grade=='Rebuilt' and comparison in ['contrast','rna_vs_count']").itertuples():
    name='Gain after minus before count' if r.comparison=='contrast' else 'RNA model minus count model'
    rows.append(['Pooled','Difference in C',name,222,27,'—',interval(r,'estimate')])
r=pick(read('panel_intervals'),test='Pooled',marker='replication',baseline='Count-Stage')
rows.append(['Pooled','Change in C','RNA gain, full vs substage',222,27,'—',interval(r,'delta')])
base=pick(read('heldout_intervals'),test='Pooled',grade='Rebuilt',comparison='contrast')
for model,label in [('Individual','RNA gain before count'),('IndividualCount','RNA gain after count'),
                    ('IndividualCount-Individual','Gain after minus before count')]:
    r=pick(read('panel_intervals'),test='Pooled',marker='replication',baseline=model)
    rows.append(['Pooled',f'{r.valid:.0f} valid draws',label,base.n,base.events,'—',interval(r,'delta')])
for r in read('stage_gains').query("measure=='both minus count' and sample in ['Source studies','Documented']").itertuples(index=False):
    rows.append(['TCGA' if r.sample=='Documented' else 'Surgical','Change in C','Add RNA to substage and count',
                 r.n,r.events,'—',interval(r,'estimate')])
add('Study estimates and paired comparisons at two years',
    f'HRs per SD within profiles. All Boston patients had counts. Informative recurrences had a comparator. Joint models include RNA and count. Of 1,000 draws, {base.valid} contributed to the paired difference with points. Valid draws are shown separately for individual findings. The final two rows omit points.',
    ['Study','Analysis','Marker or comparison','Patients','Events','Informative','Estimate (95% CI)'],rows,[16,22,38,11,10,13,31])

rows=[]
for k,label in names.items():
    a,b=[pick(read('panel_association'),term=k,model=m) for m in ['Profile','Joint']]
    c,d,e=[pick(read('panel_intervals'),test='Pooled',marker=k,baseline=m) for m in ['Points','Count','Count-Points']]
    assert np.isclose(e.delta,d.delta-c.delta)
    rows.append([label,a.rho,interval(a),interval(b),interval(c,'delta'),interval(d,'delta'),interval(e,'delta')])
add('Eight RNA measures in 222 paired patients with 27 recurrences by two years',
    'Spearman ρ relates each measure to the series-standardised log count. HRs per SD use identical pathology profiles. Changes in C are gains over substage and points with or without count. The difference is gain with count minus gain without count in paired bootstrap draws. Parentheses give 95% intervals.',
    ['RNA measure','ρ','HR without count','HR with count','Change in C without count','Change in C with count','Difference in changes'],rows,[21,9,22,22,30,30,30])

rows=[]
performance=read('panel_performance')
for setting,baseline,markers in [('Pooled','Points',['base','replication']),('Pooled','Count',['base',*names]),
                                ('Boston','Count',['base','ORACLE']),('TRACERx','Count',['base','ORACLE'])]:
    for m in markers:
        r=pick(performance,test=setting,baseline=baseline,marker=m)
        rows.append([setting,'Points + count' if baseline=='Count' else 'Points',names.get(m,'None'),r.C,r.AUC,r.Brier,r.expected,r.observed])
split=len(rows)
rows.append(['TCGA sample','Count measure','Term','Patients','Events','HR','Lower 95%','Upper 95%'])
for r in read('tcga_cox').query("window=='0-2' and marker=='replication'").itertuples():
    if r.population=='Documented':
        if r.model not in ['RNA','count','both','with_whole']: continue
    elif r.model!='both' or r.term!='replication':continue
    lab={'Documented':'Eligible','R0':'R0','STAS':'Add STAS','Grade':'Add grade','DFI':'DFI'}[r.population]
    adj={'RNA':'None','count':'Hotspot','both':'Hotspot','with_whole':'Whole slide'}[r.model]
    name='RNA' if r.term=='replication' else 'Count'
    rows.append([lab,adj,name+(' in joint model' if r.model in ('both','with_whole') else ' alone'),r.n,r.events,r.HR,r.lower,r.upper])
ranking=len(rows)
rows.append(['TCGA sample','Concordance','Events / patients','No RNA','With RNA','Change','Lower 95%','Upper 95%'])
robust=read('tcga_robust_c')
sites=pick(read('tcga_refit_c'),sample='Sites excluded',measure='both minus count')
for n,lab,metric in [(pick(read('tcga_flow'),group='Recurrence analysis').n,'Eligible','Uno'),(sites.n,'Omit 97 and J2','Harrell')]:
    a,b=[pick(robust,n=n,model=m) for m in ['count','both']]
    gain=b[metric]-a[metric]
    if metric=='Harrell':
        assert np.isclose(gain,sites.estimate)
    limits=[sites.lower,sites.upper] if metric=='Harrell' else ['—','—']
    rows.append([lab,metric+'’s C',f'{a.events} / {n}',a[metric],b[metric],gain,*limits])
add('Two-year prediction in surgical studies and sensitivity analyses in TCGA',
    'All models include substage. AUC, Brier scores, mean risks and Uno’s C use censoring weights. TCGA HRs are per SD. DFI, disease-free interval. Section C uses surgical study coefficients. The interval for the change in Harrell’s C after excluding sites 97 and J2 uses 2,000 bootstrap draws.',
    ['Test study','Pathology','Added RNA','C','AUC','Brier','Predicted','Observed'],rows,[18,20,25,12,12,13,15,15])
assert [len(s[2]) for s in sheets]==[29,27,8,29]
book=xlsxwriter.Workbook(tab.parent/'Supplementary_tables.xlsx',{'strings_to_urls':False})
book.set_properties({'title':'DNA replication and recurrence in stage I lung adenocarcinoma',
                     'created':datetime(2026,12,17)})
def style(**kwargs):
    return book.add_format({'font_name':'Times New Roman','font_size':10.5,
                            'font_color':'black','valign':'vcenter',**kwargs})
title_style=style(font_size=14,bold=True,indent=1)
note_style=style(text_wrap=True,font_size=11,indent=1)
header=style(bold=True,font_size=10,align='center',text_wrap=True,top=1,bottom=1)
link=style(bold=True,align='center')
divider=style(bold=True,indent=1)
sections={
  1:{0:'Alternative grading and cohort restrictions',9:'Manual counts with or without RNA',16:'Covariate adjustment and time interaction',21:'Ki-67 staining and paired measures in TRACERx',
     25:'RNA and early recurrence after study exclusions or accounting for competing events'},
  2:{0:'Within-profile hazard ratios',10:'Between-study comparisons of RNA hazard ratios',12:'Paired changes in log HR, joint minus separate',
     15:'Cross-study concordance with substage and points unless specified',
     22:'Change in C with the four pathological findings entered separately instead of points',
     25:'RNA added to substage and count without points'},
  3:{},
  4:{0:'A. Cross-study prediction in the surgical series (222 patients, 27 recurrences)',split:'B. Associations in TCGA with automated counts',
     ranking:'C. Adding DNA replication RNA to substage and automated hotspot count in TCGA'}
}
@lru_cache(None)
def bodyfmt(fmt, bottom=False):
    return style(num_format=fmt,align='left' if fmt=='@' else 'center',
                 indent=1 if fmt=='@' else 0,bottom=int(bottom))

def setup(sheet):
    sheet.hide_gridlines(2)
    sheet.set_landscape()
    sheet.set_paper(9)
    sheet.set_margins(0.28,0.28,0.54,0.50)
    sheet.set_footer('&LStage I lung adenocarcinoma    /    Supplementary tables&R&A    ·    &P')
    sheet.center_horizontally()
    sheet.set_zoom(90)

index=book.add_worksheet('Index')
setup(index)
index.set_column(0,0,15)
index.set_column(1,1,93)
index.set_column(2,2,14)
index.merge_range('A1:C1','DNA replication and recurrence in stage I lung adenocarcinoma',title_style)
index.set_row(0,36)
index.set_row(1,5)
index.write_row(2,0,['Table','Analysis','Rows'],header)
index.set_row(2,23)
index.set_row(7,12)
index.merge_range('A9:C9','Table notes',divider)
index.set_row(8,23)
index.merge_range('A10:C10','Intervals are reported at 95%. HR, hazard ratio. SD, standard deviation. C, Harrell’s concordance unless otherwise specified.',note_style)
index.set_row(9,25)
index.fit_to_pages(1,1)
for i,(title,note,data,widths) in enumerate(sheets,1):
    name=f'S{i}'
    index.set_row(i+2,27)
    index.write_url(i+2,0,f"internal:'{name}'!A1",link,name)
    index.write(i+2,1,title,bodyfmt('@'))
    index.write(i+2,2,len(data)-(2 if i==4 else 0),bodyfmt('0'))
    last_note=i==len(sheets)
    index.write(i+9,0,name,style(bold=True,indent=1,bottom=int(last_note)))
    index.merge_range(i+9,1,i+9,2,note,style(text_wrap=True,font_size=11,indent=1,bottom=int(last_note)))
    index.set_row(i+9,66)
    sh=book.add_worksheet(name)
    setup(sh)
    for j,w in enumerate(widths):
        sh.set_column(j,j,w)
    last=len(widths)-1
    sh.merge_range(0,0,0,last-1,f'Table {name}.  {title}',title_style)
    sh.write_url(0,last,"internal:'Index'!A1",link,'Index')
    sh.set_row(0,32)
    sh.set_row(1,5)
    sh.write_row(2,0,data.columns.tolist(),header)
    sh.set_row(2,30)
    sh.freeze_panes(3,1)
    sh.repeat_rows(0,2)
    sh.print_area(0,0,2+len(data)+len(sections[i]),last)
    sh.fit_to_pages(1,1)
    for ri,row in enumerate(data.itertuples(index=False,name=None)):
        dest=ri+3+sum(k<ri for k in sections[i])
        if ri in sections[i]:
            sh.merge_range(dest,0,dest,last,sections[i][ri],divider)
            sh.set_row(dest,18)
            dest+=1
        sh.set_row(dest,15.2 if len(data)>15 else 25)
        if i==4 and ri in (split,ranking):
            sh.write_row(dest,0,row,header)
            continue
        for ci,value in enumerate(row):
            col=data.columns[ci]
            if isinstance(value,str):fmt='@'
            elif col in ('Patients','Events','Informative'):fmt='0'
            elif i==4 and ri>ranking:fmt='0.000' if ci<5 else '+0.000;-0.000;0.000'
            elif i==4 and ri<split:fmt='0.0000'
            elif i==4 and ci in [3,4]:fmt='0'
            else:fmt='0.00'
            sh.write(dest,ci,value,bodyfmt(fmt,ri==len(data)-1))
book.close()
