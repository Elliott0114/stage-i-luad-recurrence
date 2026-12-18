"""Aggregate checks for the article, including participant flow and sensitivity analyses."""
from pathlib import Path
import os
import numpy as np
import pandas as pd

tab=Path(os.environ['RUN_TABLES'])
def read(file):
    return pd.read_table(tab/(file+'.tsv'))

rows=[]
def add(section,analysis,measure,value,n='',events='',lower='',upper='',p=''):
    rows.append([section,analysis,measure,value,n,events,lower,upper,p])

eligible=read('eligibility').query("cohort in ['BD','BV','TX']").set_index('cohort')
counts=read('selection_counts').groupby('cohort').n.sum()
screened=eligible.eligible.sum()
lost=eligible.RNA_followup_exclusions.sum()
missing=eligible.eligible-eligible.RNA_followup_exclusions-counts
assert missing.to_dict()=={'BD':0,'BV':0,'TX':2} and lost==1
add('3.3','Boston and TRACERx','No positive follow-up',lost,screened)
add('3.3','Boston and TRACERx','Missing count after follow-up exclusions',missing.sum(),screened)
add('3.3','Boston and TRACERx','Evaluable count',counts.sum(),screened)
baseline=read('baseline').set_index('cohort')
triple=read('paired_markers').query("population=='IHC and both assays'").n.unique().item()
add('3.3','TRACERx RNA and Ki-67','Complete with count',triple,int(baseline.loc['TX','ki67']))
flow=read('tcga_flow').set_index('group').n
add('3.6','TCGA RNA and hotspot count','Unspecified substage',flow['Hotspot count']-flow['Known substage'],flow['Hotspot count'])
add('3.6','TCGA with known substage','Excluded for outcome',flow['Known substage']-flow['Recurrence analysis'],flow['Known substage'])
for key in ['death_2','second_2','loss_2','risk_2']:
    add('3.1','Surgical series at two years',key,int(baseline.loc['RNA',key]),baseline.loc['RNA','n'])
for r in read('rna_groups').sort_values('rep_hi').itertuples():
    add('3.2','Above median' if r.rep_hi else 'At or below median','High-grade tumours',r.high_grade,r.n)
for r in read('profile_support').itertuples():
    for key in ['informative','in_risk_sets','median_comparators']:
        add('2.3','All' if r.n==345 else 'Paired',key,getattr(r,key),r.n,r.events)
clock=read('continuous_time').query("grade=='Rebuilt' and year==2").iloc[0]
add('3.2','Instantaneous estimate at year 2','HR',clock.HR,clock.n,clock.events,clock.lower,clock.upper)
for r in read('intermarker').itertuples():
    add('3.5',r.first+' vs '+r.second,'Spearman rho',r.rho,222)
for r in read('staging').itertuples():
    add('2.1',r.population,'HR',r.HR,r.n,r.events,r.lower,r.upper)
for r in read('competing').itertuples():
    add('2.3','Second primary '+('censored' if r.censor_second else 'competing'),
        'Subdistribution HR',r.sHR,r.n,r.events,r.lower,r.upper)
r=read('clinical').query("model=='point_interaction'").iloc[0]
add('2.3','RNA by pathology score','Ratio of HRs',r.HR,r.n,r.events,r.lower,r.upper,r.p)
for r in read('profile_estimates').query("grade=='Rebuilt' and years==2 and adjustment=='Profile' and population.str.startswith('Omit')",engine='python').itertuples():
    add('3.2 sensitivity',r.population,'HR',r.HR,r.n,r.events,r.lower,r.upper)
between=read('between_studies').query("grade=='Rebuilt' and adjustment=='Profile' and term=='replication'")
q=between.query("sample=='All' and model=='Separate'").iloc[0]
b=between.query("sample=='Paired' and model=='Joint'").iloc[0]
add('3.2','Three studies','Cochran Q',q.Q,p=q.p)
add('3.3','TRACERx vs Boston adjusted for count','RNA HR ratio',b.ratio,lower=b.lower,upper=b.upper)
r=read('japan_reference').iloc[0]
add('2.7','GSE31210 with stage I-II SD','HR',r.HR,r.n,r.events,r.lower,r.upper)
for r in read('array_composite').itertuples():
    add('2.7',r.population+' relapse or death','HR',r.HR,r.n,r.events,r.lower,r.upper)
r=read('composite_summary').query("method=='random_DL'").iloc[0]
add('2.7','Random effects, relapse or death','HR',r.HR,r.n,r.events,r.lower,r.upper)
add('2.7','Random effects, relapse or death','I-squared (%)',r.I2*100,r.n,r.events)
for r in read('protein').query("population=='all' and readout.str.endswith('_exclude_replication')",engine='python').itertuples():
    add('Fig. S4',r.readout,'Spearman rho',r.rho,r.n,'',r.lower,r.upper)
r=read('tcga_refit_c').query("sample=='Sites excluded' and measure=='both minus count'").iloc[0]
add('2.6','TCGA excluding two site codes','Change in C',r.estimate,r.n,r.events,r.lower,r.upper)
for r in read('tcga_robust_c').query("n==188 and model in ['count','both']").itertuples():
    add('2.6','TCGA substage and count'+(' plus RNA' if r.model=='both' else ''),'Uno C',r.Uno,r.n,r.events)
df=pd.DataFrame(rows,columns=['Section','Analysis','Measure','Estimate','N','Events','Lower95','Upper95','P'])
assert df.Estimate.map(np.isfinite).all() and not df.duplicated(['Section','Analysis','Measure']).any()
assert (df.Section=='3.5').sum()==10 and (df.Section=='3.2 sensitivity').sum()==3
df.to_csv(tab.parent/'Additional_estimates.tsv',sep='\t',index=False,float_format='%.10g')
