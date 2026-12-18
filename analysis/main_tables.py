"""Journal tables as editable tab-separated text."""
import csv
import os
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import numpy as np
import pandas as pd

tab=Path(os.environ["RUN_TABLES"])

def T(name):
    return pd.read_table(tab/(name+'.tsv'))

def first_table():
    b=T('baseline').set_index('cohort')
    flow=T('age_groups').set_index('cohort')
    followup=T('curves').query("year==0 and panel in ['RNA','series']").fillna({'cohort':'RNA'}).set_index('cohort').median_followup_years
    order=['RNA','BD','BV','NYU','TX']
    for k in ['age_under60','age_60_69','age_70plus']:
        b.loc[flow.index,k]=flow[k]
        b.loc['RNA',k]=flow[k].sum()
    def rnd(x):
        return str(Decimal(str(x)).quantize(Decimal('0.1'),rounding=ROUND_HALF_UP))
    def get(k,key):
        r=b.loc[k]
        if key=='size':return f'{rnd(r["size"])} ({rnd(r.size_l)}–{rnd(r.size_h)})'
        if key=='follow':return f'{followup.loc[k]:.1f}'
        if key in ['mitotic','ki67'] and k=='RNA':return str(int(r[key]))
        if key=='n':return str(int(r.n))
        if key in ['mitotic','ki67'] and r[key]==0:return '—'
        return f'{int(r[key])} ({int(np.floor(r[key]*100/r.n+.5))})'
    rows=[['Characteristic','All series','Boston D','Boston V','NYU','TRACERx']]
    for key,label in [('n','Patients'),('group','Clinical features'),('age_under60','Age <60 years'),('age_60_69','Age 60–69 years'),
         ('age_70plus','Age ≥70 years'),('female','Female'),('size','Tumour size, cm'),
         ('IA','Stage IA'),('IB','Stage IB'),('unspec','Substage unspecified'),
         ('group','Histological findings and pathology score'),('high','High-grade growth ≥20%'),('stas','STAS'),('vpi','Visceral pleural invasion'),
         ('lvi','Lymphovascular invasion'),('low','Pathology score 0'),('mid','Pathology score 1–2'),
         ('upper','Pathology score 3–5'),('group','Additional measurements'),('mitotic','Manual count available'),('ki67','Ki-67 staining available'),
         ('group','Follow-up and recurrence'),('follow','Median follow-up, years'),('early','Recurrence by 2 years'),('five','Recurrence by 5 years'),('risk_2','At risk at 2 years'),('risk_5','At risk at 5 years')]:
        rows.append([label]+(['']*len(order) if key=='group' else [get(k,key) for k in order]))
    return rows

def second_table():
    d=T('profile_estimates').query("adjustment=='Profile' and population=='Pooled'")
    rows=[['Comparison','Two-year HR (95% CI)','P','Five-year HR (95% CI)','P']]
    groups=[]
    def heading(t):
        groups.append(len(rows))
        rows.append([t]+['']*4)
    def estimate(desc,q):
        line=[desc]
        for y in [2,5]:
            r,=list(q[q.years==y].itertuples())
            line.extend([f'{r.HR:.2f} ({r.lower:.2f}–{r.upper:.2f})',f'{r.p:.3f}' if r.p>=.001 else '<0.001'])
        rows.append(line)
    def section(label,sample):
        z=d[(d['sample']==sample)&(d.grade=='Rebuilt')&(d.term=='replication')&(d.model=='Separate')].set_index('years')
        def counts(y):
            return f'{z.at[y,"informative"]}/{z.at[y,"events"]}'
        heading(f'{label} (n = {z.at[2,"n"]})    Informative / total recurrences at 2 and 5 years    {counts(2)} and {counts(5)}')
    section('A. RNA','All')
    estimate('DNA replication RNA',d[(d['sample']=='All') & (d.grade=='Rebuilt')])
    section('B. Paired RNA and count','Paired')
    for term,name,other in [('replication','RNA','count'),('mitotic','Count','RNA')]:
        for md,append in [('Separate',' alone'),('Joint',' adjusted for '+other)]:
            estimate(name+append,d[(d['sample']=='Paired') & (d.grade=='Rebuilt') & (d.model==md) & (d.term==term)])
    return rows,groups

for i,rows in enumerate((first_table(),second_table()[0]),1):
    with (tab.parent/f'Table{i}.tsv').open('w',newline='') as out:
        csv.writer(out,delimiter='\t',lineterminator='\n').writerows(rows)
