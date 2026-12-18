"""Stop on missing deliverables, broken links between analyses, or changed study denominators."""
import os
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

tab=Path(os.environ['RUN_TABLES'])
out=tab.parent
def read(name):
    return pd.read_table(tab/(name+'.tsv'))

assert set(p.name for p in Path(os.environ['RUN_FIGURES']).glob('*.pdf'))=={f'Fig{i}.pdf' for i in [1,2,3,4,5,'S1','S2','S3','S4']}
with ZipFile(out/'Supplementary_tables.xlsx') as wb:
    assert wb.testzip() is None
    assert len([s for s in wb.namelist() if s.startswith('xl/worksheets/sheet') and s.endswith('.xml')])==5
assert all((out/f'Table{i}.tsv').stat().st_size>200 for i in (1,2))
assert read('eligibility').included.sum()==345 and read('array_flow').analysed.sum()==355
s=read('profile_estimates').query("population=='Pooled' and years==2 and adjustment=='Profile'")
for label,n,events,recorded,rebuilt in [('All',345,37,34,35),('Paired',222,27,25,26)]:
    a=s[s['sample']==label]
    assert (a.n==n).all() and (a.events==events).all()
    assert set(a.grade)=={'Recorded','Rebuilt'}
    assert a.informative.eq(a.grade.map({'Recorded':recorded,'Rebuilt':rebuilt})).all()
m=read('heldout')
assert np.allclose(m.with_count-m.without_count,m.contrast)
assert read('heldout_intervals').query("test=='Pooled'").valid.eq(948).all()
assert read('known_stage').valid.eq(1000).all()
assert read('tcga_flow').n.tolist()==[276,251,246,188]
assert read('regional').regions.item()==156 and read('matched_proteins').genes.item()==34
assert read('single_summary').donors.sum()==27
assert read('spatial_depth').draws.eq(100).all()
g=read('boston_audit')
assert g.n.sum()==232 and g.RNA.sum()==148 and g.upgraded_RNA.sum()==36
assert g.loc[g.grade<3,'above20'].sum()==42 and g.loc[g.grade<3,'at20'].sum()==12
assert read('all_counts').query("population=='All'").events.eq(37).all()
assert read('all_counts').query("population=='No_RNA'").n.eq(108).all()
assert read('sampling_discordance').multiregion.sum()==58
q=read('panel_association')
assert len(q)==64 and q.n.eq(222).all() and q.term.nunique()==8
z=read('panel_performance').query("test=='Pooled'")
assert z.pairs.eq(1907).all() and z[['C','AUC','Brier','expected','observed']].apply(lambda x:x.between(0,1)).all().all()
assert len(z)==54
h=m.query("test=='Pooled' and grade=='Rebuilt'").iloc[0]
c=z.pivot(index='baseline',columns='marker',values='C')
assert np.allclose(c.loc[['Points','Count'],['base','replication']],[ [h.pathology,h.replication],[h.mitoses,h.joint] ])
u=read('panel_intervals').query("test=='Pooled'").pivot(index='baseline',columns='marker',values='delta')
assert np.allclose(u.loc['Count']-u.loc['Points'],u.loc['Count-Points'])
assert np.allclose(u.loc['Count']-u.loc['Stage'],u.loc['Count-Stage'])
assert np.allclose(u.loc['IndividualCount']-u.loc['Individual'],u.loc['IndividualCount-Individual'])
for base,which in [('Count','with_count'),('Count-Points','contrast')]:
    a=read('panel_intervals').query("test=='Pooled' and marker=='replication' and baseline==@base").iloc[0]
    b=read('heldout_intervals').query("test=='Pooled' and grade=='Rebuilt' and comparison==@which").iloc[0]
    assert np.allclose([a.delta,a.lower,a.upper],[b.estimate,b.lower,b.upper])

# Confirm the patient groups and the two different clinical baselines used on the plates.
d=read('paired_discordance').query("study=='Combined'").sort_values(['rep_hi','above'])
assert d.patients.tolist()==[90,22,31,79] and d.events.tolist()==[6,4,2,15]
assert np.allclose(d.incidence,[.068,.182,.067,.195],atol=.0005)
s=read('sampling_discordance').query("group!='Missing'")
assert s.multiregion.sum()==57 and s.crossing.sum()==16
g=read('common_baselines').query("baseline=='stage_ib' and marker=='replication'")
for test,source in [('Pooled','Source studies'),('TCGA','Documented')]:
    r=g.loc[g.test==test].iloc[0]
    u=read('stage_gains').query("sample==@source").set_index('measure')
    assert np.allclose([r.delta_RNA,r.delta_RNA_after_count],u.loc[['RNA minus substage','both minus count'],'estimate'])

# Trace the complete-case analyses and the sensitivity estimates to their source models.
extra=pd.read_table(out/'Additional_estimates.tsv').set_index(['Analysis','Measure'])
flow=extra.loc['Boston and TRACERx']
assert flow.N.eq(333).all() and flow.Estimate.sum()==333
assert flow.loc['Evaluable count','Estimate']==330
assert extra.loc[('TRACERx RNA and Ki-67','Complete with count'),['Estimate','N']].tolist()==[65,66]
assert extra.loc[('TCGA RNA and hotspot count','Unspecified substage'),'Estimate']==5
a=read('between_studies').query("grade=='Rebuilt' and adjustment=='Profile' and term=='replication'")
assert a.query("sample=='All' and model=='Separate'").df.item()==2
by_study=read('profile_estimates').query(
    "sample=='Paired' and grade=='Rebuilt' and adjustment=='Profile' and years==2 and model=='Joint' and term=='replication'").set_index('population')
assert np.isclose(by_study.loc['TRACERx','HR']/by_study.loc['Boston','HR'],
                  a.query("sample=='Paired' and model=='Joint'").ratio.item())
assert read('competing').query('censor_second==0').other.item()==10
assert read('panel_intervals').query("test=='Pooled' and marker=='replication' and baseline=='IndividualCount-Individual'").valid.item()==604
sites=read('tcga_refit_c').query("sample=='Sites excluded' and measure=='both minus count'").iloc[0]
assert (sites.n,sites.events,sites.usable)==(169,31,2000)
