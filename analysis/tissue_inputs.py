"""Patient-level lineage fractions and equal-depth sampling of tumour pseudobulks."""
import os
from pathlib import Path
import numpy as np
import pandas as pd

inputs=Path(os.environ['STUDY_INPUTS'])
root=Path(os.environ['RUN_WORK'])
tab=Path(os.environ['RUN_TABLES'])
# The UMI capture shares use all donors as denominators; absent compartments count as zero.
out=[]
for dataset in ['KR','Kim']:
    m=pd.read_table(inputs/(dataset+'.tsv'))
    assert not m.duplicated(['donor_code','lineage']).any()
    for donor,g in m.groupby('donor_code'):
        epi=g[g.lineage=='Epithelial']
        out.append(dict(dataset=dataset,donor=donor,n=g.n_cells.sum(),epi_cells=epi.n_cells.sum()/g.n_cells.sum(),
                        epi_umi=epi.total_UMI.sum()/g.total_UMI.sum(),epi_rep=epi.rep_UMI.sum()/g.rep_UMI.sum(),
                        total_rep=g.rep_UMI.sum(),total_umi=g.total_UMI.sum()))
out=pd.DataFrame(out)
out.to_csv(root/'single_donor.tsv',sep='\t',index=False)
summary=out.groupby('dataset').agg(donors=('donor','nunique'),cells=('n','sum'),epi_cells=('epi_cells','median'),
        epi_total=('epi_umi','median'),epi_rep=('epi_rep','median'),q25=('epi_rep',lambda a:a.quantile(.25)),
        q75=('epi_rep',lambda a:a.quantile(.75)))
summary.to_csv(tab/'single_summary.tsv',sep='\t')
# Draw molecules without replacement within each tumour for a depth sensitivity check.
y=pd.read_table(inputs/'visium_meta.tsv')
counts=pd.read_table(inputs/'visium_counts.tsv.gz',index_col=0)
assert list(counts.columns)==list(y.profile)
pseudobulk=counts.to_numpy()
rng=np.random.default_rng(55931)
tum=pseudobulk[:,y.region.eq('Tumour')].T.astype('int64')
assert tum.shape[0]==12
depth=int(tum.sum(axis=1).min())
for b in range(1,6):
    with open(root/f'draw{b}.bin','wb') as outbin:
        for _ in range(20):
            for sample in tum:
                a=rng.multivariate_hypergeometric(sample,depth,method='marginals')
                assert a.sum()==depth and np.all(a<=sample)
                a.astype('<i4').tofile(outbin)
