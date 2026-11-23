"""Verify tumour-only correlations without modifying authoritative Source Data."""
from pathlib import Path
from itertools import permutations
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.stats import rankdata
ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'source_data';OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
lineages=pd.read_csv(SRC/'FigureS7A_patient_lineage_CD44_summary.csv')
assert 'tissue' in lineages
lineages=lineages[lineages.tissue.eq('Tumor')]
assert not lineages.duplicated(['dataset','patient_id','lineage']).any()
axis=pd.read_csv(SRC/'FigureS6A_internal_programme_patient_pairs.csv')
def bh(v):
 a=np.asarray(v,float);ix=np.argsort(a);out=np.empty(len(a))
 out[ix]=np.minimum(1,np.minimum.accumulate((a[ix]*len(a)/np.arange(1,len(a)+1))[::-1])[::-1]);return out
@lru_cache(maxsize=2)
def perm_indices(n): return np.array(list(permutations(range(n))),dtype=np.int16)
def exact_spearman(x,y):
 a=rankdata(np.asarray(x,float));b=rankdata(np.asarray(y,float))
 assert len(a)>=4 and np.ptp(a)>0 and np.ptp(b)>0
 a=(a-a.mean())/np.linalg.norm(a-a.mean());b=(b-b.mean())/np.linalg.norm(b-b.mean())
 rho=float(a@b);p=float(np.mean(np.abs((a[perm_indices(len(a))]*b).sum(axis=1))>=abs(rho)-1e-12))
 return rho,p
rows=[]
for co,d in lineages.groupby('dataset'):
 e=d[d.lineage.eq('Epithelial')].set_index('patient_id');m=d[d.lineage.eq('Macrophage')].set_index('patient_id')
 patients=sorted(set(e[e.n_cells>=5].index)&set(m[m.n_cells>=5].index))
 for metric in ('cd44_positive_fraction','cd44_mean_all'):
  rho,prob=exact_spearman(e.loc[patients,metric],m.loc[patients,metric])
  rows.append(dict(cohort=co,comparison='epithelial_vs_macrophage_'+metric,n_patients=len(patients),patients=';'.join(patients),spearman_rho=rho,exact_two_sided_permutation_p=prob))
 z=axis[axis.cohort.eq(co)].pivot(index='patient_id',columns='axis_group',values='programme_score');delta=z['Axis-high']-z['Axis-low']
 valid=sorted(set(patients)&set(delta.dropna().index));rho,prob=exact_spearman(e.loc[valid,'cd44_positive_fraction'],delta.loc[valid])
 rows.append(dict(cohort=co,comparison='epithelial_CD44_fraction_vs_macrophage_programme_difference',n_patients=len(valid),patients=';'.join(valid),spearman_rho=rho,exact_two_sided_permutation_p=prob))
out=pd.DataFrame(rows);out['BH_FDR']=out.groupby('cohort').exact_two_sided_permutation_p.transform(bh);out['multiplicity_adjusted']=True
reported=pd.read_csv(SRC/'FigureS7D_cross_compartment_patient_correlations.csv')
check=out.merge(reported,on=['cohort','comparison'],suffixes=('_recomputed','_reported'),validate='one_to_one');assert len(check)==6
for col in ('n_patients','spearman_rho','exact_two_sided_permutation_p','BH_FDR'):
 assert np.allclose(check[col+'_recomputed'],check[col+'_reported'],atol=1e-12),col
out.to_csv(OUT/'CD44_cross_compartment_recomputed.csv',index=False)
print('Verified all six tumour-only correlations, eligibility and BH adjustment.')
