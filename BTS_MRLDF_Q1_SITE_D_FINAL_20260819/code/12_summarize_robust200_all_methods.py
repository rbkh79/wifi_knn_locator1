#!/usr/bin/env python3
from pathlib import Path
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[1]
rob=pd.read_csv(ROOT/'results'/'paired_multistart200_robust_raw_all.csv')
base=pd.read_csv(ROOT/'results'/'paired_multistart200_raw_all.csv')
allr=pd.concat([base,rob],ignore_index=True);allr.to_csv(ROOT/'results'/'paired_multistart200_all_methods_raw_all.csv',index=False)
def summ(g):
 e=g.gt_error_m.to_numpy(float)
 return pd.Series(dict(n=len(e),median_m=np.median(e),mean_m=e.mean(),p90_m=np.quantile(e,.9),retain25_pct=100*np.mean(e<=25),retain50_pct=100*np.mean(e<=50),retain100_pct=100*np.mean(e<=100),mean_runtime_s=g.runtime_s.mean(),median_runtime_s=g.runtime_s.median()))
order=['SEB-DSL-v2','MultiStart20-L2','MultiStart20-Huber','MultiStart20-SoftL1','MultiStart20-Cauchy','MultiStart20-SMR']
over=allr.groupby('method',sort=False).apply(summ,include_groups=False).reset_index();over['ord']=over.method.map({m:i for i,m in enumerate(order)});over=over.sort_values('ord').drop(columns='ord');over.to_csv(ROOT/'results'/'paired_multistart200_all_methods_raw_overall.csv',index=False)
by=allr.groupby(['kind','severity','method'],sort=False).apply(summ,include_groups=False).reset_index();by.to_csv(ROOT/'results'/'paired_multistart200_all_methods_raw_by_condition.csv',index=False)
sev=allr.groupby(['severity','method'],sort=False).apply(summ,include_groups=False).reset_index();sev.to_csv(ROOT/'results'/'paired_multistart200_all_methods_raw_by_severity.csv',index=False)
wide=allr.pivot_table(index=['global_index','kind','severity','rep','seed'],columns='method',values='gt_error_m').reset_index().sort_values(['kind','severity','rep']).reset_index(drop=True)
strata=[g.index.to_numpy() for _,g in wide.groupby(['kind','severity'],sort=True)];rng=np.random.default_rng(20260816);B=20000;rows=[]
for m in order[1:]:
 dif=(wide[m]-wide['SEB-DSL-v2']).to_numpy(float);acc=np.zeros(B,float)
 for ix in strata:
  picks=rng.integers(0,len(ix),size=(B,len(ix)));acc+=dif[ix][picks].sum(axis=1)
 acc/=len(dif)
 rows.append(dict(baseline=m,n_pairs=len(dif),baseline_minus_seb_mean_m=dif.mean(),paired_median_difference_m=np.median(dif),seb_lower_error_pct=100*np.mean(dif>0),ci95_low_m=np.quantile(acc,.025),ci95_high_m=np.quantile(acc,.975),bootstrap_positive_pct=100*np.mean(acc>0)))
pd.DataFrame(rows).to_csv(ROOT/'results'/'paired_multistart200_all_methods_stratified_bootstrap.csv',index=False)
print(over.to_string(index=False))
