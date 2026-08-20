#!/usr/bin/env python3
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]; R=ROOT/'results'
files=sorted(R.glob('paired_multistart200_raw_chunk_*.csv'))
df=pd.concat([pd.read_csv(f) for f in files],ignore_index=True).sort_values(['global_index','method']).reset_index(drop=True)
df.to_csv(R/'paired_multistart200_raw_all.csv',index=False)

def q90(x): return float(np.quantile(np.asarray(x,float),.9))
overall=(df.groupby('method').agg(runs=('gt_error_m','size'),median=('gt_error_m','median'),mean=('gt_error_m','mean'),p90=('gt_error_m',q90),retain25=('gt_error_m',lambda x:np.mean(np.asarray(x)<=25)),retain50=('gt_error_m',lambda x:np.mean(np.asarray(x)<=50)),retain100=('gt_error_m',lambda x:np.mean(np.asarray(x)<=100)),mean_runtime_s=('runtime_s','mean')).reset_index())
overall.to_csv(R/'paired_multistart200_raw_overall.csv',index=False)
by=(df.groupby(['kind','severity','method']).agg(runs=('gt_error_m','size'),median=('gt_error_m','median'),mean=('gt_error_m','mean'),p90=('gt_error_m',q90),retain50=('gt_error_m',lambda x:np.mean(np.asarray(x)<=50))).reset_index())
by.to_csv(R/'paired_multistart200_raw_by_condition.csv',index=False)
p=df.pivot_table(index=['global_index','kind','severity','rep','seed'],columns='method',values='gt_error_m').reset_index(); p['L2_minus_SEB_m']=p['MultiStart20-L2']-p['SEB-DSL-v2']; p.to_csv(R/'paired_multistart200_raw_paired.csv',index=False)
# Vectorized stratified paired bootstrap (20 strata, 10 paired reps each)
rng=np.random.default_rng(20260816); arrays=[g.L2_minus_SEB_m.to_numpy(float) for _,g in p.groupby(['kind','severity'])];B=20000
boot_strata=[]
for a in arrays:
    inds=rng.integers(0,len(a),size=(B,len(a))); boot_strata.append(a[inds].mean(axis=1))
boot=np.mean(np.column_stack(boot_strata),axis=1); point=float(p.L2_minus_SEB_m.mean());ci=np.quantile(boot,[.025,.975])
stat=pd.DataFrame([dict(metric='paired_mean_error_reduction_L2_minus_SEB_m',estimate=point,ci95_low=float(ci[0]),ci95_high=float(ci[1]),prob_positive=float(np.mean(boot>0)),n_pairs=len(p),bootstrap_reps=B)])
stat.to_csv(R/'paired_multistart200_raw_stratified_bootstrap.csv',index=False)
old=pd.read_csv(R/'basin_ablation_200_all_runs.csv');x=old.loc[old.method=='median_propagation','posthoc_gt_error_m'].to_numpy(float);vals,counts=np.unique(np.round(x,9),return_counts=True);mi=int(np.argmax(counts));q=float(np.quantile(x,.9))
verify=pd.DataFrame([dict(n=len(x),median_m=float(np.median(x)),mean_m=float(np.mean(x)),p90_m=q,mode_error_m=float(vals[mi]),mode_count=int(counts[mi]),mode_fraction=float(counts[mi]/len(x)),n_above_p90=int(np.sum(x>q)))])
verify.to_csv(R/'p90_verification_primary200.csv',index=False)
print('\nOVERALL\n'+overall.to_string(index=False));print('\nBOOTSTRAP\n'+stat.to_string(index=False));print('\nP90 VERIFY\n'+verify.to_string(index=False))
