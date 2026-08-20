#!/usr/bin/env python3
"""Paired stratified uncertainty for mean-error and Retention@50 differences.
Resampling is within each of the 20 morphology x severity strata, preserving pairing.
Intervals quantify Monte-Carlo uncertainty on Site B, not cross-site generalization.
"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT=Path(__file__).resolve().parent.parent; R=ROOT/'results'; RNG=np.random.default_rng(20260817); B=10000
mr=pd.read_csv(R/'mrldf_l2_primary200_all.csv')[['global_index','kind','severity','rep','gt_error_m','retain50']].rename(columns={'gt_error_m':'mr_error','retain50':'mr_ret'})
direct=pd.read_csv(R/'paired_multistart200_all_methods_raw_all.csv')
direct=direct[direct.method.str.startswith('MultiStart20')].copy(); direct['ret']=(direct.gt_error_m<=50).astype(float)
arch=pd.read_csv(R/'raw200_architecture_controlled_all.csv').copy()

def strat_boot(base,name_col,err_col,ret_col,label):
    out=[]
    for name,g in base.groupby(name_col):
        z=mr.merge(g[['global_index',err_col,ret_col]],on='global_index',how='inner')
        # baseline-minus-MR for error; MR-minus-baseline for retention.
        de=z[err_col].to_numpy()-z.mr_error.to_numpy(); dr=z.mr_ret.to_numpy()-z[ret_col].to_numpy()
        vals_e=[]; vals_r=[]
        groups=[idx.to_numpy() for _,idx in z.groupby(['kind','severity']).groups.items()]
        for _ in range(B):
            picks=np.concatenate([RNG.choice(ix,size=len(ix),replace=True) for ix in groups])
            vals_e.append(float(de[picks].mean())); vals_r.append(float(dr[picks].mean()))
        vals_e=np.asarray(vals_e); vals_r=np.asarray(vals_r)
        out.append(dict(comparison=f'MR-LDF-l2 vs {name}',audit=label,n_pairs=len(z),
                        mean_error_reduction_m=float(de.mean()),mean_error_reduction_ci95_low=float(np.quantile(vals_e,.025)),mean_error_reduction_ci95_high=float(np.quantile(vals_e,.975)),
                        retention_gain_pp=float(100*dr.mean()),retention_gain_ci95_low_pp=float(100*np.quantile(vals_r,.025)),retention_gain_ci95_high_pp=float(100*np.quantile(vals_r,.975)),
                        mr_wins_error_trials=int(np.sum(z.mr_error.to_numpy()<z[err_col].to_numpy())),ties_error_trials=int(np.sum(np.isclose(z.mr_error.to_numpy(),z[err_col].to_numpy())))))
    return pd.DataFrame(out)

a=strat_boot(direct,'method','gt_error_m','ret','direct_multistart_raw200')
b=strat_boot(arch[arch.sector_estimator!='mrldf_l2'],'sector_estimator','gt_error_m','retain50','equal_information_SEB_raw200')
out=pd.concat([a,b],ignore_index=True); out.to_csv(R/'paired_error_retention_statistics.csv',index=False)

# Condition-wise wins based on mean error and Ret@50.
rows=[]
for label,base,namecol,errcol,retcol in [('direct_multistart_raw200',direct,'method','gt_error_m','ret'),('equal_information_SEB_raw200',arch[arch.sector_estimator!='mrldf_l2'],'sector_estimator','gt_error_m','retain50')]:
    mrc=mr.groupby(['kind','severity']).agg(mr_mean=('mr_error','mean'),mr_ret=('mr_ret','mean')).reset_index()
    for name,g in base.groupby(namecol):
        bc=g.groupby(['kind','severity']).agg(base_mean=(errcol,'mean'),base_ret=(retcol,'mean')).reset_index(); z=mrc.merge(bc,on=['kind','severity'])
        rows.append(dict(audit=label,baseline=name,conditions=len(z),mr_lower_mean_error=int((z.mr_mean<z.base_mean).sum()),mean_error_ties=int(np.isclose(z.mr_mean,z.base_mean).sum()),mr_higher_retention=int((z.mr_ret>z.base_ret).sum()),retention_ties=int(np.isclose(z.mr_ret,z.base_ret).sum())))
pd.DataFrame(rows).to_csv(R/'conditionwise_wins.csv',index=False)
print(out.to_string(index=False)); print('\nCONDITION WINS\n',pd.DataFrame(rows).to_string(index=False))
