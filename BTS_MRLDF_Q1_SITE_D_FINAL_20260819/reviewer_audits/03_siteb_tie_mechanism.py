#!/usr/bin/env python3
from pathlib import Path
import numpy as np, pandas as pd
ROOT=Path(__file__).resolve().parents[1]; OUT=Path(__file__).resolve().parent
p=ROOT/'results'/'raw200_architecture_controlled_all.csv'; d=pd.read_csv(p)
MR='mrldf_l2'; bases=[x for x in sorted(d.sector_estimator.unique()) if x!=MR]
rows=[]; trials=[]
mr=d[d.sector_estimator==MR].set_index('global_index')
for b in bases:
    z=d[d.sector_estimator==b].set_index('global_index').loc[mr.index]
    dist=np.hypot(z.x_m-mr.x_m,z.y_m-mr.y_m)
    diff=z.gt_error_m-mr.gt_error_m
    tie=dist<=1e-6
    rows.append(dict(baseline=b,n_trials=len(dist),exact_coordinate_ties=int(tie.sum()),coordinate_disagreements=int((~tie).sum()),tie_fraction=float(tie.mean()),overall_mean_gain_m=float(diff.mean()),mean_gain_on_tied_trials_m=float(diff[tie].mean() if tie.any() else np.nan),mean_gain_on_disagreement_trials_m=float(diff[~tie].mean() if (~tie).any() else np.nan),fraction_total_gain_from_disagreements=float(diff[~tie].sum()/diff.sum() if abs(diff.sum())>1e-12 else np.nan)))
    for gi in mr.index[~tie]:
        trials.append(dict(global_index=int(gi),baseline=b,kind=mr.loc[gi,'kind'],severity=mr.loc[gi,'severity'],rep=int(mr.loc[gi,'rep']),mr_error_m=mr.loc[gi,'gt_error_m'],baseline_error_m=z.loc[gi,'gt_error_m'],gain_m=diff.loc[gi],mr_coarse_grid=int(mr.loc[gi,'coarse_grid_index']),baseline_coarse_grid=int(z.loc[gi,'coarse_grid_index']),mr_boundary_hits=int(mr.loc[gi,'coarse_boundary_hits']),baseline_boundary_hits=int(z.loc[gi,'coarse_boundary_hits'])))
pd.DataFrame(rows).to_csv(OUT/'siteb_tie_mechanism_summary.csv',index=False)
pd.DataFrame(trials).to_csv(OUT/'siteb_tie_disagreement_trials.csv',index=False)
# Union of disagreement trials and morphology summary
u=pd.DataFrame(trials).drop_duplicates('global_index')
u.to_csv(OUT/'siteb_tie_disagreement_union.csv',index=False)
if len(u): u.groupby(['kind','severity']).size().reset_index(name='n_union_disagreements').to_csv(OUT/'siteb_tie_disagreement_by_condition.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False)); print('\nUnion disagreement trials:', sorted(u.global_index.unique().tolist()))
