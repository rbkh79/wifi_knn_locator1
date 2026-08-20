#!/usr/bin/env python3
"""Mechanism audit for the 40 raw-row spatial-block NLOS trials.

The analysis is descriptive and GT-free up to the final error column. It reconstructs
the deterministic corrupted-row masks and measures how much of the differential
pair/geometry information is touched by each coherent block. Geometry leverage is
computed at the clean saved SEB/MR-LDF coordinate, not at BTS GT.
"""
from pathlib import Path
import sys, numpy as np, pandas as pd
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; sys.path.insert(0,str(HERE))
import ultra_v52 as uv
from seb_dsl_v2 import SEBDSLv2,prepare_raw
from importlib.machinery import SourceFileLoader
mod=SourceFileLoader('fair',str(HERE/'16_raw200_architecture_controlled_fairness.py')).load_module()

D=prepare_raw(pd.read_csv(ROOT/'data'/'local_raw_valid_audit.csv')); H=SEBDSLv2(D); sig0=H.signal0.copy()
res=pd.read_csv(ROOT/'results'/'raw200_architecture_controlled_all.csv')
mr=res[(res.sector_estimator=='mrldf_l2')&(res.kind=='spatial_nlos')].copy()
clean=pd.read_csv(ROOT/'results'/'raw200_architecture_controlled_clean.csv')
qclean=clean.loc[clean.sector_estimator=='mrldf_l2',['x_m','y_m']].iloc[0].to_numpy(float)
clean_gi=int(clean.loc[clean.sector_estimator=='mrldf_l2','coarse_grid_index'].iloc[0])

# Full near-pair graph under the selected 60-m protocol.
old=uv.R; uv.R=H.radius_m
P=uv.make_pairs(D,np.arange(len(D)),'pool')
uv.R=old
ia=P.ia.to_numpy(int); ib=P.ib.to_numpy(int)
p2=P[['x2','y2']].to_numpy(float); p3=P[['x3','y3']].to_numpy(float)
b=qclean; v2=b-p2; v3=b-p3; d2=np.maximum(np.sum(v2*v2,axis=1),1.); d3=np.maximum(np.sum(v3*v3,axis=1),1.)
J=-(10/np.log(10))*(v2/d2[:,None]-v3/d3[:,None]); lev_pair=np.sum(J*J,axis=1)
row_pair_count=np.zeros(len(D),float); row_lev=np.zeros(len(D),float)
for k,(a,c) in enumerate(zip(ia,ib)):
    row_pair_count[a]+=1; row_pair_count[c]+=1; row_lev[a]+=lev_pair[k]; row_lev[c]+=lev_pair[k]
lev_total=max(row_lev.sum(),1e-12); pair_total=len(P)
lev_thr=np.quantile(row_lev[row_lev>0],.8) if np.any(row_lev>0) else 0

rows=[]
for _,z in mr.sort_values(['severity','rep']).iterrows():
    seed=int(z.seed); level=float(z.severity); rng=np.random.default_rng(seed)
    _,q=mod.corrupt(sig0,D,'spatial_nlos',level,rng,return_idx=True); mask=np.zeros(len(D),bool); mask[q]=True
    touched=mask[ia]|mask[ib]
    s2=int(np.sum(D.iloc[q].sector_family.to_numpy()==2)); s3=int(np.sum(D.iloc[q].sector_family.to_numpy()==3))
    rows.append(dict(severity=level,rep=int(z.rep),seed=seed,n_corrupted=len(q),
                     center_x_m=float(D.iloc[q].x_m.mean()),center_y_m=float(D.iloc[q].y_m.mean()),
                     sector2_corrupted=s2,sector3_corrupted=s3,
                     pair_touch_fraction=float(touched.mean()),
                     geometry_leverage_share=float(row_lev[q].sum()/lev_total),
                     high_leverage_rows_corrupted=int(np.sum(row_lev[q]>=lev_thr)),
                     mean_pair_count_corrupted=float(row_pair_count[q].mean()),
                     coarse_grid_index=int(z.coarse_grid_index),basin_switched=int(z.coarse_grid_index!=clean_gi),
                     gt_error_m=float(z.gt_error_m),failure50=int(z.gt_error_m>50)))
out=pd.DataFrame(rows); out.to_csv(ROOT/'results'/'spatial_block_failure_trials.csv',index=False)

summary=out.groupby('severity').agg(trials=('rep','size'),failures50=('failure50','sum'),mean_error_m=('gt_error_m','mean'),median_error_m=('gt_error_m','median'),
    mean_pair_touch_fraction=('pair_touch_fraction','mean'),mean_geometry_leverage_share=('geometry_leverage_share','mean'),mean_high_leverage_rows=('high_leverage_rows_corrupted','mean'),basin_switch_rate=('basin_switched','mean')).reset_index()
summary.to_csv(ROOT/'results'/'spatial_block_failure_by_severity.csv',index=False)
comp=out.groupby('failure50').agg(trials=('rep','size'),mean_error_m=('gt_error_m','mean'),mean_pair_touch_fraction=('pair_touch_fraction','mean'),mean_geometry_leverage_share=('geometry_leverage_share','mean'),median_geometry_leverage_share=('geometry_leverage_share','median'),mean_high_leverage_rows=('high_leverage_rows_corrupted','mean'),basin_switch_rate=('basin_switched','mean')).reset_index()
comp.to_csv(ROOT/'results'/'spatial_block_failure_success_vs_failure.csv',index=False)
# Rank worst trials for transparent inspection.
out.sort_values('gt_error_m',ascending=False).head(12).to_csv(ROOT/'results'/'spatial_block_worst_trials.csv',index=False)
print('BY SEVERITY\n',summary.to_string(index=False))
print('\nSUCCESS VS FAILURE\n',comp.to_string(index=False))
print('\nWORST\n',out.sort_values('gt_error_m',ascending=False).head(12).to_string(index=False))
