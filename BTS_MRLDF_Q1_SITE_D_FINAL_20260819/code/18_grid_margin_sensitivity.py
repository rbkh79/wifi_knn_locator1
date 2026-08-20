#!/usr/bin/env python3
"""One-factor candidate-grid sensitivity using existing Site-B data only.

For each grid configuration the SEB/MR-LDF-l2 pipeline is rebuilt without BTS GT.
We report clean error and a fixed 20-condition stress panel (rep=0 for each of the
5 morphologies x 4 severities). No parameter is selected using GT.
"""
from pathlib import Path
import sys, numpy as np, pandas as pd
from importlib.machinery import SourceFileLoader
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; sys.path.insert(0,str(HERE))
import ultra_v52 as uv
from seb_dsl_v2 import SEBDSLv2,prepare_raw
prod=SourceFileLoader('prod',str(HERE/'run_seb_mrldf_primary200.py')).load_module()

D=prepare_raw(pd.read_csv(ROOT/'data'/'local_raw_valid_audit.csv')); GT=prod.GT; SIG0=D.signal.to_numpy(float)
CONFIGS=[('step50_margin50',50.,50.),('step75_margin50',75.,50.),('step100_margin50',100.,50.),('step75_margin25',75.,25.),('step75_margin75',75.,75.),('step37p5_margin50',37.5,50.)]

def build(step,margin):
    H=SEBDSLv2(D)
    xs=np.arange(D.x_m.min()-margin,D.x_m.max()+margin+1e-9,step); ys=np.arange(D.y_m.min()-margin,D.y_m.max()+margin+1e-9,step)
    H.engine.grid=np.array([(x,y) for y in ys for x in xs],float); H._geometry_gate(); return H

import argparse
ap=argparse.ArgumentParser(); ap.add_argument('--config-index',type=int,default=None); a=ap.parse_args()
rows=[]
configs=CONFIGS if a.config_index is None else [CONFIGS[a.config_index]]
for name,step,margin in configs:
    H=build(step,margin)
    q,gi,B,M,a2,a3=prod.localize(H,SIG0,'l2',.001); clean_err=float(np.linalg.norm(q-GT))
    rows.append(dict(config=name,grid_step_m=step,search_margin_m=margin,condition='clean',kind='clean',severity=0,rep=-1,n_grid=len(H.engine.grid),n_admissible=len(H.admissible_ids),gt_error_m=clean_err,retain50=float(clean_err<=50),coarse_grid_index=gi))
    for k in prod.KINDS:
        for l in prod.LEVELS:
            r=0; seed=prod.seed_for(k,l,r); sig=prod.corrupt(SIG0,D,k,l,np.random.default_rng(seed)); q,gi,B,M,a2,a3=prod.localize(H,sig,'l2',.001); err=float(np.linalg.norm(q-GT))
            rows.append(dict(config=name,grid_step_m=step,search_margin_m=margin,condition=f'{k}_{l}',kind=k,severity=l,rep=r,n_grid=len(H.engine.grid),n_admissible=len(H.admissible_ids),gt_error_m=err,retain50=float(err<=50),coarse_grid_index=gi))

df=pd.DataFrame(rows); suffix='' if a.config_index is None else f'_{a.config_index}'; df.to_csv(ROOT/'results'/f'grid_margin_sensitivity_trials{suffix}.csv',index=False)
stress=df[df.kind!='clean'].groupby(['config','grid_step_m','search_margin_m']).agg(stress_trials=('gt_error_m','size'),mean_error_m=('gt_error_m','mean'),median_error_m=('gt_error_m','median'),p90_error_m=('gt_error_m',lambda s:np.quantile(s,.9)),retain50=('retain50','mean'),n_grid=('n_grid','first'),n_admissible=('n_admissible','first')).reset_index()
cl=df[df.kind=='clean'][['config','grid_step_m','search_margin_m','gt_error_m','n_grid','n_admissible']].rename(columns={'gt_error_m':'clean_error_m'})
out=cl.merge(stress,on=['config','grid_step_m','search_margin_m','n_grid','n_admissible']); out.to_csv(ROOT/'results'/f'grid_margin_sensitivity_summary{suffix}.csv',index=False)
print(out.to_string(index=False))
