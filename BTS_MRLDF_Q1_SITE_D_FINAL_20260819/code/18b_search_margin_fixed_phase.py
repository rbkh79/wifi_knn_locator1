#!/usr/bin/env python3
"""Search-margin sensitivity with a fixed grid phase.
Changing search extent must not silently translate the candidate lattice. The lattice
origin is fixed to the frozen 50-m-margin protocol; only its extent changes.
"""
from pathlib import Path
import sys, numpy as np, pandas as pd
from importlib.machinery import SourceFileLoader
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; sys.path.insert(0,str(HERE))
from seb_dsl_v2 import SEBDSLv2,prepare_raw
prod=SourceFileLoader('prod',str(HERE/'run_seb_mrldf_primary200.py')).load_module()
D=prepare_raw(pd.read_csv(ROOT/'data'/'local_raw_valid_audit.csv')); SIG0=D.signal.to_numpy(float); GT=prod.GT
STEP=75.; BASE_MARGIN=50.; x0=D.x_m.min()-BASE_MARGIN; y0=D.y_m.min()-BASE_MARGIN

def lattice(margin):
    xmin,xmax=D.x_m.min()-margin,D.x_m.max()+margin; ymin,ymax=D.y_m.min()-margin,D.y_m.max()+margin
    kx0=int(np.ceil((xmin-x0)/STEP)); kx1=int(np.floor((xmax-x0)/STEP)); ky0=int(np.ceil((ymin-y0)/STEP)); ky1=int(np.floor((ymax-y0)/STEP))
    xs=x0+STEP*np.arange(kx0,kx1+1); ys=y0+STEP*np.arange(ky0,ky1+1); return np.array([(x,y) for y in ys for x in xs],float)

def eval_margin(margin):
    H=SEBDSLv2(D); H.engine.grid=lattice(margin); H._geometry_gate(); rows=[]
    q,gi,*_=prod.localize(H,SIG0,'l2',.001); err=float(np.linalg.norm(q-GT)); rows.append(dict(margin_m=margin,kind='clean',severity=0,rep=-1,gt_error_m=err,retain50=float(err<=50),n_grid=len(H.engine.grid),n_admissible=len(H.admissible_ids)))
    for k in prod.KINDS:
      for l in prod.LEVELS:
        r=0; seed=prod.seed_for(k,l,r); sig=prod.corrupt(SIG0,D,k,l,np.random.default_rng(seed)); q,gi,*_=prod.localize(H,sig,'l2',.001); err=float(np.linalg.norm(q-GT)); rows.append(dict(margin_m=margin,kind=k,severity=l,rep=r,gt_error_m=err,retain50=float(err<=50),n_grid=len(H.engine.grid),n_admissible=len(H.admissible_ids)))
    return rows

import argparse
ap=argparse.ArgumentParser(); ap.add_argument('--margin',type=float,required=True); a=ap.parse_args()
df=pd.DataFrame(eval_margin(a.margin)); df.to_csv(ROOT/'results'/f'search_margin_fixed_phase_{int(a.margin)}.csv',index=False)
st=df[df.kind!='clean']; print('margin',a.margin,'clean',df[df.kind=='clean'].gt_error_m.iloc[0],'mean',st.gt_error_m.mean(),'median',st.gt_error_m.median(),'p90',st.gt_error_m.quantile(.9),'ret',st.retain50.mean(),'grid',df.n_grid.iloc[0],'adm',df.n_admissible.iloc[0])
