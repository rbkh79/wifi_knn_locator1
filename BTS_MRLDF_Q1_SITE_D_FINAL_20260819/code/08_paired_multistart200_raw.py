#!/usr/bin/env python3
"""Paired 200-realization end-to-end outlier audit on RAW Site-B rows.

Runs the final SEB-DSL-v2 and a fixed 20-start L2 nonlinear search on exactly
matched corruption morphology/severity/replicate seeds. Corruption is applied
at the raw valid RSRP-row level; no injected observation is removed.
"""
from __future__ import annotations
import os,sys,argparse,time
os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('MKL_NUM_THREADS','1')
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; sys.path.insert(0,str(HERE))
import ultra_v52 as uv
from seb_dsl_v2 import SEBDSLv2,prepare_raw
GT=np.array([348.92700212019815,0.23213400035643872],float)
KINDS=['impulsive','negative_nlos','positive_spike','spatial_nlos','mixed']
LEVELS=[.10,.20,.30,.40]
MASTER=320260815

def seed_for(kind,level,rep): return MASTER+rep+int(level*1000)+sum(map(ord,kind))

def corrupt(sig,d,kind,level,rng):
    x=np.asarray(sig,float).copy(); n=len(x); m=max(1,int(round(level*n))); idx=np.arange(n)
    if kind=='impulsive':
        q=rng.choice(idx,m,False); x[q]+=rng.choice([-1,1],m)*rng.uniform(20,40,m)
    elif kind=='negative_nlos':
        q=rng.choice(idx,m,False); x[q]-=rng.uniform(10,30,m)
    elif kind=='positive_spike':
        q=rng.choice(idx,m,False); x[q]+=rng.uniform(10,30,m)
    elif kind=='spatial_nlos':
        c=int(rng.integers(0,n)); dist=np.hypot(d.x_m.to_numpy()-d.iloc[c].x_m,d.y_m.to_numpy()-d.iloc[c].y_m); q=np.argsort(dist)[:m]; x[q]-=rng.uniform(10,30,m)
    elif kind=='mixed':
        q=rng.choice(idx,m,False); h=m//2; x[q[:h]]-=rng.uniform(10,30,h); x[q[h:]]+=rng.choice([-1,1],m-h)*rng.uniform(20,40,m-h)
    else: raise ValueError(kind)
    return x

d=prepare_raw(pd.read_csv(ROOT/'local_raw_valid_audit.csv')); H=SEBDSLv2(d); E=H.engine; sig0=H.signal0
xmin,xmax=d.x_m.min()-50,d.x_m.max()+50; ymin,ymax=d.y_m.min()-50,d.y_m.max()+50
rng=np.random.default_rng(20260816); STARTS=np.column_stack([rng.uniform(xmin,xmax,20),rng.uniform(ymin,ymax,20)])
ARGS=[(k,l,r) for k in KINDS for l in LEVELS for r in range(10)]

def multistart_l2(sig):
    best=(np.inf,None,0)
    for q0 in STARTS:
        def f(q):
            if q[0]<xmin or q[0]>xmax or q[1]<ymin or q[1]>ymax:return 1e6
            return E.score_xy(sig,q,'l2')
        rr=minimize(f,q0,method='Nelder-Mead',options={'maxiter':160,'maxfev':240,'xatol':.2,'fatol':1e-5})
        if rr.fun<best[0]: best=(float(rr.fun),np.asarray(rr.x,float),int(rr.nfev))
    return best

def run_one(idx,kind,level,rep):
    seed=seed_for(kind,level,rep); sig=corrupt(sig0,d,kind,level,np.random.default_rng(seed)); rows=[]
    t=time.perf_counter(); z=H.localize(sig); dt=time.perf_counter()-t; q=np.array([z['x_m'],z['y_m']],float)
    rows.append(dict(global_index=idx,kind=kind,severity=level,rep=rep,seed=seed,method='SEB-DSL-v2',x_m=q[0],y_m=q[1],gt_error_m=float(np.linalg.norm(q-GT)),runtime_s=dt,objective=np.nan))
    t=time.perf_counter(); obj,q,nfev=multistart_l2(sig); dt=time.perf_counter()-t
    rows.append(dict(global_index=idx,kind=kind,severity=level,rep=rep,seed=seed,method='MultiStart20-L2',x_m=q[0],y_m=q[1],gt_error_m=float(np.linalg.norm(q-GT)),runtime_s=dt,objective=obj,nfev=nfev))
    return rows

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,required=True);ap.add_argument('--end',type=int,required=True);a=ap.parse_args(); rows=[];t=time.time()
    for idx in range(a.start,min(a.end,len(ARGS))):
        k,l,r=ARGS[idx]; rows.extend(run_one(idx,k,l,r))
    out=ROOT/'results'/f'paired_multistart200_raw_chunk_{a.start:03d}_{a.end:03d}.csv';pd.DataFrame(rows).to_csv(out,index=False);print(out,'rows',len(rows),'sec',round(time.time()-t,2),flush=True)
if __name__=='__main__':main()
