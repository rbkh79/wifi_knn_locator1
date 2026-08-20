#!/usr/bin/env python3
"""Run strong-search robust baselines on the exact 200 raw-row corruption design.

Methods: MultiStart20-Huber, MultiStart20-SoftL1, MultiStart20-Cauchy,
MultiStart20-SMR. Corruption seeds and row-level injection are identical to the
primary SEB-DSL-v2 vs MultiStart20-L2 audit. No corrupted valid row is removed.
"""
from __future__ import annotations
import os,sys,time,argparse
os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('MKL_NUM_THREADS','1')
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from multiprocessing import Pool
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; sys.path.insert(0,str(HERE))
import ultra_v52 as uv
from seb_dsl_v2 import SEBDSLv2,prepare_raw

GT=np.array([348.92700212019815,0.23213400035643872],float)
KINDS=['impulsive','negative_nlos','positive_spike','spatial_nlos','mixed']
LEVELS=[.10,.20,.30,.40]
LOSSES=['huber','softl1','cauchy','smr']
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

D=None; E=None; SIG0=None; STARTS=None; BOUNDS=None

def init_worker():
    global D,E,SIG0,STARTS,BOUNDS
    D=prepare_raw(pd.read_csv(ROOT/'local_raw_valid_audit.csv'))
    H=SEBDSLv2(D); E=H.engine; SIG0=H.signal0
    xmin,xmax=D.x_m.min()-50,D.x_m.max()+50; ymin,ymax=D.y_m.min()-50,D.y_m.max()+50
    BOUNDS=(xmin,xmax,ymin,ymax)
    rng=np.random.default_rng(20260816); STARTS=np.column_stack([rng.uniform(xmin,xmax,20),rng.uniform(ymin,ymax,20)])

def multistart(sig,loss):
    xmin,xmax,ymin,ymax=BOUNDS; best=(np.inf,None,0)
    for q0 in STARTS:
        def f(q):
            if q[0]<xmin or q[0]>xmax or q[1]<ymin or q[1]>ymax:return 1e6
            return E.score_xy(sig,q,loss)
        rr=minimize(f,q0,method='Nelder-Mead',options={'maxiter':160,'maxfev':240,'xatol':.2,'fatol':1e-5})
        if rr.fun<best[0]: best=(float(rr.fun),np.asarray(rr.x,float),int(rr.nfev))
    return best

def task(t):
    idx,kind,level,rep,loss=t
    seed=seed_for(kind,level,rep); sig=corrupt(SIG0,D,kind,level,np.random.default_rng(seed))
    st=time.perf_counter(); obj,q,nfev=multistart(sig,loss); dt=time.perf_counter()-st
    return dict(global_index=idx,kind=kind,severity=level,rep=rep,seed=seed,
                method='MultiStart20-'+({'softl1':'SoftL1','cauchy':'Cauchy','huber':'Huber','smr':'SMR'}[loss]),
                loss=loss,x_m=float(q[0]),y_m=float(q[1]),gt_error_m=float(np.linalg.norm(q-GT)),runtime_s=dt,objective=obj,nfev=nfev)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--workers',type=int,default=4); ap.add_argument('--methods',nargs='*',default=LOSSES); a=ap.parse_args()
    args=[(idx,k,l,r,loss) for idx,(k,l,r) in enumerate(( (k,l,r) for k in KINDS for l in LEVELS for r in range(10) )) for loss in a.methods]
    st=time.time()
    with Pool(processes=a.workers,initializer=init_worker) as pool:
        rows=[]
        for j,z in enumerate(pool.imap_unordered(task,args,chunksize=1),1):
            rows.append(z)
            if j%20==0: print(f'{j}/{len(args)} elapsed={time.time()-st:.1f}s',flush=True)
    out=ROOT/'results'/'paired_multistart200_robust_raw_all.csv'; pd.DataFrame(rows).sort_values(['global_index','method']).to_csv(out,index=False)
    print(out,'rows',len(rows),'sec',round(time.time()-st,2))
if __name__=='__main__': main()
