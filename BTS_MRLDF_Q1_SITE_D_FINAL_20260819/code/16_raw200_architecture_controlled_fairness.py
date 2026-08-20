#!/usr/bin/env python3
"""Raw-row 200-trial equal-information-budget SEB fairness audit.

All methods receive exactly the same:
- 738 raw valid Site-B rows,
- deterministic row-level corruption realizations,
- GT-free radius eligibility and E-optimal geometry gate,
- admissible candidate grid,
- lexicographic (boundary hits, sector MedAE) basin ranking,
- bounded differential refinement.

Only the sector-wise estimator is changed: L2, Huber, Soft-L1, Cauchy,
SMR/log-cosh, or MR-LDF-l2. BTS GT is used only after localization.
"""
from __future__ import annotations
import os, sys, time
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('MKL_NUM_THREADS','1')
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; sys.path.insert(0,str(HERE))
import ultra_v52 as uv
from seb_dsl_v2 import SEBDSLv2, prepare_raw

GT=np.array([348.92700212019815,0.23213400035643872],float)
KINDS=['impulsive','negative_nlos','positive_spike','spatial_nlos','mixed']
LEVELS=[.10,.20,.30,.40]; MASTER=320260815
LOSSES=['l2','huber','softl1','cauchy','smr','mrldf_l2']
P100_BOUNDS=(-240.,-30.); N_BOUNDS=(1.,6.); THETA0=np.array([-80.,2.]); LAM_MR=0.001


def seed_for(kind,level,rep): return MASTER+rep+int(level*1000)+sum(map(ord,kind))

def corrupt(sig,d,kind,level,rng,return_idx=False):
    x=np.asarray(sig,float).copy(); n=len(x); m=max(1,int(round(level*n))); idx=np.arange(n); q=np.array([],int)
    if kind=='impulsive': q=rng.choice(idx,m,False); x[q]+=rng.choice([-1,1],m)*rng.uniform(20,40,m)
    elif kind=='negative_nlos': q=rng.choice(idx,m,False); x[q]-=rng.uniform(10,30,m)
    elif kind=='positive_spike': q=rng.choice(idx,m,False); x[q]+=rng.uniform(10,30,m)
    elif kind=='spatial_nlos':
        c=int(rng.integers(0,n)); dist=np.hypot(d.x_m.to_numpy()-d.iloc[c].x_m,d.y_m.to_numpy()-d.iloc[c].y_m); q=np.argsort(dist)[:m]; x[q]-=rng.uniform(10,30,m)
    elif kind=='mixed': q=rng.choice(idx,m,False); h=m//2; x[q[:h]]-=rng.uniform(10,30,h); x[q[h:]]+=rng.choice([-1,1],m-h)*rng.uniform(20,40,m-h)
    return (x,np.asarray(q,int)) if return_idx else x


def lower_med_abs(e):
    a=np.abs(np.asarray(e,float)); k=(len(a)-1)//2; return float(np.partition(a,k)[k])


def data_loss(e,loss):
    if loss=='mrldf_l2': return lower_med_abs(e)
    return uv.rho_mean(e,loss)


def fit_sector_theta(X,y,loss):
    X=np.asarray(X,float); y=np.asarray(y,float)
    ls=np.linalg.lstsq(X,y,rcond=None)[0]; ls=np.array([np.clip(ls[0],*P100_BOUNDS),np.clip(ls[1],*N_BOUNDS)])
    starts=[THETA0,ls,np.array([np.clip(np.median(y),*P100_BOUNDS),2.]),np.array([-70.,3.])]
    def obj(th):
        e=X@th-y; val=data_loss(e,loss)
        if loss=='mrldf_l2': val += LAM_MR*float(np.dot(th-THETA0,th-THETA0))
        return float(val)
    best=None
    for s in starts:
        r=minimize(obj,s,method='Powell',bounds=[P100_BOUNDS,N_BOUNDS],options={'maxiter':100,'xtol':1e-5,'ftol':1e-7})
        val=obj(r.x)
        if best is None or val<best[0]: best=(val,np.asarray(r.x,float))
    th=best[1]; e=X@th-y
    return dict(p100=float(th[0]),n=float(th[1]),medae=float(np.median(np.abs(e))),lower_median=lower_med_abs(e),objective=float(best[0]))


def sector_fit(H,signal,q,sector,loss):
    d=H.data; idx=np.where((d.sector_family.to_numpy()==sector)&(d.carrier.to_numpy()==1800))[0]; g=d.iloc[idx]; y=np.asarray(signal,float)[idx]
    dist=np.hypot(g.x_m.to_numpy()-q[0],g.y_m.to_numpy()-q[1]); X=np.column_stack([np.ones(len(g)),-10*np.log10(np.maximum(dist,1.)/100.)])
    return fit_sector_theta(X,y,loss)


def choose_basin(H,signal,loss):
    rows=[]
    for i in H.admissible_ids:
        q=H.engine.grid[int(i)]; a2=sector_fit(H,signal,q,2,loss); a3=sector_fit(H,signal,q,3,loss)
        B=int(a2['n']<=N_BOUNDS[0]+1e-4 or a2['n']>=N_BOUNDS[1]-1e-4)+int(a3['n']<=N_BOUNDS[0]+1e-4 or a3['n']>=N_BOUNDS[1]-1e-4)
        M=a2['medae']+a3['medae']; rows.append((B,M,int(i),np.asarray(q,float),a2,a3))
    return min(rows,key=lambda z:(z[0],z[1]))

D=H=SIG0=None

def init_worker():
    global D,H,SIG0
    D=prepare_raw(pd.read_csv(ROOT/'data'/'local_raw_valid_audit.csv')); H=SEBDSLv2(D); SIG0=H.signal0.copy()


def evaluate_signal(signal,kind='clean',severity=0.,rep=-1,seed=-1,global_index=-1):
    basins={}; st0=time.perf_counter()
    for loss in LOSSES: basins[loss]=choose_basin(H,signal,loss)
    # Refinement depends only on signal and coarse basin; cache identical basin coordinates.
    ref_cache={}; rows=[]
    for loss in LOSSES:
        B,M,gi,q0,a2,a3=basins[loss]; key=(float(q0[0]),float(q0[1]))
        if key not in ref_cache: ref_cache[key]=H.refine(signal,q0)
        q=np.asarray(ref_cache[key],float); err=float(np.linalg.norm(q-GT))
        rows.append(dict(global_index=global_index,kind=kind,severity=severity,rep=rep,seed=seed,sector_estimator=loss,
                         x_m=q[0],y_m=q[1],gt_error_m=err,retain50=float(err<=50),coarse_grid_index=gi,
                         coarse_x_m=q0[0],coarse_y_m=q0[1],coarse_boundary_hits=B,coarse_medae_sum=M,
                         sector2_n=a2['n'],sector3_n=a3['n']))
    dt=time.perf_counter()-st0
    for z in rows: z['trial_total_runtime_s']=dt
    return rows


def task(t):
    idx,k,l,r=t; seed=seed_for(k,l,r); sig=corrupt(SIG0,D,k,l,np.random.default_rng(seed)); return evaluate_signal(sig,k,l,r,seed,idx)


def main():
    import argparse
    ap=argparse.ArgumentParser(); ap.add_argument('--workers',type=int,default=8); ap.add_argument('--start',type=int,default=0); ap.add_argument('--end',type=int,default=200); a=ap.parse_args(); init_worker()
    clean=pd.DataFrame(evaluate_signal(SIG0)); clean.to_csv(ROOT/'results'/'raw200_architecture_controlled_clean.csv',index=False)
    all_tasks=[(idx,k,l,r) for idx,(k,l,r) in enumerate((x for x in ((k,l,r) for k in KINDS for l in LEVELS for r in range(10))))]; tasks=all_tasks[a.start:a.end]
    rows=[]; st=time.time()
    with Pool(a.workers,initializer=init_worker) as pool:
        for j,out in enumerate(pool.imap_unordered(task,tasks,chunksize=1),1):
            rows.extend(out)
            if j%20==0: print(j,'/ 200 elapsed',round(time.time()-st,1),'s',flush=True)
    df=pd.DataFrame(rows).sort_values(['global_index','sector_estimator']); df.to_csv(ROOT/'results'/f'raw200_architecture_controlled_chunk_{a.start:03d}_{a.end:03d}.csv',index=False)
    if not (a.start==0 and a.end==200):
        print('saved chunk',a.start,a.end); return
    df.to_csv(ROOT/'results'/'raw200_architecture_controlled_all.csv',index=False)
    overall=df.groupby('sector_estimator').agg(runs=('gt_error_m','size'),median_error_m=('gt_error_m','median'),mean_error_m=('gt_error_m','mean'),p90_error_m=('gt_error_m',lambda s:np.quantile(s,.9)),retain50=('retain50','mean')).reset_index().sort_values('mean_error_m')
    overall.to_csv(ROOT/'results'/'raw200_architecture_controlled_overall.csv',index=False)
    byc=df.groupby(['sector_estimator','kind','severity']).agg(runs=('gt_error_m','size'),median_error_m=('gt_error_m','median'),mean_error_m=('gt_error_m','mean'),p90_error_m=('gt_error_m',lambda s:np.quantile(s,.9)),retain50=('retain50','mean')).reset_index()
    byc.to_csv(ROOT/'results'/'raw200_architecture_controlled_by_condition.csv',index=False)
    print('\nCLEAN\n',clean[['sector_estimator','gt_error_m','coarse_grid_index']].to_string(index=False)); print('\nOVERALL\n',overall.to_string(index=False))

if __name__=='__main__': main()
