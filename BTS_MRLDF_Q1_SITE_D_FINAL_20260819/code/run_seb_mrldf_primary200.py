#!/usr/bin/env python3
"""Exact production rerun for the primary SEB-DSL + MR-LDF-l2 audit.

Uses the lower empirical median for even sample counts, L2 parameter regularization,
four deterministic GT-free Powell starts, the SEB geometry gate, and bounded
differential refinement. The BTS GT below is read only for post-hoc evaluation.
"""
import os,sys,time
os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('MKL_NUM_THREADS','1')
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from multiprocessing import Pool
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;sys.path.insert(0,str(HERE))
from seb_dsl_v2 import SEBDSLv2,prepare_raw

GT=np.array([348.92700212019815,0.23213400035643872],float)
KINDS=['impulsive','negative_nlos','positive_spike','spatial_nlos','mixed'];LEVELS=[.10,.20,.30,.40];MASTER=320260815
VARIANTS=[('SEB + MR-LDF-L2','l2',0.0010)]
THETA_PRIOR_100=np.array([-80.0,2.0])
N_BOUNDS=(1.0,6.0)
P100_BOUNDS=(-240.0,-30.0)

def seed_for(kind,level,rep): return MASTER+rep+int(level*1000)+sum(map(ord,kind))
def corrupt(sig,d,kind,level,rng):
    x=np.asarray(sig,float).copy();n=len(x);m=max(1,int(round(level*n)));idx=np.arange(n)
    if kind=='impulsive':q=rng.choice(idx,m,False);x[q]+=rng.choice([-1,1],m)*rng.uniform(20,40,m)
    elif kind=='negative_nlos':q=rng.choice(idx,m,False);x[q]-=rng.uniform(10,30,m)
    elif kind=='positive_spike':q=rng.choice(idx,m,False);x[q]+=rng.uniform(10,30,m)
    elif kind=='spatial_nlos':
        c=int(rng.integers(0,n));dist=np.hypot(d.x_m.to_numpy()-d.iloc[c].x_m,d.y_m.to_numpy()-d.iloc[c].y_m);q=np.argsort(dist)[:m];x[q]-=rng.uniform(10,30,m)
    elif kind=='mixed':q=rng.choice(idx,m,False);h=m//2;x[q[:h]]-=rng.uniform(10,30,h);x[q[h:]]+=rng.choice([-1,1],m-h)*rng.uniform(20,40,m-h)
    return x

def lower_med_abs(e):
    a=np.abs(np.asarray(e,float));k=(len(a)-1)//2;return float(np.partition(a,k)[k])

def fit_mrldf(X,y,reg,lam):
    X=np.asarray(X,float);y=np.asarray(y,float);theta0=THETA_PRIOR_100
    def obj(th):
        med=lower_med_abs(X@th-y);d=th-theta0
        pen=np.sum(np.abs(d)) if reg=='l1' else np.dot(d,d)
        return med+lam*pen
    ls=np.linalg.lstsq(X,y,rcond=None)[0];ls[1]=np.clip(ls[1],*N_BOUNDS);ls[0]=np.clip(ls[0],*P100_BOUNDS)
    starts=[theta0,ls,np.array([np.median(y),2.0]),np.array([-70.0,3.0])]
    best=None
    for s in starts:
        r=minimize(obj,s,method='Powell',bounds=[P100_BOUNDS,N_BOUNDS],options={'maxiter':100,'xtol':1e-5,'ftol':1e-7})
        val=obj(r.x)
        if best is None or val<best[0]:best=(float(val),np.asarray(r.x,float))
    th=best[1];e=X@th-y
    return th,float(np.median(np.abs(e))),lower_med_abs(e),best[0]

def sector_fit(H,signal,q,sector,reg,lam):
    d=H.data;idx=np.where((d.sector_family.to_numpy()==sector)&(d.carrier.to_numpy()==1800))[0];g=d.iloc[idx];y=np.asarray(signal,float)[idx]
    dist=np.hypot(g.x_m.to_numpy()-q[0],g.y_m.to_numpy()-q[1]);X=np.column_stack([np.ones(len(g)),-10*np.log10(np.maximum(dist,1.)/100.)])
    th,medae,lmed,obj=fit_mrldf(X,y,reg,lam)
    return dict(p100=float(th[0]),n=float(th[1]),medae=medae,lower_median=lmed,objective=obj)

def localize(H,signal,reg,lam):
    rows=[]
    for i in H.admissible_ids:
        q=H.engine.grid[int(i)];a2=sector_fit(H,signal,q,2,reg,lam);a3=sector_fit(H,signal,q,3,reg,lam)
        B=int(a2['n']<=N_BOUNDS[0]+1e-4 or a2['n']>=N_BOUNDS[1]-1e-4)+int(a3['n']<=N_BOUNDS[0]+1e-4 or a3['n']>=N_BOUNDS[1]-1e-4)
        M=a2['medae']+a3['medae'];rows.append((B,M,int(i),q.copy(),a2,a3))
    B,M,gi,q0,a2,a3=min(rows,key=lambda z:(z[0],z[1]))
    q=H.refine(signal,q0)
    return np.asarray(q,float),gi,B,M,a2,a3

D=H=SIG0=None
def init_worker():
    global D,H,SIG0
    D=prepare_raw(pd.read_csv(ROOT/'data'/'local_raw_valid_audit.csv'));H=SEBDSLv2(D);SIG0=H.signal0

def task(t):
    idx,k,l,r=t;seed=seed_for(k,l,r);sig=corrupt(SIG0,D,k,l,np.random.default_rng(seed));out=[]
    for name,reg,lam in VARIANTS:
        st=time.perf_counter();q,gi,B,M,a2,a3=localize(H,sig,reg,lam);dt=time.perf_counter()-st
        out.append(dict(global_index=idx,kind=k,severity=l,rep=r,seed=seed,variant=name,scientific_method='MR-LDF-L2',lambda_value=lam,theta_prior_p100=THETA_PRIOR_100[0],theta_prior_n=THETA_PRIOR_100[1],x_m=q[0],y_m=q[1],gt_error_m=float(np.linalg.norm(q-GT)),retain50=float(np.linalg.norm(q-GT)<=50),runtime_s=dt,coarse_grid_index=gi,coarse_boundary_hits=B,coarse_medae_sum=M,sector2_n=a2['n'],sector3_n=a3['n']))
    return out

def main():
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--end',type=int,default=200);ap.add_argument('--workers',type=int,default=8);a=ap.parse_args();init_worker()
    clean=[]
    for name,reg,lam in VARIANTS:
        st=time.perf_counter();q,gi,B,M,a2,a3=localize(H,SIG0,reg,lam);clean.append(dict(variant=name,scientific_method='MR-LDF-L2',x_m=q[0],y_m=q[1],gt_error_m=float(np.linalg.norm(q-GT)),runtime_s=time.perf_counter()-st,coarse_grid_index=gi,coarse_boundary_hits=B,coarse_medae_sum=M,sector2_n=a2['n'],sector3_n=a3['n']))
    pd.DataFrame(clean).to_csv(ROOT/'results'/'mrldf_l2_clean_reproduced.csv',index=False)
    allts=[(idx,k,l,r) for idx,(k,l,r) in enumerate(((k,l,r) for k in KINDS for l in LEVELS for r in range(10)))];ts=allts[a.start:a.end];rows=[];st=time.time()
    with Pool(a.workers,initializer=init_worker) as pool:
        for j,z in enumerate(pool.imap_unordered(task,ts,chunksize=1),1):
            rows.extend(z)
            if j%20==0:print(j,'/',len(ts),'elapsed',round(time.time()-st,1),flush=True)
    df=pd.DataFrame(rows).sort_values(['global_index','variant']);df.to_csv(ROOT/'results'/f'mrldf_primary200_chunk_{a.start:03d}_{a.end:03d}.csv',index=False)
    ov=df.groupby('variant').agg(runs=('gt_error_m','size'),median_error_m=('gt_error_m','median'),mean_error_m=('gt_error_m','mean'),p90_error_m=('gt_error_m',lambda x:np.quantile(x,.9)),retain50=('retain50','mean'),median_runtime_s=('runtime_s','median')).reset_index();print('\nCLEAN\n',pd.DataFrame(clean).to_string(index=False));print('\nOV\n',ov.to_string(index=False))
if __name__=='__main__':main()