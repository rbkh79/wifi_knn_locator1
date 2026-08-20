#!/usr/bin/env python3
"""Fast exact-objective MultiStart20 robust baseline audit on the exact 200 raw-row corruptions.
The Numba scorer reproduces ultra_v52.Engine.score_xy to numerical precision.
"""
from __future__ import annotations
import os,sys,time,argparse
os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('MKL_NUM_THREADS','1')
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from multiprocessing import Pool
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; sys.path.insert(0,str(HERE))
from seb_dsl_v2 import SEBDSLv2,prepare_raw
from fast_robust_score import FastEngine

GT=np.array([348.92700212019815,0.23213400035643872],float)
KINDS=['impulsive','negative_nlos','positive_spike','spatial_nlos','mixed'];LEVELS=[.10,.20,.30,.40]
LOSSES=['huber','softl1','cauchy','smr'];MASTER=320260815

def seed_for(kind,level,rep):return MASTER+rep+int(level*1000)+sum(map(ord,kind))
def corrupt(sig,d,kind,level,rng):
 x=np.asarray(sig,float).copy();n=len(x);m=max(1,int(round(level*n)));idx=np.arange(n)
 if kind=='impulsive':q=rng.choice(idx,m,False);x[q]+=rng.choice(np.array([-1.,1.]),m)*rng.uniform(20,40,m)
 elif kind=='negative_nlos':q=rng.choice(idx,m,False);x[q]-=rng.uniform(10,30,m)
 elif kind=='positive_spike':q=rng.choice(idx,m,False);x[q]+=rng.uniform(10,30,m)
 elif kind=='spatial_nlos':
  c=int(rng.integers(0,n));dist=np.hypot(d.x_m.to_numpy()-d.iloc[c].x_m,d.y_m.to_numpy()-d.iloc[c].y_m);q=np.argsort(dist)[:m];x[q]-=rng.uniform(10,30,m)
 elif kind=='mixed':
  q=rng.choice(idx,m,False);h=m//2;x[q[:h]]-=rng.uniform(10,30,h);x[q[h:]]+=rng.choice(np.array([-1.,1.]),m-h)*rng.uniform(20,40,m-h)
 return x

D=H=E=F=SIG0=STARTS=BOUNDS=None
def init_worker():
 global D,H,E,F,SIG0,STARTS,BOUNDS
 D=prepare_raw(pd.read_csv(ROOT/'local_raw_valid_audit.csv'));H=SEBDSLv2(D);E=H.engine;SIG0=H.signal0;F=FastEngine(E)
 xmin,xmax=D.x_m.min()-50,D.x_m.max()+50;ymin,ymax=D.y_m.min()-50,D.y_m.max()+50;BOUNDS=(xmin,xmax,ymin,ymax)
 rng=np.random.default_rng(20260816);STARTS=np.column_stack([rng.uniform(xmin,xmax,20),rng.uniform(ymin,ymax,20)])

def multistart(sig,loss):
 xmin,xmax,ymin,ymax=BOUNDS;fn=F.scorer(sig,loss);best=(np.inf,None,0)
 for q0 in STARTS:
  def f(q):
   if q[0]<xmin or q[0]>xmax or q[1]<ymin or q[1]>ymax:return 1e6
   return fn(q)
  rr=minimize(f,q0,method='Nelder-Mead',options={'maxiter':160,'maxfev':240,'xatol':.2,'fatol':1e-5})
  if rr.fun<best[0]:best=(float(rr.fun),np.asarray(rr.x,float),int(rr.nfev))
 return best

def task(t):
 idx,kind,level,rep,loss=t;seed=seed_for(kind,level,rep);sig=corrupt(SIG0,D,kind,level,np.random.default_rng(seed));st=time.perf_counter();obj,q,nfev=multistart(sig,loss);dt=time.perf_counter()-st
 return dict(global_index=idx,kind=kind,severity=level,rep=rep,seed=seed,method='MultiStart20-'+{'huber':'Huber','softl1':'SoftL1','cauchy':'Cauchy','smr':'SMR'}[loss],loss=loss,x_m=q[0],y_m=q[1],gt_error_m=float(np.linalg.norm(q-GT)),runtime_s=dt,objective=obj,nfev=nfev)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=5);ap.add_argument('--start',type=int,default=0);ap.add_argument('--end',type=int,default=800);a=ap.parse_args()
 base=[(k,l,r) for k in KINDS for l in LEVELS for r in range(10)];tasks=[(i,k,l,r,loss) for i,(k,l,r) in enumerate(base) for loss in LOSSES]
 tasks=tasks[a.start:a.end];st=time.time();rows=[]
 with Pool(a.workers,initializer=init_worker) as p:
  for j,z in enumerate(p.imap_unordered(task,tasks,chunksize=1),1):
   rows.append(z)
   if j%100==0:print(j,'/',len(tasks),'elapsed',round(time.time()-st,1),flush=True)
 out=ROOT/'results'/f'paired_multistart200_robust_raw_chunk_{a.start:03d}_{a.end:03d}.csv';pd.DataFrame(rows).sort_values(['global_index','method']).to_csv(out,index=False);print(out,len(rows),'sec',round(time.time()-st,1))
if __name__=='__main__':main()
