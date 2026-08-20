#!/usr/bin/env python3
"""Sensitivity audits using only the existing Site-B measurements.

A) lambda/prior: fixed 20-condition contamination panel (rep=0).
B) geometry gamma/trust radius: clean raw Site-B only.
Neither audit is used to select parameters; both are diagnostic.
"""
from __future__ import annotations
import os, sys, time
from pathlib import Path
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('MKL_NUM_THREADS','1')
import numpy as np, pandas as pd
from scipy.optimize import minimize
from multiprocessing import Pool
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; sys.path.insert(0,str(HERE))
import seb_dsl_v2 as sv
GT=np.array([348.92700212019815,0.23213400035643872],float)
KINDS=['impulsive','negative_nlos','positive_spike','spatial_nlos','mixed']; LEVELS=[.10,.20,.30,.40]; MASTER=320260815
P100_BOUNDS=(-240.,-30.); N_BOUNDS=(1.,6.)

def seed_for(k,l): return MASTER+int(l*1000)+sum(map(ord,k))
def corrupt(sig,d,k,l,rng):
    x=np.asarray(sig,float).copy(); n=len(x); m=max(1,int(round(l*n))); idx=np.arange(n)
    if k=='impulsive': q=rng.choice(idx,m,False); x[q]+=rng.choice([-1,1],m)*rng.uniform(20,40,m)
    elif k=='negative_nlos': q=rng.choice(idx,m,False); x[q]-=rng.uniform(10,30,m)
    elif k=='positive_spike': q=rng.choice(idx,m,False); x[q]+=rng.uniform(10,30,m)
    elif k=='spatial_nlos':
        c=int(rng.integers(0,n)); dist=np.hypot(d.x_m.to_numpy()-d.iloc[c].x_m,d.y_m.to_numpy()-d.iloc[c].y_m); q=np.argsort(dist)[:m]; x[q]-=rng.uniform(10,30,m)
    elif k=='mixed': q=rng.choice(idx,m,False); h=m//2; x[q[:h]]-=rng.uniform(10,30,h); x[q[h:]]+=rng.choice([-1,1],m-h)*rng.uniform(20,40,m-h)
    return x

def lmed(e):
    a=np.abs(np.asarray(e,float)); kk=(len(a)-1)//2; return float(np.partition(a,kk)[kk])

def fit(X,y,prior,lam):
    prior=np.asarray(prior,float); X=np.asarray(X,float); y=np.asarray(y,float)
    def obj(th): d=th-prior; return lmed(X@th-y)+lam*float(d@d)
    ls=np.linalg.lstsq(X,y,rcond=None)[0]; ls[0]=np.clip(ls[0],*P100_BOUNDS); ls[1]=np.clip(ls[1],*N_BOUNDS)
    starts=[prior,ls,np.array([np.median(y),2.]),np.array([-70.,3.])]; best=None
    for s in starts:
        r=minimize(obj,np.asarray(s,float),method='Powell',bounds=[P100_BOUNDS,N_BOUNDS],options={'maxiter':100,'xtol':1e-5,'ftol':1e-7}); v=obj(r.x)
        if best is None or v<best[0]: best=(v,np.asarray(r.x,float))
    th=best[1]; return th,float(np.median(np.abs(X@th-y)))

def sec(H,sig,q,s,prior,lam):
    d=H.data; idx=np.where((d.sector_family.to_numpy()==s)&(d.carrier.to_numpy()==1800))[0]; g=d.iloc[idx]; y=np.asarray(sig,float)[idx]
    dist=np.hypot(g.x_m.to_numpy()-q[0],g.y_m.to_numpy()-q[1]); X=np.column_stack([np.ones(len(g)),-10*np.log10(np.maximum(dist,1.)/100.)]); th,m=fit(X,y,prior,lam); return th,m

def loc(H,sig,prior,lam):
    rows=[]
    for i in H.admissible_ids:
        q=H.engine.grid[int(i)]; t2,m2=sec(H,sig,q,2,prior,lam); t3,m3=sec(H,sig,q,3,prior,lam)
        B=int(t2[1]<=1.0001 or t2[1]>=5.9999)+int(t3[1]<=1.0001 or t3[1]>=5.9999); rows.append((B,m2+m3,int(i),q.copy()))
    B,M,gi,q0=min(rows,key=lambda z:(z[0],z[1])); q=H.refine(sig,q0); return np.asarray(q,float),gi,B,M

def make_H(gamma=.03,trust=37.5):
    sv.GEOMETRY_GAMMA=float(gamma); sv.TRUST_RADIUS_M=float(trust)
    d=sv.prepare_raw(pd.read_csv(ROOT/'data'/'local_raw_valid_audit.csv')); return d,sv.SEBDSLv2(d)

LP=[('lambda_MR','0.0005',.0005,(-80.,2.)),('lambda_MR','0.001',.001,(-80.,2.)),('lambda_MR','0.002',.002,(-80.,2.)),
    ('prior_P100','-85',.001,(-85.,2.)),('prior_P100','-80',.001,(-80.,2.)),('prior_P100','-75',.001,(-75.,2.)),
    ('prior_n','1.5',.001,(-80.,1.5)),('prior_n','2.0',.001,(-80.,2.)),('prior_n','2.5',.001,(-80.,2.5))]

def run_lp(c):
    group,setting,lam,prior=c; d,H=make_H(); sig0=H.signal0.copy(); vals=[]
    qc,*_=loc(H,sig0,prior,lam); clean=float(np.linalg.norm(qc-GT))
    for k in KINDS:
        for l in LEVELS:
            sig=corrupt(sig0,d,k,l,np.random.default_rng(seed_for(k,l))); q,*_=loc(H,sig,prior,lam); e=float(np.linalg.norm(q-GT)); vals.append(e)
    a=np.asarray(vals); return dict(group=group,setting=setting,lambda_MR=lam,prior_P100=prior[0],prior_n=prior[1],clean_error_m=clean,runs=len(a),median_error_m=float(np.median(a)),mean_error_m=float(np.mean(a)),p90_error_m=float(np.quantile(a,.9)),retain50=float(np.mean(a<=50)))

def run_clean(c):
    group,setting,gamma,trust=c; d,H=make_H(gamma,trust); q,*_=loc(H,H.signal0,(-80.,2.),.001); return dict(group=group,setting=setting,gamma=gamma,trust_radius_m=trust,clean_error_m=float(np.linalg.norm(q-GT)),admissible_candidates=len(H.admissible_ids),pair_radius_m=H.radius_m)

def main():
    with Pool(min(9,os.cpu_count() or 1)) as p: lp=list(p.map(run_lp,LP))
    pd.DataFrame(lp).to_csv(ROOT/'results'/'mrldf_lambda_prior_sensitivity_20condition.csv',index=False)
    CG=[('geometry_gamma','0.01',.01,37.5),('geometry_gamma','0.03',.03,37.5),('geometry_gamma','0.10',.10,37.5),('trust_radius_m','25',.03,25.),('trust_radius_m','37.5',.03,37.5),('trust_radius_m','50',.03,50.)]
    with Pool(min(6,os.cpu_count() or 1)) as p: cg=list(p.map(run_clean,CG))
    pd.DataFrame(cg).to_csv(ROOT/'results'/'mrldf_geometry_trust_sensitivity_clean.csv',index=False)
    print(pd.DataFrame(lp).to_string(index=False)); print('\n',pd.DataFrame(cg).to_string(index=False))
if __name__=='__main__': main()
