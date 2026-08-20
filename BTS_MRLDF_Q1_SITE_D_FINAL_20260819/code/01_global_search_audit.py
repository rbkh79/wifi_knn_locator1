#!/usr/bin/env python3
from __future__ import annotations
import os, sys, time
from pathlib import Path
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('MKL_NUM_THREADS','1')
import numpy as np, pandas as pd
from scipy.optimize import minimize, differential_evolution, dual_annealing
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; sys.path.insert(0,str(HERE))
import ultra_v52 as uv
GT=np.array([348.92700212019815,0.23213400035643872])

def load_raw():
    d=pd.read_csv(ROOT/'local_raw_valid_audit.csv')
    d=d[(d.Accuracy<=30)&d.sector_family.isin([2,3])].copy().reset_index(drop=True)
    d['source_file']=d.source_file.astype(str); d['cell_id']=d.CellID.astype(str)
    return d

def err(q): return float(np.linalg.norm(np.asarray(q)-GT))

def bounded_nm(E,sig,loss,q0,bounds,maxfev=350):
    (xmin,xmax),(ymin,ymax)=bounds
    def f(q):
        x,y=q
        if x<xmin or x>xmax or y<ymin or y>ymax:
            dx=max(xmin-x,0,x-xmax); dy=max(ymin-y,0,y-ymax)
            return 1e6+dx*dx+dy*dy
        return E.score_xy(sig,q,loss)
    return minimize(f,q0,method='Nelder-Mead',options={'maxiter':250,'maxfev':maxfev,'xatol':0.1,'fatol':1e-6})

def main():
    d=load_raw(); E=uv.Engine(d); sig=E.sig0
    xmin,xmax=float(d.x_m.min()-50),float(d.x_m.max()+50); ymin,ymax=float(d.y_m.min()-50),float(d.y_m.max()+50)
    bounds=[(xmin,xmax),(ymin,ymax)]; rows=[]
    for loss in ['l2','huber','softl1','cauchy','smr']:
        t=time.perf_counter(); z=E.localize(sig,loss,maxiter=100); dt=time.perf_counter()-t; q=np.array([z['x_m'],z['y_m']])
        rows.append(dict(strategy='coarse75+NM',loss=loss,x_m=q[0],y_m=q[1],gt_error_m=err(q),objective=E.score_xy(sig,q,loss),runtime_s=dt,nfev=np.nan))
    # Dense 10-m grid plus five local refinements: deterministic strong search.
    xs=np.arange(xmin,xmax+1e-9,10.0); ys=np.arange(ymin,ymax+1e-9,10.0); grid=np.array([(x,y) for y in ys for x in xs])
    for loss in ['l2','huber','smr']:
        t=time.perf_counter(); vals=np.array([E.score_xy(sig,q,loss) for q in grid]); order=np.argsort(vals)[:5]; best=[]; nfev=len(grid)
        for j in order:
            r=bounded_nm(E,sig,loss,grid[j],bounds); nfev+=r.nfev; best.append((r.fun,r.x))
        fun,q=min(best,key=lambda z:z[0]); dt=time.perf_counter()-t
        rows.append(dict(strategy='dense10+top5NM',loss=loss,x_m=q[0],y_m=q[1],gt_error_m=err(q),objective=float(fun),runtime_s=dt,nfev=nfev))
    # 25 deterministic random multi-starts.
    rng=np.random.default_rng(20260816); starts=np.column_stack([rng.uniform(xmin,xmax,25),rng.uniform(ymin,ymax,25)])
    # Include nominal-grid neighborhoods without using GT: corners, center, quartiles.
    starts=np.vstack([starts, [[xmin,ymin],[xmin,ymax],[xmax,ymin],[xmax,ymax],[(xmin+xmax)/2,(ymin+ymax)/2]]])
    for loss in ['l2','huber','smr']:
        t=time.perf_counter(); best=[]; nfev=0
        for q0 in starts:
            r=bounded_nm(E,sig,loss,q0,bounds,maxfev=300); nfev+=r.nfev; best.append((r.fun,r.x))
        fun,q=min(best,key=lambda z:z[0]); dt=time.perf_counter()-t
        rows.append(dict(strategy='multistart30_NM',loss=loss,x_m=q[0],y_m=q[1],gt_error_m=err(q),objective=float(fun),runtime_s=dt,nfev=nfev))
    # Population global search; run multiple fixed seeds and keep best objective.
    for loss in ['l2','huber','smr']:
        t=time.perf_counter(); cand=[]; nfev=0
        for seed in [11,23,47]:
            r=differential_evolution(lambda q:E.score_xy(sig,q,loss),bounds=bounds,seed=seed,popsize=12,maxiter=80,tol=1e-7,polish=True,workers=1,updating='immediate')
            cand.append((r.fun,r.x)); nfev+=r.nfev
        fun,q=min(cand,key=lambda z:z[0]); dt=time.perf_counter()-t
        rows.append(dict(strategy='DE_3seeds',loss=loss,x_m=q[0],y_m=q[1],gt_error_m=err(q),objective=float(fun),runtime_s=dt,nfev=nfev))
    # Independent global-search family for L2.
    t=time.perf_counter(); r=dual_annealing(lambda q:E.score_xy(sig,q,'l2'),bounds=bounds,seed=20260816,maxiter=500,no_local_search=False); dt=time.perf_counter()-t
    rows.append(dict(strategy='dual_annealing',loss='l2',x_m=r.x[0],y_m=r.x[1],gt_error_m=err(r.x),objective=float(r.fun),runtime_s=dt,nfev=r.nfev))
    out=pd.DataFrame(rows); out.to_csv(ROOT/'results/global_search_audit_raw.csv',index=False)
    ctx=[]
    points={'GT_nominal':GT,'SEB_DSL_median_smr':np.array([357.5816348310267,6.825020253603354]),'SEB_DSL_arch_L2':np.array([349.20504812387406,1.3594136297844974])}
    for label,q in points.items():
        for loss in ['l2','huber','softl1','cauchy','smr']:
            ctx.append(dict(point=label,loss=loss,x_m=q[0],y_m=q[1],gt_error_m=err(q),objective=E.score_xy(sig,q,loss)))
    pd.DataFrame(ctx).to_csv(ROOT/'results/global_search_objective_context.csv',index=False)
    print(out.to_string(index=False))
if __name__=='__main__': main()
