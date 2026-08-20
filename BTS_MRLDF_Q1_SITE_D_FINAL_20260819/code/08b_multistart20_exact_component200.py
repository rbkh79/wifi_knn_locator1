#!/usr/bin/env python3
import os,sys,argparse,time
os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['MKL_NUM_THREADS']='1'
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent; ROOT=HERE.parent; sys.path.insert(0,str(HERE))
import reviewer_experiments as rx, hmrbs_nr_fastgrid as hm
D=rx.load_canonical(); H=hm.HMRBS(D); E=H.engine
xmin,xmax=D.x_m.min()-50,D.x_m.max()+50; ymin,ymax=D.y_m.min()-50,D.y_m.max()+50
rng=np.random.default_rng(20260816)
starts=np.column_stack([rng.uniform(xmin,xmax,20),rng.uniform(ymin,ymax,20)])
ARGS=[(k,l,r) for k in rx.KINDS for l in rx.LEVELS for r in range(10)]

def run_one(kind,lev,rep):
    seed=rx.seed_for(kind,lev,rep); sig=rx.corrupt(E.sig0,D,kind,lev,np.random.default_rng(seed))
    best=(np.inf,None,0); t=time.perf_counter()
    for q0 in starts:
        def f(q):
            if q[0]<xmin or q[0]>xmax or q[1]<ymin or q[1]>ymax:return 1e6
            return E.score_xy(sig,q,'l2')
        rr=minimize(f,q0,method='Nelder-Mead',options={'maxiter':160,'maxfev':240,'xatol':.2,'fatol':1e-5})
        if rr.fun<best[0]: best=(float(rr.fun),np.asarray(rr.x,float),int(rr.nfev))
    elapsed=time.perf_counter()-t; q=best[1]
    return dict(kind=kind,level=lev,rep=rep,seed=seed,method='MultiStart20-L2',x_m=q[0],y_m=q[1],posthoc_gt_error_m=float(np.linalg.norm(q-rx.GT)),objective=best[0],runtime_s=elapsed,nfev_best=best[2])

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--start',type=int,required=True); ap.add_argument('--end',type=int,required=True); a=ap.parse_args()
    rows=[]; t=time.time()
    for idx in range(a.start,min(a.end,len(ARGS))):
        k,l,r=ARGS[idx]; z=run_one(k,l,r); z['global_index']=idx; rows.append(z)
    out=ROOT/'results'/f'multistart200_chunk_{a.start:03d}_{a.end:03d}.csv'; pd.DataFrame(rows).to_csv(out,index=False)
    print(out,'rows',len(rows),'sec',round(time.time()-t,2),flush=True)
if __name__=='__main__':main()
