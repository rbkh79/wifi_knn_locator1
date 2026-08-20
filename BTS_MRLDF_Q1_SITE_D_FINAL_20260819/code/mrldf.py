"""Exact MR-LDF-l2 sector estimator used by the primary manuscript.

Objective: lower empirical median absolute residual + lambda*||theta-prior||_2^2.
For even N the lower median matches the companion median-regularized formulation.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import minimize

DEFAULT_PRIOR=np.array([-80.0,2.0])
DEFAULT_LAMBDA=1e-3
P100_BOUNDS=(-240.0,-30.0)
N_BOUNDS=(1.0,6.0)

def design_matrix(dist_m):
    d=np.maximum(np.asarray(dist_m,float),1.0)
    return np.column_stack([np.ones(d.size),-10.0*np.log10(d/100.0)])

def lower_median_abs(residual):
    a=np.abs(np.asarray(residual,float)); k=(len(a)-1)//2
    return float(np.partition(a,k)[k])

def objective(theta,X,y,prior=DEFAULT_PRIOR,lam=DEFAULT_LAMBDA):
    d=np.asarray(theta,float)-np.asarray(prior,float)
    return lower_median_abs(X@np.asarray(theta,float)-y)+float(lam)*float(d@d)

def fit_mrldf(dist_m,rsrp_dbm,prior=DEFAULT_PRIOR,lam=DEFAULT_LAMBDA,
               p100_bounds=P100_BOUNDS,n_bounds=N_BOUNDS):
    y=np.asarray(rsrp_dbm,float); X=design_matrix(dist_m); prior=np.asarray(prior,float)
    ls=np.linalg.lstsq(X,y,rcond=None)[0]
    ls[0]=np.clip(ls[0],*p100_bounds); ls[1]=np.clip(ls[1],*n_bounds)
    starts=[prior,ls,np.array([np.median(y),2.0]),np.array([-70.0,3.0])]
    best=None
    for s in starts:
        r=minimize(objective,np.asarray(s,float),args=(X,y,prior,lam),method='Powell',
                   bounds=[p100_bounds,n_bounds],options={'maxiter':100,'xtol':1e-5,'ftol':1e-7})
        v=objective(r.x,X,y,prior,lam)
        if best is None or v<best[0]: best=(float(v),np.asarray(r.x,float),bool(r.success))
    th=best[1]; e=X@th-y
    return {'P100':float(th[0]),'n':float(th[1]),'objective':best[0],
            'lower_median_abs':lower_median_abs(e),'medae':float(np.median(np.abs(e))),
            'mae':float(np.mean(np.abs(e))),'residual':e,'success':best[2]}

def range_from_rsrp(rsrp_dbm,P100,n):
    r=np.asarray(rsrp_dbm,float)
    return 100.0*10.0**((float(P100)-r)/(10.0*float(n)))
