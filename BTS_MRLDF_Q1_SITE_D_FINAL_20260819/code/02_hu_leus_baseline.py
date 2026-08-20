#!/usr/bin/env python3
"""GT-free adaptation of Hu & Leus (IEEE TSP 2017) DRSS estimators.

The published A-BLUE/LE require a known PLE. Here the estimator is run per
LTE CellID (so the same-cell reference-power assumption is as close as possible),
and the PLE is selected from a fixed grid by minimizing the original same-cell
DRSS residual; no BTS ground truth is used. Cell-level coordinates are fused by
coordinate-wise median. This is an adapted literature baseline, not a verbatim
RSDP-BCDE implementation.
"""
from __future__ import annotations
import numpy as np, pandas as pd, time
from pathlib import Path
from scipy.optimize import brentq
from scipy.linalg import eigh
ROOT=Path(__file__).resolve().parent.parent
GT=np.array([348.92700212019815,0.23213400035643872])

def invsqrt_spd(A):
    w,V=np.linalg.eigh((A+A.T)/2); w=np.maximum(w,1e-10); return (V*(1/np.sqrt(w)))@V.T

def build_model(pos,rss,gamma):
    # Highest-RSS sample is the reference node, as recommended in Hu & Leus.
    j=int(np.argmax(rss)); s1=pos[j]; p1=rss[j]
    mask=np.arange(len(rss))!=j; si=pos[mask]; dr=rss[mask]-p1
    pp=10.0**(dr/(5.0*gamma))
    Psi=np.column_stack([2*s1[0]-2*pp*si[:,0],2*s1[1]-2*pp*si[:,1],pp-1.0])
    p=np.sum(s1*s1)-pp*np.sum(si*si,axis=1)
    n=len(rss); Gm=np.zeros((n-1,n)); Gm[:,j]=-1.0; cols=np.where(mask)[0]
    Gm[np.arange(n-1),cols]=1.0
    W=invsqrt_spd(Gm@Gm.T)
    return W@Psi,W@p,j

def ublue(Phi,rho):
    return np.linalg.lstsq(Phi,rho,rcond=None)[0]

def ablue(Phi,rho):
    th=ublue(Phi,rho); xu=th[:2].copy(); H=Phi.T@Phi
    tau=np.array([0.,0.,float(xu@xu-th[2])]); G=np.array([[1.,0.],[0.,1.],[2*xu[0],2*xu[1]]])
    A=G.T@H@G; b=G.T@H@tau
    try: corr=np.linalg.solve(A,b)
    except np.linalg.LinAlgError: corr=np.linalg.lstsq(A,b,rcond=None)[0]
    return xu-corr

def le(Phi,rho):
    H=Phi.T@Phi; c=Phi.T@rho; A=np.diag([1.,1.,0.]); b=np.array([0.,0.,-0.5])
    # generalized eigenvalue of H^{-1/2} A H^{-1/2}
    Hw=invsqrt_spd(H); ev=np.linalg.eigvalsh(Hw@A@Hw); lmax=max(float(ev.max()),1e-12)
    low=-1.0/lmax+1e-8
    def theta(lam):
        M=H+lam*A; rhs=c+lam*b
        try:return np.linalg.solve(M,rhs)
        except np.linalg.LinAlgError:return np.linalg.lstsq(M,rhs,rcond=None)[0]
    def f(lam):
        t=theta(lam); return float(t[0]**2+t[1]**2-t[2])
    fl=f(low); hi=1.0; fh=f(hi); k=0
    while np.isfinite(fl) and np.isfinite(fh) and fl*fh>0 and hi<1e10 and k<50:
        hi*=10; fh=f(hi); k+=1
    if not (np.isfinite(fl) and np.isfinite(fh)) or fl*fh>0:
        return theta(0.0)[:2]
    lam=brentq(f,low,hi,maxiter=200); return theta(lam)[:2]

def drss_mse(pos,rss,q,gamma):
    j=int(np.argmax(rss)); d=np.linalg.norm(pos-q,axis=1); d=np.maximum(d,1.0); pred=-10*gamma*np.log10(d/d[j]); obs=rss-rss[j]; return float(np.mean((pred-obs)**2))

def fit_cell(g,method):
    # Collapse exact duplicate coordinates by median RSS to avoid singular repeated anchors.
    h=g.groupby(['x_m','y_m'],as_index=False)['signal'].median(); pos=h[['x_m','y_m']].to_numpy(float); rss=h.signal.to_numpy(float)
    if len(h)<8:return None
    best=None
    for gamma in np.arange(0.5,8.0001,0.1):
        try:
            Phi,rho,_=build_model(pos,rss,float(gamma)); q=ablue(Phi,rho) if method=='A-BLUE' else le(Phi,rho)
            if not np.all(np.isfinite(q)) or np.any(np.abs(q)>5000):continue
            sc=drss_mse(pos,rss,q,float(gamma))
            if best is None or sc<best[0]:best=(sc,float(gamma),q,len(h))
        except Exception: continue
    return best

def main():
    d=pd.read_csv(ROOT/'local_raw_valid_audit.csv');d=d[(d.Accuracy<=30)&d.sector_family.isin([2,3])].copy();d['cell_id']=d.CellID.astype(str)
    rows=[]
    for method in ['A-BLUE','LE']:
        t=time.perf_counter(); qs=[]
        for cid,g in d.groupby('cell_id'):
            z=fit_cell(g,method)
            if z is None:continue
            sc,gamma,q,n=z;qs.append(q);rows.append(dict(method=method,scope=f'cell_{cid}',x_m=q[0],y_m=q[1],gt_error_m=float(np.linalg.norm(q-GT)),ple=gamma,drss_mse=sc,n_positions=n,runtime_s=np.nan))
        if qs:
            q=np.median(np.vstack(qs),axis=0);dt=time.perf_counter()-t
            rows.append(dict(method=method,scope='median_fusion',x_m=q[0],y_m=q[1],gt_error_m=float(np.linalg.norm(q-GT)),ple=np.nan,drss_mse=np.nan,n_positions=len(qs),runtime_s=dt))
    out=pd.DataFrame(rows);out.to_csv(ROOT/'results/hu_leus_adapted_baseline.csv',index=False);print(out.to_string(index=False))
if __name__=='__main__':main()
