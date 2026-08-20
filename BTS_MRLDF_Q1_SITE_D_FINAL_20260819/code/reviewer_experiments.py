#!/usr/bin/env python3
from __future__ import annotations
import os, sys, math, json, hashlib, warnings
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('MKL_NUM_THREADS','1')
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(HERE))
import ultra_v52 as uv
import hmrbs_nr_fastgrid as hm

GT=np.array([348.92700212019815,0.23213400035643872],float)
KINDS=['impulsive','negative_nlos','positive_spike','spatial_nlos','mixed']
LEVELS=[0.10,0.20,0.30,0.40]
MASTER=320260815
LOSSES=['l2','huber','softl1','cauchy','smr']


def load_canonical():
    d=pd.read_csv(ROOT/'prepared_site_V52_canonical.csv')
    d['source_file']=d.source_file.astype(str); d['cell_id']=d.cell_id.astype(str)
    return d

def load_raw():
    d=pd.read_csv(ROOT/'local_raw_valid_audit.csv')
    d=d[(d.Accuracy<=30)&(d.sector_family.isin([2,3]))].copy().reset_index(drop=True)
    d['source_file']=d.source_file.astype(str); d['cell_id']=d.CellID.astype(str)
    return d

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

def seed_for(kind,level,rep):
    return MASTER+rep+int(level*1000)+sum(map(ord,kind))

# ---------- basic helpers ----------
def refine_diff(H, sig, q0, loss='smr', trust=None):
    q0=np.asarray(q0,float); R=float(hm.TRUST_RADIUS_M if trust is None else trust)
    def obj(q):
        q=np.asarray(q,float); dd=np.abs(q-q0)
        if np.any(dd>R): return 1e6+float(np.sum(np.maximum(dd-R,0.0)**2))
        return H.engine.score_xy(sig,q,loss)
    r=minimize(obj,q0,method='Nelder-Mead',options={'maxiter':60,'maxfev':110,'xatol':0.5,'fatol':1e-4})
    return np.asarray(r.x,float)

def locate_components(d, sig):
    H=hm.HMRBS(d); E=H.engine
    med=H.median_propagation_basin(sig); cv=H.crossview_minimax_basin(sig); I=hm.robust_moran_i(d,sig)
    # direct differential SMR (no geometry gate)
    z=E.localize(sig,'smr',maxiter=60); direct=np.array([z['x_m'],z['y_m']],float)
    # geometry-gated differential SMR
    sc=[(E.score_pre(sig,int(i),'smr'),int(i)) for i in H.admissible_ids]
    gi=min(sc,key=lambda x:x[0])[1]; geom=refine_diff(H,sig,E.grid[gi],'smr')
    # median propagation and cross-view branches
    medq=H._joint_refine(sig,med['chosen']['q']); cvq=H._joint_refine(sig,cv['chosen']['q'])
    # original morphology arbitration
    if med['chosen']['i']==cv['chosen']['i']:
        chosen=med['chosen']; branch='agreement'
    elif np.isfinite(I) and I>=hm.MORAN_THRESHOLD:
        chosen=cv['chosen']; branch='crossview_minimax'
    else:
        chosen=med['chosen']; branch='median_propagation'
    fullq=H._joint_refine(sig,chosen['q'])
    coarse=np.asarray(chosen['q'],float)
    return {
        'direct_smr':direct,'geometry_smr':geom,'median_propagation':medq,
        'crossview_minimax':cvq,'full_original':fullq,'full_no_refinement':coarse,
        'moran_i':float(I),'median_grid':int(med['chosen']['i']),'crossview_grid':int(cv['chosen']['i']),'full_branch':branch,
        'admissible_n':int(len(H.admissible_ids))
    }

# ---------- generic architecture-controlled loss ----------
def line_fit_loss(X,y,loss,iters=40):
    be=np.linalg.lstsq(X,y,rcond=None)[0]; be[1]=np.clip(be[1],0.5,8.0)
    for _ in range(iters):
        er=X@be-y; w=uv.weights(er,loss)
        nb=np.linalg.lstsq(X.T@(w[:,None]*X)+1e-6*np.eye(2), X.T@(w*y), rcond=None)[0]; nb[1]=np.clip(nb[1],0.5,8.0)
        if np.linalg.norm(nb-be)<1e-7: be=nb; break
        be=nb
    return be

def sector_evidence(d,sig,q,sector,loss):
    idx=np.where((d.sector_family.to_numpy()==sector)&(d.carrier.to_numpy()==1800))[0]
    g=d.iloc[idx]; y=np.asarray(sig,float)[idx]
    dist=np.hypot(g.x_m.to_numpy()-q[0],g.y_m.to_numpy()-q[1])
    X=np.column_stack([np.ones(len(g)),-10*np.log10(np.maximum(dist,1.0)/100.0)])
    fitloss='smr' if loss=='median_smr' else loss
    be=line_fit_loss(X,y,fitloss); er=X@be-y
    return {'n':float(be[1]),'p100':float(be[0]),'rho':float(uv.rho_mean(er,fitloss)),'medae':float(np.median(np.abs(er)))}

def generic_view_score(H,sig,q,view,loss):
    vals=[]; fitloss='smr' if loss=='median_smr' else loss
    for f in H.engine.folds:
        if f.view!=view: continue
        X=f.design(q,False); Xt=f.design(q,True); y,yt=f.ys(sig); be=uv.fit(X,y,f.ncat,fitloss); er=Xt@be-yt
        if loss=='median_smr': vals.append(float(np.median(np.abs(er)) + np.sqrt(max(0,2*uv.rho_mean(er,'smr')))))
        else: vals.append(float(uv.rho_mean(er,loss)))
    return float(np.mean(vals))

def generic_branch_A(H,d,sig,loss):
    rows=[]
    for i in H.admissible_ids:
        q=H.engine.grid[i]; a2=sector_evidence(d,sig,q,2,loss); a3=sector_evidence(d,sig,q,3,loss)
        bh=int(a2['n']<=.5001 or a2['n']>=7.9999)+int(a3['n']<=.5001 or a3['n']>=7.9999)
        if loss=='median_smr': key=(bh,a2['medae']+a3['medae'],a2['rho']+a3['rho'])
        else: key=(bh,a2['rho']+a3['rho'],a2['medae']+a3['medae'])
        rows.append((key,int(i),q.copy()))
    return min(rows,key=lambda t:t[0])[1:]

def generic_branch_B(H,sig,loss):
    rows=[]
    for i in H.admissible_ids:
        q=H.engine.grid[i]; sp=generic_view_score(H,sig,q,'pool',loss); s18=generic_view_score(H,sig,q,'1800',loss)
        rows.append(((max(sp,s18),sp+s18,-H.info[i]/H.info_max),int(i),q.copy()))
    return min(rows,key=lambda t:t[0])[1:]

def generic_refine(H,sig,q0,loss,trust=None):
    q0=np.asarray(q0,float); R=float(hm.TRUST_RADIUS_M if trust is None else trust)
    if loss=='median_smr': return H._joint_refine(sig,q0)
    def obj(q):
        q=np.asarray(q,float); dd=np.abs(q-q0)
        if np.any(dd>R):return 1e6+float(np.sum(np.maximum(dd-R,0)**2))
        return H.engine.score_xy(sig,q,loss)
    r=minimize(obj,q0,method='Nelder-Mead',options={'maxiter':60,'maxfev':110,'xatol':.5,'fatol':1e-4})
    return np.asarray(r.x,float)

def locate_architecture_controlled(d,sig,loss,mode='full'):
    H=hm.HMRBS(d); ai,aq=generic_branch_A(H,d,sig,loss); bi,bq=generic_branch_B(H,sig,loss); I=hm.robust_moran_i(d,sig)
    if mode=='median_arch':
        chosen_i,chosen_q=ai,aq; branch='sector_evidence'
    else:
        if ai==bi: chosen_i,chosen_q,branch=ai,aq,'agreement'
        elif np.isfinite(I) and I>=hm.MORAN_THRESHOLD: chosen_i,chosen_q,branch=bi,bq,'crossview_minimax'
        else: chosen_i,chosen_q,branch=ai,aq,'sector_evidence'
    q=generic_refine(H,sig,chosen_q,loss)
    return q,{'branch':branch,'moran_i':float(I),'a_i':int(ai),'b_i':int(bi),'chosen_i':int(chosen_i)}

# ---------- sensitivity localizer ----------
def locate_median_with_params(d,sig,gamma=.03,trust=37.5,pair_radius=60.,alpha=.25):
    old=(hm.GEOMETRY_GAMMA,hm.TRUST_RADIUS_M,uv.R,uv.ALPHA)
    hm.GEOMETRY_GAMMA=float(gamma); hm.TRUST_RADIUS_M=float(trust); uv.R=float(pair_radius); uv.ALPHA=float(alpha)
    try:
        H=hm.HMRBS(d); med=H.median_propagation_basin(sig); q=H._joint_refine(sig,med['chosen']['q'])
        return q, {'admissible_n':len(H.admissible_ids),'grid_i':int(med['chosen']['i'])}
    finally:
        hm.GEOMETRY_GAMMA,hm.TRUST_RADIUS_M,uv.R,uv.ALPHA=old

def locate_full_moran_threshold(d,sig,thr=.15,k=3):
    old=(hm.MORAN_THRESHOLD,hm.MORAN_K); hm.MORAN_THRESHOLD=float(thr); hm.MORAN_K=int(k)
    try:
        H=hm.HMRBS(d); z=H.localize(sig); return np.array([z.x_m,z.y_m]), {'branch':z.branch,'moran_i':z.moran_i}
    finally: hm.MORAN_THRESHOLD,hm.MORAN_K=old

# ---------- landscapes ----------
def proposed_sector_score(d,sig,q):
    a2=sector_evidence(d,sig,q,2,'median_smr'); a3=sector_evidence(d,sig,q,3,'median_smr')
    return float(a2['medae']+a3['medae']), float(a2['rho']+a3['rho'])

def info_at_q(d,q,pair_radius=60.):
    old=uv.R; uv.R=float(pair_radius)
    try: P=uv.make_pairs(d,np.arange(len(d)),'pool')
    finally: uv.R=old
    if P is None or len(P)<2:return np.nan
    def gv(qq):
        x,y=qq;d2=np.hypot(P.x2.to_numpy()-x,P.y2.to_numpy()-y);d3=np.hypot(P.x3.to_numpy()-x,P.y3.to_numpy()-y)
        return -10*np.log10(np.maximum(d2,1)/np.maximum(d3,1))
    h=1.; gx=(gv((q[0]+h,q[1]))-gv((q[0]-h,q[1])))/(2*h); gy=(gv((q[0],q[1]+h))-gv((q[0],q[1]-h)))/(2*h); J=np.column_stack([gx,gy])
    return float(np.linalg.eigvalsh(J.T@J/len(J))[0])
