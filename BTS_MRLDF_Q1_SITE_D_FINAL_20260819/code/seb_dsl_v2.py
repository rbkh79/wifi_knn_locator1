#!/usr/bin/env python3
"""SEB-DSL v2: GT-free geometry-gated sector-evidence basin proposal.

Reviewer-driven simplifications:
- no Moran/cross-view arbitration;
- pair radius is selected by a GT-free sample-adequacy rule;
- analytic distance-ratio Jacobian;
- basin ranking uses only physical boundary violations + sector MedAE;
- SMR/log-cosh is used for robust sector parameter fitting;
- all physically valid RSRP rows are retained;
- refinement stays bounded around the selected basin and uses held-out differential evidence.
"""
from __future__ import annotations
import numpy as np, pandas as pd
from scipy.optimize import minimize
import ultra_v52 as uv

GEOMETRY_GAMMA=0.03
TRUST_RADIUS_M=37.5
RADIUS_CANDIDATES=(30.,45.,60.,75.,90.,120.)
MIN_TRAIN_PER_PARAMETER=5.0
MIN_TEST_PAIRS=20
MIN_FOLDS=4


def prepare_raw(df):
    d=df.copy();d=d[(d['Accuracy']<=30)&d['sector_family'].isin([2,3])].copy();d['source_file']=d['source_file'].astype(str);d['cell_id']=d['CellID'].astype(str);return d.reset_index(drop=True)

def choose_pair_radius(data):
    old=uv.R; audit=[]
    try:
        for r in RADIUS_CANDIDATES:
            uv.R=float(r); E=uv.Engine(data)
            ratios=[len(f.ia)/(f.ncat+5) for f in E.folds]; tests=[len(f.iat) for f in E.folds]
            ok=(len(E.folds)>=MIN_FOLDS and ratios and min(ratios)>=MIN_TRAIN_PER_PARAMETER and min(tests)>=MIN_TEST_PAIRS)
            audit.append(dict(radius_m=r,n_folds=len(E.folds),min_train_per_parameter=min(ratios) if ratios else np.nan,min_test_pairs=min(tests) if tests else 0,eligible=bool(ok)))
            if ok:return float(r),audit
    finally: uv.R=old
    return None,audit

def _smr_line_fit(X,y,max_iter=40):
    be=np.linalg.lstsq(X,y,rcond=None)[0];be[1]=np.clip(be[1],.5,8.)
    for _ in range(max_iter):
        e=X@be-y;w=uv.weights(e,'smr');nb=np.linalg.lstsq(X.T@(w[:,None]*X)+1e-6*np.eye(2),X.T@(w*y),rcond=None)[0];nb[1]=np.clip(nb[1],.5,8.)
        if np.linalg.norm(nb-be)<1e-7:be=nb;break
        be=nb
    return be

def sector_fit(data,signal,q,sector):
    idx=np.where((data.sector_family.to_numpy()==sector)&(data.carrier.to_numpy()==1800))[0];g=data.iloc[idx];y=np.asarray(signal,float)[idx]
    dist=np.hypot(g.x_m.to_numpy()-q[0],g.y_m.to_numpy()-q[1]);X=np.column_stack([np.ones(len(g)),-10*np.log10(np.maximum(dist,1.)/100.)]);be=_smr_line_fit(X,y);e=X@be-y
    return dict(p100=float(be[0]),n=float(be[1]),medae=float(np.median(np.abs(e))),smr=float(uv.rho_mean(e,'smr')),n_rows=int(len(y)))

class SEBDSLv2:
    def __init__(self,data):
        self.data=data.reset_index(drop=True).copy(); self.radius_m,self.radius_audit=choose_pair_radius(self.data)
        if self.radius_m is None: raise ValueError('Ineligible data: minimum pair/fold support is not satisfied by any pre-specified radius.')
        self._oldR=uv.R; uv.R=self.radius_m
        self.engine=uv.Engine(self.data);self.signal0=self.engine.sig0.copy();self._geometry_gate()
    def _geometry_gate(self):
        P=uv.make_pairs(self.data,np.arange(len(self.data)),'pool')
        if P is None or len(P)<2:raise ValueError('Insufficient differential pairs')
        info=[];c=10.0/np.log(10.0)
        for q in self.engine.grid:
            b=np.asarray(q,float);p2=P[['x2','y2']].to_numpy(float);p3=P[['x3','y3']].to_numpy(float)
            v2=b-p2;v3=b-p3;d2sq=np.maximum(np.sum(v2*v2,axis=1),1.0);d3sq=np.maximum(np.sum(v3*v3,axis=1),1.0)
            J=-c*(v2/d2sq[:,None]-v3/d3sq[:,None]);info.append(float(np.linalg.eigvalsh(J.T@J/len(J))[0]))
        self.info=np.asarray(info);self.info_max=float(self.info.max());self.admissible_ids=np.where(self.info>=GEOMETRY_GAMMA*self.info_max)[0]
    def heldout_scores(self,signal,q):
        meds,sms=[],[]
        for f in self.engine.folds:
            X=f.design(q,False);Xt=f.design(q,True);y,yt=f.ys(signal);be=uv.fit(X,y,f.ncat,'smr');e=Xt@be-yt;meds.append(float(np.median(np.abs(e))));sms.append(float(uv.rho_mean(e,'smr')))
        return (float(np.mean(meds)),float(np.mean(sms))) if meds else (np.inf,np.inf)
    def choose_basin(self,signal):
        rows=[]
        for i in self.admissible_ids:
            q=self.engine.grid[int(i)];a2=sector_fit(self.data,signal,q,2);a3=sector_fit(self.data,signal,q,3);B=int(a2['n']<=.5001 or a2['n']>=7.9999)+int(a3['n']<=.5001 or a3['n']>=7.9999);M=a2['medae']+a3['medae'];rows.append(dict(i=int(i),q=q.copy(),sector2=a2,sector3=a3,boundary_hits=B,medae_sum=M,info_rel=float(self.info[int(i)]/self.info_max)))
        return min(rows,key=lambda r:(r['boundary_hits'],r['medae_sum']))
    def refine(self,signal,q0):
        q0=np.asarray(q0,float);M0,S0=self.heldout_scores(signal,q0);M0=max(M0,1e-9);S0=max(S0,1e-9)
        def obj(q):
            q=np.asarray(q,float);d=np.abs(q-q0)
            if np.any(d>TRUST_RADIUS_M):return 1e6+float(np.sum(np.maximum(d-TRUST_RADIUS_M,0)**2))
            M,S=self.heldout_scores(signal,q);return M/M0+S/S0
        r=minimize(obj,q0,method='Nelder-Mead',options={'maxiter':70,'maxfev':120,'xatol':.25,'fatol':1e-5});return np.asarray(r.x,float)
    def localize(self,signal=None):
        sig=self.signal0 if signal is None else np.asarray(signal,float)
        basin=self.choose_basin(sig)
        q=self.refine(sig,basin['q'])

        # Refit sector propagation parameters at the FINAL refined BTS coordinate.
        # Coarse-basin parameters are retained separately for auditability.
        final_sector2=sector_fit(self.data,sig,q,2)
        final_sector3=sector_fit(self.data,sig,q,3)
        final_boundary_hits=(
            int(final_sector2['n']<=.5001 or final_sector2['n']>=7.9999)
            + int(final_sector3['n']<=.5001 or final_sector3['n']>=7.9999)
        )

        return dict(
            x_m=float(q[0]),y_m=float(q[1]),
            coarse_grid_index=int(basin['i']),
            coarse_x_m=float(basin['q'][0]),coarse_y_m=float(basin['q'][1]),
            pair_radius_m=self.radius_m,
            admissible_candidates=int(len(self.admissible_ids)),
            sector2=final_sector2,sector3=final_sector3,
            coarse_sector2=basin['sector2'],coarse_sector3=basin['sector3'],
            boundary_hits=final_boundary_hits,
            coarse_boundary_hits=basin['boundary_hits'],
            medae_sum=float(final_sector2['medae']+final_sector3['medae']),
            coarse_medae_sum=basin['medae_sum'])
