#!/usr/bin/env python3
from __future__ import annotations
import os, sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np, pandas as pd
from scipy.optimize import minimize
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('MKL_NUM_THREADS','1')
ROOT=Path(__file__).resolve().parents[1]; OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'code'))
import ultra_v52 as uv
import seb_dsl_v2 as sv
GT=np.array([348.92700212019815,0.23213400035643872],float)
P100_BOUNDS=(-240.,-30.); N_BOUNDS=(1.,6.); LOSSES=['l2','huber','softl1','cauchy','smr','mrldf_l2']

def corrupt(sig,d,kind,level,rng):
    x=np.asarray(sig,float).copy(); n=len(x); m=max(1,int(round(level*n))); idx=np.arange(n)
    if kind=='impulsive': q=rng.choice(idx,m,False); x[q]+=rng.choice([-1,1],m)*rng.uniform(20,40,m)
    elif kind=='negative_nlos': q=rng.choice(idx,m,False); x[q]-=rng.uniform(10,30,m)
    elif kind=='positive_spike': q=rng.choice(idx,m,False); x[q]+=rng.uniform(10,30,m)
    elif kind=='spatial_nlos':
        c=int(rng.integers(0,n)); dist=np.hypot(d.x_m.to_numpy()-d.iloc[c].x_m,d.y_m.to_numpy()-d.iloc[c].y_m); q=np.argsort(dist)[:m]; x[q]-=rng.uniform(10,30,m)
    elif kind=='mixed': q=rng.choice(idx,m,False); h=m//2; x[q[:h]]-=rng.uniform(10,30,h); x[q[h:]]+=rng.choice([-1,1],m-h)*rng.uniform(20,40,m-h)
    return x

def lower_med_abs(e):
    a=np.abs(np.asarray(e,float)); k=(len(a)-1)//2; return float(np.partition(a,k)[k])

def rho(e,loss): return lower_med_abs(e) if loss=='mrldf_l2' else uv.rho_mean(e,loss)

def fit_theta(X,y,loss,prior=(-80.,2.),lam=.001):
    X=np.asarray(X,float); y=np.asarray(y,float); prior=np.asarray(prior,float)
    ls=np.linalg.lstsq(X,y,rcond=None)[0]; ls=np.array([np.clip(ls[0],*P100_BOUNDS),np.clip(ls[1],*N_BOUNDS)])
    starts=[prior,ls,np.array([np.clip(np.median(y),*P100_BOUNDS),2.]),np.array([-70.,3.])]
    def obj(th):
        v=rho(X@th-y,loss)
        if loss=='mrldf_l2': v += lam*float(np.dot(th-prior,th-prior))
        return float(v)
    best=None
    for s in starts:
        r=minimize(obj,np.asarray(s,float),method='Powell',bounds=[P100_BOUNDS,N_BOUNDS],options={'maxiter':100,'xtol':1e-5,'ftol':1e-7}); v=obj(r.x)
        if best is None or v<best[0]: best=(v,np.asarray(r.x,float))
    th=best[1]; return th,float(np.median(np.abs(X@th-y)))

def sec(H,sig,q,s,loss,prior=(-80.,2.),lam=.001):
    d=H.data; idx=np.where((d.sector_family.to_numpy()==s)&(d.carrier.to_numpy()==1800))[0]; g=d.iloc[idx]; y=np.asarray(sig,float)[idx]
    dist=np.hypot(g.x_m.to_numpy()-q[0],g.y_m.to_numpy()-q[1]); X=np.column_stack([np.ones(len(g)),-10*np.log10(np.maximum(dist,1.)/100.)]); return fit_theta(X,y,loss,prior,lam)

def localize(H,sig,loss,prior=(-80.,2.),lam=.001):
    rows=[]
    for i in H.admissible_ids:
        q=H.engine.grid[int(i)]; t2,m2=sec(H,sig,q,2,loss,prior,lam); t3,m3=sec(H,sig,q,3,loss,prior,lam)
        B=int(t2[1]<=1.0001 or t2[1]>=5.9999)+int(t3[1]<=1.0001 or t3[1]>=5.9999); rows.append((B,m2+m3,int(i),np.asarray(q,float)))
    B,M,gi,q0=min(rows,key=lambda z:(z[0],z[1])); return np.asarray(H.refine(sig,q0),float)

def make_H(gamma=.03,trust=37.5):
    sv.GEOMETRY_GAMMA=float(gamma); sv.TRUST_RADIUS_M=float(trust)
    d=sv.prepare_raw(pd.read_csv(ROOT/'data'/'local_raw_valid_audit.csv')); return d,sv.SEBDSLv2(d)

def load_meta():
    primary=pd.read_csv(ROOT/'results'/'raw200_architecture_controlled_all.csv')
    px=primary.pivot(index='global_index',columns='sector_estimator',values='x_m'); py=primary.pivot(index='global_index',columns='sector_estimator',values='y_m'); mask=np.zeros(len(px),bool)
    for b in [c for c in px.columns if c!='mrldf_l2']: mask |= (np.hypot(px[b]-px['mrldf_l2'],py[b]-py['mrldf_l2'])>1e-6).to_numpy()
    hard=px.index[mask].tolist(); meta=primary[(primary.global_index.isin(hard))&(primary.sector_estimator=='mrldf_l2')][['global_index','kind','severity','rep','seed']].sort_values('global_index')
    conv=primary[(primary.global_index.isin(hard))&(primary.sector_estimator!='mrldf_l2')].groupby('global_index').gt_error_m.min().to_dict()
    return hard,meta.to_dict('records'),conv

def run_core(cfg):
    lam,p0,n0,meta,conv=cfg; d,H=make_H(); s0=H.signal0.copy(); errs=[]; wins=[]
    for r in meta:
        sig=corrupt(s0,d,r['kind'],float(r['severity']),np.random.default_rng(int(r['seed']))); q=localize(H,sig,'mrldf_l2',(p0,n0),lam); e=float(np.linalg.norm(q-GT)); errs.append(e); wins.append(e<float(conv[int(r['global_index'])]))
    bc=np.mean([conv[int(r['global_index'])] for r in meta])
    return dict(lambda_MR=lam,prior_P100=p0,prior_n=n0,n_hard=len(errs),mean_error_m=np.mean(errs),median_error_m=np.median(errs),p90_error_m=np.quantile(errs,.9),mean_best_conventional_m=bc,mean_gain_vs_best_conventional_m=bc-np.mean(errs),paired_win_rate=np.mean(wins))

def run_geom(cfg):
    typ,gam,tr,meta=cfg; d,H=make_H(gam,tr); s0=H.signal0.copy(); out=[]
    signals=[]
    for r in meta: signals.append(corrupt(s0,d,r['kind'],float(r['severity']),np.random.default_rng(int(r['seed']))))
    for loss in LOSSES:
        ee=[float(np.linalg.norm(localize(H,sig,loss)-GT)) for sig in signals]
        out.append(dict(config_type=typ,gamma=gam,trust_radius_m=tr,method=loss,n_hard=len(ee),mean_error_m=np.mean(ee),median_error_m=np.median(ee),p90_error_m=np.quantile(ee,.9),retain50=np.mean(np.asarray(ee)<=50)))
    return out

def main():
    hard,meta,conv=load_meta(); pd.DataFrame(meta).to_csv(OUT/'siteb_tail_disagreement_trial_ids.csv',index=False)
    core_cfg=[(lam,p0,n0,meta,conv) for lam in [.0005,.001,.002] for p0 in [-85.,-80.,-75.] for n0 in [1.5,2.,2.5]]
    core=[]
    with ProcessPoolExecutor(max_workers=min(9,os.cpu_count() or 1)) as ex:
        fut=[ex.submit(run_core,c) for c in core_cfg]
        for f in as_completed(fut): core.append(f.result())
    core=pd.DataFrame(core).sort_values(['lambda_MR','prior_P100','prior_n']); core.to_csv(OUT/'siteb_core_parameter_factorial_tail.csv',index=False)
    cs=pd.DataFrame([{'configs':len(core),'min_mean_gain_vs_best_conventional_m':core.mean_gain_vs_best_conventional_m.min(),'median_mean_gain_vs_best_conventional_m':core.mean_gain_vs_best_conventional_m.median(),'max_mean_gain_vs_best_conventional_m':core.mean_gain_vs_best_conventional_m.max(),'fraction_configs_positive_mean_gain':np.mean(core.mean_gain_vs_best_conventional_m>0),'min_paired_win_rate':core.paired_win_rate.min(),'median_paired_win_rate':core.paired_win_rate.median(),'max_paired_win_rate':core.paired_win_rate.max()}]); cs.to_csv(OUT/'siteb_core_parameter_factorial_summary.csv',index=False)
    geom_cfg=[('gamma',.01,37.5,meta),('gamma',.03,37.5,meta),('gamma',.10,37.5,meta),('trust',.03,25.,meta),('trust',.03,50.,meta),('trust',.03,75.,meta)]
    grow=[]
    with ProcessPoolExecutor(max_workers=min(6,os.cpu_count() or 1)) as ex:
        fut=[ex.submit(run_geom,c) for c in geom_cfg]
        for f in as_completed(fut): grow.extend(f.result())
    gd=pd.DataFrame(grow).sort_values(['config_type','gamma','trust_radius_m','method']); gd.to_csv(OUT/'siteb_geometry_trust_tail_all_methods.csv',index=False)
    gs=[]
    for (typ,gam,tr),z in gd.groupby(['config_type','gamma','trust_radius_m']):
        mr=float(z[z.method=='mrldf_l2'].mean_error_m.iloc[0]); bc=float(z[z.method!='mrldf_l2'].mean_error_m.min()); gs.append(dict(config_type=typ,gamma=gam,trust_radius_m=tr,mr_mean_m=mr,best_conventional_mean_m=bc,gain_m=bc-mr,mr_best=int(mr<bc)))
    gs=pd.DataFrame(gs); gs.to_csv(OUT/'siteb_geometry_trust_tail_summary.csv',index=False)
    print('Hard trials:',hard); print('\nCORE\n',cs.to_string(index=False)); print('\nGEOM\n',gs.to_string(index=False))
if __name__=='__main__': main()
