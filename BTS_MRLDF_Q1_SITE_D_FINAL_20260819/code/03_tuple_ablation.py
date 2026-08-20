#!/usr/bin/env python3
from __future__ import annotations
import os,sys,time
from pathlib import Path
os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('MKL_NUM_THREADS','1')
import numpy as np,pandas as pd
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;sys.path.insert(0,str(HERE))
import ultra_v52 as uv
from seb_dsl import SEBDSL,sector_fit
GT=np.array([348.92700212019815,0.23213400035643872])
KINDS=['impulsive','negative_nlos','positive_spike','spatial_nlos','mixed'];LEVELS=[.1,.2,.3,.4];MASTER=320260815

def load():
 d=pd.read_csv(ROOT/'local_raw_valid_audit.csv');d=d[(d.Accuracy<=30)&d.sector_family.isin([2,3])].copy().reset_index(drop=True);d['source_file']=d.source_file.astype(str);d['cell_id']=d.CellID.astype(str);return d

def corrupt(sig,d,kind,level,rng):
 x=np.asarray(sig,float).copy();n=len(x);m=max(1,int(round(level*n)));idx=np.arange(n)
 if kind=='impulsive':q=rng.choice(idx,m,False);x[q]+=rng.choice([-1,1],m)*rng.uniform(20,40,m)
 elif kind=='negative_nlos':q=rng.choice(idx,m,False);x[q]-=rng.uniform(10,30,m)
 elif kind=='positive_spike':q=rng.choice(idx,m,False);x[q]+=rng.uniform(10,30,m)
 elif kind=='spatial_nlos':c=int(rng.integers(0,n));dist=np.hypot(d.x_m.to_numpy()-d.iloc[c].x_m,d.y_m.to_numpy()-d.iloc[c].y_m);q=np.argsort(dist)[:m];x[q]-=rng.uniform(10,30,m)
 else:q=rng.choice(idx,m,False);h=m//2;x[q[:h]]-=rng.uniform(10,30,h);x[q[h:]]+=rng.choice([-1,1],m-h)*rng.uniform(20,40,m-h)
 return x

def seed(kind,level,rep):return MASTER+rep+int(level*1000)+sum(map(ord,kind))

def candidate_rows(H,sig):
 rows=[]
 for i in H.admissible_ids:
  q=H.engine.grid[int(i)];a2=sector_fit(H.data,sig,q,2);a3=sector_fit(H.data,sig,q,3)
  B=int(a2['n']<=.5001 or a2['n']>=7.9999)+int(a3['n']<=.5001 or a3['n']>=7.9999)
  rows.append(dict(i=int(i),q=q.copy(),B=B,M=a2['medae']+a3['medae'],S=a2['smr']+a3['smr'],D=H.engine.score_pre(sig,int(i),'smr')))
 return rows

def choose(rows,config):
 keys={
 'B_only':lambda r:(r['B'],),
 'M_only':lambda r:(r['M'],),
 'M_S':lambda r:(r['M'],r['S']),
 'B_M_S':lambda r:(r['B'],r['M'],r['S']),
 'full_B_M_S_D':lambda r:(r['B'],r['M'],r['S'],r['D'])}
 return min(rows,key=keys[config])

def main():
 d=load();H=SEBDSL(d);configs=['B_only','M_only','M_S','B_M_S','full_B_M_S_D'];raw=[]
 rows=candidate_rows(H,H.signal0)
 for c in configs:
  z=choose(rows,c);q=H.refine(H.signal0,z['q']);raw.append(dict(config=c,grid_i=z['i'],coarse_x=z['q'][0],coarse_y=z['q'][1],x_m=q[0],y_m=q[1],gt_error_m=float(np.linalg.norm(q-GT)),B=z['B'],M=z['M'],S=z['S'],D=z['D']))
 pd.DataFrame(raw).to_csv(ROOT/'results/tuple_ablation_raw.csv',index=False)
 # 200 paired synthetic realizations, coarse-basin metric to isolate ranking tuple.
 rr=[]
 for kind in KINDS:
  for lev in LEVELS:
   for rep in range(10):
    sig=corrupt(H.signal0,d,kind,lev,np.random.default_rng(seed(kind,lev,rep)));rows=candidate_rows(H,sig)
    for c in configs:
     z=choose(rows,c);q=np.asarray(z['q']);rr.append(dict(kind=kind,severity=lev,rep=rep,config=c,grid_i=z['i'],gt_error_m=float(np.linalg.norm(q-GT)),retain50=float(np.linalg.norm(q-GT)<=50)))
 allr=pd.DataFrame(rr);allr.to_csv(ROOT/'results/tuple_ablation_synthetic200_all.csv',index=False)
 overall=allr.groupby('config').agg(median_error_m=('gt_error_m','median'),mean_error_m=('gt_error_m','mean'),p90_error_m=('gt_error_m',lambda x:np.quantile(x,.9)),retain50=('retain50','mean')).reset_index();overall.to_csv(ROOT/'results/tuple_ablation_synthetic200_overall.csv',index=False)
 print(pd.DataFrame(raw).to_string(index=False));print('\n',overall.to_string(index=False))
if __name__=='__main__':main()
