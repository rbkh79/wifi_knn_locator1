#!/usr/bin/env python3
from __future__ import annotations
import sys, numpy as np, pandas as pd
from pathlib import Path
from scipy.optimize import minimize
ROOT=Path(__file__).resolve().parent.parent;sys.path.insert(0,str(ROOT/'code'))
import ultra_v52 as uv
from seb_dsl import SEBDSL,sector_fit
GT=np.array([348.92700212019815,0.23213400035643872])

def load():
 d=pd.read_csv(ROOT/'local_raw_valid_audit.csv');d=d[(d.Accuracy<=30)&d.sector_family.isin([2,3])].copy().reset_index(drop=True);d['source_file']=d.source_file.astype(str);d['cell_id']=d.CellID.astype(str);return d

def geometry_ids(d,gamma=.03):
 # no fold dependency: form all-data pool pairs only for geometry.
 P=uv.make_pairs(d,np.arange(len(d)),'pool');xs=np.arange(d.x_m.min()-50,d.x_m.max()+51,75);ys=np.arange(d.y_m.min()-50,d.y_m.max()+51,75);grid=np.array([(x,y) for y in ys for x in xs],float)
 def gvec(q):
  x,y=q;da=np.hypot(P.x2.to_numpy()-x,P.y2.to_numpy()-y);db=np.hypot(P.x3.to_numpy()-x,P.y3.to_numpy()-y);return -10*np.log10(np.maximum(da,1)/np.maximum(db,1))
 info=[]
 for q in grid:
  x,y=q;gx=(gvec((x+1,y))-gvec((x-1,y)))/2;gy=(gvec((x,y+1))-gvec((x,y-1)))/2;J=np.column_stack([gx,gy]);info.append(np.linalg.eigvalsh(J.T@J/len(J))[0])
 info=np.array(info);ids=np.where(info>=gamma*info.max())[0];return grid,ids,info

def evidence(d,sig,q):
 a2=sector_fit(d,sig,np.asarray(q),2);a3=sector_fit(d,sig,np.asarray(q),3);B=int(a2['n']<=.5001 or a2['n']>=7.9999)+int(a3['n']<=.5001 or a3['n']>=7.9999);return B,a2['medae']+a3['medae'],a2['smr']+a3['smr']

def localize(d,mode='M',trust=37.5):
 sig=d.signal.to_numpy(float);grid,ids,info=geometry_ids(d);rows=[]
 for i in ids:
  B,M,S=evidence(d,sig,grid[i]);rows.append((B,M,S,int(i)))
 z=min(rows,key=lambda a:(a[0],a[1]));q0=grid[z[3]].copy();M0=max(z[1],1e-8);S0=max(z[2],1e-8)
 def obj(q):
  if np.any(np.abs(np.asarray(q)-q0)>trust):return 1e6+np.sum(np.maximum(np.abs(np.asarray(q)-q0)-trust,0)**2)
  B,M,S=evidence(d,sig,q)
  return (1000*B + M/M0) if mode=='M' else (1000*B + M/M0 + S/S0)
 r=minimize(obj,q0,method='Nelder-Mead',options={'maxiter':80,'maxfev':150,'xatol':.25,'fatol':1e-5});return r.x,q0,len(ids)

def main():
 d=load();rows=[]
 for mode in ['M','M_plus_S']:
  q,q0,n=localize(d,mode);rows.append(dict(heldout='none',mode=mode,x_m=q[0],y_m=q[1],gt_error_m=np.linalg.norm(q-GT),coarse_x=q0[0],coarse_y=q0[1],admissible=n))
  for s in sorted(d.source_file.unique()):
   dd=d[d.source_file!=s].copy().reset_index(drop=True)
   try:q,q0,n=localize(dd,mode);rows.append(dict(heldout=s,mode=mode,x_m=q[0],y_m=q[1],gt_error_m=np.linalg.norm(q-GT),coarse_x=q0[0],coarse_y=q0[1],admissible=n))
   except Exception as e:rows.append(dict(heldout=s,mode=mode,x_m=np.nan,y_m=np.nan,gt_error_m=np.nan,coarse_x=np.nan,coarse_y=np.nan,admissible=0,error=str(e)))
 out=pd.DataFrame(rows);out.to_csv(ROOT/'results/sector_refine_loso.csv',index=False);print(out.to_string(index=False))
if __name__=='__main__':main()
