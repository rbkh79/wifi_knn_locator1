import os,math,sys,time
os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('MKL_NUM_THREADS','1')
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree
ALPHA=.25;R=60.;K=2;LAM=.3;HUBER_DELTA=3.;CAUCHY_C=8.;SOFT_F=3.;GRID_STEP=75.;GRID_EXPAND=50.

def candidate_grid(d,step=GRID_STEP,expand=GRID_EXPAND,phase_anchor_expand=GRID_EXPAND):
 # Keep lattice phase fixed when only the search extent changes.
 x0=float(d.x_m.min()-phase_anchor_expand);y0=float(d.y_m.min()-phase_anchor_expand)
 xmin,xmax=float(d.x_m.min()-expand),float(d.x_m.max()+expand)
 ymin,ymax=float(d.y_m.min()-expand),float(d.y_m.max()+expand)
 kx0=int(np.ceil((xmin-x0)/step));kx1=int(np.floor((xmax-x0)/step))
 ky0=int(np.ceil((ymin-y0)/step));ky1=int(np.floor((ymax-y0)/step))
 xs=x0+step*np.arange(kx0,kx1+1);ys=y0+step*np.arange(ky0,ky1+1)
 return np.array([(x,y) for y in ys for x in xs],float)

def rho_mean(e,loss):
 e=np.asarray(e,float);a=np.abs(e)
 if loss=='l2':return float(np.mean(.5*e*e))
 if loss=='huber':return float(np.mean(np.where(a<=HUBER_DELTA,.5*e*e,HUBER_DELTA*(a-.5*HUBER_DELTA))))
 if loss=='cauchy':return float(np.mean(.5*CAUCHY_C**2*np.log1p((e/CAUCHY_C)**2)))
 if loss=='softl1':return float(np.mean(SOFT_F**2*(np.sqrt(1+(e/SOFT_F)**2)-1)))
 if loss=='smr':
  z=ALPHA*e;return float(np.mean((np.logaddexp(z,-z)-np.log(2))/(ALPHA**2)))
 raise ValueError(loss)

def weights(e,loss):
 a=np.abs(e);eps=1e-9
 if loss=='l2':return np.ones_like(e)
 if loss=='huber':return np.where(a<=HUBER_DELTA,1.,HUBER_DELTA/np.maximum(a,eps))
 if loss=='cauchy':return 1/(1+(e/CAUCHY_C)**2)
 if loss=='softl1':return 1/np.sqrt(1+(e/SOFT_F)**2)
 if loss=='smr':
  z=ALPHA*e;w=np.ones_like(z);m=np.abs(z)>1e-8;w[m]=np.tanh(z[m])/z[m];return w
 raise ValueError(loss)

def solve(A,b):
 try:return np.linalg.solve(A,b)
 except:return np.linalg.lstsq(A,b,rcond=None)[0]

def fit(X,y,ncat,loss,iters=25,mask=None):
 if mask is not None:X=X[mask];y=y[mask]
 p=X.shape[1];pen=np.zeros(p);pen[ncat:ncat+4]=LAM
 eye=np.diag(pen)+1e-6*np.eye(p);be=solve(X.T@X+eye,X.T@y);be[-1]=np.clip(be[-1],.5,8.)
 for _ in range(iters):
  e=X@be-y;w=weights(e,loss);nb=solve(X.T@(w[:,None]*X)+eye,X.T@(w*y));nb[-1]=np.clip(nb[-1],.5,8.)
  if np.linalg.norm(nb-be)<1e-7:be=nb;break
  be=nb
 return be

class Fold:
 def __init__(self,view,held,A,B,cats):
  self.view=view;self.held=held;self.cats=cats;self.ncat=len(cats)
  self.ia=A.ia.to_numpy(int);self.ib=A.ib.to_numpy(int);self.iat=B.ia.to_numpy(int);self.ibt=B.ib.to_numpy(int)
  self.train=np.array([A.x2,A.y2,A.x3,A.y3,A.xm,A.ym]).T.astype(float)
  self.test=np.array([B.x2,B.y2,B.x3,B.y3,B.xm,B.ym]).T.astype(float)
  self.ct=A.ctype.to_numpy();self.ctt=B.ctype.to_numpy()
 def ys(self,sig):return sig[self.ia]-sig[self.ib],sig[self.iat]-sig[self.ibt]
 def design(self,xy,test=False):
  xb,yb=xy;P=self.test if test else self.train;ct=self.ctt if test else self.ct
  x2,y2,x3,y3,xm,ym=P.T;th=np.arctan2(xm-xb,ym-yb) # radians already, same orientation as original bearing after cos/sin
  cols=[(ct==c).astype(float) for c in self.cats]
  cols += [np.cos(th),np.sin(th),np.cos(2*th),np.sin(2*th)]
  d2=np.hypot(x2-xb,y2-yb);d3=np.hypot(x3-xb,y3-yb);cols.append(-10*np.log10(np.maximum(d2,1.)/np.maximum(d3,1.)))
  return np.column_stack(cols)

def make_pairs(d,idxs,view):
 sub=d.iloc[idxs];A=sub[sub.sector_family==2];B=sub[sub.sector_family==3]
 if view=='1800':A=A[A.carrier==1800];B=B[B.carrier==1800]
 if not len(A) or not len(B):return None
 dist,ix=cKDTree(B[['x_m','y_m']]).query(A[['x_m','y_m']]);rows=[];Br=B.reset_index()
 Ar=A.reset_index()
 for i,(dd,j) in enumerate(zip(dist,ix)):
  if dd<=R:
   a=Ar.iloc[i];b=Br.iloc[int(j)];rows.append(dict(ia=int(a['index']),ib=int(b['index']),x2=float(a.x_m),y2=float(a.y_m),x3=float(b.x_m),y3=float(b.y_m),ctype=f'{int(a.carrier)}-{int(b.carrier)}',xm=float((a.x_m+b.x_m)/2),ym=float((a.y_m+b.y_m)/2)))
 return pd.DataFrame(rows) if rows else None

class Engine:
 def __init__(self,d):
  self.d=d.reset_index(drop=True);self.sig0=self.d.signal.to_numpy(float);self.folds=[]
  for view in ['pool','1800']:
   for held in sorted(self.d.source_file.astype(str).unique()):
    tridx=np.where(self.d.source_file.astype(str).to_numpy()!=held)[0];teidx=np.where(self.d.source_file.astype(str).to_numpy()==held)[0]
    A=make_pairs(self.d,tridx,view);B=make_pairs(self.d,teidx,view)
    if A is None or B is None:continue
    cats=sorted(A.ctype.unique())
    if not set(B.ctype.unique()).issubset(cats):continue
    self.folds.append(Fold(view,held,A,B,cats))
  self.grid=candidate_grid(self.d)
  self.gX=[[(f.design(q,False),f.design(q,True)) for f in self.folds] for q in self.grid]
 def score_pre(self,sig,gi,loss,masks=None,ret_err=False):
  by={'pool':[],'1800':[]};errs=[]
  for k,f in enumerate(self.folds):
   X,Xt=self.gX[gi][k];y,yt=f.ys(sig);mask=masks.get((f.view,f.held)) if masks else None;be=fit(X,y,f.ncat,'smr' if masks else loss,mask=mask);e=Xt@be-yt;by[f.view].append(rho_mean(e,'smr' if masks else loss));errs.extend(e)
  sc=float(np.mean([np.mean(v) for v in by.values() if v]))
  if ret_err:
   e=np.asarray(errs);return sc,float(np.sqrt(np.mean(e*e))),float(np.mean(np.abs(e)))
  return sc
 def score_xy(self,sig,xy,loss,masks=None,ret_err=False):
  xy=np.asarray(xy,float)
  if (not np.all(np.isfinite(xy))) or np.any(np.abs(xy)>5000):
   return (1e12,1e6,1e6) if ret_err else 1e12
  by={'pool':[],'1800':[]};errs=[]
  for f in self.folds:
   X=f.design(xy,False);Xt=f.design(xy,True);y,yt=f.ys(sig);mask=masks.get((f.view,f.held)) if masks else None;be=fit(X,y,f.ncat,'smr' if masks else loss,mask=mask);e=Xt@be-yt;by[f.view].append(rho_mean(e,'smr' if masks else loss));errs.extend(e)
  sc=float(np.mean([np.mean(v) for v in by.values() if v]))
  if ret_err:
   e=np.asarray(errs);return sc,float(np.sqrt(np.mean(e*e))),float(np.mean(np.abs(e)))
  return sc
 def localize(self,sig,loss,maxiter=80):
  ss=np.array([self.score_pre(sig,i,loss) for i in range(len(self.grid))]);q0=self.grid[int(np.argmin(ss))]
  r=minimize(lambda q:self.score_xy(sig,q,loss),q0,method='Nelder-Mead',options={'maxiter':maxiter,'maxfev':140,'xatol':.5,'fatol':1e-4});sc,rm,ma=self.score_xy(sig,r.x,loss,ret_err=True)
  return dict(method=loss,x_m=float(r.x[0]),y_m=float(r.x[1]),cv_score=sc,heldout_rmse=rm,heldout_mae=ma)


if __name__=='__main__':
 d=pd.read_csv('/mnt/data/prepared_site_V52_canonical.csv');e=Engine(d);print('folds',[(f.view,f.held,len(f.ia),len(f.iat),f.cats) for f in e.folds]);
 t=time.time();out={}
 for m in ['l2','huber','softl1','cauchy','smr']:
  z=e.localize(e.sig0,m);out[m]=z;print(m,z,'sec',time.time()-t);t=time.time()
 z=e.am_refine(e.sig0,(out['smr']['x_m'],out['smr']['y_m']));print('am',z,'sec',time.time()-t)
