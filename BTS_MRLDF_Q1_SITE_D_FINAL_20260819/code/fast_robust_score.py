from __future__ import annotations
import numpy as np
from numba import njit
from numba.typed import List
import ultra_v52 as uv

ALPHA=uv.ALPHA; LAM=uv.LAM; HUBER_DELTA=uv.HUBER_DELTA; CAUCHY_C=uv.CAUCHY_C; SOFT_F=uv.SOFT_F
LOSS_CODE={'l2':0,'huber':1,'softl1':2,'cauchy':3,'smr':4}

@njit(cache=True)
def _weights(e,code):
    n=e.size; w=np.empty(n,np.float64)
    for i in range(n):
        v=e[i]; a=abs(v)
        if code==0: w[i]=1.0
        elif code==1: w[i]=1.0 if a<=HUBER_DELTA else HUBER_DELTA/max(a,1e-9)
        elif code==2: w[i]=1.0/np.sqrt(1.0+(v/SOFT_F)**2)
        elif code==3: w[i]=1.0/(1.0+(v/CAUCHY_C)**2)
        else:
            z=ALPHA*v
            w[i]=1.0 if abs(z)<=1e-8 else np.tanh(z)/z
    return w

@njit(cache=True)
def _rho_mean(e,code):
    s=0.0; n=e.size
    for i in range(n):
        v=e[i]; a=abs(v)
        if code==0: s += .5*v*v
        elif code==1: s += .5*v*v if a<=HUBER_DELTA else HUBER_DELTA*(a-.5*HUBER_DELTA)
        elif code==2: s += SOFT_F**2*(np.sqrt(1.0+(v/SOFT_F)**2)-1.0)
        elif code==3: s += .5*CAUCHY_C**2*np.log1p((v/CAUCHY_C)**2)
        else:
            z=ALPHA*v; az=abs(z)
            # stable log(cosh(z)) = |z| + log1p(exp(-2|z|)) - log(2)
            s += (az + np.log1p(np.exp(-2.0*az)) - np.log(2.0))/(ALPHA**2)
    return s/n

@njit(cache=True)
def _design(P,ct,ncat,xb,yb):
    n=P.shape[0]; p=ncat+5; X=np.empty((n,p),np.float64)
    for i in range(n):
        for j in range(ncat): X[i,j]=1.0 if ct[i]==j else 0.0
        x2,y2,x3,y3,xm,ym=P[i,0],P[i,1],P[i,2],P[i,3],P[i,4],P[i,5]
        th=np.arctan2(xm-xb,ym-yb)
        X[i,ncat]=np.cos(th);X[i,ncat+1]=np.sin(th);X[i,ncat+2]=np.cos(2*th);X[i,ncat+3]=np.sin(2*th)
        d2=max(np.hypot(x2-xb,y2-yb),1.0); d3=max(np.hypot(x3-xb,y3-yb),1.0)
        X[i,ncat+4]=-10.0*np.log10(d2/d3)
    return X

@njit(cache=True)
def _fit(X,y,ncat,code,iters=25):
    p=X.shape[1]
    A=X.T@X; b=X.T@y
    for j in range(p): A[j,j]+=1e-6
    for j in range(ncat,ncat+4): A[j,j]+=LAM
    be=np.linalg.solve(A,b); be[-1]=min(max(be[-1],.5),8.0)
    for _ in range(iters):
        e=X@be-y; w=_weights(e,code)
        A=X.T@(w.reshape((-1,1))*X); b=X.T@(w*y)
        for j in range(p): A[j,j]+=1e-6
        for j in range(ncat,ncat+4): A[j,j]+=LAM
        nb=np.linalg.solve(A,b); nb[-1]=min(max(nb[-1],.5),8.0)
        if np.sqrt(np.sum((nb-be)**2))<1e-7:
            be=nb; break
        be=nb
    return be

@njit(cache=True)
def score_xy_numba(xb,yb,code,Ptr,Pte,ctr,cte,ncats,ytr,yte,views):
    # average within view, then across views as original Engine.score_xy
    s0=0.0;n0=0;s1=0.0;n1=0
    for k in range(len(Ptr)):
        X=_design(Ptr[k],ctr[k],ncats[k],xb,yb); Xt=_design(Pte[k],cte[k],ncats[k],xb,yb)
        be=_fit(X,ytr[k],ncats[k],code); e=Xt@be-yte[k]; z=_rho_mean(e,code)
        if views[k]==0: s0+=z;n0+=1
        else: s1+=z;n1+=1
    nv=0; total=0.0
    if n0>0: total+=s0/n0;nv+=1
    if n1>0: total+=s1/n1;nv+=1
    return total/nv

class FastEngine:
    def __init__(self,E):
        self.E=E
        self.Ptr=List();self.Pte=List();self.ctr=List();self.cte=List();self.ncats=np.empty(len(E.folds),np.int64);self.views=np.empty(len(E.folds),np.int64)
        for k,f in enumerate(E.folds):
            cats={c:i for i,c in enumerate(f.cats)}
            self.Ptr.append(np.ascontiguousarray(f.train,dtype=np.float64)); self.Pte.append(np.ascontiguousarray(f.test,dtype=np.float64))
            self.ctr.append(np.ascontiguousarray(np.array([cats[c] for c in f.ct],dtype=np.int64))); self.cte.append(np.ascontiguousarray(np.array([cats[c] for c in f.ctt],dtype=np.int64)))
            self.ncats[k]=f.ncat; self.views[k]=0 if f.view=='pool' else 1
        self._idx=[(f.ia.copy(),f.ib.copy(),f.iat.copy(),f.ibt.copy()) for f in E.folds]
        # compile with clean signal
        ys=self.make_y(E.sig0); score_xy_numba(0.0,0.0,1,self.Ptr,self.Pte,self.ctr,self.cte,self.ncats,*ys,self.views)
    def make_y(self,sig):
        ytr=List();yte=List()
        for ia,ib,iat,ibt in self._idx:
            ytr.append(np.ascontiguousarray(sig[ia]-sig[ib],dtype=np.float64));yte.append(np.ascontiguousarray(sig[iat]-sig[ibt],dtype=np.float64))
        return ytr,yte
    def scorer(self,sig,loss):
        ytr,yte=self.make_y(np.asarray(sig,float));code=LOSS_CODE[loss]
        def f(q):return float(score_xy_numba(float(q[0]),float(q[1]),code,self.Ptr,self.Pte,self.ctr,self.cte,self.ncats,ytr,yte,self.views))
        return f
