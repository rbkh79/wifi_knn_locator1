import sys,time,pandas as pd,numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
from scipy.optimize import minimize,differential_evolution,dual_annealing
sys.path.insert(0,str(ROOT/'code')); import ultra_v52 as uv
GT=np.array([348.92700212019815,0.23213400035643872]); p=str(ROOT/'local_raw_valid_audit.csv')
d=pd.read_csv(p);d=d[(d.Accuracy<=30)&d.sector_family.isin([2,3])].copy().reset_index(drop=True);d['source_file']=d.source_file.astype(str);d['cell_id']=d.CellID.astype(str);E=uv.Engine(d);sig=E.sig0
xmin,xmax=d.x_m.min()-50,d.x_m.max()+50;ymin,ymax=d.y_m.min()-50,d.y_m.max()+50;bounds=[(xmin,xmax),(ymin,ymax)]
def err(q):return np.linalg.norm(np.asarray(q)-GT)
def nm(q0):
 def f(q):
  x,y=q
  if x<xmin or x>xmax or y<ymin or y>ymax:return 1e6
  return E.score_xy(sig,q,'l2')
 return minimize(f,q0,method='Nelder-Mead',options={'maxiter':200,'maxfev':300,'xatol':.1,'fatol':1e-6})
rows=[]
t=time.time();z=E.localize(sig,'l2',100);q=np.array([z['x_m'],z['y_m']]);rows.append(['coarse75+NM',*q,err(q),E.score_xy(sig,q,'l2'),time.time()-t,np.nan])
# dense 10m
xs=np.arange(xmin,xmax+.1,10);ys=np.arange(ymin,ymax+.1,10);grid=np.array([(x,y) for y in ys for x in xs]);t=time.time();vals=np.array([E.score_xy(sig,q,'l2') for q in grid]); nfev=len(grid);best=[]
for j in np.argsort(vals)[:5]:
 r=nm(grid[j]);best.append((r.fun,r.x));nfev+=r.nfev
fun,q=min(best,key=lambda z:z[0]);rows.append(['dense10+top5NM',*q,err(q),fun,time.time()-t,nfev])
# 20 multistarts
t=time.time();rng=np.random.default_rng(20260816);starts=np.column_stack([rng.uniform(xmin,xmax,20),rng.uniform(ymin,ymax,20)]);best=[];nfev=0
for q0 in starts:
 r=nm(q0);best.append((r.fun,r.x));nfev+=r.nfev
fun,q=min(best,key=lambda z:z[0]);rows.append(['multistart20_NM',*q,err(q),fun,time.time()-t,nfev])
# DE 3 seeds
t=time.time();best=[];nfev=0
for seed in [11,23,47]:
 r=differential_evolution(lambda q:E.score_xy(sig,q,'l2'),bounds,seed=seed,popsize=10,maxiter=60,tol=1e-7,polish=True);best.append((r.fun,r.x));nfev+=r.nfev
fun,q=min(best,key=lambda z:z[0]);rows.append(['DE_3seeds',*q,err(q),fun,time.time()-t,nfev])
# dual annealing
t=time.time();r=dual_annealing(lambda q:E.score_xy(sig,q,'l2'),bounds,seed=20260816,maxiter=250);q=r.x;rows.append(['dual_annealing',*q,err(q),r.fun,time.time()-t,r.nfev])
out=pd.DataFrame(rows,columns=['strategy','x_m','y_m','gt_error_m','objective','runtime_s','nfev']);out.to_csv(ROOT/'results'/'global_search_l2_raw.csv',index=False);print(out.to_string(index=False));print('GT objective',E.score_xy(sig,GT,'l2'))
