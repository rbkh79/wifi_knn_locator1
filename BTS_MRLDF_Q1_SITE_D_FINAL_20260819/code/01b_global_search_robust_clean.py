import sys,time,pandas as pd,numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
from scipy.optimize import minimize
sys.path.insert(0,str(ROOT/'code'));import ultra_v52 as uv
GT=np.array([348.92700212019815,0.23213400035643872]);p=str(ROOT/'local_raw_valid_audit.csv')
d=pd.read_csv(p);d=d[(d.Accuracy<=30)&d.sector_family.isin([2,3])].copy().reset_index(drop=True);d['source_file']=d.source_file.astype(str);d['cell_id']=d.CellID.astype(str);E=uv.Engine(d);sig=E.sig0
xmin,xmax=d.x_m.min()-50,d.x_m.max()+50;ymin,ymax=d.y_m.min()-50,d.y_m.max()+50

def nm(q0,loss):
 def f(q):
  x,y=q
  if x<xmin or x>xmax or y<ymin or y>ymax:return 1e6
  return E.score_xy(sig,q,loss)
 return minimize(f,q0,method='Nelder-Mead',options={'maxiter':200,'maxfev':300,'xatol':.1,'fatol':1e-6})
xs=np.arange(xmin,xmax+.1,10);ys=np.arange(ymin,ymax+.1,10);grid=np.array([(x,y) for y in ys for x in xs]);rng=np.random.default_rng(20260816);starts=np.column_stack([rng.uniform(xmin,xmax,20),rng.uniform(ymin,ymax,20)]);rows=[]
for loss in ['l2','huber','smr']:
 t=time.perf_counter();vals=np.array([E.score_xy(sig,q,loss) for q in grid]);best=[];n=len(grid)
 for j in np.argsort(vals)[:5]:r=nm(grid[j],loss);best.append((r.fun,r.x));n+=r.nfev
 fun,q=min(best,key=lambda z:z[0]);rows.append([loss,'dense10+top5NM',q[0],q[1],np.linalg.norm(q-GT),fun,time.perf_counter()-t,n])
 t=time.perf_counter();best=[];n=0
 for q0 in starts:r=nm(q0,loss);best.append((r.fun,r.x));n+=r.nfev
 fun,q=min(best,key=lambda z:z[0]);rows.append([loss,'multistart20_NM',q[0],q[1],np.linalg.norm(q-GT),fun,time.perf_counter()-t,n])
out=pd.DataFrame(rows,columns=['loss','strategy','x_m','y_m','gt_error_m','objective','runtime_s','nfev']);out.to_csv(ROOT/'results'/'global_search_robust_clean.csv',index=False);print(out.to_string(index=False))
