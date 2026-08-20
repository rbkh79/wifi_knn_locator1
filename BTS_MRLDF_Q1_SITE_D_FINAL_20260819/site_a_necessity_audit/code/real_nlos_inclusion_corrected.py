import os,time,numpy as np,pandas as pd
from scipy.optimize import minimize
src=open('/mnt/data/run_siteA_sig_ownobj_matchedridge_clean.py').read(); pre=src.rsplit('\nrows=[]\n',1)[0]; ns={}; exec(pre,ns); globals().update(ns)
OUT='/mnt/data/SITE_A_MRLDF_NECESSITY_AUDIT_20260819';os.makedirs(OUT+'/results',exist_ok=True)
# method-independent real block
blkmask=(de.Latitude.between(36.309929,36.310392))&(de.Longitude.between(59.527487,59.527689));dev=[]
for i,row in de[blkmask].iterrows():
 g=de[(de.view==row['view'])&(de.source_file!=row.source_file)];dd=np.hypot(g.x-row.x,g.y-row.y);ng=g[dd<=100]
 if len(ng)>=3:
  base=float(ng.RSRP_use.median());dv=float(row.RSRP_use-base)
  if dv<0:dev.append({'row_index':int(i),'deviation_db':dv,'view':int(row['view']),'rsrp':float(row.RSRP_use),'local_baseline':base})
realdev=pd.DataFrame(dev).drop_duplicates('row_index').sort_values('row_index').reset_index(drop=True);realdev.to_csv(OUT+'/results/real_nlos_rows_method_independent.csv',index=False)
nlos=np.array(realdev.row_index.astype(int));benign=np.array([i for i in range(len(de)) if i not in set(nlos)],int);perm=np.random.default_rng(2026081902).permutation(nlos)

def install(idx):
 sub=de.iloc[np.sort(np.unique(idx))].copy();cnt=sub.groupby(['view','gx','gy'])['view'].transform('size').to_numpy(float);ww=(1/(1+(sub.Accuracy.to_numpy(float)/15.)**2))/cnt;ww/=ww.mean()
 c=sub.groupby(['view','gx','gy','env','date'],as_index=False).agg(x=('x','median'),y=('y','median'),RSRP_use=('RSRP_use','median'),Accuracy=('Accuracy','median'),nraw=('RSRP_use','size'))
 wc=1/(1+(c.Accuracy.to_numpy(float)/15.)**2);wc/=wc.mean()
 upd={
 'Praw':sub[['x','y']].to_numpy(float),'yraw':sub.RSRP_use.to_numpy(float),'wraw':ww,'viewraw':sub.view.to_numpy(int),'envSraw':np.zeros(len(sub)),'envVraw':np.zeros(len(sub)),'dayraw':[],
 'Pcell':c[['x','y']].to_numpy(float),'ycell':c.RSRP_use.to_numpy(float),'wcell':wc,'viewcell':c.view.to_numpy(int),'envScell':np.zeros(len(c)),'envVcell':np.zeros(len(c)),'daycell':[],'cell':c}
 ns.update(upd);globals().update(upd)
 return sub

clean=pd.read_csv('/mnt/data/SITE_A_SIG_OWNOBJ_MATCHEDRIDGE_20260819/results/clean_posthoc.csv').set_index('loss');start={l:clean.loc[l,['x_m','y_m']].to_numpy(float) for l in LOSSES};qprev={k:v.copy() for k,v in start.items()}
def refine(loss,q0):
 lo=QSEC-TRUST;hi=QSEC+TRUST
 def fo(t):
  q=np.clip(t,lo,hi)
  if iso(q,'raw')<GAMMA_ISO:return 1e6
  o,bh,b=fit(q,loss,'raw',None,False);return o+1000*bh
 rr=minimize(fo,q0,method='Nelder-Mead',options={'maxiter':60,'maxfev':95,'xatol':.2,'fatol':1e-6});q=np.clip(rr.x,lo,hi);o,bh,b=fit(q,loss,'raw',None,True);return q,float(o),int(bh),np.asarray(b,float)
rows=[];b0={}
for frac in [0,25,50,75,100]:
 k=int(round(len(perm)*frac/100.));inc=np.sort(perm[:k]);sub=install(np.concatenate([benign,inc]))
 for loss in LOSSES:
  t=time.time();q,o,bh,b=refine(loss,qprev[loss]);qprev[loss]=q.copy()
  if frac==0:b0[loss]=b.copy()
  dp=[abs(b[2*j]-b0[loss][2*j]) for j in range(V)];dn=[abs(b[2*j+1]-b0[loss][2*j+1]) for j in range(V)]
  row={'nlos_pool_fraction_included_pct':frac,'loss':loss,'n_rows':len(sub),'n_real_nlos_rows_included':k,'error_m':float(np.linalg.norm(q-qgt)),'shift_from_0pct_m':float(np.linalg.norm(q-start[loss])),'x_m':q[0],'y_m':q[1],'fit_obj':o,'boundary_hits':bh,'runtime_s':time.time()-t,'mean_abs_delta_P100_dB':float(np.mean(dp)),'max_abs_delta_P100_dB':float(np.max(dp)),'mean_abs_delta_n':float(np.mean(dn)),'max_abs_delta_n':float(np.max(dn))}
  for j in range(V):row[f'P100_v{j}']=float(b[2*j]);row[f'n_v{j}']=float(b[2*j+1])
  rows.append(row);print('DONE',frac,loss,round(row['error_m'],2),round(row['mean_abs_delta_n'],3),flush=True)
tr=pd.DataFrame(rows);tr.to_csv(OUT+'/results/real_nlos_fixed_basin_continuation.csv',index=False)
tr['RetentionAt50']=tr.error_m<=50;tr['Failure_gt50']=tr.error_m>50;tr.to_csv(OUT+'/results/real_nlos_breakdown_curve.csv',index=False)
print(tr[['nlos_pool_fraction_included_pct','loss','error_m','shift_from_0pct_m','mean_abs_delta_P100_dB','mean_abs_delta_n','boundary_hits']].to_string(index=False))
