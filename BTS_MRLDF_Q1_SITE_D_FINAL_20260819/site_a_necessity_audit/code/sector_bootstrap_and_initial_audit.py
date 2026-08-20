import os, json, math, time
import numpy as np, pandas as pd
from scipy.optimize import minimize

src=open('/mnt/data/run_siteA_sig_ownobj_matchedridge_clean.py').read(); pre=src.rsplit('\nrows=[]\n',1)[0]; ns={}; exec(pre,ns); globals().update(ns)
OUT='/mnt/data/SITE_A_MRLDF_NECESSITY_AUDIT_20260819'; os.makedirs(OUT+'/results',exist_ok=True); os.makedirs(OUT+'/code',exist_ok=True)

# --- A. fast sector-ID-only stability on a GT-free 10-m lattice around the frozen sector solution ---
def complex_bearing_matrix(g,Q):
    dx=g.x.to_numpy(float)[None,:]-Q[:,0,None]; dy=g.y.to_numpy(float)[None,:]-Q[:,1,None]
    r=np.hypot(dx,dy); r=np.maximum(r,1e-9); return (dx+1j*dy)/r

offs=np.arange(-250,250.1,10.0); Q=np.array([(QSEC[0]+dx,QSEC[1]+dy) for dy in offs for dx in offs],float)
U={}; groups={}
for sid,g in sector_cells.groupby('sector_id'):
    sid=int(sid); groups[sid]=g.reset_index(drop=True); U[sid]=complex_bearing_matrix(groups[sid],Q)

def scores_from_counts(counts):
    mus=[]; conc={}
    for sid in [1,2,3]:
        c=counts[sid].astype(float); z=(U[sid]@c)/max(c.sum(),1.0); mus.append((np.degrees(np.angle(z))+360)%360); conc[sid]=np.abs(z)
    A=np.sort(np.vstack(mus),axis=0); gaps=np.vstack([A[1]-A[0],A[2]-A[1],A[0]+360-A[2]])
    return np.std(gaps,axis=0)/120.0+(1-conc[int(dominant_sector)])
full_counts={sid:np.ones(len(groups[sid])) for sid in [1,2,3]}; sfull=scores_from_counts(full_counts); qgrid_full=Q[np.argmin(sfull)]
rng=np.random.default_rng(20260819); boot=[]
for b in range(500):
    counts={}
    for sid in [1,2,3]:
        n=len(groups[sid]); ix=rng.integers(0,n,n); counts[sid]=np.bincount(ix,minlength=n)
    sc=scores_from_counts(counts); q=Q[np.argmin(sc)]
    boot.append({'boot':b,'x_m':q[0],'y_m':q[1],'grid_score':float(np.min(sc)),'shift_from_full_grid_m':float(np.linalg.norm(q-qgrid_full)),'posthoc_gt_error_m':float(np.linalg.norm(q-qgt)),'hit_250m_search_edge':bool(np.any(np.isclose(np.abs(q-QSEC),250)))})
bootdf=pd.DataFrame(boot); bootdf.to_csv(OUT+'/results/sector_id_bootstrap500.csv',index=False)

# leave-one-source-out: sector IDs available/ineligible; when eligible use same lattice evaluation
loso=[]
for sf in sorted(d_all.source_file.unique()):
    tmp=d_all[d_all.source_file!=sf].copy(); sc=tmp.groupby(['sector_id','gx_all','gy_all'],as_index=False).agg(x=('x','median'),y=('y','median'),nraw=('RSRP_use','size'))
    ids=set(sc.sector_id.astype(int).unique())
    if ids!={1,2,3}:
        loso.append({'held_out_source':sf,'eligible':False,'reason':'missing_sector_family','sector_ids':','.join(map(str,sorted(ids)))})
    else:
        # Direct local refinement of no-RSRP score from frozen QSEC.
        def ss(q):
            mus=[];cc=[]
            for sid,g in sc.groupby('sector_id'):
                th=np.arctan2(g.y.to_numpy(float)-q[1],g.x.to_numpy(float)-q[0]);z=np.mean(np.exp(1j*th));mus.append((np.degrees(np.angle(z))+360)%360);cc.append((int(sid),abs(z)))
            a=sorted(mus);gaps=np.diff(a+[a[0]+360]); cd=dict(cc)
            return float(np.std(gaps)/120.+(1-cd.get(int(dominant_sector),0)))
        rr=minimize(ss,QSEC,method='Nelder-Mead',options={'maxiter':80,'maxfev':140,'xatol':.2,'fatol':1e-7});q=rr.x
        loso.append({'held_out_source':sf,'eligible':True,'reason':'','sector_ids':'1,2,3','x_m':q[0],'y_m':q[1],'shift_from_full_m':float(np.linalg.norm(q-QSEC)),'posthoc_gt_error_m':float(np.linalg.norm(q-qgt))})
losodf=pd.DataFrame(loso);losodf.to_csv(OUT+'/results/sector_id_leave_one_source_out.csv',index=False)

# --- B. actual real-NLOS row inclusion; no signal modification ---
blkmask=(de.Latitude.between(36.309929,36.310392))&(de.Longitude.between(59.527487,59.527689)); dev=[]
for i,row in de[blkmask].iterrows():
    g=de[(de.view==row['view'])&(de.source_file!=row.source_file)];dd=np.hypot(g.x-row.x,g.y-row.y);ng=g[dd<=100]
    if len(ng)>=3:
        base=float(ng.RSRP_use.median());dv=float(row.RSRP_use-base)
        if dv<0:dev.append({'row_index':int(i),'deviation_db':dv,'view':int(row['view']),'rsrp':float(row.RSRP_use),'local_baseline':base})
realdev=pd.DataFrame(dev).drop_duplicates('row_index').sort_values('row_index').reset_index(drop=True);realdev.to_csv(OUT+'/results/real_nlos_rows_method_independent.csv',index=False)
nlos=np.array(realdev.row_index.astype(int)); benign=np.array([i for i in range(len(de)) if i not in set(nlos)],int); perm=np.random.default_rng(2026081902).permutation(nlos)

def install(idx):
    global Praw,yraw,wraw,viewraw,envSraw,envVraw,dayraw,Pcell,ycell,wcell,viewcell,envScell,envVcell,daycell,cell
    sub=de.iloc[np.sort(np.unique(idx))].copy(); cnt=sub.groupby(['view','gx','gy'])['view'].transform('size').to_numpy(float);ww=(1/(1+(sub.Accuracy.to_numpy(float)/15.)**2))/cnt;ww/=ww.mean()
    Praw=sub[['x','y']].to_numpy(float);yraw=sub.RSRP_use.to_numpy(float);wraw=ww;viewraw=sub.view.to_numpy(int);envSraw=np.zeros(len(sub));envVraw=np.zeros(len(sub));dayraw=[]
    cell=sub.groupby(['view','gx','gy','env','date'],as_index=False).agg(x=('x','median'),y=('y','median'),RSRP_use=('RSRP_use','median'),Accuracy=('Accuracy','median'),nraw=('RSRP_use','size'))
    Pcell=cell[['x','y']].to_numpy(float);ycell=cell.RSRP_use.to_numpy(float);wcell=1/(1+(cell.Accuracy.to_numpy(float)/15.)**2);wcell/=wcell.mean();viewcell=cell.view.to_numpy(int);envScell=np.zeros(len(cell));envVcell=np.zeros(len(cell));daycell=[]
    return sub

clean=pd.read_csv('/mnt/data/SITE_A_SIG_OWNOBJ_MATCHEDRIDGE_20260819/results/clean_posthoc.csv').set_index('loss')
start={l:clean.loc[l,['x_m','y_m']].to_numpy(float) for l in LOSSES}
# warm-start fixed-basin continuation: isolates estimator drift as actual NLOS records are returned.
def refine_from(loss,q0):
    lo=QSEC-TRUST;hi=QSEC+TRUST
    def fo(t):
        q=np.clip(t,lo,hi)
        if iso(q,'raw')<GAMMA_ISO:return 1e6
        o,bh,b=fit(q,loss,'raw',None,False);return o+1000*bh
    rr=minimize(fo,q0,method='Nelder-Mead',options={'maxiter':60,'maxfev':95,'xatol':.2,'fatol':1e-6});q=np.clip(rr.x,lo,hi);o,bh,b=fit(q,loss,'raw',None,True)
    return q,float(o),int(bh),np.asarray(b,float)

rows=[]; b0={};qprev=start.copy()
for frac in [0,25,50,75,100]:
    k=int(round(len(perm)*frac/100.));inc=np.sort(perm[:k]);sub=install(np.concatenate([benign,inc]))
    for loss in LOSSES:
        t=time.time();q,o,bh,b=refine_from(loss,qprev[loss]);qprev[loss]=q.copy()
        if frac==0:b0[loss]=b.copy()
        dp=[abs(b[2*j]-b0[loss][2*j]) for j in range(V)];dn=[abs(b[2*j+1]-b0[loss][2*j+1]) for j in range(V)]
        row={'nlos_pool_fraction_included_pct':frac,'loss':loss,'n_rows':len(sub),'n_real_nlos_rows_included':k,'error_m':float(np.linalg.norm(q-qgt)),'shift_from_0pct_m':float(np.linalg.norm(q-start[loss])),'x_m':q[0],'y_m':q[1],'fit_obj':o,'boundary_hits':bh,'runtime_s':time.time()-t,'mean_abs_delta_P100_dB':float(np.mean(dp)),'max_abs_delta_P100_dB':float(np.max(dp)),'mean_abs_delta_n':float(np.mean(dn)),'max_abs_delta_n':float(np.max(dn))}
        for j in range(V):row[f'P100_v{j}']=float(b[2*j]);row[f'n_v{j}']=float(b[2*j+1])
        rows.append(row);print('DONE',frac,loss,round(row['error_m'],2),flush=True)
tr=pd.DataFrame(rows);tr.to_csv(OUT+'/results/real_nlos_fixed_basin_continuation.csv',index=False)
pd.DataFrame([{'nlos_pool_fraction_included_pct':f,'method':'sector_ID_only','error_m':float(np.linalg.norm(QSEC-qgt)),'uses_RSRP':False} for f in [0,25,50,75,100]]).to_csv(OUT+'/results/sector_id_only_reference_curve.csv',index=False)

summary={'sector_only_exact_posthoc_error_m':float(np.linalg.norm(QSEC-qgt)),'sector_grid_reference_posthoc_error_m':float(np.linalg.norm(qgrid_full-qgt)),'sector_bootstrap_n':len(bootdf),'sector_bootstrap_shift_median_m':float(bootdf.shift_from_full_grid_m.median()),'sector_bootstrap_shift_p90_m':float(bootdf.shift_from_full_grid_m.quantile(.9)),'sector_bootstrap_gt_error_median_m':float(bootdf.posthoc_gt_error_m.median()),'sector_bootstrap_gt_error_p90_m':float(bootdf.posthoc_gt_error_m.quantile(.9)),'sector_bootstrap_retention50_pct':float(100*np.mean(bootdf.posthoc_gt_error_m<=50)),'sector_bootstrap_edge_hit_pct':float(100*np.mean(bootdf.hit_250m_search_edge)),'LOSO_ineligible_sources':int((~losodf.eligible).sum()),'LOSO_total_sources':len(losodf),'real_NLOS_rows':len(realdev),'real_NLOS_median_dev_db':float(realdev.deviation_db.median()),'real_NLOS_min_dev_db':float(realdev.deviation_db.min())}
json.dump(summary,open(OUT+'/results/audit_summary.json','w'),indent=2)
json.dump({'name':'MR-LDF Necessity & Real-Outlier Breakdown Audit','sector_bootstrap':'500 stratified 10-m sector-cell bootstraps evaluated on a fixed GT-free 10-m lattice centered on frozen sector solution','real_NLOS':'actual measured records only; no added noise/no altered RSRP','inclusion_path':'fixed RNG seed nested 0/25/50/75/100% of method-independent real negative block','localization':'fixed sector basin continuation from each loss clean solution','matched_regularization':True,'common_lambda':LAM_MR,'common_prior':[-80,2],'GT_used_in_execution':False},open(OUT+'/FROZEN_NECESSITY_PROTOCOL.json','w'),indent=2)
with open(OUT+'/README_FA.md','w') as f:f.write('# Site A MR-LDF Necessity Audit\n\nدر بخش NLOS هیچ نویزی اضافه نشده است؛ خود رکوردهای واقعی منفی به داده بازگردانده شده‌اند. تمام lossها prior و lambda یکسان دارند. Sector-ID-only نیز بدون RSS با bootstrap/LOSO ممیزی شده است.\n')
print('\nSUMMARY\n',json.dumps(summary,indent=2));print('\nCURVE\n',tr[['nlos_pool_fraction_included_pct','loss','error_m','shift_from_0pct_m','mean_abs_delta_P100_dB','mean_abs_delta_n','boundary_hits']].to_string(index=False))
