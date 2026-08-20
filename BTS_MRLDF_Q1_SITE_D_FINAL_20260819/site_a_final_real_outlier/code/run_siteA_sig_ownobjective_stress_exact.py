import numpy as np,pandas as pd,time,os,json
src=open('/mnt/data/run_siteA_sig_ownobjective_clean.py').read(); pre=src.rsplit('\nrows=[];pars=[]\n',1)[0]; ns={}; exec(pre,ns); globals().update(ns)
OUT4='/mnt/data/SITE_A_SIG_OWNOBJ_20260819';os.makedirs(OUT4+'/results',exist_ok=True)
# method-independent negative deviations from documented coherent field block
blkmask=(de.Latitude.between(36.309929,36.310392))&(de.Longitude.between(59.527487,59.527689))
dev=[]
for i,row in de[blkmask].iterrows():
    g=de[(de.view==row['view'])&(de.source_file!=row.source_file)];dd=np.hypot(g.x-row.x,g.y-row.y);ng=g[dd<=100]
    if len(ng)>=3:
        base=float(ng.RSRP_use.median());dv=float(row.RSRP_use-base)
        if dv<0:dev.append({'row_index':int(i),'deviation_db':dv,'view':int(row['view']),'rsrp':float(row.RSRP_use),'local_baseline':base})
realdev=pd.DataFrame(dev);realdev.to_csv(OUT4+'/results/real_block_deviation_pool.csv',index=False);dvals=realdev.deviation_db.to_numpy(float)
cell_keys=['view','gx','gy','env','date']
def cell_y_from_raw(yc):
    tmp=de[cell_keys].copy();tmp['yc']=yc;cc=tmp.groupby(cell_keys,as_index=False).yc.median();return cell[cell_keys].merge(cc,on=cell_keys,how='left').yc.to_numpy(float)
rng=np.random.default_rng(20260819);rows=[]
for sev in [10,20,30,40]:
    for rep in range(10):
        yrc=yraw.copy();ncor=max(1,int(round(len(yrc)*sev/100.)));idx=rng.choice(len(yrc),size=ncor,replace=False);dv=rng.choice(dvals,size=ncor,replace=True);yrc[idx]=np.clip(yrc[idx]+dv,-150,-20);ycc=cell_y_from_raw(yrc)
        for loss in LOSSES:
            t=time.time();r=localize_own(loss,yrc,ycc);err=float(np.linalg.norm(np.array([r['x_m'],r['y_m']])-qgt));rows.append({'severity':sev,'rep':rep,'loss':loss,'error_m':err,'n_corrupted':ncor,'mean_injected_db':float(np.mean(dv)),**{k:v for k,v in r.items() if k!='beta'},'runtime_s':time.time()-t});print('DONE',sev,rep,loss,round(err,2),flush=True)
tr=pd.DataFrame(rows);tr.to_csv(OUT4+'/results/confirmatory_realdev40_trials.csv',index=False)
def stats(g):
 e=g.error_m.to_numpy();return pd.Series({'median_m':np.median(e),'mean_m':np.mean(e),'p90_m':np.percentile(e,90),'RetentionAt50_pct':100*np.mean(e<=50)})
su=tr.groupby('loss').apply(stats,include_groups=False).reset_index();su.to_csv(OUT4+'/results/confirmatory_realdev40_summary.csv',index=False);sv=tr.groupby(['loss','severity']).apply(stats,include_groups=False).reset_index();sv.to_csv(OUT4+'/results/confirmatory_realdev40_by_severity.csv',index=False)
mr=tr[tr.loss=='mrldf_l2'].sort_values(['severity','rep']).reset_index(drop=True);br=[]
for loss in [x for x in LOSSES if x!='mrldf_l2']:
 bb=tr[tr.loss==loss].sort_values(['severity','rep']).reset_index(drop=True);diff=bb.error_m.to_numpy()-mr.error_m.to_numpy();rg=np.random.default_rng(9100+LOSSES.index(loss));vals=[]
 for _ in range(20000):
  ds=[]
  for sev in [10,20,30,40]:
   ix=np.where(mr.severity.to_numpy()==sev)[0];pick=rg.choice(ix,size=len(ix),replace=True);ds.extend(diff[pick])
  vals.append(np.mean(ds))
 br.append({'baseline':loss,'paired_mean_diff_baseline_minus_MR_m':float(diff.mean()),'ci2.5_m':float(np.percentile(vals,2.5)),'ci97.5_m':float(np.percentile(vals,97.5)),'MR_better_trials':int(np.sum(diff>0)),'ties':int(np.sum(np.isclose(diff,0,atol=1e-8))),'n':len(diff)})
pd.DataFrame(br).to_csv(OUT4+'/results/confirmatory_realdev40_bootstrap.csv',index=False)
json.dump({'stress_source':'documented Site-A coherent negative field block','pool_n':int(len(realdev)),'median_dev_db':float(realdev.deviation_db.median()),'min_dev_db':float(realdev.deviation_db.min()),'severities':[10,20,30,40],'reps':10,'paired':True,'raw_row_corruption_before_cell_aggregation':True,'sector_basin_fixed_before_stress':True,'GT_used_in_execution':False},open(OUT4+'/CONFIRMATORY_STRESS_PROTOCOL.json','w'),indent=2)
print('\nSUMMARY\n'+su.to_string(index=False));print('\nBOOT\n'+pd.DataFrame(br).to_string(index=False))
