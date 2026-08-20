import sys, os, time
import pandas as pd, numpy as np
SEV=int(sys.argv[1]); REP=int(sys.argv[2])
BASE='/mnt/data/DATASET_C_JOINT_REAL_ENV_20260818'; SRC=BASE+'/code/run_joint_c_experiment.py'; OUT=BASE+f'/results/confirmatory_fullsearch_sev{SEV}.csv'
text=open(SRC,encoding='utf-8').read(); prefix=text.split('# Save protocol before posthoc calculations')[0]; ns={}; exec(compile(prefix,SRC,'exec'),ns)
LOSSES=ns['LOSSES']; yy=ns['yy']; qgt=ns['qgt']; localize=ns['localize']
dev=pd.read_csv(BASE+'/results/real_environment_deviation_pool.csv')['deviation_db'].dropna().to_numpy(float)
if os.path.exists(OUT):
    old=pd.read_csv(OUT); done={(int(r.rep),str(r.loss)) for _,r in old.iterrows()}; rows=old.to_dict('records')
else: done=set(); rows=[]
seed=20260818+SEV*1000+REP; rng=np.random.default_rng(seed); ycor=yy.copy(); ncor=max(1,int(round(len(yy)*SEV/100)))
idx=rng.choice(len(yy),size=ncor,replace=False); dv=rng.choice(dev,size=ncor,replace=True); ycor[idx]=np.clip(ycor[idx]+dv,-150,-20)
for loss in LOSSES:
    if (REP,loss) in done: continue
    t=time.time(); r=localize(loss,ycor,refine=True); err=float(np.linalg.norm(np.array([r['x_m'],r['y_m']])-qgt))
    rec={'severity':SEV,'rep':REP,'seed':seed,'loss':loss,'error_m':err,'x_m':r['x_m'],'y_m':r['y_m'],'boundary_hits':r['boundary_hits'],'iso':r['iso'],'objective':r['obj'],'runtime_s':time.time()-t,'n_corrupted':ncor,'mean_injected_deviation_db':float(np.mean(dv)),'median_injected_deviation_db':float(np.median(dv)),'min_injected_deviation_db':float(np.min(dv))}
    rows.append(rec); pd.DataFrame(rows).sort_values(['rep','loss']).to_csv(OUT,index=False)
    print(f'SEV={SEV} REP={REP} {loss} err={err:.3f} t={rec["runtime_s"]:.2f}s',flush=True)
