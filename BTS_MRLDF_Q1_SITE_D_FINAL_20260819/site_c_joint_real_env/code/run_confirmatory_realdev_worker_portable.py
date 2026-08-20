import sys, os, time
from pathlib import Path
import pandas as pd, numpy as np
SEV=int(sys.argv[1])
BASE=str(Path(__file__).resolve().parents[1])
SRC=BASE+'/code/run_joint_c_experiment_portable.py'
OUT=BASE+f'/results/confirmatory_fullsearch_sev{SEV}.csv'
text=open(SRC,encoding='utf-8').read()
prefix=text.split('# Save protocol before posthoc calculations')[0]
ns={}
exec(compile(prefix,SRC,'exec'),ns)
LOSSES=ns['LOSSES']; yy=ns['yy']; qgt=ns['qgt']; localize=ns['localize']
realdev=pd.read_csv(BASE+'/results/real_environment_deviation_pool.csv')
dev=realdev['deviation_db'].dropna().to_numpy(float)
if len(dev)==0: raise RuntimeError('empty real-deviation pool')
if os.path.exists(OUT):
    old=pd.read_csv(OUT); done={(int(r.rep),str(r.loss)) for _,r in old.iterrows()}; rows=old.to_dict('records')
else:
    done=set(); rows=[]
for rep in range(10):
    seed=20260818 + SEV*1000 + rep
    rng=np.random.default_rng(seed)
    ycor=yy.copy(); ncor=max(1,int(round(len(yy)*SEV/100)))
    idx=rng.choice(len(yy),size=ncor,replace=False)
    dv=rng.choice(dev,size=ncor,replace=True)
    ycor[idx]=np.clip(ycor[idx]+dv,-150,-20)
    mean_dv=float(np.mean(dv)); med_dv=float(np.median(dv)); min_dv=float(np.min(dv))
    for loss in LOSSES:
        if (rep,loss) in done: continue
        t=time.time(); r=localize(loss,ycor,refine=True)
        err=float(np.linalg.norm(np.array([r['x_m'],r['y_m']])-qgt))
        rec={'severity':SEV,'rep':rep,'seed':seed,'loss':loss,'error_m':err,'x_m':r['x_m'],'y_m':r['y_m'],'boundary_hits':r['boundary_hits'],'iso':r['iso'],'objective':r['obj'],'runtime_s':time.time()-t,'n_corrupted':ncor,'mean_injected_deviation_db':mean_dv,'median_injected_deviation_db':med_dv,'min_injected_deviation_db':min_dv}
        rows.append(rec); pd.DataFrame(rows).to_csv(OUT,index=False)
        print(f'SEV={SEV} REP={rep} {loss} err={err:.3f} t={rec["runtime_s"]:.2f}s',flush=True)
print('DONE',SEV,flush=True)
