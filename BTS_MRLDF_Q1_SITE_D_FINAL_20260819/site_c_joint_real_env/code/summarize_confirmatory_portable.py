from pathlib import Path
import pandas as pd, numpy as np
BASE=Path(__file__).resolve().parents[1]
res=BASE/'results'
frames=[pd.read_csv(res/f'confirmatory_fullsearch_sev{s}.csv') for s in [10,20,30,40]]
st=pd.concat(frames,ignore_index=True).sort_values(['severity','rep','loss'])
st.to_csv(res/'confirmatory_fullsearch_40_trials.csv',index=False)
order=['mrldf_l2','cauchy','huber','softl1','smr','l2']
rows=[]
for loss,g in st.groupby('loss'):
    rows.append(dict(loss=loss,median_m=g.error_m.median(),mean_m=g.error_m.mean(),p90_m=np.percentile(g.error_m,90),ret50_pct=100*np.mean(g.error_m<=50),ret75_pct=100*np.mean(g.error_m<=75),max_m=g.error_m.max(),mean_runtime_s=g.runtime_s.mean()))
pd.DataFrame(rows).set_index('loss').loc[order].reset_index().to_csv(res/'confirmatory_fullsearch_40_summary.csv',index=False)
by=[]
for (sev,loss),g in st.groupby(['severity','loss']):
    by.append(dict(severity=sev,loss=loss,median_m=g.error_m.median(),mean_m=g.error_m.mean(),p90_m=np.percentile(g.error_m,90),ret50_pct=100*np.mean(g.error_m<=50)))
pd.DataFrame(by).to_csv(res/'confirmatory_fullsearch_by_severity.csv',index=False)
mr=st[st.loss=='mrldf_l2'].sort_values(['severity','rep'])
br=[]
for loss in [x for x in order if x!='mrldf_l2']:
    bb=st[st.loss==loss].sort_values(['severity','rep']); diff=bb.error_m.to_numpy()-mr.error_m.to_numpy(); rg=np.random.default_rng(777); vals=[]; rvals=[]
    # stratified by severity
    blocks=[np.where(mr.severity.to_numpy()==s)[0] for s in [10,20,30,40]]
    for _ in range(20000):
        ix=np.concatenate([rg.choice(b,size=len(b),replace=True) for b in blocks]); vals.append(diff[ix].mean()); rvals.append(100*(np.mean(mr.error_m.to_numpy()[ix]<=50)-np.mean(bb.error_m.to_numpy()[ix]<=50)))
    br.append(dict(baseline=loss,mean_diff_baseline_minus_mr_m=diff.mean(),**{'ci2.5_m':np.percentile(vals,2.5),'ci97.5_m':np.percentile(vals,97.5),'ret50_gain_mr_minus_baseline_pctpt':100*(np.mean(mr.error_m<=50)-np.mean(bb.error_m<=50)),'ret_ci2.5_pctpt':np.percentile(rvals,2.5),'ret_ci97.5_pctpt':np.percentile(rvals,97.5),'mr_lower_error_trials':int(np.sum(mr.error_m.to_numpy()<bb.error_m.to_numpy())),'baseline_lower_error_trials':int(np.sum(bb.error_m.to_numpy()<mr.error_m.to_numpy())),'ties':int(np.sum(bb.error_m.to_numpy()==mr.error_m.to_numpy()))}))
pd.DataFrame(br).to_csv(res/'confirmatory_paired_bootstrap.csv',index=False)
print('Wrote confirmatory summaries to',res)
