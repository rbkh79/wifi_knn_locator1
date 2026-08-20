from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

BASE=Path(__file__).resolve().parents[1]
R=BASE/'results'; F=BASE/'figures'; F.mkdir(exist_ok=True)

# 1 global clean error
x=pd.read_csv(R/'global_search_l2_raw.csv')
fig,ax=plt.subplots(figsize=(7.2,4.2))
ax.bar(x['strategy'],x['gt_error_m'])
ax.set_ylabel('Nominal BTS error (m)')
ax.set_xlabel('L2 search strategy')
ax.tick_params(axis='x',rotation=25)
ax.set_title('Clean raw Site B: stronger L2 search can recover the near-GT basin')
fig.tight_layout(); fig.savefig(F/'fig_global_search_clean_error.png',dpi=220); plt.close(fig)

# 2 robust clean comparison (error and runtime separate figures)
x=pd.read_csv(R/'global_search_robust_clean.csv')
x['label']=x['loss'].str.upper()+'\n'+x['strategy'].str.replace('_',' ',regex=False)
fig,ax=plt.subplots(figsize=(7.2,4.2))
ax.bar(x['label'],x['gt_error_m'])
ax.set_ylabel('Nominal BTS error (m)')
ax.set_title('Clean raw Site B: strong search does not rescue every robust objective')
ax.tick_params(axis='x',rotation=20)
fig.tight_layout(); fig.savefig(F/'fig_global_search_robust_error.png',dpi=220); plt.close(fig)

fig,ax=plt.subplots(figsize=(7.2,4.2))
ax.bar(x['label'],x['runtime_s'])
ax.set_ylabel('Runtime (s)')
ax.set_title('Runtime of strong-search baselines on clean raw Site B')
ax.tick_params(axis='x',rotation=20)
fig.tight_layout(); fig.savefig(F/'fig_global_search_clean_runtime.png',dpi=220); plt.close(fig)

# 3 paired 200-run raw-row contamination severity curve
x=pd.read_csv(R/'paired_multistart200_raw_all.csv')
sevs=sorted(x['severity'].unique())
fig,ax=plt.subplots(figsize=(7.2,4.6))
for method in x['method'].unique():
    sub=x[x.method==method]
    means=sub.groupby('severity')['gt_error_m'].mean().reindex(sevs)
    ax.plot([100*s for s in sevs],means.values,marker='o',label=method)
ax.set_xlabel('Contamination severity (%)'); ax.set_ylabel('Mean localization error (m)')
ax.set_title('Paired 200-run raw-RSRP strong-search audit'); ax.legend()
fig.tight_layout(); fig.savefig(F/'fig_paired_multistart200_severity.png',dpi=220); plt.close(fig)

# 5 literature baseline
x=pd.read_csv(R/'hu_leus_adapted_baseline.csv')
f=x[x.scope=='median_fusion'].copy()
prop_err=10.8797434
labels=list(f['method'])+['SEB-DSL-v2']
vals=list(f['gt_error_m'])+[prop_err]
fig,ax=plt.subplots(figsize=(5.8,4.0))
ax.bar(labels,vals)
ax.set_ylabel('Nominal BTS error (m)')
ax.set_title('Assumption-matched adapted DRSS literature baselines')
fig.tight_layout(); fig.savefig(F/'fig_literature_baseline.png',dpi=220); plt.close(fig)

# 6 radius eligibility
x=pd.read_csv(R/'radius_eligibility_audit.csv')
fig,ax=plt.subplots(figsize=(6.5,4.1))
ax.plot(x['radius_m'],x['min_train_per_parameter'],marker='o',label='Min train pairs / parameter')
ax.axhline(5,linestyle='--',label='Required ratio = 5')
ax.set_xlabel('Candidate pair radius (m)'); ax.set_ylabel('Minimum train-pair / parameter ratio')
ax.set_title('GT-free pair-radius eligibility')
ax.legend()
fig.tight_layout(); fig.savefig(F/'fig_radius_eligibility.png',dpi=220); plt.close(fig)

fig,ax=plt.subplots(figsize=(6.5,4.1))
ax.plot(x['radius_m'],x['min_test_pairs'],marker='o')
ax.axhline(20,linestyle='--',label='Required held-out pairs = 20')
ax.set_xlabel('Candidate pair radius (m)'); ax.set_ylabel('Minimum held-out pair count')
ax.set_title('Held-out support under candidate radii'); ax.legend()
fig.tight_layout(); fig.savefig(F/'fig_radius_test_support.png',dpi=220); plt.close(fig)

# 7 LOSO eligibility
x=pd.read_csv(R/'loso_v2_eligibility.csv')
fig,ax=plt.subplots(figsize=(6.6,4.1))
xs=np.arange(len(x))
vals=x['gt_error_m'].fillna(0).values
bars=ax.bar(xs,vals)
for i,(bar,status) in enumerate(zip(bars,x['status'])):
    if status!='eligible':
        ax.text(bar.get_x()+bar.get_width()/2,4,'INELIGIBLE',ha='center',va='bottom',rotation=90,fontsize=8)
ax.set_xticks(xs,[f"S{v}" for v in x['heldout_session']])
ax.set_ylabel('Nominal BTS error (m)')
ax.set_xlabel('Held-out session')
ax.set_title('LOSO with pre-GT eligibility declaration')
fig.tight_layout(); fig.savefig(F/'fig_loso_v2_eligibility.png',dpi=220); plt.close(fig)

# 8 tuple ablation
x=pd.read_csv(R/'tuple_ablation_synthetic200_overall.csv')
fig,ax=plt.subplots(figsize=(6.8,4.2))
ax.bar(x['config'],x['mean_error_m'])
ax.set_ylabel('Mean coarse-basin error (m)')
ax.set_title('Internal sector-evidence ranking ablation (200 trials)')
ax.tick_params(axis='x',rotation=20)
fig.tight_layout(); fig.savefig(F/'fig_tuple_ablation.png',dpi=220); plt.close(fig)

# 9 runtime comparison incl v2
rt=pd.read_csv(R/'sebdsl_runtime_20.csv')['runtime_s']
rows=[('SEB-DSL-v2',rt.median())]
g=pd.read_csv(R/'global_search_robust_clean.csv')
for _,r in g.iterrows():
    rows.append((r['loss'].upper()+' '+r['strategy'].replace('_',' '),r['runtime_s']))
df=pd.DataFrame(rows,columns=['method','runtime'])
fig,ax=plt.subplots(figsize=(7.4,4.4))
ax.bar(df['method'],df['runtime'])
ax.set_ylabel('Runtime (s)')
ax.set_title('End-to-end SEB-DSL-v2 and strong-search baseline runtimes')
ax.tick_params(axis='x',rotation=25)
fig.tight_layout(); fig.savefig(F/'fig_runtime_comparison.png',dpi=220); plt.close(fig)

print('Generated',len(list(F.glob('*.png'))),'figures in',F)
