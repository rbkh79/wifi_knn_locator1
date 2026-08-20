from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT/'results'
FIG = ROOT/'figures'
FIG.mkdir(exist_ok=True)

src = pd.read_csv(RES/'paired_multistart200_all_methods_raw_by_condition.csv')
order_k = ['impulsive','negative_nlos','positive_spike','spatial_nlos','mixed']
labels_k = ['Impulsive','Negative NLOS','Positive spike','Spatial-block NLOS','Mixed']
order_s = [0.1,0.2,0.3,0.4]

seb = src[src.method.eq('SEB-DSL-v2')].copy()
base = src[~src.method.eq('SEB-DSL-v2')].copy()
best = (base.sort_values('mean_m').groupby(['kind','severity'], as_index=False).first()
        [['kind','severity','method','mean_m','retain50_pct']]
        .rename(columns={'method':'best_baseline','mean_m':'best_baseline_mean_m','retain50_pct':'best_baseline_ret50_pct'}))
out = seb[['kind','severity','mean_m','retain50_pct']].merge(best,on=['kind','severity'])
out = out.rename(columns={'mean_m':'seb_mean_m','retain50_pct':'seb_ret50_pct'})
out['margin_best_minus_seb_m'] = out['best_baseline_mean_m'] - out['seb_mean_m']
out['seb_wins_mean'] = out['margin_best_minus_seb_m'] > 0
out.to_csv(RES/'morphology_specific_primary20.csv', index=False)

# Matrix helpers
idx = pd.MultiIndex.from_product([order_k,order_s], names=['kind','severity'])
tmp = out.set_index(['kind','severity']).reindex(idx).reset_index()
seb_mat = tmp.pivot(index='kind',columns='severity',values='seb_mean_m').reindex(index=order_k,columns=order_s).to_numpy()
margin_mat = tmp.pivot(index='kind',columns='severity',values='margin_best_minus_seb_m').reindex(index=order_k,columns=order_s).to_numpy()

# Figure 1: SEB mean-error heatmap
fig, ax = plt.subplots(figsize=(7.0,4.6))
im = ax.imshow(seb_mat, aspect='auto')
ax.set_xticks(range(len(order_s)), [f'{int(s*100)}%' for s in order_s])
ax.set_yticks(range(len(order_k)), labels_k)
ax.set_xlabel('Contamination severity')
ax.set_ylabel('Corruption morphology')
ax.set_title('SEB-DSL mean localization error by morphology and severity')
for i in range(seb_mat.shape[0]):
    for j in range(seb_mat.shape[1]):
        ax.text(j,i,f'{seb_mat[i,j]:.1f}',ha='center',va='center',fontsize=9)
cbar = fig.colorbar(im, ax=ax)
cbar.set_label('Mean error (m)')
fig.tight_layout()
fig.savefig(FIG/'fig_morphology_seb_mean_heatmap.png', dpi=220, bbox_inches='tight')
plt.close(fig)

# Figure 2: margin vs strongest baseline. Positive = SEB better.
fig, ax = plt.subplots(figsize=(7.0,4.6))
im = ax.imshow(margin_mat, aspect='auto')
ax.set_xticks(range(len(order_s)), [f'{int(s*100)}%' for s in order_s])
ax.set_yticks(range(len(order_k)), labels_k)
ax.set_xlabel('Contamination severity')
ax.set_ylabel('Corruption morphology')
ax.set_title('Mean-error margin: best strong-search baseline minus SEB-DSL')
for i in range(margin_mat.shape[0]):
    for j in range(margin_mat.shape[1]):
        ax.text(j,i,f'{margin_mat[i,j]:+.1f}',ha='center',va='center',fontsize=9)
cbar = fig.colorbar(im, ax=ax)
cbar.set_label('Margin (m); positive favors SEB-DSL')
fig.tight_layout()
fig.savefig(FIG/'fig_morphology_best_margin_heatmap.png', dpi=220, bbox_inches='tight')
plt.close(fig)

print(out.sort_values(['kind','severity']).to_string(index=False))
