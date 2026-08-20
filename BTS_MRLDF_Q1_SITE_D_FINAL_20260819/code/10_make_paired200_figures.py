#!/usr/bin/env python3
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; R=ROOT/'results'; F=ROOT/'figures'
df=pd.read_csv(R/'paired_multistart200_raw_all.csv')
# Severity-aggregated mean error
s=df.groupby(['severity','method']).gt_error_m.mean().reset_index()
fig,ax=plt.subplots(figsize=(5.2,3.35))
for method,g in s.groupby('method'):
    g=g.sort_values('severity'); ax.plot(g.severity*100,g.gt_error_m,marker='o',label=method)
ax.set_xlabel('Contamination severity (%)');ax.set_ylabel('Mean localization error (m)');ax.set_title('Paired 200-run raw-RSRP strong-search audit');ax.grid(True,alpha=.25);ax.legend();fig.tight_layout();fig.savefig(F/'fig_paired_multistart200_severity.png',dpi=300,bbox_inches='tight');plt.close(fig)
# ECDF
fig,ax=plt.subplots(figsize=(5.2,3.35))
for method,g in df.groupby('method'):
    x=np.sort(g.gt_error_m.to_numpy()); y=np.arange(1,len(x)+1)/len(x);ax.plot(x,y,label=method)
ax.axvline(50,linestyle='--',linewidth=1);ax.set_xlabel('Localization error (m)');ax.set_ylabel('Empirical CDF');ax.set_title('Error distribution over 200 paired corruptions');ax.grid(True,alpha=.25);ax.legend();fig.tight_layout();fig.savefig(F/'fig_paired_multistart200_ecdf.png',dpi=300,bbox_inches='tight');plt.close(fig)
# P90 verification of canonical component audit
old=pd.read_csv(R/'basin_ablation_200_all_runs.csv');x=np.sort(old.loc[old.method=='median_propagation','posthoc_gt_error_m'].to_numpy());
fig,ax=plt.subplots(figsize=(5.2,3.35));ax.plot(np.arange(1,len(x)+1),x,marker='.',markersize=3,linewidth=1);ax.axvline(180,linestyle='--',linewidth=1,label='90th percentile index');ax.set_xlabel('Ordered trial index');ax.set_ylabel('Nominal error (m)');ax.set_title('Why median and P90 coincide in the component audit');ax.grid(True,alpha=.25);ax.legend();fig.tight_layout();fig.savefig(F/'fig_p90_verification_component200.png',dpi=300,bbox_inches='tight');plt.close(fig)
