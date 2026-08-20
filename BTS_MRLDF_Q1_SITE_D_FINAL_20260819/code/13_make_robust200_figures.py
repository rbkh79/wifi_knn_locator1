#!/usr/bin/env python3
from pathlib import Path
import pandas as pd,numpy as np,matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1];over=pd.read_csv(ROOT/'results'/'paired_multistart200_all_methods_raw_overall.csv')
lab={'SEB-DSL-v2':'SEB-DSL','MultiStart20-L2':'MS20-L2','MultiStart20-Huber':'MS20-Huber','MultiStart20-SoftL1':'MS20-SoftL1','MultiStart20-Cauchy':'MS20-Cauchy','MultiStart20-SMR':'MS20-SMR'};x=np.arange(len(over))
fig,ax=plt.subplots(figsize=(7.2,3.8));ax.bar(x,over.mean_m);ax.set_xticks(x,[lab[m] for m in over.method],rotation=25,ha='right');ax.set_ylabel('Mean localization error (m)');ax.grid(axis='y',alpha=.25);fig.tight_layout();fig.savefig(ROOT/'figures'/'fig_paired200_all_strong_mean.png',dpi=220);plt.close(fig)
fig,ax=plt.subplots(figsize=(7.2,3.8));ax.bar(x,over.retain50_pct);ax.set_xticks(x,[lab[m] for m in over.method],rotation=25,ha='right');ax.set_ylabel('Retention@50 (%)');ax.set_ylim(0,100);ax.grid(axis='y',alpha=.25);fig.tight_layout();fig.savefig(ROOT/'figures'/'fig_paired200_all_strong_ret50.png',dpi=220);plt.close(fig)
sev=pd.read_csv(ROOT/'results'/'paired_multistart200_all_methods_raw_by_severity.csv');fig,ax=plt.subplots(figsize=(7.2,4.2))
for m,g in sev.groupby('method',sort=False):g=g.sort_values('severity');ax.plot(g.severity*100,g.mean_m,marker='o',label=lab[m])
ax.set_xlabel('Contamination severity (%)');ax.set_ylabel('Mean localization error (m)');ax.set_xticks([10,20,30,40]);ax.grid(alpha=.25);ax.legend(ncol=2,fontsize=8);fig.tight_layout();fig.savefig(ROOT/'figures'/'fig_paired200_all_strong_severity.png',dpi=220);plt.close(fig)
