#!/usr/bin/env python3
from pathlib import Path
import pandas as pd, numpy as np
ROOT=Path(__file__).resolve().parents[1]; OUT=Path(__file__).resolve().parent
lp=pd.read_csv(ROOT/'results'/'mrldf_lambda_prior_sensitivity_20condition.csv')
gt=pd.read_csv(ROOT/'results'/'mrldf_geometry_trust_sensitivity_clean.csv')
grid=pd.read_csv(ROOT/'results'/'grid_spacing_sensitivity_summary.csv')
margin=pd.read_csv(ROOT/'results'/'search_margin_fixed_phase_summary.csv')
radius=pd.read_csv(ROOT/'results'/'radius_rule_threshold_sensitivity.csv')
rows=[]
# robust-core settings, fixed 20-condition panel
for group,z in lp.groupby('group'):
    rows.append(dict(parameter_group=group,n_settings=len(z),tested_values=';'.join(z.setting.astype(str)),clean_error_range_m=f"{z.clean_error_m.min():.2f}-{z.clean_error_m.max():.2f}",stress_mean_range_m=f"{z.mean_error_m.min():.2f}-{z.mean_error_m.max():.2f}",retention_range_pct=f"{100*z.retain50.min():.1f}-{100*z.retain50.max():.1f}",interpretation='stable on fixed 20-condition panel'))
# geometry/trust clean
for group,z in gt.groupby('group'):
    rows.append(dict(parameter_group=group,n_settings=len(z),tested_values=';'.join(z.setting.astype(str)),clean_error_range_m=f"{z.clean_error_m.min():.2f}-{z.clean_error_m.max():.2f}",stress_mean_range_m='not rerun in original one-factor audit',retention_range_pct='-',interpretation='clean solution stable'))
# fixed-phase search margin
rows.append(dict(parameter_group='search_margin_fixed_phase',n_settings=len(margin),tested_values=';'.join(margin.search_margin_m.astype(str)),clean_error_range_m=f"{margin.clean_error_m.min():.2f}-{margin.clean_error_m.max():.2f}",stress_mean_range_m=f"{margin.mean_error_m.min():.2f}-{margin.mean_error_m.max():.2f}",retention_range_pct=f"{100*margin.retain50.min():.1f}-{100*margin.retain50.max():.1f}",interpretation='stable after lattice-phase fix'))
# support threshold
rows.append(dict(parameter_group='min_train_per_parameter_threshold',n_settings=len(radius),tested_values=';'.join(radius.min_train_per_parameter_threshold.astype(str)),clean_error_range_m='selected radius always 60 m',stress_mean_range_m='-',retention_range_pct='-',interpretation='support-rule decision stable'))
# grid spacing deliberately exposed as material
rows.append(dict(parameter_group='grid_spacing',n_settings=len(grid),tested_values=';'.join(grid.grid_step_m.astype(str)),clean_error_range_m=f"{grid.clean_error_m.min():.2f}-{grid.clean_error_m.max():.2f}",stress_mean_range_m=f"{grid.mean_error_m.min():.2f}-{grid.mean_error_m.max():.2f}",retention_range_pct=f"{100*grid.retain50.min():.1f}-{100*grid.retain50.max():.1f}",interpretation='material discretization constant; not claimed insensitive'))
out=pd.DataFrame(rows); out.to_csv(OUT/'conclusion_stability_compact.csv',index=False)
# machine-readable ranges
summary={
 'lambda_prior_all_9_configs_retention_same': bool(np.allclose(lp.retain50,lp.retain50.iloc[0])),
 'lambda_prior_stress_mean_min': float(lp.mean_error_m.min()),
 'lambda_prior_stress_mean_max': float(lp.mean_error_m.max()),
 'lambda_prior_clean_min': float(lp.clean_error_m.min()),
 'lambda_prior_clean_max': float(lp.clean_error_m.max()),
 'fixed_phase_margin_stable': bool(margin[['clean_error_m','mean_error_m','retain50']].nunique().max()==1),
 'radius_selected_unique': sorted(radius.selected_radius_m.unique().tolist()),
 'grid_spacing_is_material': bool(grid.retain50.max()-grid.retain50.min()>=0.2),
}
pd.DataFrame([summary]).to_csv(OUT/'conclusion_stability_summary.csv',index=False)
print(out.to_string(index=False)); print('\n',summary)
