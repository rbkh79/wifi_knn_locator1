# Site A Final Audit Provenance

## Primary all-real-data result
Source:
- `site_a_final_real_outlier/results/primary/clean_posthoc.csv`

Reported:
- MR-LDF-l2 = 39.22 m
- L2 / Huber / Soft-L1 / Cauchy / SMR = 55.09 m

## Paired field-derived stress
Sources:
- `site_a_final_real_outlier/results/primary/confirmatory_realdev40_trials.csv`
- `site_a_final_real_outlier/results/primary/confirmatory_realdev40_summary.csv`
- `site_a_final_real_outlier/results/primary/confirmatory_realdev40_bootstrap.csv`

Reported MR-LDF-l2:
- Median = 29.53 m
- Mean = 32.14 m
- P90 = 45.61 m
- Retention@50 = 95%

## Strict matched regularization
Source:
- `site_a_final_real_outlier/results/strict_matched_regularization/`

All conventional losses receive the same lambda=0.001 prior penalty around (P100,n)=(-80,2).

## Sector-ID-only necessity audit
Sources:
- `site_a_necessity_audit/results/sector_id_bootstrap500.csv`
- `site_a_necessity_audit/results/sector_id_leave_one_source_out.csv`

Reported metadata-only diagnostic:
- full-data nominal error = 16.37 m
- bootstrap median = 16.37 m
- bootstrap P90 = 31.90 m
- bootstrap Retention@50 = 98.8%
- removal of sparse sector-source files can make the proposal ineligible

## Actual real-NLOS record inclusion
Sources:
- `site_a_necessity_audit/results/real_nlos_rows_method_independent.csv`
- `site_a_necessity_audit/results/real_nlos_fixed_basin_continuation.csv`
- `site_a_necessity_audit/results/real_nlos_error_curve_wide.csv`

The original measured rows are included with their recorded RSRP unchanged. No new amplitude noise is added.
MR-LDF-l2 error at 0/25/50/75/100% inclusion:
38.93 / 35.16 / 35.13 / 34.98 / 34.90 m.

## Trust/boundary mechanism
Sources:
- `site_a_boundary_carrier_ablation/trust_radius_summary.csv`
- `site_a_boundary_carrier_ablation/boundary_baselines_full.csv`
- `site_a_boundary_carrier_ablation/objective_rays.csv`

Key result:
- Rt=37.5 m: conventional losses = 55.09 m and trust-edge saturated; MR-LDF interior.
- Rt=75 m: conventional losses separate to 91.54-94.81 m; MR-LDF = 37.76 m and remains interior.
- Rt=125 m: conventional losses move to ~166-169 m.

## Carrier negative control
Source:
- `site_a_boundary_carrier_ablation/carrier_ablation_combined.csv`

MR-LDF does not win every subset; subset 2+3 is retained as a negative control.
