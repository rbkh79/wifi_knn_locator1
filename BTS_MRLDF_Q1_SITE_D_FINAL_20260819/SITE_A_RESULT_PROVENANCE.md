# Site-A result provenance — final expanded audit

## Source data
- Prior Site-A archive: `site_a_final_real_outlier/source_inputs/siteA_base_dataset_20260818.zip`
- New 2026-08-19 campaign: `site_a_final_real_outlier/source_inputs/siteA_new_campaign_20260819.zip`

## Target definition
- MNC: 35
- eNB: 134620
- Receiver reference Accuracy filter: <=30 m
- No valid RSRP removed as an outlier

## Analysis support
- 1277 raw target-eNB RSRP rows
- 153 proposal cells after 10-m spatial aggregation
- Propagation views:
  - PCI407 / EARFCN100 / LocalCell71
  - PCI407 / EARFCN1800 / LocalCell11
  - PCI407 / EARFCN3048 / LocalCell61
- One shared BTS coordinate; independent P100,n per view
- Sparse other sector identities used only for GT-free categorical sector geometry

## Clean/all-real-data table
Source: `site_a_final_real_outlier/results/primary/clean_posthoc.csv`
- MR-LDF-l2: 39.216791 m
- L2/Huber/Soft-L1/Cauchy/SMR: 55.090688 m

## MR-LDF fitted parameters
Source: `site_a_final_real_outlier/results/primary/params.csv`
- EARFCN100: P100=-75.5004 dBm, n=1.1030
- EARFCN1800: P100=-60.7842 dBm, n=2.8788
- EARFCN3048: P100=-83.5052 dBm, n=1.1616

## Field-derived deviation pool
Source: `site_a_final_real_outlier/results/primary/real_block_deviation_pool.csv`
- n=69 negative deviations
- median about -13 dB
- minimum about -19 dB
- obtained by local same-view comparison using other acquisition files within 100 m

## Confirmatory paired stress
Sources:
- `site_a_final_real_outlier/results/primary/confirmatory_realdev40_trials.csv`
- `confirmatory_realdev40_summary.csv`
- `confirmatory_realdev40_by_severity.csv`
- `confirmatory_realdev40_bootstrap.csv`

Design: 4 severities x 10 repetitions; identical corruption realization given to all six estimators; raw-row corruption before cell aggregation.

Primary MR summary: median 29.5285 m; mean 32.1424 m; P90 45.6076 m; Ret@50 95%.

Paired baseline-minus-MR mean differences:
- L2 +21.5665 m, CI [18.3872,24.8041]
- Huber +21.0572 m, CI [17.0560,24.8054]
- Soft-L1 +21.7154 m, CI [17.7929,25.3298]
- Cauchy +20.2536 m, CI [16.3798,23.9979]
- SMR +21.3881 m, CI [17.5471,25.0460]

## Strict matched-regularization audit
Source: `site_a_final_real_outlier/results/strict_matched_regularization/`
All conventional estimators receive the same lambda=0.001 P100/n quadratic prior centered at (-80,2). Clean coordinates and 40-run aggregate results remain unchanged to reported precision; all paired bootstrap intervals remain positive.

## Interpretation
Site A is a development-informed real field dataset, not an untouched prospective validation site. The repeated stress is field-derived empirical-deviation replay, not 40 independently acquired NLOS campaigns.
