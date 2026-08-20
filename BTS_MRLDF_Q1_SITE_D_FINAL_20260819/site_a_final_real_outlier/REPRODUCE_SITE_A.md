# Reproducing the final Site-A audit

This directory preserves the exact experiment scripts and source archives used for the expanded Site-A results reported in the article.

## Inputs
- `source_inputs/siteA_base_dataset_20260818.zip`: previous Site-A field archive.
- `source_inputs/siteA_new_campaign_20260819.zip`: the new 2026-08-19 Site-A campaign (`outlier(2).zip`).

## Exact script dependency chain
The archived runtime scripts were written for the `/mnt/data` research runtime and use these names:
1. `run_siteA_sector_geom_mrldf_core.py`
2. `run_siteA_sig_basin_clean.py`
3. `run_siteA_sig_ownobjective_clean.py`
4. `run_siteA_sig_ownobjective_stress.py`
5. `run_siteA_sig_ownobj_matchedridge_clean.py`
6. `run_siteA_sig_ownobj_matchedridge_stress.py`

The package stores exact snapshots of all six files. The first script expects the base input zip and an extracted directory for the new campaign. The published CSV outputs are already included under `results/` and are covered by SHA-256 hashes.

## Scientific scope
- Target transmitter: MNC 35, eNB 134620 only.
- Receiver Accuracy filter: <=30 m (reference-coordinate quality, not RSRP-outlier deletion).
- All physically valid target-eNB RSRP observations are retained.
- Propagation: one shared BTS coordinate; view-specific `P100,n` for three supported carrier views.
- GT-free sector-identity basin from target-eNB sector labels; sparse sectors provide geometry evidence only.
- Primary comparison: identical observations, weights, geometry, bounds, basin, and search for L2, Huber, soft-L1, Cauchy, SMR, and MR-LDF-l2; each estimator ranks candidates by its own objective after the common boundary-hit rule.
- Stress: 40 paired empirical field-derived negative-deviation replays using the 69-value Site-A deviation pool.
- Strict fairness: the five conventional losses also receive the same lambda=0.001 P100/n prior penalty as MR-LDF-l2.
