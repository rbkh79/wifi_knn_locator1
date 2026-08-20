# Code map

- `code/run_seb_mrldf_primary200.py`: exact primary MR-LDF-l2 clean + 200 corruption runner.
- `code/mrldf.py`: standalone MR-LDF-l2 parameter estimator for P100,n.
- `code/seb_dsl_v2.py`: GT-free radius eligibility, E-optimal gate, basin proposal, bounded refinement.
- `code/ultra_v52.py`: differential model, fold/pair construction, robust losses, fixed-phase candidate grid helper.
- `code/16_raw200_architecture_controlled_fairness.py`: same-raw-data equal-information fairness audit.
- `code/17_spatial_block_failure_analysis.py`: spatial-block mechanism audit.
- `code/18_grid_margin_sensitivity.py`: grid spacing / extent diagnostic.
- `code/18b_search_margin_fixed_phase.py`: search-margin test with fixed lattice phase.
- `code/19_paired_retention_statistics.py`: paired error/retention bootstrap and condition wins.
- `code/15_sensitivity_mrldf_existing_data.py`: lambda/prior/gamma/trust-radius diagnostic.
- `code/aerpaw_sa_mrldf.py`: controlled AERPAW sector-aware transfer.

## Site C — joint multi-view real-field branch

- `site_c_joint_real_env/code/run_joint_c_experiment.py`: exact runtime script for the Site-C joint multi-view clean/raw-field experiment.
- `site_c_joint_real_env/code/run_joint_c_experiment_portable.py`: portable version using paths relative to the package.
- `site_c_joint_real_env/code/run_confirmatory_realdev_worker.py`: exact full-search worker for the frozen field-derived negative-deviation stress.
- `site_c_joint_real_env/code/run_confirmatory_realdev_worker_portable.py`: portable full-search stress worker.
- `site_c_joint_real_env/code/summarize_confirmatory_portable.py`: recomputes 40-run summaries and paired bootstrap tables.
- `site_c_joint_real_env/code/run_site_c_full_portable.sh`: convenience script for clean Site-C run + four stress severities + summary.
- `site_c_joint_real_env/FROZEN_PROTOCOL.json`: frozen model/search/stress specification.
- `site_c_joint_real_env/results/confirmatory_fullsearch_40_trials.csv`: all 240 estimator outputs (40 matched corrupted datasets × 6 estimators).
- `site_c_joint_real_env/results/confirmatory_paired_bootstrap.csv`: paired bootstrap comparison of each baseline against MR-LDF-l2.
- `site_c_joint_real_env/results/real_environment_deviation_pool.csv`: method-independent 65-value negative-deviation pool derived from Site-C field measurements.


## Site A — final sector-identity / real-outlier branch

- `site_a_final_real_outlier/code/run_siteA_sector_geom_mrldf_core.py`: exact core dependency snapshot.
- `site_a_final_real_outlier/code/run_siteA_sig_basin_clean.py`: GT-free sector-identity basin dependency.
- `site_a_final_real_outlier/code/run_siteA_sig_ownobjective_clean_exact.py`: exact primary clean comparison.
- `site_a_final_real_outlier/code/run_siteA_sig_ownobjective_stress_exact.py`: exact 40-trial field-derived stress.
- `site_a_final_real_outlier/code/run_siteA_sig_ownobj_matchedridge_clean_exact.py`: matched-regularization clean check.
- `site_a_final_real_outlier/code/run_siteA_sig_ownobj_matchedridge_stress_exact.py`: matched-regularization stress check.
- `site_a_final_real_outlier/results/primary/`: clean result, fitted P100/n, 240 trial rows, severity summary, bootstrap, 69-value pool.
- `site_a_final_real_outlier/results/strict_matched_regularization/`: strict fairness results.
- `site_a_final_real_outlier/source_inputs/`: prior Site-A archive and the 2026-08-19 new campaign archive.
- `site_a_final_real_outlier/REPRODUCE_SITE_A.md`: exact dependency chain and scope.

## Prospective Site D
- `site_d_frozen_transfer/SITE_D_PRE_GT_AUDIT.json` - pre-GT branch eligibility.
- `site_d_frozen_transfer/run_siteD_regimeIII_blind.py` - original frozen Regime-III blind localization.
- `site_d_frozen_transfer/run_siteD_regimeIII_blind_portable.py` - path-portable copy; verified to reproduce the exact blind SHA-256 coordinate hash.
- `site_d_frozen_transfer/blind_regimeIII/FROZEN_SITE_D_REGIMEIII_PROTOCOL.json` - exact Site-D frozen execution settings.
- `site_d_frozen_transfer/blind_regimeIII/blind_localization_results.csv` - blind coordinates.
- `site_d_frozen_transfer/blind_regimeIII/blind_propagation_params.csv` - fitted propagation parameters.
- `site_d_frozen_transfer/blind_regimeIII/BLIND_COORDINATE_SHA256.txt` - pre-evaluation coordinate digest.
- `site_d_frozen_transfer/siteD_posthoc_clean_errors.csv` - evaluation against field-confirmed physical BTS GT.
- `site_d_frozen_transfer/siteD_reference_perturbation_20m.csv` and `...30m.csv` - deterministic GT rescoring.
- `site_d_frozen_transfer/source_inputs/D.zip` - original Site-D input archive.
