# Site C result provenance

## Raw-field result

Source: `site_c_joint_real_env/results/clean_posthoc_gt.csv`

- MR-LDF-l2: 32.660214 m
- L2: 92.161747 m
- Huber: 86.927015 m
- Soft-L1: 85.918400 m
- Cauchy: 86.921991 m
- SMR: 91.167060 m

Model/protocol: `site_c_joint_real_env/FROZEN_PROTOCOL.json`
Exact implementation: `site_c_joint_real_env/code/run_joint_c_experiment.py`
Portable implementation: `site_c_joint_real_env/code/run_joint_c_experiment_portable.py`

## Field-deviation pool

Source: `site_c_joint_real_env/results/real_environment_deviation_pool.csv`

- N=65
- mean=-6.7846 dB
- median=-7.0 dB
- min=-19.0 dB
- max=-1.0 dB

The pool is computed before localization-estimator comparison from building/alley acquisition labels and local same-view measurements from another source file. It is not an outlier-deletion mask.

## 40-realization full-search stress

Raw 240 outputs: `site_c_joint_real_env/results/confirmatory_fullsearch_40_trials.csv`
Summary: `site_c_joint_real_env/results/confirmatory_fullsearch_40_summary.csv`
By severity: `site_c_joint_real_env/results/confirmatory_fullsearch_by_severity.csv`
Bootstrap: `site_c_joint_real_env/results/confirmatory_paired_bootstrap.csv`

Each severity 10/20/30/40% has 10 repetitions; every repetition is supplied identically to all six estimators and reruns the full 100->25->5 m search plus local refinement.
