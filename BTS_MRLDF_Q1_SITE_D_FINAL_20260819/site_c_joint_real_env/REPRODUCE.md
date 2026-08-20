# Reproduce Site C joint multi-view experiment

The `code/*_portable.py` scripts use paths relative to this directory. The archived `code/run_joint_c_experiment.py` and `run_confirmatory_realdev_worker.py` are the exact runtime versions used for the reported results and retain their original `/mnt/data/...` paths.

## Dependencies

```bash
pip install numpy pandas scipy matplotlib tabulate openpyxl
```

## Clean/raw-field experiment and empirical pool

```bash
python code/run_joint_c_experiment_portable.py
```

## Full 40-realization paired stress

This reruns all six estimators end to end and can take substantial time because the median objective uses repeated Powell optimization.

```bash
for s in 10 20 30 40; do
  python code/run_confirmatory_realdev_worker_portable.py "$s"
done
python code/summarize_confirmatory_portable.py
```

or:

```bash
bash code/run_site_c_full_portable.sh
```

The primary files are `results/clean_posthoc_gt.csv`, `results/confirmatory_fullsearch_40_trials.csv`, `results/confirmatory_fullsearch_40_summary.csv`, and `results/confirmatory_paired_bootstrap.csv`.
