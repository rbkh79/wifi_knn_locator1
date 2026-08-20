#!/usr/bin/env bash
set -euo pipefail
BASE=/mnt/data/DATASET_C_JOINT_REAL_ENV_20260818
python "$BASE/code/run_confirmatory_realdev_worker.py" 10 > "$BASE/results/log_sev10.txt" 2>&1 & p1=$!
python "$BASE/code/run_confirmatory_realdev_worker.py" 20 > "$BASE/results/log_sev20.txt" 2>&1 & p2=$!
python "$BASE/code/run_confirmatory_realdev_worker.py" 30 > "$BASE/results/log_sev30.txt" 2>&1 & p3=$!
python "$BASE/code/run_confirmatory_realdev_worker.py" 40 > "$BASE/results/log_sev40.txt" 2>&1 & p4=$!
wait $p1 $p2 $p3 $p4
