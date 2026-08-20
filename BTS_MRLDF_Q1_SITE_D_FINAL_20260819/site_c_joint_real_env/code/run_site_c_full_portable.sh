#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
python "$HERE/run_joint_c_experiment_portable.py"
for s in 10 20 30 40; do
  python "$HERE/run_confirmatory_realdev_worker_portable.py" "$s"
done
python "$HERE/summarize_confirmatory_portable.py"
