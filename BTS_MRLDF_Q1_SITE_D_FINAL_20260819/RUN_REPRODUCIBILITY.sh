#!/usr/bin/env bash
set -euo pipefail

# From package root.
python code/run_seb_mrldf_primary200.py --start 0 --end 100 --workers 8
python code/run_seb_mrldf_primary200.py --start 100 --end 200 --workers 8

# Equal-information raw-row fairness (can run as one command on a normal workstation).
python code/16_raw200_architecture_controlled_fairness.py --start 0 --end 200 --workers 8

python code/17_spatial_block_failure_analysis.py
python code/19_paired_retention_statistics.py
python code/15_sensitivity_mrldf_existing_data.py

# Diagnostic grid runs.
python code/18_grid_margin_sensitivity.py --config-index 0
python code/18_grid_margin_sensitivity.py --config-index 1
python code/18_grid_margin_sensitivity.py --config-index 2
python code/18b_search_margin_fixed_phase.py --margin 25
python code/18b_search_margin_fixed_phase.py --margin 50
python code/18b_search_margin_fixed_phase.py --margin 75

pdflatex -interaction=nonstopmode -halt-on-error SEB_DSL_MRLDF_Q1_REVISED_FINAL.tex
pdflatex -interaction=nonstopmode -halt-on-error SEB_DSL_MRLDF_Q1_REVISED_FINAL.tex
pdflatex -interaction=nonstopmode -halt-on-error SEB_DSL_MRLDF_Q1_REVISED_SUPPLEMENT.tex
pdflatex -interaction=nonstopmode -halt-on-error SEB_DSL_MRLDF_Q1_REVISED_SUPPLEMENT.tex
