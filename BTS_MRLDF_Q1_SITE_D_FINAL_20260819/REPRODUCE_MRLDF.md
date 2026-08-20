# Reproduce SEB-DSL + MR-LDF-l2 and the no-new-data audits

## Install

```bash
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\\Scripts\\activate
pip install -r requirements.txt
```

## Primary MR-LDF-l2 200 audit

```bash
python code/run_seb_mrldf_primary200.py --start 0 --end 100 --workers 8
python code/run_seb_mrldf_primary200.py --start 100 --end 200 --workers 8
```

Production estimator:
- objective = `lower_median(|X theta-r|)+0.001*||theta-[-80,2]||_2^2`
- theta=[P100,n]
- P100 bounds [-240,-30] dBm
- n bounds [1,6]
- Powell, 4 deterministic starts, maxiter=100, xtol=1e-5, ftol=1e-7

## Raw-row equal-information fairness

```bash
python code/16_raw200_architecture_controlled_fairness.py --start 0 --end 200 --workers 8
```

This gives every sector estimator the same SEB support, geometry, candidate ranking and refinement. Only sector fitting changes.

Outputs:
- `results/raw200_architecture_controlled_all.csv`
- `results/raw200_architecture_controlled_overall.csv`
- `results/raw200_architecture_controlled_by_condition.csv`

## Spatial-block mechanism

```bash
python code/17_spatial_block_failure_analysis.py
```

Output: `results/spatial_block_failure_trials.csv`.

## Paired statistics

```bash
python code/19_paired_retention_statistics.py
```

Outputs:
- `results/paired_error_retention_statistics.csv`
- `results/conditionwise_wins.csv`

## Existing-data sensitivity

```bash
python code/15_sensitivity_mrldf_existing_data.py
python code/18_grid_margin_sensitivity.py --config-index 0
python code/18_grid_margin_sensitivity.py --config-index 1
python code/18_grid_margin_sensitivity.py --config-index 2
python code/18b_search_margin_fixed_phase.py --margin 25
python code/18b_search_margin_fixed_phase.py --margin 50
python code/18b_search_margin_fixed_phase.py --margin 75
```

Important: search-margin changes use a fixed lattice phase. Changing margin must not translate the candidate lattice.

## Frozen untouched-site protocol

Use `FROZEN_PROTOCOL.json`. Do not change these settings after new-site collection begins. Compute eligibility, save/hash the coordinate, then reveal GT.

## Compile

```bash
pdflatex -interaction=nonstopmode -halt-on-error SEB_DSL_MRLDF_Q1_REVISED_FINAL.tex
pdflatex -interaction=nonstopmode -halt-on-error SEB_DSL_MRLDF_Q1_REVISED_FINAL.tex
pdflatex -interaction=nonstopmode -halt-on-error SEB_DSL_MRLDF_Q1_REVISED_SUPPLEMENT.tex
pdflatex -interaction=nonstopmode -halt-on-error SEB_DSL_MRLDF_Q1_REVISED_SUPPLEMENT.tex
```

## Prospective Site-D rerun
From the extracted package root:

```bash
cd site_d_frozen_transfer
python run_siteD_regimeIII_blind_portable.py
```

Expected blind coordinate SHA-256:

```text
d6f25e6b313cb90f14725fba6d0c8dcfa274bb5f07f72b327c16fcdca9730e87
```

The portable script changes only the filesystem root relative to the original frozen blind script. It has been verified to reproduce the exact canonical coordinate hash. GT evaluation files are separate and are not required to generate the blind coordinate estimates.
