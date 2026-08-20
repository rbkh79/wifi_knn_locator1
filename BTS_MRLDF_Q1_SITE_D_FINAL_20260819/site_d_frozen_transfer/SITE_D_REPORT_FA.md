# Site D — Frozen-Protocol New-Site Transfer Audit

## Status

- Site-D data were collected on 2026-08-19.
- The framework protocol file used for branch rules and MR-LDF constants is version `2026-08-17-pre-untouched-site-freeze`.
- No Site-D ground-truth coordinate was used for branch selection, model fitting, search, or parameter tuning.
- Blind localization coordinates were written first and SHA-256 hashed before the post-hoc field-reference evaluation.

## Raw-data structure

- Total rows: 707
- MNC 35: 529 rows; MNC 11: 178 rows
- Dominant target eNB selected by a metadata-only rule: `134903`
- Target-eNB rows before receiver-quality filtering: 529
- Target-eNB rows after frozen `Accuracy <= 30 m` and physical RSRP validity filtering: 382
- Three target-eNB sector identities are observed from LocalCellID suffixes: 1, 2, and 3.
- Independent 10-m sector-cell support: sector 1 = 31, sector 2 = 16, sector 3 = 1.
- Supported propagation views under the frozen minimum of 8 independent 10-m cells:
  - PCI 146 / EARFCN 1800 / LCID 11: 257 rows, 31 cells
  - PCI 283 / EARFCN 1800 / LCID 12: 117 rows, 16 cells

## Frozen geometry-conditioned branch selection

### Regime I — Differential SEB
Rejected before GT. The source/sector structure produces 0 valid leave-one-source differential folds, below the frozen minimum of 4.

### Regime II — Sector-ID constrained
Rejected before GT. Although three sector IDs occur, the third sector has only one independent 10-m cell and the frozen three-sector geometry gate fails (minimum sector-centroid angular separation is far below 60 degrees at the best categorical basin).

### Regime III — Joint multi-view
Eligible. Two independently supported target-eNB views are available, and the projected joint-RSS isotropy gate admits candidates at the frozen threshold `gamma = 0.03`.

Therefore the frozen hierarchy selects **Regime III** for Site D. No branch was selected by post-hoc localization error.

## Blind clean localization results

The blind coordinate file was saved before reference evaluation and hashed as:

`d6f25e6b313cb90f14725fba6d0c8dcfa274bb5f07f72b327c16fcdca9730e87`

The field collector has confirmed that `آنتن سایت d.xlsx` was recorded at the exact physical BTS location. The numerical GT coordinate used for post-hoc error is the median receiver coordinate in that file: latitude 36.3123987, longitude 59.5224971. We therefore treat the physical site as field-confirmed BTS ground truth, while explicitly not claiming survey-grade numeric coordinate precision; the median logged receiver accuracy in the antenna-location file is about 26.68 m.

| Estimator | Post-hoc error (m) | Isotropy | Boundary hits |
|---|---:|---:|---:|
| **MR-LDF-l2** | **20.23** | 0.3508 | 0 |
| Cauchy | 98.74 | 0.4115 | 0 |
| SMR | 99.22 | 0.4198 | 0 |
| L2 | 366.51 | 0.0313 | 0 |
| Huber | 419.94 | 0.0300 | 0 |
| Soft-L1 | 419.94 | 0.0300 | 0 |

Thus MR-LDF is the best of the six matched RSS estimators on the new Site-D raw field archive under the frozen Regime-III transfer.

## Reference-location uncertainty audit

The saved coordinates were rescored only; no estimator was refit.

- 20-m reference perturbation: 289 deterministic reference positions; MR-LDF is best at **289/289** positions. The minimum margin to the best conventional estimator is **54.29 m**.
- 30-m reference perturbation: 433 deterministic positions; MR-LDF is best at **433/433** positions. The minimum margin remains **39.00 m**.

This is important because the physical BTS site is field-confirmed but the numeric GPS coordinate is not survey-grade.

## Propagation diagnostic

With the nominal field reference, the dominant PCI-146 view shows a meaningful distance trend (simple log-distance R² about 0.40, Spearman about -0.71). The PCI-283 view has almost no simple distance trend (R² about 0.013), indicating strong directional/environmental mismatch. The frozen joint branch is therefore a difficult and relevant transfer case rather than a trivially clean LDF dataset.

MR-LDF estimates physically interior PLEs on both supported views (approximately 1.55 and 1.77), while several conventional estimators drive the second view close to the lower PLE boundary or move the BTS coordinate to a remote basin.

## Near-tower-file diagnostic

Because one input file was explicitly recorded at the antenna location, an additional post-hoc diagnostic reran the same frozen Regime-III method after removing that file. This is not the primary prospective result and was performed only as a robustness check.

- MR-LDF error without the antenna-location file: about **62.75 m**.
- L2 / Huber / Soft-L1: about **366–368 m**.
- Cauchy / SMR: about **416 m**.

Therefore the near-tower file materially helps absolute MR accuracy, as expected, but it does not explain the estimator ranking.

## Interpretation for the paper

Site D materially changes the generalization status of the manuscript. Sites A–C are developmental, whereas Site D is a new field site collected after the protocol was frozen. The correct wording is therefore **prospective frozen-protocol new-site transfer**, not broad population-level validation. The clean Site-D result directly addresses the previous absence of prospective validation, while the manuscript still distinguishes field-confirmed physical GT from survey-grade coordinate control.

The strongest defensible statement is:

> On an unseen Site D collected after protocol freeze, the predeclared geometry hierarchy rejected Regimes I–II, selected the joint multi-view branch without GT, and MR-LDF-l2 achieved a 20.23-m nominal field-reference error, versus 98.74–419.94 m for five matched conventional estimators. The MR ranking remained unchanged under deterministic 20-m and 30-m reference perturbations.

