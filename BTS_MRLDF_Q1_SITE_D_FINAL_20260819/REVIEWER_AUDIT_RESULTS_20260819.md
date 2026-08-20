# Reviewer Audit Results - Final Site-D Revision

## Developmental Sites A-C
The prior reviewer audits remain unchanged:
- Deterministic 20-m reference perturbation: MR-LDF retains the best paired-stress mean ranking at 289/289 shifts on each of Sites A-C.
- Site-B equal-information mechanism: 192/200 exact coordinate ties; all aggregate mean gain comes from 8 spatial-block NLOS disagreement trials.
- Hyperparameter conclusion-stability: lambda/prior/gamma/trust/search/support audits retained; grid spacing remains a material development constant.
- Site-A trust-radius audit: equal 55.09-m conventional outputs are boundary saturation, not duplicated losses.

## Prospective Site D
Collection date: 2026-08-19, after protocol version `2026-08-17-pre-untouched-site-freeze`.

Pre-GT:
- 707 total raw LTE rows.
- dominant target eNB 134903 selected by metadata only.
- 382 target-eNB rows after frozen filtering.
- Regime I rejected: 0 valid differential folds.
- Regime II rejected: sparse third sector / frozen tri-sector gate failure.
- Regime III selected: two supported views pass projected-isotropy eligibility.
- Blind estimator coordinates saved and SHA-256 hashed before GT evaluation.

Field-confirmed physical BTS GT:
- acquisition operator confirms antenna-location file was recorded at exact physical BTS location.
- numeric coordinate = median GPS fixes at that location: 36.3123987, 59.5224971.
- coordinate is receiver-GNSS-derived and not claimed survey-grade.

Blind errors:
- MR-LDF-l2: 20.23 m
- Cauchy: 98.74 m
- SMR: 99.22 m
- L2: 366.51 m
- Huber: 419.94 m
- Soft-L1: 419.94 m

Reference-coordinate rescoring without refitting:
- 20-m disk: MR best 289/289; minimum margin 54.29 m.
- 30-m disk: MR best 433/433; minimum margin 39.00 m.

No-antenna-file post-hoc diagnostic:
- MR-LDF: 62.75 m
- L2/Huber/Soft-L1: about 366-368 m
- Cauchy/SMR: about 416 m

Interpretation: Site D directly addresses the prior absence of prospective validation, but one prospective tower is not sufficient for population-level generalization.
