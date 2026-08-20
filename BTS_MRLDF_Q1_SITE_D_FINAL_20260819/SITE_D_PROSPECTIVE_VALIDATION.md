# Site D Prospective Frozen-Protocol Validation Note

## Why Site D changes the manuscript
Sites A-C informed method development. Site D was collected after the geometry-conditioned hierarchy and MR-LDF constants were frozen (`FROZEN_PROTOCOL.json`, version `2026-08-17-pre-untouched-site-freeze`). Therefore Site D is not used to choose the branch logic or tune MR-LDF.

## Validation firewall
1. Select the dominant target eNB by metadata only.
2. Apply frozen receiver-accuracy and RSRP validity filters.
3. Evaluate Regime I eligibility without BTS GT.
4. If ineligible, evaluate Regime II without BTS GT.
5. If ineligible, evaluate Regime III using the frozen support/isotropy rules.
6. Save all blind estimator coordinates and propagation parameters.
7. Hash the canonical blind-coordinate CSV payload with SHA-256.
8. Only then evaluate against the field-confirmed physical BTS location.

Blind-coordinate SHA-256:
`d6f25e6b313cb90f14725fba6d0c8dcfa274bb5f07f72b327c16fcdca9730e87`

## Pre-GT branch result
- Regime I: ineligible - 0 valid leave-one-source differential folds (minimum 4).
- Regime II: ineligible - third sector has one independent 10-m cell and frozen tri-sector geometry gate fails.
- Regime III: eligible - two independently supported views and projected-isotropy candidates pass gamma=0.03.

## Field ground truth
The acquisition operator confirms that the antenna-location file was recorded at the exact physical BTS location. The numerical coordinate used for error calculation is the median of GPS fixes recorded while standing at that location: (36.3123987, 59.5224971). The physical site identity is therefore field-confirmed, but the numeric coordinate is not claimed to be survey-grade.

## Blind performance
| Estimator | Error (m) |
|---|---:|
| MR-LDF-l2 | 20.23 |
| Cauchy | 98.74 |
| SMR | 99.22 |
| L2 | 366.51 |
| Huber | 419.94 |
| Soft-L1 | 419.94 |

Reference-coordinate rescoring does not refit any estimator:
- 20 m disk: MR best at 289/289 positions, minimum margin 54.29 m.
- 30 m disk: MR best at 433/433 positions, minimum margin 39.00 m.

## Claim boundary
This is one prospective frozen-protocol new-site transfer. It directly reduces the previous development-bias concern, but it is not sufficient to claim population-level generalization across unseen towers, operators, cities, or propagation environments.

## Portable rerun verification
`run_siteD_regimeIII_blind_portable.py` replaces only the hard-coded filesystem root with the script directory. A clean rerun reproduces the exact original coordinate hash: `d6f25e6b313cb90f14725fba6d0c8dcfa274bb5f07f72b327c16fcdca9730e87`.
