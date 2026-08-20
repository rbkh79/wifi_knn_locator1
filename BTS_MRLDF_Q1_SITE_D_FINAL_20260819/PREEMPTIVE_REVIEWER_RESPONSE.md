# Preemptive Reviewer Response - Final Site-D Revision

## Is the framework post-hoc across sites?
Sites A-C informed development, so the manuscript does not present them as external validation. The geometry-conditioned hierarchy and MR-LDF constants were then frozen before Site D was collected. On Site D, branch eligibility was computed without BTS GT, the predeclared hierarchy rejected Regimes I-II and selected Regime III, and blind coordinates were saved and SHA-256 hashed before evaluation. No Site-D retuning was performed.

## Does Site D provide true independent generalization?
It provides a prospective frozen-protocol **new-site transfer**, not population-level generalization. One site cannot characterize the distribution of unseen towers, cities, operators, or propagation environments. The paper states this explicitly.

## Is Site-D GT trustworthy?
The acquisition operator confirms that the antenna-location file was recorded at the exact physical BTS location. The numeric coordinate is the median of receiver GPS fixes made at that site. We therefore call the location field-confirmed physical BTS GT, while explicitly not claiming survey-grade coordinate precision. The saved estimates are additionally rescored over 20-m and 30-m deterministic GT perturbation disks; MR-LDF remains best at all tested positions.

## Could the antenna-location file leak GT into the algorithm?
The file is used as ordinary receiver/RSS data. The frozen Site-D code does not interpret the filename as a GT label; environment parsing only distinguishes building/alley/open categories, and the antenna filename falls into the generic open category. GT is not used in branch selection, fitting, search, or ranking. A separate post-hoc diagnostic removes the entire antenna-location file; MR-LDF degrades to 62.75 m, while competitors remain roughly 366-416 m, so near-tower coverage improves absolute accuracy but does not explain the ranking.

## Why are some Site-B/Site-A baseline errors nearly identical?
Site B: 192/200 trials are exact coordinate ties; the aggregate MR gain comes from eight spatial-block NLOS basin-switch cases. Site A: the 55.09-m equality is common trust-boundary saturation; enlarging the trust radius separates the conventional losses while MR remains interior.

## Is the comparison unfair because MR has an l2 parameter prior?
No. The strict Site-A matched-regularization audit gives the conventional losses the same lambda=0.001 prior penalty; the qualitative ranking is essentially unchanged.

## Is the paper claiming universal superiority?
No. Clean strong-search L2 can outperform MR on Site B, and MR loses on one Site-A carrier subset. The paper claims the strongest observed overall RSS robustness under the matched outlier-contaminated regimes plus successful frozen-protocol transfer to one prospective Site D.
