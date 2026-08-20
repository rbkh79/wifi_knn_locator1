# Draft Response to Reviewer Concerns - Site-D Final Revision

## Concern 1 - Development bias / lack of independent validation
We agreed with this concern in the previous revision and explicitly labeled Sites A-C as developmental. We have now added a new Site D collected after the geometry-conditioned branch rules and MR-LDF constants were frozen. Site-D BTS GT was not used for branch eligibility, fitting, search, or estimator ranking. The predeclared hierarchy rejected Regimes I-II, selected Regime III, and the six blind coordinate estimates were written and SHA-256 hashed before GT evaluation. Against the field-confirmed physical BTS location, MR-LDF-l2 gives 20.23 m error versus 98.74-419.94 m for the five matched alternatives. We therefore now describe Site D as a **prospective frozen-protocol new-site transfer**, while still avoiding a population-level generalization claim from one prospective tower.

## Concern 2 - Limited number of sites / effective sample support
The revised evidence now includes three developmental field sites plus one prospective Site D. We still do not treat raw rows as independent spatial samples. Site D contains 707 raw LTE rows, 382 retained target-eNB rows, and two supported views with 31 and 16 independent 10-m cells. Broader cross-city/operator generalization remains a stated limitation.

## Concern 3 - Non-survey-grade GT
For Sites A-C we retain the deterministic 20-m reference-location perturbation audit. For Site D, the acquisition operator confirms that the antenna-location measurements were recorded at the exact physical BTS location. The numerical coordinate used in the paper is the median of receiver GPS fixes made while standing at that site; therefore we describe it as **field-confirmed physical BTS ground truth**, not survey-grade coordinate control. Rescoring the already-saved blind coordinates shows MR-LDF remains best at 289/289 positions within a 20-m disk (minimum margin 54.29 m) and 433/433 positions within a 30-m disk (minimum margin 39.00 m).

## Concern 4 - Hu-Leus fairness
We agree that the common-source isotropic DRSS assumptions are not fully matched to directional LTE sectors. Numerical Hu-Leus A-BLUE/LE results remain removed from the main result table and are reported only in the Supplement as an explicit assumption-mismatch audit.

## Concern 5 - Hyperparameter sensitivity
We retain the consolidated sensitivity analysis. MR-LDF lambda/prior, gamma, trust radius, fixed-phase search extent, and support thresholds are audited. Grid spacing is materially sensitive and is explicitly identified as a frozen development discretization constant rather than an invariant hyperparameter. No Site-D retuning is performed.

## Concern 6 - Near-identical Site-B fairness numbers
The mechanism audit remains: MR-LDF and each conventional estimator return exactly the same coordinate in 192/200 trials. All aggregate mean-error improvement arises from eight spatial-block NLOS cases; mean gain on tied cases is 0 m and on the eight disagreement cases is approximately 291-296 m.

## Concern 7 - Statistical power / interpretation
The manuscript distinguishes raw rows from effective spatial support and limits bootstrap interpretation to within-site paired corruption uncertainty. The new Site D reduces, but does not eliminate, the external-generalization limitation. The final claim is estimator-specific and explicitly separates successful one-site prospective transfer from population-level generalization.
