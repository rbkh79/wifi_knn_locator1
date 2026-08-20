# Reviewer-Concern Resolution - final Site-D revision (2026-08-19)

## 1. Development bias / external generalization
The previous version correctly admitted that Sites A-C were developmental. The new revision now adds **Site D**, collected after the protocol freeze. The predeclared hierarchy is applied without BTS GT, the blind coordinates are saved and SHA-256 hashed before evaluation, and no Site-D hyperparameter retuning is performed.

This materially reduces the development-bias concern. The manuscript still does **not** claim population-level external generalization: Site D is one prospective field transfer, not a multi-site external validation cohort.

## 2. Number of sites / effective support
The paper now contains three developmental sites (A-C) plus one prospectively collected site (D). Raw row counts are not treated as independent spatial sample counts. Site D has 707 raw rows, 382 retained target-eNB rows, and two supported propagation views with 31 and 16 independent 10-m cells.

## 3. Ground-truth quality
For Sites A-C, deterministic 20-m reference perturbation remains reported. For Site D, the acquisition operator confirms that the antenna-location file was recorded at the exact physical BTS location. The numerical coordinate is the median of GPS fixes at that physical site and is therefore field-confirmed but not described as survey-grade.

The already-saved Site-D coordinates are rescored without refitting:
- 20-m disk: MR-LDF best at 289/289 shifts; minimum margin 54.29 m.
- 30-m disk: MR-LDF best at 433/433 shifts; minimum margin 39.00 m.

## 4. Hu-Leus assumption mismatch
Unchanged from the prior fix: numerical Hu-Leus A-BLUE/LE results remain in the Supplement only as an assumption-mismatch audit.

## 5. Hyperparameter sensitivity
Unchanged from the prior fix. Lambda/prior/gamma/trust/search/support sensitivity is summarized, while 75-m grid spacing remains explicitly identified as a material frozen development constant.

## 6. Near-identical Site-B 42.22-42.39 m
Unchanged from the prior mechanism audit: 192/200 exact coordinate ties; all aggregate mean gain comes from eight spatial-block NLOS cases.

## 7. Final claim boundary
The revised manuscript now supports two distinct statements:
1. Within matched developmental field/stress architectures, MR-LDF-l2 provides the strongest observed overall RSS localization robustness under the evaluated outlier regimes.
2. The frozen protocol transfers successfully to one prospectively collected new Site D, where MR-LDF-l2 gives 20.23 m versus 98.74-419.94 m for five matched alternatives.

It still does not claim universal clean-data dominance or population-level generalization across unseen towers/cities/operators.
