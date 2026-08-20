# خلاصه نتایج نهایی چندسایتی — 2026-08-19

## Site B
- Clean/raw: 10.88 m
- 200 paired raw-row outlier, matched SEB architecture: MR 15.56 median / 30.57 mean / 32.57 P90 / 96.5% Ret@50
- Conventional sector estimators: 42.22–42.39 m mean, 93.5% Ret@50

## Site C
- 283 raw RSRP
- Clean/all-field: MR 32.66 m; baselines 85.92–92.16 m
- 40 field-derived stress: MR 60.66 median / 63.26 mean / 101.44 P90 / 37.5% Ret@50
- Baselines: 86.02–97.41 m mean, 0% Ret@50
- All paired mean-error bootstrap intervals favor MR

## Expanded Site A
- target eNB: 134620 only
- raw target rows: 1277
- proposal 10-m cells: 153
- three view-specific log-distance models with one shared coordinate
- all-real-data error: MR 39.22 m; all five matched comparators 55.09 m
- Site-A negative field-deviation pool: 69 values, median -13 dB, min -19 dB
- 40 paired field-derived stress: MR 29.53 median / 32.14 mean / 45.61 P90 / 95% Ret@50
- baselines: 52.40–53.86 m mean / 5–12.5% Ret@50
- paired MR mean-error gain: 20.25–21.72 m; every 95% CI > 0
- matched-ridge audit: giving every baseline lambda=0.001 and prior (-80,2) leaves results unchanged to reported precision

## Claim boundary
The evidence now shows the same estimator-level direction on Site B, Site C, and expanded Site A under matched architectures. This strengthens cross-dataset support for MR-LDF-l2 under outlier contamination. It is not untouched population-level validation because the field sites informed method development.

## Site D - prospective frozen-protocol transfer
- Site D پس از freeze شدن protocol جمع‌آوری شده است.
- eNB هدف: 134903
- 707 raw rows؛ 382 target-eNB rows پس از فیلتر frozen.
- Regime I و II قبل از GT رد شدند؛ Regime III انتخاب شد.
- blind coordinates قبل از GT hash شدند.
- موقعیت فیزیکی دکل با برداشت در محل دقیق آنتن field-confirmed است.
- MR-LDF-l2: **20.23 m**
- Cauchy: 98.74 m؛ SMR: 99.22 m؛ L2: 366.51 m؛ Huber/Soft-L1: 419.94 m.
- GT perturbation: MR در 289/289 حالت شعاع 20m و 433/433 حالت شعاع 30m بهترین باقی می‌ماند.
