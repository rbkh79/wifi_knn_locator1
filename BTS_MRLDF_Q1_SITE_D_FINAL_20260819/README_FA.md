# بسته نهایی مقاله GC-MR-LDF با Site D prospective transfer

این نسخه، مقاله و Supplement را با **Site D** به‌روزرسانی می‌کند. Site D پس از freeze شدن قواعد geometry-conditioning و ثابت‌های MR-LDF جمع‌آوری شده و بنابراین در مقاله به‌عنوان **prospective frozen-protocol new-site transfer** گزارش می‌شود؛ نه صرفاً یک سایت توسعه‌ای دیگر.

## وضعیت نهایی مقاله
- مقاله اصلی: `SEB_DSL_MRLDF_Q1_REVISED_FINAL.pdf` - 14 صفحه
- Supplement: `SEB_DSL_MRLDF_Q1_REVISED_SUPPLEMENT.pdf` - 8 صفحه
- سورس‌های LaTeX هر دو فایل در همین پوشه موجود است.
- Sites A-C همچنان developmental هستند.
- Site D در توسعه branch-rule یا hyperparameterها استفاده نشده است.
- ادعای population-level generalization همچنان مطرح نمی‌شود؛ Site D یک prospective transfer موفق است، نه یک cohort خارجی چندسایتی.

## نتیجه اصلی Site D
- 707 raw LTE rows
- target eNB: `134903` با metadata-only selection
- 382 target-eNB rows پس از فیلترهای frozen
- Regime I: قبل از GT رد شد (0 valid differential folds)
- Regime II: قبل از GT رد شد (sparse third sector / tri-sector gate failure)
- Regime III: قبل از GT انتخاب شد
- blind coordinates قبل از ارزیابی GT ذخیره و SHA-256 hash شدند
- موقعیت فیزیکی دکل با فایل برداشت‌شده در محل دقیق آنتن field-confirmed است؛ مختصات عددی median همان GPS fixes است و survey-grade ادعا نمی‌شود.

### Post-hoc error against field-confirmed physical BTS GT
- **MR-LDF-l2: 20.23 m**
- Cauchy: 98.74 m
- SMR: 99.22 m
- L2: 366.51 m
- Huber: 419.94 m
- Soft-L1: 419.94 m

### GT-coordinate sensitivity
- 20-m disk: MR best at **289/289** shifts; minimum margin = **54.29 m**
- 30-m disk: MR best at **433/433** shifts; minimum margin = **39.00 m**

## پوشه Site D
`site_d_frozen_transfer/` شامل موارد زیر است:
- `source_inputs/D.zip`
- فایل‌های Excel بازشده‌ی کمپین
- `SITE_D_PRE_GT_AUDIT.json`
- frozen Regime-III script/protocol + portable rerun script (hash-verified)
- blind coordinates و propagation parameters
- `BLIND_COORDINATE_SHA256.txt`
- post-hoc GT evaluation
- 20/30-m reference perturbation outputs
- no-antenna-file diagnostic

## اصلاحات داوری قبلی که حفظ شده‌اند
1. Hu-Leus عددی در Supplement و به‌عنوان assumption-mismatch audit باقی مانده است.
2. Site-B 42.22-42.39 m با 192/200 exact coordinate ties و 8 spatial-block failure cases توضیح داده شده است.
3. Site-A 55.09 m equality با trust-boundary saturation و trust-radius diagnostic توضیح داده شده است.
4. sensitivity یکپارچه‌ی lambda/prior/gamma/trust/search/support/grid spacing حفظ شده است.
5. grid spacing به‌صورت material frozen development constant گزارش می‌شود.
6. raw-row counts از effective spatial support جدا شده‌اند.
7. GT perturbation Sites A-C و Site D در متن/ضمیمه گزارش شده است.

## Claim نهایی
مقاله ادعای universal superiority ندارد. ادعای نهایی این است که MR-LDF-l2 در معماری‌های matched ارزیابی‌شده، قوی‌ترین robust RSS estimator مشاهده‌شده برای حفظ مکان BTS در شرایط outlier-contaminated بوده و پروتکل frozen آن روی یک Site D جدید نیز به‌صورت prospective با موفقیت transfer شده است.
