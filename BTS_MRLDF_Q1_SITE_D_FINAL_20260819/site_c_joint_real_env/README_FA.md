# Dataset C — Joint Multi-View Real-Environment BTS Localization

## هدف
این آزمایش برای بررسی نسخه واقعی‌تر مکان‌یابی BTS روی Dataset C انجام شده است. در تمام روش‌ها، ساختار مدل، داده، candidate search، geometry gate، GPS-quality weighting، environment/session nuisance terms و bounds یکسان هستند و فقط estimator عوض می‌شود: MR-LDF-l2، L2، Huber، Soft-L1، Cauchy و SMR.

## مدل
یک مختصات مشترک BTS برای تمام viewهای هم‌مکان در نظر گرفته شده است:

`r_i,v = P100_v - 10 n_v log10(d_i/100) + delta_env(i) + c_period(i) + e_i`

- مختصات BTS `(x,y)` بین همه viewها مشترک است.
- هر Cell/Carrier دارای `P100_v` و `n_v` مستقل است.
- environment offsets برای `building` و `alley` نسبت به `open` تخمین زده می‌شوند.
- یک period/session offset کم‌بعد نیز وجود دارد.
- هیچ RSRP معتبر به دلیل outlier بودن حذف نشده است.
- فقط `Accuracy <= 30 m` به‌عنوان کیفیت مختصات receiver اعمال شده است.

## Viewهای واجد شرایط
چهار view با حداقل 8 سلول مستقل 10 متری وارد مدل شدند:
- MCI eNB 521400 / PCI18 / EARFCN3102 / LC51
- MCI eNB 521400 / PCI18 / EARFCN3300 / LC1
- Irancell eNB 134472 / PCI353 / EARFCN100 / LC71
- Irancell eNB 134472 / PCI353 / EARFCN3048 / LC61

در مجموع 283 رکورد خام وارد آزمایش شدند.

## Geometry
به‌جای differential-pair geometry، Jacobian کل مدل RSS نسبت به مختصات BTS ساخته و اثر nuisance parameters با projection حذف شده است. معیار هندسی `lambda_min / trace` است و آستانه 0.03 به‌صورت GT-free استفاده شده است. مختصات واقعی Site C در این معیار admissible است.

## نتیجه اصلی روی تمام داده واقعی Dataset C
همه building/alley/open records حفظ شده‌اند. خطاها post-hoc نسبت به Field-GT گزارش شده‌اند:

| Estimator | BTS error (m) |
|---|---:|
| **MR-LDF-l2** | **32.66** |
| Soft-L1 | 85.92 |
| Cauchy | 86.92 |
| Huber | 86.93 |
| SMR | 91.17 |
| L2 | 92.16 |

بنابراین در این architecture مشترک، MR-LDF-l2 با فاصله قابل‌توجه بهترین مختصات را داده است.

## شواهد outlier/NLOS واقعی در خود Dataset C
از building/alley records یک audit مستقل از estimator ساخته شد. برای هر رکورد، median رکوردهای همان view از source دیگری در شعاع 100 متر به‌عنوان local reference استفاده شد. فقط انحراف‌های منفی نگه داشته شدند. 65 افت منفی واقعی به دست آمد:
- Median attenuation ≈ -7 dB
- 25th percentile ≈ -9 dB
- شدیدترین افت ≈ -19 dB

این رکوردها در نتیجه اصلی حذف نشده‌اند.

## Empirical negative-deviation stress
یک diagnostic جداگانه، افت‌های منفی واقعی بالا را دوباره روی raw RSRPها اعمال کرد. candidate bank برای همه estimatorها مشترک بود. نتایج یک realization ثابت در شدت‌های 10/20/30/40 درصد:

| Severity | MR-LDF | L2 | Huber | Soft-L1 | Cauchy | SMR |
|---:|---:|---:|---:|---:|---:|---:|
| 10% | 83.89 | 91.17 | 86.93 | 91.17 | **82.21** | 86.92 |
| 20% | **57.34** | 82.21 | 67.25 | 67.25 | 67.25 | 67.25 |
| 30% | **45.74** | 92.16 | 67.27 | 74.05 | 67.27 | 82.21 |
| 40% | **83.89** | 92.16 | 86.92 | 86.92 | 86.92 | 86.92 |

در 20، 30 و 40 درصد MR-LDF بهترین است؛ در 10 درصد Cauchy حدود 1.7 متر بهتر است. این جدول diagnostic است و هنوز Monte-Carlo کامل نیست.

## Full-search 10% empirical stress diagnostic
یک اجرای کامل multi-resolution search نیز برای یک realization 10% اجرا شد:
- MR-LDF-l2: 47.85 m
- Huber: 77.12 m
- Soft-L1: 77.12 m
- SMR: 81.92 m
- Cauchy: 82.04 m
- L2: 122.71 m

در این اجرای کامل نیز MR-LDF بهترین بود.

## تفسیر
این نتیجه از نظر هدف پایان‌نامه مهم است: روی raw real Dataset C، با environment/session effects و joint `(x,y,P100,n)` estimation، MR-LDF هم دقت مطلق مناسبی (~33 m) دارد و هم در diagnosticهای empirical negative-outlier عمدتاً پایدارتر است. با این حال، برای ادعای آماری Q1 باید empirical-deviation stress با چندین repetition کامل شود و Dataset C دیگر untouched محسوب نمی‌شود.
