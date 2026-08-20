# Dataset C — Confirmatory 40-Realization Empirical Real-Deviation Stress

## پروتکل
- معماری دقیقاً همان `FROZEN_PROTOCOL.json` باقی ماند.
- مدل مشترک: Joint Multi-View shared `(x,y)` + view-specific `(P100,n)` + environment/session offsets + GPS-quality weighting + projected joint-RSS geometry gate + multi-resolution search + refinement.
- هیچ hyperparameter بر اساس نتایج این 40 اجرا تغییر نکرد.
- چهار شدت: 10، 20، 30 و 40 درصد.
- 10 تکرار مستقل در هر شدت = 40 realization برای هر estimator.
- شش estimator و در نتیجه 240 localization run کامل.
- در هر `(severity, rep)`، دقیقاً همان raw rows و همان deviation amplitudes به همه estimatorها داده شد.
- deviation amplitudes از 65 افت منفی method-independent استخراج‌شده از building/alley records خود Dataset C نمونه‌برداری شدند. این آزمون «empirical real-deviation replay» است، نه ادعای اینکه همه آلودگی‌های بازپخش‌شده NLOS فیزیکیِ مستقلاً تأییدشده‌اند.

## نتیجه روی raw real Dataset C قبل از replay
| loss      |   gt_error_m |
|:----------|-------------:|
| MR-LDF-l2 |       32.66  |
| Soft-L1   |       85.918 |
| Cauchy    |       86.922 |
| Huber     |       86.927 |
| SMR       |       91.167 |
| L2        |       92.162 |

## نتیجه کلی 40 realization
| loss      |   median_m |   mean_m |   p90_m |   ret50_pct |   ret75_pct |   max_m |   mean_runtime_s |
|:----------|-----------:|---------:|--------:|------------:|------------:|--------:|-----------------:|
| MR-LDF-l2 |     60.659 |   63.258 | 101.436 |        37.5 |        60   | 111.793 |           19.33  |
| Cauchy    |     82.328 |   86.021 | 120.477 |         0   |        15   | 133.456 |            0.453 |
| Huber     |     82.632 |   86.44  | 117.033 |         0   |        17.5 | 133.511 |            0.423 |
| Soft-L1   |     83.835 |   86.767 | 119.578 |         0   |        10   | 133.551 |            0.428 |
| SMR       |     84.892 |   89.123 | 120.985 |         0   |         7.5 | 133.365 |            0.491 |
| L2        |     91.809 |   97.414 | 124.946 |         0   |         0   | 132.103 |            0.104 |

## نتیجه به تفکیک شدت
|   severity | loss      |   median_m |   mean_m |   p90_m |   ret50_pct |
|-----------:|:----------|-----------:|---------:|--------:|------------:|
|         10 | MR-LDF-l2 |     51.74  |   61.572 | 109.563 |          50 |
|         10 | Huber     |     89.784 |   94.033 | 117.033 |           0 |
|         10 | Soft-L1   |     88.088 |   94.983 | 119.786 |           0 |
|         10 | Cauchy    |     89.522 |   95.188 | 120.658 |           0 |
|         10 | SMR       |     90.335 |   96.234 | 121.228 |           0 |
|         10 | L2        |     91.437 |   99.382 | 131.263 |           0 |
|         20 | MR-LDF-l2 |     51.118 |   54.739 |  88.608 |          50 |
|         20 | Huber     |     81.872 |   84.73  |  93.644 |           0 |
|         20 | Cauchy    |     82.331 |   87.374 |  94.449 |           0 |
|         20 | Soft-L1   |     83.533 |   87.89  |  91.081 |           0 |
|         20 | SMR       |     84.748 |   90.326 |  96.088 |           0 |
|         20 | L2        |     92.721 |  104.095 | 124.426 |           0 |
|         30 | MR-LDF-l2 |     81.253 |   72.018 |  98.305 |          20 |
|         30 | Huber     |     79.432 |   82.697 | 107.425 |           0 |
|         30 | Soft-L1   |     77.503 |   82.745 |  90.173 |           0 |
|         30 | Cauchy    |     81.737 |   84.112 | 107.725 |           0 |
|         30 | SMR       |     84.488 |   85.056 |  92.352 |           0 |
|         30 | L2        |     91.995 |   93.718 |  95.595 |           0 |
|         40 | MR-LDF-l2 |     67.571 |   64.702 |  98.557 |          30 |
|         40 | Cauchy    |     79.197 |   77.409 |  88.202 |           0 |
|         40 | Soft-L1   |     81.874 |   81.448 |  89.551 |           0 |
|         40 | Huber     |     81.78  |   84.3   |  89.552 |           0 |
|         40 | SMR       |     82.936 |   84.876 |  90.269 |           0 |
|         40 | L2        |     88.606 |   92.463 |  96.225 |           0 |

## Paired stratified bootstrap
تعریف اختلاف: `baseline error - MR error`. مقدار مثبت یعنی MR-LDF بهتر است. Bootstrap درون هر severity انجام شده و 20,000 بازنمونه دارد.

| baseline   |   mean_diff_baseline_minus_mr_m |   ci2.5_m |   ci97.5_m |   ret50_gain_mr_minus_baseline_pctpt |   ret_ci2.5_pctpt |   ret_ci97.5_pctpt |   mr_lower_error_trials |   baseline_lower_error_trials |   ties |
|:-----------|--------------------------------:|----------:|-----------:|-------------------------------------:|------------------:|-------------------:|------------------------:|------------------------------:|-------:|
| L2         |                          34.157 |    24.665 |     44.147 |                                 37.5 |              22.5 |               52.5 |                      32 |                             8 |      0 |
| Huber      |                          23.182 |    13.407 |     32.793 |                                 37.5 |              22.5 |               52.5 |                      29 |                            11 |      0 |
| Soft-L1    |                          23.509 |    14.345 |     32.44  |                                 37.5 |              22.5 |               52.5 |                      29 |                            11 |      0 |
| Cauchy     |                          22.763 |    13.32  |     32.367 |                                 37.5 |              22.5 |               52.5 |                      29 |                            11 |      0 |
| SMR        |                          25.865 |    16.214 |     35.208 |                                 37.5 |              22.5 |               52.5 |                      29 |                            11 |      0 |

## تفسیر علمی
1. MR-LDF کمترین **mean absolute BTS error** را در هر چهار شدت 10، 20، 30 و 40 درصد دارد.
2. در کل 40 realization، MR-LDF: median=60.66 m، mean=63.26 m، P90=101.44 m و Retention@50=37.5% است. هیچ baseline دیگری حتی یک trial زیر 50 m ندارد.
3. paired mean-error gain نسبت به تمام پنج baseline مثبت است و تمام 95% bootstrap CIها بالاتر از صفر هستند.
4. MR در 32/40 trial از L2 و در 29/40 trial از هر robust baseline خطای کمتری دارد.
5. برتری universal نیست: در severity=30%، median Soft-L1 و Huber اندکی از median MR کمتر است، هرچند MR کمترین mean و تنها Retention@50 غیرصفر را دارد. بنابراین claim درست «بهترین overall absolute localization accuracy under the paired real-deviation stress» است، نه «برنده همه metricها در همه conditionها».
6. این CIها عدم‌قطعیت Monte-Carlo روی همین Dataset C را نشان می‌دهند و cross-site generalization interval نیستند.
7. Dataset C قبلاً در توسعه دیده شده؛ بنابراین این نتیجه برای thesis/paper evidence قوی است ولی untouched-site confirmation را جایگزین نمی‌کند.
