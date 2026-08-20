# Site A — Final Joint Multi-View / Sector-ID Basin / MR-LDF Real-Outlier Audit

## هدف
این بسته آخرین آزمایش Site A با داده‌های قدیمی + داده‌های جدید 2026-08-19 است. هدف، مقایسه منصفانه MR-LDF-ℓ2 با L2، Huber، Soft-L1، Cauchy و SMR در حضور تمام داده‌های معتبر، شامل داده‌های طبیعی atypical/NLOS، و سپس در stress مبتنی بر افت‌های واقعی خود Site A است.

## قاعده مهم داده
- هدف BTS فقط `MNC=35, eNB=134620` است. داده eNB=521410 در تخمین مختصات 134620 وارد نشده، چون هم‌مکانی آن در Site A تأیید نشده است.
- `Accuracy <= 30 m` فقط فیلتر کیفیت مختصات مرجع گیرنده است.
- هیچ RSRP معتبر به دلیل Outlier بودن حذف نشده است.
- 1277 raw row هدف در سه Cell/Carrier view قوی استفاده شده است.
- 153 سلول proposal مستقل/تقریباً مستقل پس از 10-m spatial aggregation وجود دارد.
- سه view اصلی: PCI407/EARFCN100/LC71، PCI407/EARFCN1800/LC11، PCI407/EARFCN3048/LC61.
- Sector-ID geometry از همه مشاهدات معتبر eNB هدف استفاده می‌کند، حتی سکتورهای کم‌support؛ اما سکتورهای کم‌support برای fit مستقل P100,n استفاده نمی‌شوند.

## معماری نهایی
1. **GT-free Sector-ID basin proposal**: فقط از شناسه سکتور و هندسه نقاط گیرنده استفاده می‌کند؛ نه RSRP و نه BTS GT.
2. مختصات BTS `(x,y)` بین سه carrier مشترک است.
3. برای هر view، `P100_v` و `n_v` مستقل تخمین زده می‌شود.
4. تمام raw rowها در final refinement باقی می‌مانند؛ spatial balancing باعث می‌شود توقف طولانی گوشی در یک سلول 10m به pseudo-replication تبدیل نشود.
5. Geometry gate از projected joint-RSS Jacobian استفاده می‌کند.
6. برای مقایسه primary، معماری و search یکسان است؛ فقط estimator/loss تغییر می‌کند.
7. Ranking داخل basin به‌صورت `boundary hits -> estimator own objective` است. این همان منطق Site-C-style own-objective comparison است و از تحمیل MedAE مشترک به همه estimatorها جلوگیری می‌کند.

## Clean / all-real-data result
تمام داده واقعی، شامل رکوردهای atypical/NLOS طبیعی، در fit حضور دارند.

| Method | BTS error (m) |
|---|---:|
| **MR-LDF-ℓ2** | **39.22** |
| L2 | 55.09 |
| Huber | 55.09 |
| Soft-L1 | 55.09 |
| Cauchy | 55.09 |
| SMR | 55.09 |

در این اجرا MR-LDF بدون boundary hit باقی می‌ماند؛ baselineها در بهترین basin خود یک boundary hit دارند.

## Real-deviation pool
یک بلوک منفی واقعی و مکانی Site A با مقایسه method-independent نسبت به اندازه‌گیری‌های همان view در شعاع محلی ساخته شد:
- pool size = 69 negative deviations
- median attenuation ≈ -13 dB
- minimum ≈ -19 dB
- هیچ‌یک از این رکوردها برای clean experiment حذف نشده‌اند.

## 40 paired empirical-real-deviation trials
شدت‌ها 10،20،30،40 درصد و برای هر شدت 10 تکرار است. corruption روی raw RSRP قبل از cell aggregation اعمال می‌شود و دقیقاً همان realization به هر شش estimator داده می‌شود.

| Method | Median (m) | Mean (m) | P90 (m) | Ret@50 |
|---|---:|---:|---:|---:|
| **MR-LDF-ℓ2** | **29.53** | **32.14** | **45.61** | **95.0%** |
| Cauchy | 55.09 | 52.40 | 55.09 | 12.5% |
| Huber | 55.09 | 53.20 | 55.09 | 7.5% |
| L2 | 55.09 | 53.71 | 55.09 | 7.5% |
| SMR | 55.09 | 53.53 | 55.09 | 7.5% |
| Soft-L1 | 55.09 | 53.86 | 55.09 | 5.0% |

### MR-LDF by severity
| Severity | Median (m) | Mean (m) | P90 (m) | Ret@50 |
|---:|---:|---:|---:|---:|
| 10% | 27.23 | 28.19 | 40.59 | 100% |
| 20% | 28.93 | 31.04 | 43.36 | 90% |
| 30% | 33.58 | 35.65 | 49.65 | 90% |
| 40% | 31.73 | 33.69 | 45.61 | 100% |

## Paired stratified bootstrap (20,000 resamples)
`baseline error - MR error`؛ مقدار مثبت یعنی MR بهتر است.

| Baseline | Mean gain of MR (m) | 95% CI (m) | MR better trials |
|---|---:|---:|---:|
| L2 | 21.57 | [18.39, 24.80] | 40/40 |
| Huber | 21.06 | [17.06, 24.81] | 38/40 |
| Soft-L1 | 21.72 | [17.79, 25.33] | 38/40 |
| Cauchy | 20.25 | [16.38, 24.00] | 37/40 |
| SMR | 21.39 | [17.55, 25.05] | 37/40 |

همه CIها کاملاً بالاتر از صفر هستند.

## سخت‌گیرانه‌تر: regularization یکسان برای همه
برای پاسخ به این ایراد احتمالی که MR فقط به‌دلیل ℓ2 prior بهتر است، به تمام پنج baseline نیز دقیقاً همان `λ=0.001` و prior `(P100,n)=(-80,2)` داده شد. نتیجه 40-trial عملاً بدون تغییر ماند:
- MR-LDF mean = 32.14 m, median = 29.53 m, P90 = 45.61 m, Ret@50 = 95%.
- baselines mean ≈ 52.40–53.86 m.
- تمام paired bootstrap CIs باز هم بالاتر از صفر هستند.

این audit قوی‌ترین evidence است که تفاوت به data-fidelity median-based estimator مربوط است، نه صرفاً وجود ridge.

## Diagnosticهایی که نهایی نشدند
- **Common-MedAE ranking** برای همه estimatorها: اختلاف lossها را بیش از حد خنثی کرد؛ MR overall mean ≈ 38.35 m بود ولی برتری آماری گسترده نداشت. بنابراین برای comparison estimatorها مناسب نبود.
- **Physical 3GPP-like horizontal pattern** با 65°/30dB و scale محدود: روی clean Site A بدتر شد (MR ≈ 96.93 m) و رد شد. این negative control نشان می‌دهد angular complexity را صرفاً برای بهتر شدن نتیجه فعال نکرده‌ایم.

## تفسیر درست
- Site A دیگر «untouched external validation» نیست؛ معماری روی داده‌های موجود توسعه/بازبینی شده است.
- بنابراین این نتیجه برای پایان‌نامه و به‌عنوان secondary field evidence قوی است، اما نباید به‌عنوان independent prospective validation معرفی شود.
- strong claim مجاز: در این Site-A matched field-derived outlier audit و تحت معماری یکسان، MR-LDF-ℓ2 کمترین خطای کلی را با فاصله معنی‌دار paired-bootstrap نسبت به تمام پنج comparator به دست داد.
- universal superiority claim مجاز نیست.
