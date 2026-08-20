# گزارش نهایی — MR-LDF Necessity & Real-NLOS Audit روی Site A

## 1) Sector-ID-only baseline

- خطای post-hoc مرکز Sector-ID روی کل داده: **16.37 m**.
- bootstrap تعداد **500** روی سلول‌های مکانی سکتورها: median GT error = **16.37 m**، P90 = **31.90 m**، P95 = **41.94 m** و Retention@50 = **98.8%**.
- median جابه‌جایی مرکز نسبت به full-data basin = **10.00 m** و P90 = **22.36 m**.
- با این حال، leave-one-source-out نشان می‌دهد حذف **2** منبع کلیدی باعث ineligible شدن Sector-ID می‌شود: `base_5.xlsx` و `base_6.xlsx`. علت: یکی تنها پشتیبان sector-2 و دیگری تنها پشتیبان sector-3 است.

> نتیجه: Sector-ID-only روی Site A یک baseline هندسی بسیار قوی است، اما به metadata و دو منبع sparse-sector وابسته است؛ بنابراین نباید آن را به‌عنوان baseline RSS یا یک localizer عمومی برای همه سایت‌ها جا زد.

## 2) Real-NLOS inclusion — بدون افزودن هیچ نویز

- تعداد رکورد واقعی منفی شناسایی‌شده به‌صورت method-independent: **69**.
- median افت واقعی: **-13.0 dB**؛ شدیدترین افت: **-19.0 dB**.
- در این آزمایش هیچ RSRP تغییر نکرده است. رکوردهای واقعی NLOS ابتدا کنار گذاشته شدند و سپس 0/25/50/75/100 درصد همان رکوردهای واقعی با یک مسیر nested از پیش seed‌شده به داده بازگردانده شدند.
- تمام lossها همان prior `(-80,2)` و همان `lambda=0.001` را دارند؛ فقط data-fidelity loss فرق می‌کند.

| Real-NLOS pool included | MR-LDF | L2 | Huber | Soft-L1 | Cauchy | SMR |
|---:|---:|---:|---:|---:|---:|---:|
| 0% | **38.93** | 55.09 | 55.09 | 55.09 | 55.09 | 55.09 |
| 25% | **35.16** | 55.09 | 55.09 | 55.09 | 55.09 | 55.09 |
| 50% | **35.13** | 55.09 | 55.09 | 55.09 | 55.09 | 55.09 |
| 75% | **34.98** | 55.09 | 55.09 | 55.09 | 55.09 | 55.09 |
| 100% | **34.90** | 55.09 | 55.09 | 55.09 | 55.09 | 55.09 |

MR-LDF در تمام پنج نقطه زیر 50 m می‌ماند؛ پنج comparator در این fixed basin روی مختصات 55.09 m و یک boundary hit باقی می‌مانند. در 100% بازگردانی رکوردهای واقعی NLOS، MR-LDF حدود **34.90 m** است.

## 3) پایداری پارامترهای propagation

- 0%: mean |ΔP100| = 0.000 dB، mean |Δn| = 0.000.
- 25%: mean |ΔP100| = 0.544 dB، mean |Δn| = 0.128.
- 50%: mean |ΔP100| = 1.582 dB، mean |Δn| = 0.404.
- 75%: mean |ΔP100| = 0.439 dB، mean |Δn| = 0.085.
- 100%: mean |ΔP100| = 0.446 dB، mean |Δn| = 0.095.

نکته: اضافه‌شدن این بلوک واقعی الزاماً نباید خطا را مونوتون زیاد کند؛ این رکوردها علاوه بر attenuation، اطلاعات مکانی هم دارند. بنابراین این آزمایش را باید **real-record inclusion / stability audit** نامید، نه synthetic breakdown contamination.

## 4) نتیجه قابل استفاده در مقاله

**ادعای درست:** در یک basin هندسی مشترک و با regularization یکسان، MR-LDF بهترین estimator مبتنی بر RSS در Site A است و با بازگرداندن خود رکوردهای NLOS واقعی همچنان داخل 50 m باقی می‌ماند، در حالی که L2/Huber/Soft-L1/Cauchy/SMR به راه‌حل مرزی 55.09 m می‌رسند.

**ادعای نادرست که نباید نوشته شود:** MR-LDF بهترین localizer مطلق Site A در برابر هر نوع اطلاعات جانبی است؛ چون Sector-ID-only روی full dataset nominally 16.37 m دارد.

بهترین framing برای مقاله: **Sector-ID proposes the physical basin; MR-LDF provides the robust RSS-based propagation fit and coordinate refinement.**