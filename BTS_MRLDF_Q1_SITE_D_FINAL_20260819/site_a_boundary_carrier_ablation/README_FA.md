# Site A — Boundary/Carrier Ablation Audit

## هدف
این audit برای پاسخ به این سؤال اجرا شد که چرا L2، Huber، Soft-L1، Cauchy و SMR در آزمایش اصلی Site A همگی خطای 55.09 m داده‌اند.

## نتیجه قطعی
این برابری ناشی از یکی شدن توابع زیان یا bug در پیاده‌سازی نیست. objectiveها و پارامترهای fitted هر روش متفاوت‌اند، اما در trust radius = 37.5 m هر پنج baseline به یک مختصات یکسان می‌رسند که دقیقاً گوشه‌ی مثبت trust box است:

Q_sector = (-53.12745, -97.32855) m

baseline coordinate = Q_sector + (37.5, 37.5) m = (-15.62745, -59.82855) m

بنابراین عدد 55.09 m یک **trust-box saturation** است، نه یک optimum داخلی مشترک.

## Boundary-rule diagnostic
چهار حالت برای پنج baseline اجرا شد:
- boundary ranking روشن، n in [1,6]
- boundary ranking خاموش، n in [1,6]
- boundary ranking روشن، n in [0.5,6]
- boundary ranking خاموش، n in [0.5,6]

در هر چهار حالت، هر پنج baseline همان 55.09 m و همان گوشه‌ی trust box را دادند. با بازکردن lower bound، view سوم فقط از n=1 به n=0.5 چسبید؛ مختصات تغییر نکرد. پس علت اصلی نه lexicographic boundary rule است و نه صرفاً n>=1.

## Carrier ablation
- Views 1+2: همه پنج baseline = 55.09 m، حتی با boundary_hits=0.
- Views 1+3: همه پنج baseline = 55.09 m.
- Views 2+3: همه پنج baseline = 55.09 m.
- همه سه view: همان نتیجه اصلی.

پس view سوم به‌تنهایی علت collapse نیست. جهت غالب objectiveهای جمعی در داخل basin مشترک است.

## Trust-radius diagnostic
| Trust | MR-LDF | L2 | Huber | Soft-L1 | Cauchy | SMR |
|---:|---:|---:|---:|---:|---:|---:|
| 37.5 m | 38.60 | 55.09 | 55.09 | 55.09 | 55.09 | 55.09 |
| 75 m | 37.76 | 91.54 | 94.81 | 94.46 | 93.94 | 93.86 |
| 125 m | — | 169.22 | 166.17 | 167.73 | 167.84 | 168.16 |

در 37.5 m همه baselineها روی گوشه trust box هستند. در 75 m equality شکسته می‌شود، ولی همه baselineها باز روی لبه‌ی trust box جدید قرار می‌گیرند و خطا بدتر می‌شود. در 125 m نیز همه روی لبه y=+125 m قرار دارند و به basin بسیار دور می‌روند. MR-LDF در 75 m روی لبه نیست و تقریباً همان دقت 38 m را حفظ می‌کند.

## تفسیر مخابراتی/بهینه‌سازی
Conventional sum-type losses یک شیب مکانی مشترک به سمت ناحیه‌ای دورتر دارند. trust box فیزیکی آنها را در نسخه اصلی متوقف می‌کند؛ چون همه در یک جهت به مرز می‌خورند، مختصات خروجی دقیقاً برابر می‌شود. MR-LDF به‌دلیل median-based fidelity، minimum داخلی متفاوتی در basin فیزیکی دارد و به مرز trust وابسته نیست.

## نتیجه برای مقاله
- جدول 55.09 m را می‌توان نگه داشت، ولی باید توضیح داد که comparator equality ناشی از **common trust-bound saturation** است.
- `Trust-edge hit` باید در Supplement گزارش شود.
- trust-radius=75 m diagnostic یک negative-control مناسب است: با آزادی بیشتر، baselineها نه‌تنها بهتر نمی‌شوند بلکه به 91–95 m می‌روند، در حالی که MR-LDF حدود 37.8 m باقی می‌ماند.
- trust=125 m فقط diagnostic است و نباید برای انتخاب hyperparameter استفاده شود.
- نباید ادعا شود که همه robust losses ذاتاً یکسان‌اند؛ آنها فقط تحت architecture فریز‌شده در یک مرز مشترک terminate می‌شوند.

## فایل‌ها
- boundary_baselines_full.csv: boundary/n-bound diagnostic
- carrier_ablation_combined.csv: view-pair ablation
- trust_radius_summary.csv: trust-radius diagnostic
- objective_rays.csv: objective profiles along x/y/diagonal rays
- trust125_baselines.csv: full 125-m baseline diagnostic
- run_siteA_boundary_carrier_ablation.py: reproducible code
- run_siteA_trust_diagnostic.py: trust-radius code
