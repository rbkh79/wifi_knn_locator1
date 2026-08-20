# Reference verification notes

منابع اصلی مقاله به سمت منابع peer-reviewed/primary و رکورد رسمی dataset هدایت شده‌اند. موارد کلیدی که در مرحله نهایی کنترل شدند:

- Hu, Y. & Leus, G., “Robust Differential Received Signal Strength-Based Localization,” IEEE Transactions on Signal Processing, 2017, DOI `10.1109/TSP.2017.2684741`.
- Yang, S. et al., “Robust Differential Received Signal Strength Based Localization With Model Parameter Errors,” IEEE Signal Processing Letters, 2018, DOI `10.1109/LSP.2018.2872901`.
- Jeong et al., LTE RSS-based base-station localization with unknown PLE, IEEE ICTC 2020.
- Xiao et al., NLOS identification/mitigation using received signal strength, IEEE Transactions on Wireless Communications, 2015.
- Zou & Liu, RSS localization with unknown model parameters and sensor-position errors, IEEE Transactions on Vehicular Technology, 2021.
- Barron, “A General and Adaptive Robust Loss Function,” CVPR 2019.
- Singh et al., official AERPAW Dryad dataset record, DOI `10.5061/dryad.gmsbcc30x`; author metadata in the article was corrected to include A. Ram.
- Maeng et al., “Impact of 3-D Antenna Radiation Pattern in UAV Air-to-Ground Path Loss Modeling and RSRP-Based Localization in Rural Area,” IEEE Open Journal of Antennas and Propagation, 2023, DOI `10.1109/OJAP.2023.3322145`.

The companion Abbasi--Sadoghi Yazdi median-regularized fitting manuscript is included in `source_package/Median_Regularized_Gaussian_Fitting_JAMC.pdf`. It is cited as a companion manuscript rather than represented as a published journal paper unless/until its publication status changes.

## Method consistency note

The companion median-regularized formulation defines the empirical median objective in terms of the central absolute residual and, for even N, uses the lower empirical median. The BTS implementation follows that lower-median convention in the production MR-LDF-l2 sector estimator.

## 2026-08-18 additions for Joint Multi-View / unknown-parameter RSS

- J. Shi, G. Wang, and L. Jin, "Least Squared Relative Error Estimator for RSS Based Localization With Unknown Transmit Power," IEEE Signal Processing Letters, vol. 27, pp. 1165-1169, 2020. DOI: 10.1109/LSP.2020.3005298.
- X. Mei, Y. Chen, X. Xu, and H. Wu, "RSS Localization Using Multistep Linearization in the Presence of Unknown Path Loss Exponent," IEEE Sensors Letters, vol. 6, no. 8, pp. 1-4, 2022. DOI: 10.1109/LSENS.2022.3190869.
- Y. Li, B. Mukhopadhyay, J. Xu, and M.-S. Alouini, "Experimental Validation of Cooperative RSS-Based Localization With Unknown Transmit Power, Path Loss Exponent, and Precise Anchor Location," IEEE Transactions on Wireless Communications, vol. 23, no. 11, pp. 16482-16497, 2024. DOI: 10.1109/TWC.2024.3441643.
- T. Janssen, R. Berkvens, and M. Weyn, "RSS-Based Localization and Mobility Evaluation Using a Single NB-IoT Cell," Sensors, vol. 20, no. 21, Art. 6172, 2020. DOI: 10.3390/s20216172.

## 2026-08-19 primary-source verification refresh

برای نسخه submission candidate، رکوردهای رسمی/primary زیر دوباره کنترل شدند و با bibliography فعلی سازگارند:

- G. Wang, H. Chen, Y. Li, and M. Jin, “On Received-Signal-Strength Based Localization with Unknown Transmit Power and Path Loss Exponent,” IEEE Wireless Communications Letters, 2012, IEEE document 6248140.
- M. R. Gholami, R. M. Vaghefi, and E. G. Ström, “RSS-Based Sensor Localization in the Presence of Unknown Channel Parameters,” IEEE Transactions on Signal Processing, 2013, IEEE document 6509479.
- Y. Xu, J. Zhou, and P. Zhang, “RSS-Based Source Localization When Path-Loss Model Parameters are Unknown,” IEEE Communications Letters, 2014, IEEE document 6800009.
- Y. Hu and G. Leus, “Robust Differential Received Signal Strength-Based Localization,” IEEE Transactions on Signal Processing, 2017, IEEE document 7882674.
- Y. Sun, S. Yang, G. Wang, and H. Chen, “Robust RSS-Based Source Localization With Unknown Model Parameters in Mixed LOS/NLOS Environments,” IEEE Transactions on Vehicular Technology, 2021, IEEE document 9372898.
- Y. Zou and H. Liu, “RSS-Based Target Localization With Unknown Model Parameters and Sensor Position Errors,” IEEE Transactions on Vehicular Technology, 2021, IEEE document 9454374.
- Y. Li, B. Mukhopadhyay, J. Xu, and M.-S. Alouini, “Experimental Validation of Cooperative RSS-Based Localization With Unknown Transmit Power, Path Loss Exponent, and Precise Anchor Location,” IEEE Transactions on Wireless Communications, 2024, IEEE document 10639317.

این مرور صرفاً برای کنترل bibliographic validity انجام شده است؛ ادعاهای مقاله همچنان از آزمایش‌های خود بسته پژوهشی استخراج می‌شوند.
