## Paired W-vs-Kelley tests and % ME bias removed (R/me_tests.R)

Source: results/me/settings_v4, 10800 paired settings (W, Kelley and rho = 1 share every draw for the same base setting and replication). Bootstrap: 2000 draws, replications resampled within setting with W, Kelley and rho = 1 kept together, seed 2010.

### Paired test, D = est_W - est_Kelley

z = mean(D) / (SD(D) / sqrt(K)) over the K paired replications in the group, two-sided normal p. With K = 150,000 to 750,000 any real difference is significant; mean(D)/SD(D) is the standardized effect. SD(D) pools settings, so it includes between-setting spread of D.

| d1 | mu_C2 | rho | settings | K | mean D (W - Kelley) | SD(D) | mean(D)/SD(D) | z | p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| d1 = 0 | C1 | 0.9 | 300 | 150000 | 0.0417 | 0.1566 | 0.27 | 103.1 | <1e-4 |
| d1 = 0 | C1 | 0.8 | 300 | 150000 | 0.0737 | 0.2936 | 0.25 | 97.1 | <1e-4 |
| d1 = 0 | C1 | 0.7 | 300 | 150000 | 0.0955 | 0.4207 | 0.23 | 87.9 | <1e-4 |
| d1 = 0 | T | 0.9 | 300 | 150000 | 0.0142 | 0.1191 | 0.12 | 46.1 | <1e-4 |
| d1 = 0 | T | 0.8 | 300 | 150000 | 0.0278 | 0.2356 | 0.12 | 45.7 | <1e-4 |
| d1 = 0 | T | 0.7 | 300 | 150000 | 0.0389 | 0.3565 | 0.11 | 42.2 | <1e-4 |
| d1 > 0 | C1 | 0.9 | 1500 | 750000 | 0.0711 | 0.1631 | 0.44 | 377.8 | <1e-4 |
| d1 > 0 | C1 | 0.8 | 1500 | 750000 | 0.1329 | 0.3059 | 0.43 | 376.3 | <1e-4 |
| d1 > 0 | C1 | 0.7 | 1500 | 750000 | 0.1851 | 0.4383 | 0.42 | 365.7 | <1e-4 |
| d1 > 0 | T | 0.9 | 1500 | 750000 | 0.0437 | 0.1226 | 0.36 | 308.5 | <1e-4 |
| d1 > 0 | T | 0.8 | 1500 | 750000 | 0.0871 | 0.2422 | 0.36 | 311.5 | <1e-4 |
| d1 > 0 | T | 0.7 | 1500 | 750000 | 0.1285 | 0.3667 | 0.35 | 303.4 | <1e-4 |

### % ME bias removed by Kelley

b_ME = estimate minus the rho = 1 estimate on the same draws; % removed = 100 (1 - |b_ME Kelley| / |b_ME W|). **Pooled** uses the group means of b_ME; W's ME bias changes sign across settings (with a), so the pooled |b_ME W| shrinks by cancellation and the pooled % is inflated. **By setting** = 100 (1 - mean |b_ME Kelley,s| / mean |b_ME W,s|) over the settings whose W ME bias is distinguishable from 0 (|b_ME W,s| >= 2 MCSE, MCSE = SD(est_W - est_rho1)/sqrt(500)). At d1 = 0 the dropped settings include every a = 0 setting (Y does not depend on X, b_ME is exactly 0); at d1 > 0, Y depends on X through d1 X, so most a = 0 settings are kept. The by-setting CI is BCa. **Caution:** the by-setting statistic is itself biased downward: noise inflates |setting mean b_ME|, most for Kelley's small biases, so it understates the share removed. The bootstrap shows it (bias-correction z0 = 1.0 to 2.9, i.e. 84% to 99.8% of draws below the estimate), and with z0 > 2 the BCa interval uses extreme tail quantiles and can be degenerate or exclude the estimate (see bca_z0 in me_tests.csv). Read the by-setting values as conservative (lower bounds, roughly) with Monte Carlo uncertainty well under 1 point, not as exact CIs.

**RMS, noise-corrected** = 100 (1 - sqrt(mean_s (b_K,s^2 - MCSE_K,s^2)) / sqrt(mean_s (b_W,s^2 - MCSE_W,s^2))), over all settings in the group (no MCSE filter: subtracting MCSE^2 makes each term unbiased for the squared true ME bias, so near-zero settings add no noise bias). It measures root-mean-square rather than mean absolute ME bias, so it weights settings with large bias more. If the Kelley sum is negative it is set to 0 (100% removed). Percentile and BCa CIs from the same bootstrap draws; BCa acceleration from the exact delete-one-replication jackknife; z0 near 0 means the statistic is close to unbiased.

| d1 | mu_C2 | rho | b_ME W | b_ME Kelley | pooled [95% percentile CI] | settings kept (dropped; of which a = 0) | mean abs (lower bound for this measure) [BCa CI] (z0) | RMS b_ME W / Kelley | RMS, noise-corrected | [percentile CI] | [BCa CI] (z0) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| d1 = 0 | C1 | 0.9 | 0.0488 | 0.0072 | 85.3 [84.4, 86.3] | 234 (66; 60) | 71.6 [71.4, 72.0] (1.16) | 0.1823 / 0.0609 | 66.6 | [65.9, 67.0] | [66.1, 67.2] (0.36) |
| d1 = 0 | C1 | 0.8 | 0.0852 | 0.0115 | 86.5 [85.7, 87.2] | 232 (68; 60) | 71.8 [71.7, 72.0] (1.37) | 0.3391 / 0.1177 | 65.3 | [64.8, 65.6] | [64.9, 65.7] (0.19) |
| d1 = 0 | C1 | 0.7 | 0.1096 | 0.0141 | 87.2 [86.4, 88.0] | 232 (68; 60) | 71.6 [71.5, 71.8] (1.64) | 0.4783 / 0.1727 | 63.9 | [63.5, 64.2] | [63.6, 64.3] (0.18) |
| d1 = 0 | T | 0.9 | 0.0157 | 0.0015 | 90.2 [87.0, 93.7] | 234 (66; 60) | 70.3 [70.0, 71.2] (1.00) | 0.1085 / 0.0418 | 61.5 | [60.4, 62.0] | [61.0, 62.5] (0.68) |
| d1 = 0 | T | 0.8 | 0.0290 | 0.0013 | 95.7 [92.9, 98.5] | 232 (68; 60) | 71.8 [71.6, 72.2] (1.22) | 0.2181 / 0.0831 | 61.9 | [61.2, 62.3] | [61.5, 62.5] (0.51) |
| d1 = 0 | T | 0.7 | 0.0392 | 0.0003 | 99.3 [96.7, 100.0] | 232 (68; 60) | 72.5 [72.4, 72.8] (1.48) | 0.3320 / 0.1246 | 62.5 | [61.9, 62.8] | [62.1, 63.0] (0.44) |
| d1 > 0 | C1 | 0.9 | 0.0733 | 0.0021 | 97.1 [96.7, 97.5] | 1410 (90; 25) | 71.4 [71.4, 71.4] (2.88) | 0.1968 / 0.0618 | 68.6 | [68.3, 68.7] | [68.5, 68.9] (0.81) |
| d1 > 0 | C1 | 0.8 | 0.1337 | 0.0008 | 99.4 [99.1, 99.7] | 1433 (67; 20) | 70.0 [70.0, 70.1] (2.27) | 0.3676 / 0.1200 | 67.4 | [67.1, 67.5] | [67.2, 67.6] (0.58) |
| d1 > 0 | C1 | 0.7 | 0.1816 | -0.0034 | 98.1 [97.8, 98.4] | 1436 (64; 20) | 69.0 [68.9, 69.1] (1.57) | 0.5196 / 0.1773 | 65.9 | [65.7, 66.0] | [65.8, 66.1] (0.52) |
| d1 > 0 | T | 0.9 | 0.0402 | -0.0035 | 91.4 [90.6, 92.1] | 1418 (82; 25) | 69.6 [69.7, 69.7] (2.58) | 0.1192 / 0.0433 | 63.7 | [63.1, 63.7] | [63.6, 63.9] (1.59) |
| d1 > 0 | T | 0.8 | 0.0776 | -0.0095 | 87.8 [87.2, 88.4] | 1440 (60; 20) | 69.1 [69.1, 69.2] (2.16) | 0.2393 / 0.0867 | 63.8 | [63.4, 63.8] | [63.7, 64.0] (1.29) |
| d1 > 0 | T | 0.7 | 0.1113 | -0.0172 | 84.6 [84.1, 85.1] | 1441 (59; 20) | 68.9 [68.9, 69.1] (1.50) | 0.3628 / 0.1312 | 63.8 | [63.6, 63.9] | [63.7, 64.0] (1.01) |

