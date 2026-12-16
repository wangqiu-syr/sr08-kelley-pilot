## Performance indices (R/me_summarize.R, R/me_plots.R)

Per cell, pooling the settings in it (500 replications each); tau = 0. Bias is the mean estimate; mean abs bias is the mean over settings of |setting bias| (|mean| would let W's bias, which changes sign with a, cancel); SD is the pooled within-setting SD; MSE = mean of q^2; RMSE = sqrt(MSE); coverage and CI width are for the 95% MI interval (Rubin's T, Rubin's df); SMD is the true-X gap over the pre-match pooled SD of X. Full tables: results/me/me_summary.csv (method x rho x B x s2t x d1 x mu_C2) and me_summary_short.csv (pooled over s2t).

### Main table: by rho and method (all other factors pooled)

| rho | method | bias | mean abs bias | SD | MSE | coverage | CI width | SMD C1 | SMD C2:T | % ISB red. |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1.0 | (W = X) | -0.1719 | 0.1730 | 0.052 | 0.0857 | 40.1 | 0.138 | 0.006 | 0.000 | 84.3 |
| 0.9 | W | -0.1193 | 0.1799 | 0.123 | 0.0864 | 43.5 | 0.300 | 0.104 | 0.068 | 85.0 |
| 0.8 | W | -0.0743 | 0.2353 | 0.163 | 0.1316 | 38.1 | 0.380 | 0.203 | 0.128 | 84.0 |
| 0.7 | W | -0.0375 | 0.3050 | 0.191 | 0.2124 | 33.2 | 0.439 | 0.303 | 0.171 | 81.3 |
| 0.9 | kelley | -0.1718 | 0.1793 | 0.127 | 0.0941 | 51.5 | 0.310 | 0.005 | 0.013 | 83.7 |
| 0.8 | kelley | -0.1745 | 0.1913 | 0.174 | 0.1095 | 52.1 | 0.399 | 0.006 | 0.014 | 81.6 |
| 0.7 | kelley | -0.1793 | 0.2082 | 0.210 | 0.1309 | 51.5 | 0.470 | 0.007 | 0.004 | 77.8 |

### d1 = 0 vs d1 > 0: does Kelley beat W without extrapolation bias?

At rho = 0.7 and d1 = 0 (no extrapolation bias), over 480 paired settings with a != 0 (the 120 with a = 0 are ties: Y does not depend on X, so both methods are exact): Kelley has the smaller |bias| in 90%, the smaller RMSE in 89%, and coverage closer to 95% in 92%. Mean |bias| 0.106 (Kelley) vs 0.339 (W); RMSE 0.199 vs 0.377; coverage 80.0% vs 25.0%. Kelley's RMSE is larger in 52 settings, with s2t in {0.5, 1.5} and B in {0.5, 0.75, 1}: small initial bias, where W's measurement-error bias is small and Kelley's extra variance (fewer C1 matches) and nonlinearity bias weigh more.

Kelley is not unbiased at d1 = 0: its remaining bias comes from settings with a nonlinear outcome (a != 0) and unequal variances (s2t != 1). The Kelley score balances E[X], but X | K has variance v_g (1 - rho), which differs between T and C1 when s2t != 1, so E[f(X) | K] differs when f is curved. At s2t = 1 Kelley is close to unbiased with near-nominal coverage:

| s2t | method | mu_C2 | bias | mean abs bias | RMSE | coverage |
| --- | --- | --- | --- | --- | --- | --- |
| 0.5 | kelley | C1 | -0.1125 | 0.1125 | 0.212 | 76.2 |
| 0.5 | kelley | T | -0.1078 | 0.1078 | 0.196 | 74.2 |
| 0.5 | W | C1 | -0.0261 | 0.2152 | 0.304 | 36.9 |
| 0.5 | W | T | -0.0331 | 0.2151 | 0.303 | 36.8 |
| 1.0 | kelley | C1 | 0.0033 | 0.0061 | 0.162 | 93.3 |
| 1.0 | kelley | T | 0.0033 | 0.0061 | 0.162 | 93.3 |
| 1.0 | W | C1 | 0.0979 | 0.2899 | 0.446 | 34.6 |
| 1.0 | W | T | 0.0528 | 0.2623 | 0.383 | 37.2 |
| 1.5 | kelley | C1 | 0.1601 | 0.1601 | 0.357 | 82.1 |
| 1.5 | kelley | T | 0.1141 | 0.1141 | 0.338 | 85.1 |
| 1.5 | W | C1 | 0.2656 | 0.3872 | 0.711 | 41.9 |
| 1.5 | W | T | 0.1064 | 0.2579 | 0.466 | 52.7 |

With d1 > 0 the d model extrapolates (d imputed too low), giving about -0.21 bias at every rho; W's measurement-error bias has the opposite sign and partly cancels it, so W looks better there for the wrong reason.

### Indices by d1, mu_C2, method and rho

| d1 | mu_C2 | rho | method | bias | mean abs bias | SD | RMSE | coverage | CI width | SMD C1 | SMD C2:T | % ISB red. | n_reps |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| d1 = 0 | C1 | 0.9 | kelley | 0.0101 | 0.0343 | 0.107 | 0.126 | 92.0 | 0.235 | 0.005 | 0.014 | 98.2 | 150000 |
| d1 = 0 | C1 | 0.9 | W | 0.0517 | 0.1078 | 0.108 | 0.217 | 58.5 | 0.233 | 0.104 | 0.120 | 97.8 | 150000 |
| d1 = 0 | C1 | 0.8 | kelley | 0.0144 | 0.0641 | 0.152 | 0.196 | 87.7 | 0.325 | 0.006 | 0.016 | 94.9 | 150000 |
| d1 = 0 | C1 | 0.8 | W | 0.0881 | 0.2047 | 0.149 | 0.376 | 44.7 | 0.320 | 0.203 | 0.230 | 94.1 | 150000 |
| d1 = 0 | C1 | 0.7 | kelley | 0.0170 | 0.0929 | 0.186 | 0.257 | 83.9 | 0.395 | 0.007 | 0.006 | 90.1 | 150000 |
| d1 = 0 | C1 | 0.7 | W | 0.1125 | 0.2975 | 0.176 | 0.516 | 37.8 | 0.384 | 0.303 | 0.327 | 89.1 | 150000 |
| d1 = 0 | T | 1.0 | W | 0.0029 | 0.0038 | 0.007 | 0.010 | 97.0 | 0.039 | 0.006 | 0.000 | 100.0 | 150000 |
| d1 = 0 | T | 0.9 | kelley | 0.0044 | 0.0279 | 0.120 | 0.128 | 92.1 | 0.251 | 0.005 | 0.012 | 98.0 | 150000 |
| d1 = 0 | T | 0.9 | W | 0.0186 | 0.0823 | 0.118 | 0.164 | 63.1 | 0.249 | 0.104 | 0.016 | 98.0 | 150000 |
| d1 = 0 | T | 0.8 | kelley | 0.0042 | 0.0521 | 0.170 | 0.191 | 87.9 | 0.348 | 0.006 | 0.012 | 94.7 | 150000 |
| d1 = 0 | T | 0.8 | W | 0.0319 | 0.1621 | 0.163 | 0.277 | 49.8 | 0.342 | 0.203 | 0.027 | 94.7 | 150000 |
| d1 = 0 | T | 0.7 | kelley | 0.0032 | 0.0760 | 0.208 | 0.244 | 84.2 | 0.423 | 0.007 | 0.002 | 89.7 | 150000 |
| d1 = 0 | T | 0.7 | W | 0.0421 | 0.2451 | 0.194 | 0.390 | 42.2 | 0.411 | 0.303 | 0.015 | 90.3 | 150000 |
| d1 > 0 | C1 | 0.9 | kelley | -0.2048 | 0.2070 | 0.123 | 0.326 | 43.5 | 0.315 | 0.005 | 0.014 | 80.9 | 750000 |
| d1 > 0 | C1 | 0.9 | W | -0.1336 | 0.1962 | 0.118 | 0.305 | 39.8 | 0.301 | 0.104 | 0.120 | 82.8 | 750000 |
| d1 > 0 | C1 | 0.8 | kelley | -0.2061 | 0.2167 | 0.167 | 0.346 | 45.2 | 0.400 | 0.006 | 0.016 | 79.0 | 750000 |
| d1 > 0 | C1 | 0.8 | W | -0.0732 | 0.2616 | 0.154 | 0.385 | 34.3 | 0.373 | 0.203 | 0.230 | 82.3 | 750000 |
| d1 > 0 | C1 | 0.7 | kelley | -0.2103 | 0.2341 | 0.201 | 0.374 | 45.3 | 0.468 | 0.007 | 0.006 | 75.3 | 750000 |
| d1 > 0 | C1 | 0.7 | W | -0.0253 | 0.3350 | 0.179 | 0.498 | 29.1 | 0.427 | 0.303 | 0.327 | 79.8 | 750000 |
| d1 > 0 | T | 1.0 | W | -0.2069 | 0.2069 | 0.056 | 0.321 | 28.7 | 0.158 | 0.006 | 0.000 | 81.2 | 750000 |
| d1 > 0 | T | 0.9 | kelley | -0.2104 | 0.2108 | 0.135 | 0.336 | 43.2 | 0.332 | 0.005 | 0.012 | 80.8 | 750000 |
| d1 > 0 | T | 0.9 | W | -0.1667 | 0.1976 | 0.131 | 0.316 | 40.2 | 0.324 | 0.104 | 0.016 | 82.1 | 750000 |
| d1 > 0 | T | 0.8 | kelley | -0.2164 | 0.2192 | 0.185 | 0.358 | 44.7 | 0.424 | 0.006 | 0.012 | 79.0 | 750000 |
| d1 > 0 | T | 0.8 | W | -0.1293 | 0.2298 | 0.173 | 0.352 | 38.2 | 0.406 | 0.203 | 0.027 | 81.5 | 750000 |
| d1 > 0 | T | 0.7 | kelley | -0.2241 | 0.2318 | 0.224 | 0.386 | 44.7 | 0.497 | 0.007 | 0.002 | 75.5 | 750000 |
| d1 > 0 | T | 0.7 | W | -0.0956 | 0.2885 | 0.203 | 0.423 | 34.5 | 0.468 | 0.303 | 0.015 | 79.4 | 750000 |

### Figures

![signed bias vs rho](figures/me_fig_a_bias.png)

(a) Signed ATT bias vs reliability; W red, Kelley blue; mu_C2 = T solid, C1 dashed.

![true-X gap vs rho](figures/me_fig_b_gap.png)

(b) True-X gap in C1 pairs vs reliability, by B; dashed: theory (1 - rho) B for W.

![coverage vs rho](figures/me_fig_c_coverage.png)

(c) Coverage of the 95% MI interval; dashed line at 95%.

![bias split](figures/me_fig_d_split.png)

(d) Bias split: C1 pairs (light) and C2 twins (dark), total as a diamond.

