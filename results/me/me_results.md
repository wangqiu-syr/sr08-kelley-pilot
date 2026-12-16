# Measurement error in X: SR08 Appendix B with an error-prone covariate

Written 2026-11-08 00:09 by `Rscript R/sr08_me.R full` from 23400 settings (full grid). 500 replications, 50 imputations, seed 2008 (ME draws seed 2009).

## Design

- Y is generated from the true X. Matching and the d model use the observed W = X + u, with the error variance set per group so the reliability is rho in T, C1 and C2.
- **W**: match T to C1 on W (caliper 0.2 x SD(W_T), inside the greedy loop). A C2 twin has the same W as its partner.
- **kelley**: match T to C1 on the within-group Kelley score K = rho W + (1 - rho) mean(W_g) (caliper 0.2 x SD(K_T), the same width in W units). A C2 twin has the W whose C2 Kelley score mu_C2 + rho (W_C2 - mu_C2) equals its partner's K, so its expected true X equals the partner's.
- A twin's true X is drawn from X | W in the C2 population centred at mu_C2 (mu_T or mu_C1). The d model is lm(Y ~ score + D) with an intercept on C1 units and their twins (score = W or K).
- **Theory**, matching on W: E[X | W, T] - E[X | W, g] = (1 - rho)(mu_T - mu_g), so the true-X gap is (1 - rho) B in C1 pairs, (1 - rho)(mu_T - mu_C2) for C2:T twins and (1 - rho)(mu_C1 - mu_C2) for C1:C2 twins. Matching on Kelley scores: 0 for all three.
- tau = 0, so the ATT estimate is its bias. It splits exactly into a C1-pair part and a C2-twin part.

**Check, rho = 1 vs #8 baseline** (1800 settings): identical; max |difference| in % ISB reduction 0.

## Headline (rho = 0.7)

Kelley matching removes the measurement-error gap in true X on every leg; matching on W leaves the theory value. 
At d1 = 0, where the d model is exact: on |signed bias| Kelley beats W under both mu_C2 levels; on % ISB reduction Kelley beats W only when mu_C2 = C1. 
At d1 > 0 the d model extrapolates from matched C1 units to unmatched treated units with higher X and imputes d too low, a bias present at rho = 1 too.

| mu_C2 | method | C1-pair gap | theory | C2:T twin gap | theory  | ATT bias, d1 = 0 | ATT bias, d1 > 0 | % ISB red., d1 = 0 | % ISB red., all |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1 | kelley | 0.006 | 0.0 | 0.007 | 0.0 | 0.0170 | -0.2103 | 90.1 | 77.8 |
| C1 | W | 0.302 | 0.3 | 0.329 | 0.3 | 0.1125 | -0.0253 | 89.1 | 81.3 |
| T | kelley | 0.006 | 0.0 | 0.003 | 0.0 | 0.0032 | -0.2241 | 89.7 | 77.8 |
| T | W | 0.302 | 0.3 | 0.018 | 0.0 | 0.0421 | -0.0956 | 90.3 | 81.2 |

**Caveat on % ISB reduction.** At d1 > 0 the measurement-error bias from matching on W has the opposite sign to the d-model bias, so the two partly cancel and W can show a higher % ISB reduction than Kelley while balancing the true X worse. ISB also counts variance, which grows as rho falls. Judge the methods on the true-X gaps and the signed bias, and on % ISB reduction mainly at d1 = 0.

## True-X gaps by leg (signed, mean per pair), next to theory

| mu_C2 | method | rho | true-X gap before | after (all controls) | C1 pairs | theory | C2:T twins | theory  | C1:C2 twins | theory   |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1 | kelley | 1.0 | 0.996 | 0.004 | 0.006 | 0.0 | 0.000 | 0.0 | 0.000 | 0.0 |
| C1 | kelley | 0.9 | 0.996 | 0.004 | 0.005 | 0.0 | 0.015 | 0.0 | 0.001 | 0.0 |
| C1 | kelley | 0.8 | 0.996 | 0.004 | 0.005 | 0.0 | 0.018 | 0.0 | 0.000 | 0.0 |
| C1 | kelley | 0.7 | 0.996 | 0.004 | 0.006 | 0.0 | 0.007 | 0.0 | 0.000 | 0.0 |
| C1 | W | 1.0 | 0.996 | 0.004 | 0.006 | 0.0 | 0.000 | 0.0 | 0.000 | 0.0 |
| C1 | W | 0.9 | 0.996 | 0.103 | 0.103 | 0.1 | 0.121 | 0.1 | 0.001 | 0.0 |
| C1 | W | 0.8 | 0.996 | 0.202 | 0.202 | 0.2 | 0.231 | 0.2 | 0.001 | 0.0 |
| C1 | W | 0.7 | 0.996 | 0.302 | 0.302 | 0.3 | 0.329 | 0.3 | 0.001 | 0.0 |
| T | kelley | 1.0 | 0.996 | 0.004 | 0.006 | 0.0 | 0.000 | 0.0 | 0.000 | 0.0 |
| T | kelley | 0.9 | 0.996 | 0.004 | 0.005 | 0.0 | 0.013 | 0.0 | 0.001 | 0.0 |
| T | kelley | 0.8 | 0.996 | 0.004 | 0.005 | 0.0 | 0.014 | 0.0 | 0.000 | 0.0 |
| T | kelley | 0.7 | 0.996 | 0.004 | 0.006 | 0.0 | 0.003 | 0.0 | 0.000 | 0.0 |
| T | W | 1.0 | 0.996 | 0.004 | 0.006 | 0.0 | 0.000 | 0.0 | 0.000 | 0.0 |
| T | W | 0.9 | 0.996 | 0.083 | 0.103 | 0.1 | 0.017 | 0.0 | -0.099 | -0.1 |
| T | W | 0.8 | 0.996 | 0.166 | 0.202 | 0.2 | 0.028 | 0.0 | -0.199 | -0.2 |
| T | W | 0.7 | 0.996 | 0.253 | 0.302 | 0.3 | 0.018 | 0.0 | -0.299 | -0.3 |

## Signed ATT bias by d1: d1 = 0 vs d1 > 0

| d1 | mu_C2 | rho | method | ATT bias | from C1 pairs | from C2 twins | % ISB red. |
| --- | --- | --- | --- | --- | --- | --- | --- |
| d1 = 0 | C1 | 1.0 | kelley | 0.0029 | 0.0029 | 0.0000 | 100.0 |
| d1 = 0 | C1 | 1.0 | W | 0.0029 | 0.0029 | 0.0000 | 100.0 |
| d1 = 0 | C1 | 0.9 | kelley | 0.0101 | 0.0000 | 0.0101 | 98.2 |
| d1 = 0 | C1 | 0.9 | W | 0.0517 | 0.0127 | 0.0390 | 97.8 |
| d1 = 0 | C1 | 0.8 | kelley | 0.0144 | -0.0032 | 0.0176 | 94.9 |
| d1 = 0 | C1 | 0.8 | W | 0.0881 | 0.0220 | 0.0661 | 94.1 |
| d1 = 0 | C1 | 0.7 | kelley | 0.0170 | -0.0064 | 0.0233 | 90.1 |
| d1 = 0 | C1 | 0.7 | W | 0.1125 | 0.0293 | 0.0832 | 89.1 |
| d1 = 0 | T | 1.0 | kelley | 0.0029 | 0.0029 | 0.0000 | 100.0 |
| d1 = 0 | T | 1.0 | W | 0.0029 | 0.0029 | 0.0000 | 100.0 |
| d1 = 0 | T | 0.9 | kelley | 0.0044 | 0.0000 | 0.0045 | 98.0 |
| d1 = 0 | T | 0.9 | W | 0.0186 | 0.0127 | 0.0059 | 98.0 |
| d1 = 0 | T | 0.8 | kelley | 0.0042 | -0.0032 | 0.0073 | 94.7 |
| d1 = 0 | T | 0.8 | W | 0.0319 | 0.0220 | 0.0099 | 94.7 |
| d1 = 0 | T | 0.7 | kelley | 0.0032 | -0.0064 | 0.0095 | 89.7 |
| d1 = 0 | T | 0.7 | W | 0.0421 | 0.0293 | 0.0128 | 90.3 |
| d1 > 0 | C1 | 1.0 | kelley | -0.2069 | 0.0029 | -0.2098 | 81.2 |
| d1 > 0 | C1 | 1.0 | W | -0.2069 | 0.0029 | -0.2098 | 81.2 |
| d1 > 0 | C1 | 0.9 | kelley | -0.2048 | 0.0000 | -0.2047 | 80.9 |
| d1 > 0 | C1 | 0.9 | W | -0.1336 | 0.0127 | -0.1463 | 82.8 |
| d1 > 0 | C1 | 0.8 | kelley | -0.2061 | -0.0032 | -0.2029 | 79.0 |
| d1 > 0 | C1 | 0.8 | W | -0.0732 | 0.0220 | -0.0952 | 82.3 |
| d1 > 0 | C1 | 0.7 | kelley | -0.2103 | -0.0064 | -0.2040 | 75.3 |
| d1 > 0 | C1 | 0.7 | W | -0.0253 | 0.0293 | -0.0546 | 79.8 |
| d1 > 0 | T | 1.0 | kelley | -0.2069 | 0.0029 | -0.2098 | 81.2 |
| d1 > 0 | T | 1.0 | W | -0.2069 | 0.0029 | -0.2098 | 81.2 |
| d1 > 0 | T | 0.9 | kelley | -0.2104 | 0.0000 | -0.2103 | 80.8 |
| d1 > 0 | T | 0.9 | W | -0.1667 | 0.0127 | -0.1794 | 82.1 |
| d1 > 0 | T | 0.8 | kelley | -0.2164 | -0.0032 | -0.2132 | 79.0 |
| d1 > 0 | T | 0.8 | W | -0.1293 | 0.0220 | -0.1513 | 81.5 |
| d1 > 0 | T | 0.7 | kelley | -0.2241 | -0.0064 | -0.2177 | 75.5 |
| d1 > 0 | T | 0.7 | W | -0.0956 | 0.0293 | -0.1249 | 79.4 |

## Signed ATT bias split, all d1

d error = mean imputed d minus the true d0 + d1 X at the C2:T twins.

| mu_C2 | method | rho | % ISB red. | share C1 | ATT bias | from C1 pairs | from C2 twins | d error at C2:T twins |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1 | kelley | 1.0 | 84.3 | 0.819 | -0.1719 | 0.0029 | -0.1748 | -0.9905 |
| C1 | kelley | 0.9 | 83.8 | 0.803 | -0.1690 | 0.0000 | -0.1689 | -0.9279 |
| C1 | kelley | 0.8 | 81.6 | 0.784 | -0.1693 | -0.0032 | -0.1662 | -0.8539 |
| C1 | kelley | 0.7 | 77.8 | 0.761 | -0.1724 | -0.0064 | -0.1661 | -0.7855 |
| C1 | W | 1.0 | 84.3 | 0.819 | -0.1719 | 0.0029 | -0.1748 | -0.9905 |
| C1 | W | 0.9 | 85.3 | 0.831 | -0.1027 | 0.0127 | -0.1154 | -0.9326 |
| C1 | W | 0.8 | 84.2 | 0.845 | -0.0463 | 0.0220 | -0.0683 | -0.8728 |
| C1 | W | 0.7 | 81.3 | 0.858 | -0.0023 | 0.0293 | -0.0316 | -0.8177 |
| T | kelley | 1.0 | 84.3 | 0.819 | -0.1719 | 0.0029 | -0.1748 | -0.9905 |
| T | kelley | 0.9 | 83.7 | 0.803 | -0.1746 | 0.0000 | -0.1745 | -0.9294 |
| T | kelley | 0.8 | 81.6 | 0.784 | -0.1796 | -0.0032 | -0.1765 | -0.8566 |
| T | kelley | 0.7 | 77.8 | 0.761 | -0.1862 | -0.0064 | -0.1798 | -0.7881 |
| T | W | 1.0 | 84.3 | 0.819 | -0.1719 | 0.0029 | -0.1748 | -0.9905 |
| T | W | 0.9 | 84.7 | 0.831 | -0.1358 | 0.0127 | -0.1485 | -0.9217 |
| T | W | 0.8 | 83.7 | 0.845 | -0.1024 | 0.0220 | -0.1244 | -0.8489 |
| T | W | 0.7 | 81.2 | 0.858 | -0.0726 | 0.0293 | -0.1019 | -0.7888 |

## True-X gap in C1 pairs by rho and B (mu_C2 pooled)

| rho | B | kelley | W | expected (1-rho)B |
| --- | --- | --- | --- | --- |
| 1.0 | 0.50 | 0.002 | 0.002 | 0.000 |
| 1.0 | 0.75 | 0.004 | 0.004 | 0.000 |
| 1.0 | 1.00 | 0.006 | 0.006 | 0.000 |
| 1.0 | 1.25 | 0.008 | 0.008 | 0.000 |
| 1.0 | 1.50 | 0.010 | 0.010 | 0.000 |
| 0.9 | 0.50 | 0.002 | 0.051 | 0.050 |
| 0.9 | 0.75 | 0.003 | 0.077 | 0.075 |
| 0.9 | 1.00 | 0.005 | 0.103 | 0.100 |
| 0.9 | 1.25 | 0.006 | 0.130 | 0.125 |
| 0.9 | 1.50 | 0.009 | 0.156 | 0.150 |
| 0.8 | 0.50 | 0.001 | 0.100 | 0.100 |
| 0.8 | 0.75 | 0.003 | 0.151 | 0.150 |
| 0.8 | 1.00 | 0.005 | 0.202 | 0.200 |
| 0.8 | 1.25 | 0.008 | 0.253 | 0.250 |
| 0.8 | 1.50 | 0.009 | 0.306 | 0.300 |
| 0.7 | 0.50 | 0.002 | 0.151 | 0.150 |
| 0.7 | 0.75 | 0.003 | 0.225 | 0.225 |
| 0.7 | 1.00 | 0.005 | 0.302 | 0.300 |
| 0.7 | 1.25 | 0.007 | 0.377 | 0.375 |
| 0.7 | 1.50 | 0.012 | 0.454 | 0.450 |

## % ISB reduction by rho and B (see the caveat above)

| rho | B | kelley | W |
| --- | --- | --- | --- |
| 1.0 | 0.50 | 78.1 | 78.1 |
| 1.0 | 0.75 | 84.2 | 84.2 |
| 1.0 | 1.00 | 86.3 | 86.3 |
| 1.0 | 1.25 | 86.6 | 86.6 |
| 1.0 | 1.50 | 86.4 | 86.4 |
| 0.9 | 0.50 | 76.0 | 76.8 |
| 0.9 | 0.75 | 84.1 | 84.6 |
| 0.9 | 1.00 | 86.2 | 87.3 |
| 0.9 | 1.25 | 86.4 | 88.1 |
| 0.9 | 1.50 | 86.0 | 88.2 |
| 0.8 | 0.50 | 68.7 | 74.7 |
| 0.8 | 0.75 | 82.8 | 83.3 |
| 0.8 | 1.00 | 85.5 | 86.5 |
| 0.8 | 1.25 | 85.8 | 87.5 |
| 0.8 | 1.50 | 85.4 | 87.9 |
| 0.7 | 0.50 | 55.6 | 71.2 |
| 0.7 | 0.75 | 79.9 | 80.6 |
| 0.7 | 1.00 | 84.3 | 83.9 |
| 0.7 | 1.25 | 84.8 | 85.1 |
| 0.7 | 1.50 | 84.4 | 85.6 |

