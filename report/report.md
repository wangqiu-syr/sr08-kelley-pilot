# Kelley scores in the Stuart–Rubin local/non-local matching design: A pilot study under equal reliability

[Qiu Wang](https://orcid.org/0000-0003-1635-8050) (Syracuse University) · Version 1.0.0 · December 2026 · Code and data: https://doi.org/10.5281/zenodo.25312325 (https://github.com/wangqiu-syr/sr08-kelley-pilot)

Text and figures: [CC BY 4.0](../LICENSE-report). Code: [MIT](../LICENSE). How to reproduce every number: the [README](../README.md).

## Abstract

Stuart and Rubin (2008) proposed matching treated units first to a local control group and, for units
without a close local match, to a non-local pool, with an adjustment for the difference between the two
control groups. Their method assumes that the matching covariate is measured without error. In this pilot
study I add measurement error to the covariate, with the same reliability in every group, and compare
matching on the observed score with matching on the group-specific Kelley score, the regressed
true-score estimate (Kelley, 1947). The simulation extends Stuart and Rubin's Appendix B design to 23,400
conditions with 500 replications each. For matching accuracy, matching on the observed score leaves a gap in the true covariate of one minus the
reliability times the group difference in every set of matched pairs, as Cochran's (1968) attenuation result
predicts, and matching on the Kelley score removes the gap in every set. For the accuracy of the average
treatment effect on the treated, the gap left by the observed score biases the estimate. When the adjustment
model is correct, the Kelley score cuts the mean absolute bias about threefold and raises the coverage of 95%
intervals at reliability .7 from about 25% to about 80%. Two shortfalls remain: bias where the outcome is curved and the
groups' variances differ, and Rubin's-rules standard errors about 10% too small. When the local/non-local
difference changes with the covariate, a constant adjustment is the largest source of bias for every
method. Code, summary results and this report are public.

*Keywords:* matching, measurement error, Kelley score, non-local control groups, reliability, simulation
study

## 1. Question

Matching methods balance the covariate they see. When that covariate is measured with error, units
matched on the observed score $W = X + u$ are balanced on $W$ but not on the true covariate $X$. A unit's expected
true $X$ is pulled toward its group's mean, so two units with the same $W$ from groups with different means still
differ in expected $X$. That difference biases the treatment effect estimate whenever the outcome depends on $X$. With one treated and
one control group, matching on $W$ removes only the share $\rho$ of the initial bias (Cochran, 1968, p. 295; Wang
et al., 2017), and unreliable covariates also leave bias after propensity-score adjustment (Steiner et al., 2011).

Stuart and Rubin (2008) added a second layer to this problem. Their local/non-local design matched treated
units (T) first to local controls (C1). Treated units without an acceptable local match received a control
from a large non-local pool (C2), and the C2 outcome was shifted by an estimated local/non-local difference $d$.
The difference $d$ was itself estimated from C1 units paired with C2 units. Measurement error could therefore
bias the estimate through three sets of matched pairs, not one: the T:C1 pairs, the T:C2 matches of treated
units, and the C1:C2 matches that estimate $d$.

A natural remedy is to match on an estimate of each unit's true score. Kelley (1947, p. 409, Eq. 11:20)
estimated true ability as a weighted sum of the observed score and "the mean of the group to which he
belongs", with the reliability as the weight: $K = \rho W + (1 - \rho) \cdot \bar{W}_g$. Under normality, $K$ is the regression of
$X$ on $W$ within group $g$ (Lord & Novick, 1968, p. 65, Eq. 3.7.2a). Units matched on a group-specific function of
this kind are balanced on true $X$ in expectation (Lockwood & McCaffrey, 2016). As one of the ideas in my 2009 dissertation proposal, I extended Stuart's
simulation program with an error-prone covariate, matching on that covariate and correcting the slope of the
$d$ model for attenuation. This pilot study takes the next step and matches on the group-specific Kelley score. I
call the combination, the Stuart–Rubin estimator applied to group-specific Kelley scores, Stuart–Rubin–Kelley
matching.

The pilot study asks two questions. How much bias does matching on $W$ leave in each set of pairs, and does it agree
with theory? Does matching on the group-specific Kelley score remove that bias, and at what cost in precision
and coverage?

## 2. Design

The design follows the ADEMP structure of Morris et al. (2019): aims, data-generating mechanism, estimand,
methods and performance measures.

**Aims.** The study has three aims: to measure the true-$X$ gap that matching on $W$ leaves in each of the three sets of matched pairs (T:C1, T:C2 and C1:C2),
against theory; to compare matching on $W$ and on the Kelley score on bias, precision, standard errors and
coverage of the average treatment effect on the treated (ATT); and to check that the extension reproduces
the rebuild of Stuart and Rubin's simulation (Wang, 2026a) when there is no measurement error.

**Data-generating mechanism.** The base design is Stuart and Rubin's (2008) Appendix B grid as rebuilt by
Wang (2026a). True $X$ is normal in each group: $X_{\mathrm{T}} \sim N(B/2, \sigma^2_{\mathrm{T}})$ and $X_{\mathrm{C1}} \sim N(-B/2, 2 - \sigma^2_{\mathrm{T}})$, so $B$ is the
initial difference in mean $X$ and $\sigma^2_{\mathrm{T}}$ sets the ratio of the group variances. C2 is infinite, with mean $\mu_{\mathrm{C2}}$
and the variance of the group at whose mean it sits: $\sigma^2_{\mathrm{T}}$ when C2 sits at the T mean and $2 - \sigma^2_{\mathrm{T}}$ when it
sits at the C1 mean. The outcome depends on the true $X$:
$E(Y \mid X, D) = \exp(aX) + (\delta_0 + \delta_1 X)D$, where $D = 1$ for non-local (C2) units and $D = 0$ for T and C1, as in
Stuart and Rubin's (2008) Equation 4. The parameter $a$ sets the
curvature of the outcome, and $\delta_1$ makes the local/non-local difference $d = \delta_0 + \delta_1 X$ change with $X$. The true
ATT is 0, and there is no residual outcome variance. At $a = 0$ the outcome is constant when $\delta_1 = 0$, following Stuart and Rubin's (2008, p. 303, note 1)
convention, so every estimate there is exactly 0; these conditions are left out of the averages at $\delta_1 = 0$.
At $\delta_1 > 0$ the outcome at $a = 0$ is $(\delta_0 + \delta_1 X)D$, which depends on $X$. The 1,800 base
conditions cross the factors in Table 1, all from Stuart and Rubin (2008).

**Table 1**

*Factors of the Base Design*

| Factor | Levels |
| --- | --- |
| $N_{\mathrm{T}}$, treated sample size | 100, 200 |
| $N_{\mathrm{C1}}/N_{\mathrm{T}}$, local controls per treated unit | 2, 5 |
| $B$, initial difference in mean $X$ | 0.50, 0.75, 1.00, 1.25, 1.50 |
| $\sigma^2_{\mathrm{T}}$, variance of $X$ in T (C1: $2 - \sigma^2_{\mathrm{T}}$) | 0.5, 1, 1.5 |
| $a$, curvature of the outcome | −1, −0.5, 0, 0.5, 1 |
| $\delta_1$, slope of $d$ in $X$ | 0, 0.25, 0.50, 0.75, 1.00, 1.25 |
| $\delta_0$, intercept of $d$ | 0 |

Measurement error adds $W = X + u$, with $u \sim N(0, \sigma^2_{u,g})$ for $g = \mathrm{T}, \mathrm{C1}, \mathrm{C2}$, independent of everything else. The error variance is
set within each group as $\sigma^2_{u,g} = \operatorname{Var}(X_g)(1 - \rho)/\rho$, so that the reliability equals $\rho$ in T, C1 and C2 (equal
reliability). The reliabilities are $\rho = 0.9$, 0.8 and 0.7, and C2 sits either at the T mean or at the C1 mean.
Because C2 is infinite, a C2 unit matched to a partner receives its true $X$ from the C2 population given its
$W$. Each base condition is run with true $X$ ($\rho = 1$) and with each of the three reliabilities, two C2 locations
and two matching methods, giving $1{,}800 \times (1 + 3 \times 2 \times 2) = 23{,}400$ conditions, each with 500 replications.

**Estimand.** The ATT, whose true value is 0, so each estimate is its own error. A secondary target is $d$ at the
C2 matches of treated units.

**Methods.** Both methods use the rebuild's estimator and differ only in the matching variable. Treated units
are matched one to one to C1 by greedy matching in random order, within a caliper of 0.2 standard deviations
(SD) of the matching variable in T, applied inside the matching loop. Each treated unit without a C1 match,
and each matched C1 unit, receives an exact match from C2. The $d$ model, a regression of $Y$ on the matching
score and the non-local indicator $D$, is fitted on the matched C1 units and their C2 matches. It estimates
one $d$ for all units, so it is correct only when $\delta_1 = 0$. Fifty values of $d$ are drawn from its fitted
distribution, and the estimates are combined by Rubin's rules (Rubin, 1987).
- *Matching on $W$* uses the observed score; a C2 match has the same $W$ as its partner.
- *Matching on the Kelley score* uses $K = \rho W + (1 - \rho) \cdot \bar{W}_g$, computed within each group with the known $\rho$ (for C2, around its
  known mean $\mu_{\mathrm{C2}}$, since C2 is infinite). A C2
  match receives the $W$ whose C2 Kelley score equals its partner's $K$, so its expected true $X$ equals its
  partner's.
- *True $X$* ($\rho = 1$) is the benchmark.

**Performance measures.** Each measure is computed per condition from the 500 replications and averaged over
the conditions in a cell, with its Monte Carlo standard error (MCSE; Morris et al., 2019). The measures answer
two separate questions.
- *Matching accuracy: how well does the matching variable balance the true covariate?* The true-$X$ gap in each
  set of pairs is the mean difference in true $X$ between a unit and its match. Theory gives the gaps for
  matching on $W$: $(1 - \rho)B$ in T:C1 pairs, $(1 - \rho)(\mu_{\mathrm{T}} - \mu_{\mathrm{C2}})$ in T:C2 matches and $(1 - \rho)(\mu_{\mathrm{C1}} - \mu_{\mathrm{C2}})$ in C1:C2
  matches; for the Kelley score, 0 in every set. These gaps depend only on the matching, not on the outcome or
  on $d$.
- *ATT accuracy: how good is the estimate of the treatment effect?* Signed bias; absolute bias (|bias|, which
  keeps signs from cancelling across levels of $a$); standardized bias; root mean squared error (RMSE);
  empirical and model standard errors (EmpSE, the standard deviation of the estimates; ModSE, the square root
  of the mean of Rubin's total variance $T$ over replications, $\sqrt{\operatorname{mean}(\widehat{\mathrm{SE}}^2)}$, as in Morris et al., 2019) and their ratio; and coverage of the 95% interval. The
  share of measurement-error bias removed by the Kelley score compares each estimate with the $\rho = 1$ estimate
  on the same draws. The percent reduction in integrated squared bias (ISB; Stuart & Rubin, 2008) is reported
  for comparison only, because it can rise when biases of opposite sign cancel. For true $X$, which has no
  outcome noise, ModSE, the SE ratio and coverage are not interpreted.

## 3. Computational materials

The simulation runs on the released engine of the rebuild, sr08-replication v1.1.0 (Wang, 2026a), unchanged
and in its default mode; `engines/sr08/PROVENANCE.md` records its checksum. The measurement-error step and the
Kelley score are in `R/sr08_me.R`; summaries, tests and figures are made by the other scripts in `R/`. Seed
2008 drives the true-$X$ draws and the imputation draws of $d$, and seed 2009 the measurement-error draws
and the true $X$ of C2 matches, so $W$ and the Kelley score
share every draw within a replication. The runs used R 4.5.1 (R Core Team, 2025) with the base `parallel`
package. The repository holds the summary results for every condition and cell; the per-replication results
are not posted, and the code regenerates them exactly from the seeds. A rerun of six conditions on the
released engine reproduced all 500 replications of each exactly.

## 4. Results

### 4.1 The check without measurement error

In all 1,800 conditions at $\rho = 1$, the extension reproduced the rebuild's published results table (Wang, 2026a)
exactly: the mean initial and final ISB, the percent ISB reduction and the share of C1 matches agree to the
last digit. Every difference reported below therefore comes from the measurement error and the matching
method, not from the code.

### 4.2 Matching accuracy: true-$X$ gaps follow theory

Matching on $W$ leaves the gap that theory predicts in every set of pairs (Table 2). At $\rho = 0.7$ the C1-pair gap
is 0.302, against a theoretical 0.30. The C2 matches of treated units show 0.329 when C2 sits at the C1 mean
and 0.018 when it sits at the T mean, against 0.30 and 0. The C1:C2 matches show 0.001 and −0.299, against 0
and −0.30. The C1-pair gap grows in proportion to $B$: 0.151, 0.225, 0.302, 0.377 and 0.454 for $B = 0.5$ to 1.5,
against $(1 - \rho)B = 0.150$ to 0.450 (Figure 1). The Kelley score leaves at most 0.018 in any set at any
reliability, and at most 0.012 in C1 pairs (at $B = 1.5$, where the caliper leaves 0.010 even with true $X$).
Matching on the group-specific Kelley score removes the measurement-error gap in true $X$ in every set of pairs.

**Table 2**

*True-$X$ Gap per Pair by Set of Pairs, $\delta_1 = 0$, With Theory for Matching on $W$*

| C2 at | Method | C1 pairs | Theory | C2 matches of T | Theory | C1:C2 matches | Theory |
| --- | --- | --- | --- | --- | --- | --- | --- |
| **$\rho = .9$** | | | | | | | |
| C1 mean | $W$ | 0.103 | .1 | 0.121 | .1 | 0.001 | 0 |
| C1 mean | Kelley score | 0.005 | 0 | 0.015 | 0 | 0.001 | 0 |
| T mean | $W$ | 0.103 | .1 | 0.017 | 0 | −0.099 | −.1 |
| T mean | Kelley score | 0.005 | 0 | 0.013 | 0 | 0.001 | 0 |
| **$\rho = .8$** | | | | | | | |
| C1 mean | $W$ | 0.202 | .2 | 0.231 | .2 | 0.001 | 0 |
| C1 mean | Kelley score | 0.005 | 0 | 0.018 | 0 | 0.000 | 0 |
| T mean | $W$ | 0.202 | .2 | 0.028 | 0 | −0.199 | −.2 |
| T mean | Kelley score | 0.005 | 0 | 0.014 | 0 | 0.000 | 0 |
| **$\rho = .7$** | | | | | | | |
| C1 mean | $W$ | 0.302 | .3 | 0.329 | .3 | 0.001 | 0 |
| C1 mean | Kelley score | 0.006 | 0 | 0.007 | 0 | 0.000 | 0 |
| T mean | $W$ | 0.302 | .3 | 0.018 | 0 | −0.299 | −.3 |
| T mean | Kelley score | 0.006 | 0 | 0.003 | 0 | 0.000 | 0 |

*Note.* The gap is the partner's true $X$ minus its match's, averaged over pairs and replications. Theory is
shown for $B = 1$, the mean of the $B$ levels. MCSEs are below 0.001 for C1 pairs and C1:C2 matches and 0.001 to
0.007 for the C2 matches of treated units. True $X$ leaves 0.006 in C1 pairs, the caliper's residual imbalance.

**Figure 1**

*Mean True-$X$ Gap Between Treated Units and Their C1 Matches, by Reliability and Initial Bias $B$*

![Mean true-X gap in C1 pairs by reliability, method and B, with the theoretical line for W](figures/fig01_gap.png)

*Note.* The gap is the treated unit's true $X$ minus its C1 match's true $X$, averaged over pairs, replications and conditions. Each $B$ has 360 base conditions; $W$ and the Kelley score are run at both C2 locations (720 conditions per point) and true $X$ once (360). The panels are $B = .50$, .75, 1.00, 1.25 and 1.50. Red is $W$, blue the Kelley score and black true $X$. The dashed line is the theoretical gap for matching on $W$, $(1 - \rho)B$. All panels share one vertical scale ($X$ units). The MCSE of each point is below 0.001. Only C1 pairs are shown; the C2 matches of treated units and the C1:C2 matches are in Table 2.

### 4.3 From matching accuracy to ATT accuracy

A gap in true $X$ becomes bias in the ATT only through the outcome. With a linear outcome the bias is
proportional to the gap. With a curved outcome, a difference between groups in the spread of $X$ at the same
score adds bias even when the mean gap is zero (Section 4.6). The adjustment by $d$ adds a second, separate source
of bias when $d$ changes with $X$, whatever the quality of the matching (Section 4.5). The following sections
therefore report ATT accuracy where the $d$ model is correct ($\delta_1 = 0$), then where it is not, and then the one
setting in which the Kelley score falls short.

### 4.4 ATT accuracy with a correct $d$ model

Balance in true $X$ matters only if it carries through to the ATT, which is best judged where the $d$ model is
correct, at $\delta_1 = 0$ (Table 3, Figure 2). Averages here are over the 240 conditions with $a \neq 0$. At $\rho = 0.7$ the Kelley score's signed bias is 0.021
against $W$'s 0.141 when C2 sits at the C1 mean, and 0.004 against 0.053 at the T mean. Its |bias| is about a third
of $W$'s (0.116 against 0.372, and 0.095 against 0.306), and its RMSE about half (0.201 against 0.404, and 0.198
against 0.351). Its coverage is 80%, against 22% and 28% for $W$ (Figure 3). $W$'s bias is larger when C2 sits at the C1 mean,
because the C2 matches of treated units then carry an extra gap of about $(1 - \rho)B$, while the Kelley score's
bias barely depends on where C2 sits (Figure 4). The percent ISB reduction, in contrast, is about equal for
the two methods (90.1 against 89.1, and 89.7 against 90.3, on Stuart and Rubin's convention, which includes $a = 0$), so it hides a difference that bias, RMSE and
coverage all show. With a correct $d$ model, matching on the Kelley score cut the mean absolute bias about threefold
and raised coverage by 52 to 58 percentage points.

**Figure 2**

*Signed Bias of the ATT Estimate by Reliability, Matching Method and C2 Location*

![Signed ATT bias by reliability for W, the Kelley score and true X, at delta1 = 0 and delta1 > 0](figures/fig02_bias.png)

*Note.* Each point is the mean ATT estimate over the conditions in the cell (240 conditions at $\delta_1 = 0$, where $a = 0$ is left out, and 1,500 at $\delta_1 > 0$, 500 replications each); because the true ATT is 0, the mean estimate is the bias. Red is $W$ and blue the Kelley score; solid lines mark C2 at the T mean and dashed lines C2 at the C1 mean. The point at $\rho = 1$ is true $X$. The horizontal line marks zero bias. Both panels share one vertical scale (outcome units). Interval bands are not drawn, because the largest MCSE of a point is 0.0007; Supplementary Figure S2 in `docs/figure_notes.md` shows them.

**Figure 3**

*Coverage of the 95% Rubin's-Rules Interval by Reliability, Matching Method and C2 Location*

![Coverage of the 95% interval by reliability for W, the Kelley score and true X, at delta1 = 0 and delta1 > 0](figures/fig03_coverage.png)

*Note.* Each point is the percentage of replications whose 95% Rubin's-rules interval contains 0, averaged over the conditions in the cell (240 at $\delta_1 = 0$, where $a = 0$ is left out; 1,500 at $\delta_1 > 0$). The dashed line marks 95%. Colours and line types are as in Figure 2, and the point at $\rho = 1$ is true $X$. Both panels share one vertical scale (20% to 100%). The MCSE of each point is at most 0.12 percentage points. Because the outcome has no residual variance, the coverage of true $X$ is not a check of its standard error.

**Table 3**

*Performance of the ATT Estimator at $\rho = .7$, by $\delta_1$, C2 Location and Method*

| $\delta_1$ | C2 at | Method | Bias | \|Bias\| | RMSE | EmpSE | ModSE | SE ratio | Coverage, % |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | C1 mean | Kelley score | 0.021 | 0.116 | 0.201 | 0.149 | 0.136 | 0.89 | 79.8 |
| 0 | C1 mean | $W$ | 0.141 | 0.372 | 0.404 | 0.138 | 0.134 | 0.97 | 22.2 |
| 0 | T mean | Kelley score | 0.004 | 0.095 | 0.198 | 0.159 | 0.145 | 0.89 | 80.2 |
| 0 | T mean | $W$ | 0.053 | 0.306 | 0.351 | 0.147 | 0.141 | 0.96 | 27.8 |
| 0 | — | true $X$ | 0.004 | 0.005 | 0.008 | 0.006 | 0.013 | — | — |
| $> 0$ | C1 mean | Kelley score | −0.210 | 0.234 | 0.299 | 0.144 | 0.128 | 0.87 | 45.3 |
| $> 0$ | C1 mean | $W$ | −0.025 | 0.335 | 0.365 | 0.124 | 0.118 | 0.94 | 29.1 |
| $> 0$ | T mean | Kelley score | −0.224 | 0.232 | 0.304 | 0.152 | 0.135 | 0.87 | 44.7 |
| $> 0$ | T mean | $W$ | −0.096 | 0.289 | 0.336 | 0.134 | 0.127 | 0.93 | 34.5 |
| $> 0$ | — | true $X$ | −0.207 | 0.207 | 0.214 | 0.045 | 0.041 | — | — |

*Note.* $\rho = 0.7$, except for true $X$ ($\rho = 1$). There are 240 conditions per row at $\delta_1 = 0$ and 1,500 at $\delta_1 > 0$,
each with 500 replications. At $\delta_1 = 0$ the 60 conditions with $a = 0$, where the outcome is constant and every
estimate is 0, are left out. MCSEs are at most 0.0007 for bias and |bias|, 0.0012 for RMSE, 0.0005 for EmpSE, 0.0013 for ModSE,
0.01 for the SE ratio and 0.11 percentage points for coverage. True $X$ is an infeasible reference: it shows that the $d$ model fails at $\delta_1 > 0$ even without
measurement error. Because the outcome has no residual variance, its SE ratio and coverage are not a check of its
standard error and are not tabulated; the text quotes its coverage only for that comparison. The
results at $\rho = 0.9$ and 0.8 are in `results/me/`.

### 4.5 ATT accuracy when $d$ changes with $X$: a constant adjustment dominates

The picture changes at $\delta_1 > 0$. Ranges in this paragraph are across $\rho = 0.9$ to 0.7 and both C2 locations; Table 3 gives the values at $\rho = 0.7$. The $d$ model is fitted on matched C1 units, whose $X$ is lower than that of the
treated units matched in C2, and it underestimates $d$ (mean error −0.79 to −0.99). This gives an ATT bias
of −0.207 even with true $X$, so the bias belongs to the $d$ model, and it enters only through the C2 matches
(Figure 4). The Kelley score keeps this bias (−0.205 to −0.224). $W$'s positive measurement-error bias partly
cancels it, so $W$'s signed bias is smaller, −0.025 to −0.167. On |bias|, which does not let signs cancel within
a condition, $W$ is worse at $\rho = 0.7$: 0.335 against 0.234 with C2 at the C1 mean, and 0.289 against 0.232 at the
T mean. Every method covers poorly: 43% to 45% for the Kelley score, 29% to 40% for $W$ and 29% for true $X$. When
$d$ changes with $X$, the constant adjustment, not the measurement error, is the largest error, and $W$'s smaller
signed bias there comes from two errors cancelling, not from better balance.

**Figure 4**

*Signed ATT Bias Split Into the Part From C1 Pairs and the Part From C2 Matches*

![Signed ATT bias split into the C1-pair part and the C2-match part, by reliability and method, in four panels](figures/fig04_split.png)

*Note.* The ATT estimate is a weighted sum over treated units matched in C1 and treated units matched in C2, so its bias splits exactly into two parts. Light bars are the C1-pair part and dark bars the C2-match part (red = $W$, blue = Kelley score); diamonds mark the total. Bars are labelled by $\rho$ and method ($W$, or $K$ for the Kelley score); the first pair of bars, in grey, is true $X$. The panels cross $\delta_1 = 0$ or $> 0$ with C2 at the T or the C1 mean. All panels share one vertical scale. As in Figures 2 and 3, each bar averages 240 conditions at $\delta_1 = 0$, where $a = 0$ is left out, and 1,500 at $\delta_1 > 0$. The MCSE of each part is at most 0.0006. The error in $d$ itself is not shown (Section 4.5).

### 4.6 ATT accuracy where the Kelley score falls short: a curved outcome and unequal variances

Even with a correct $d$ model, the Kelley score is not unbiased everywhere. Its remaining bias comes from the
conditions where the outcome is curved ($a \neq 0$) and the group variances differ ($\sigma^2_{\mathrm{T}} \neq 1$). At $\rho = 0.7$, with C2
at the C1 mean, its bias is −0.141 at $\sigma^2_{\mathrm{T}} = 0.5$, 0.004 at $\sigma^2_{\mathrm{T}} = 1$ and 0.200 at $\sigma^2_{\mathrm{T}} = 1.5$, and its coverage
is 70.2%, 91.6% and 77.7% (over the conditions with $a \neq 0$). At $\sigma^2_{\mathrm{T}} = 1$ its |bias| is at most 0.021 at every $a$; at $\sigma^2_{\mathrm{T}} = 1.5$ it reaches 0.533 at
$a = 1$. In the condition of Figure 5 ($N_{\mathrm{T}} = 100$, $N_{\mathrm{C1}}/N_{\mathrm{T}} = 2$, $B = 1$, $\sigma^2_{\mathrm{T}} = 1.5$, $a = 0.5$), the Kelley score
covers 82.8% (MCSE 1.7 percentage points), against 97.0% for true $X$ and 2.8% for $W$, with a bias of 0.063.

The mechanism is the conditional variance. The Kelley score matches the conditional mean of $X$, but the
variance of $X$ given $K$ is $(1 - \rho)\sigma^2_g$, which depends on the group's true-score variance. At $\sigma^2_{\mathrm{T}} = 1.5$ and
$\rho = 0.7$ it is 0.45 in T and 0.15 in C1. For the curved outcome, $E[\exp(aX) \mid K, g] = \exp(aK + a^2 P_g/2)$ with $P_g = (1 - \rho)\sigma^2_g$, so its expected value given $K$ depends on this
variance as well as on the mean, so equal $K$ does not mean equal expected outcome. The Kelley score balances the
mean of true $X$, and it falls short when the outcome is curved and the groups' true-score variances differ.

**Figure 5**

*Ninety-Five Percent Intervals of 500 Replications in One Condition With Unequal Variances and a Curved Outcome*

![Ninety-five percent intervals of 500 replications, ranked by absolute z, for true X, W and the Kelley score in one condition](figures/fig05_zip.png)

*Note.* The condition is $N_{\mathrm{T}} = 100$, $N_{\mathrm{C1}}/N_{\mathrm{T}} = 2$, $B = 1$, $\sigma^2_{\mathrm{T}} = 1.5$, $a = .5$ and $\delta_1 = 0$, with C2 at the C1 mean. The panels are true $X$ ($\rho = 1$), $W$ ($\rho = .7$) and the Kelley score ($\rho = .7$). Each horizontal line is one replication's 95% interval, ranked by $|z|$, the absolute estimate divided by the square root of Rubin's total variance. Faint lines cover 0 and solid lines miss it. The vertical line is the true value 0, and the dashed line marks the 95th centile. All panels share one horizontal scale. Coverage is 97.0%, 2.8% and 82.8% (MCSEs 0.8, 0.7 and 1.7 percentage points), and bias is 0.006, 0.271 and 0.063. One condition is shown; Section 4.6 gives the cell averages.

### 4.7 Standard errors and the share of measurement-error bias removed

The shortfall in coverage is not due to bias alone. Rubin's-rules standard errors are too small for the Kelley
score, smaller at lower reliability. At $\delta_1 = 0$ the SE ratio is 0.96 to 0.97 at $\rho = 0.9$, 0.92 to 0.93 at $\rho = 0.8$
and 0.89 at $\rho = 0.7$ (MCSE below 0.01), against 0.96 to 0.98 for $W$. Coverage below 95% thus reflects both the
remaining bias and standard errors about 10% short at $\rho = 0.7$.

How much of $W$'s measurement-error bias the Kelley score removes depends on the summary. The primary summary
is the noise-corrected root mean square over conditions. For each condition $s$, let $\bar{e}_s$ be the mean over
$n = 500$ replications of the measurement-error bias $e$ (the estimate minus the true-$X$ estimate on the same draws)
and $v_s$ its variance; then $q_s = \bar{e}_s^2 - v_s/n$ estimates the squared bias without noise, and the percent removed
is $100\,[1 - \sqrt{\operatorname{mean}_s q^{K}_s}/\sqrt{\operatorname{mean}_s q^{W}_s}]$. By it, the Kelley score removes 62% to 67% of the measurement-error bias at $\delta_1 = 0$ and 64% to 69% at
$\delta_1 > 0$. Without the strongly curved conditions ($a = \pm 1$) the same summary is 77% to 81%. Two other summaries are
shown for comparison only: the pooled version, $100\,(1 - |\bar{e}^K|/|\bar{e}^W|)$ over all replications (85% to 99%), is
inflated because $W$'s bias changes sign with $a$, and the mean absolute version, $100\,(1 - \operatorname{mean}_s|\bar{e}^K_s|/\operatorname{mean}_s|\bar{e}^W_s|)$
over conditions where $W$'s bias exceeds two MCSEs (69% to 73%), is biased by noise in small condition biases. The paired difference $\Delta = (W \text{ estimate}) - (\text{Kelley-score estimate})$ on the same draws has a standardized
mean of 0.12 to 0.30 at $\delta_1 = 0$ and 0.35 to 0.44 at $\delta_1 > 0$, larger when C2 sits at the C1 mean and as
reliability falls (Figure 6). Matching on the Kelley score removed about two-thirds of the root-mean-square
measurement-error bias of matching on $W$.

**Figure 6**

*Paired Difference Between the $W$ and Kelley-Score Estimates on the Same Draws*

![Violins of the paired difference between the W and Kelley-score estimates by reliability and C2 location, at delta1 = 0 and delta1 > 0](figures/fig06_paired_D.png)

*Note.* The paired difference $\Delta$ is the $W$ estimate minus the Kelley-score estimate in the same replication of the same base condition, so the two share every random draw. Violins pool conditions (240 at $\delta_1 = 0$, where $a = 0$ is left out, and 1,500 at $\delta_1 > 0$) and use all pairs, with the outer 1% trimmed and the kernel bandwidth fixed at the rule-of-thumb value for 20,000 points. The bar marks the median of all pairs. Dark grey is C2 at the T mean and light grey C2 at the C1 mean. Both panels share one vertical scale (outcome units). The standardized mean differences are in Section 4.7.

## 5. Discussion

**Matching accuracy.** Measurement error in the matching covariate unbalances local/non-local matching in a
simple way: a gap in true $X$ of $(1 - \rho)$ times the group difference in each set of matched pairs. Matching on the
group-specific Kelley score removes that gap in every set.

**ATT accuracy.** Better balance carries through to the estimate when the adjustment model is correct: the
Kelley score reduces the mean absolute bias about threefold and raises coverage from about a quarter to about
four-fifths. It does not carry through fully in two
cases. With a curved outcome and unequal group variances, equal mean balance still leaves bias. And when $d$
changes with $X$, a constant adjustment biases every method, whatever the matching variable.

**Summaries can mislead.** The percent ISB reduction was about equal for the two methods when the adjustment
was correct, and it favoured $W$ when the adjustment was wrong, as did signed bias. Both reward biases of opposite
sign that cancel. The true-$X$ gaps and the absolute bias gave a consistent picture throughout.

**What remains.** The study leaves four questions open.
- *One error variance for all groups.* Here every group had the same reliability. A single instrument applied
  to all groups has one error variance, and the reliabilities then differ between groups whose true-score
  variances differ. In that setting no single function of $W$ is a valid matching variable (Lockwood &
  McCaffrey, 2016), and the Kelley score with group-specific reliabilities is untested.
- *Unequal conditional variances with a curved outcome.* Matching on the conditional mean cannot remove a bias
  that comes from the conditional variance (Section 4.6).
- *A constant adjustment when $d$ changes with $X$.* Its extrapolation bias was the largest error for every method
  and masked the comparison of matching methods (Section 4.5). The follow-up study tests a covariate-varying
  adjustment (Wang, 2026b).
- *Rubin's standard errors about 10% short.* The shortfall is larger for the Kelley score (SE ratio 0.89 at
  $\rho = 0.7$) than for $W$ (0.96 to 0.97), so it needs a cause specific to the Kelley score; it was not explained
  here. A follow-up study traces it to two terms that Rubin's total variance leaves out: a covariance from local
  controls whose outcomes enter both a C1 pair and the estimate of $d$, present for both methods, and the
  variance of the estimated group means in the Kelley score, present for the Kelley score only (Wang, 2026b).

**Limitations.** The study covers one error structure, known reliabilities, two C2 locations and reliabilities
down to 0.7. The outcome has no residual variance, as in Stuart and Rubin (2008), so the true-$X$ benchmark's
standard errors and coverage cannot be judged. The adjustment model is constant throughout, so the comparison of
methods at $\delta_1 > 0$ is confounded with its extrapolation bias. Within these limits, the comparison with a correct
adjustment model is clear: matching on the group-specific Kelley score removes the measurement-error gap and
most of the bias it causes, well beyond Monte Carlo error.

## Acknowledgment

The design follows Stuart and Rubin (2008). The engine is the independent rebuild in sr08-replication. My 2009
revisions of Elizabeth A. Stuart's original program, which first added measurement error, are described here
in words only; neither her program nor my revisions of it are redistributed, since they were shared on a
do-not-distribute basis.

## AI assistance

Code, documentation and analyses were developed with Claude (Anthropic) as a coding assistant, under the author's direction. The author designed the study, checked the results and is responsible for the content.

## References

- Cochran, W. G. (1968). The effectiveness of adjustment by subclassification in removing bias in observational studies. *Biometrics, 24*(2), 295–313.
- Kelley, T. L. (1947). *Fundamentals of statistics*. Harvard University Press.
- Lockwood, J. R., & McCaffrey, D. F. (2016). Matching and weighting with functions of error-prone covariates for causal inference. *Journal of the American Statistical Association, 111*(516), 1831–1839. https://doi.org/10.1080/01621459.2015.1122601
- Lord, F. M., & Novick, M. R. (1968). *Statistical theories of mental test scores*. Addison-Wesley.
- Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine, 38*(11), 2074–2102. https://doi.org/10.1002/sim.8086
- R Core Team. (2025). *R: A language and environment for statistical computing* (Version 4.5.1). R Foundation for Statistical Computing. https://www.R-project.org/
- Rubin, D. B. (1987). *Multiple imputation for nonresponse in surveys*. Wiley. https://doi.org/10.1002/9780470316696
- Steiner, P. M., Cook, T. D., & Shadish, W. R. (2011). On the importance of reliable covariate measurement in selection bias adjustments using propensity scores. *Journal of Educational and Behavioral Statistics, 36*(2), 213–236.
- Stuart, E. A., & Rubin, D. B. (2008). Matching with multiple control groups with adjustment for group differences. *Journal of Educational and Behavioral Statistics, 33*(3), 279–306. https://doi.org/10.3102/1076998607306078
- Wang, Q. (2026a). *Matching with local and non-local control groups: An R rebuild of Stuart and Rubin's (2008) simulation* (Version 1.1.0) [Computer software and report]. Zenodo. https://doi.org/10.5281/zenodo.24412461
- Wang, Q. (2026b). *Measurement error and local/non-local matching on group-specific Kelley scores: The Stuart–Rubin–Kelley method* [Computer software and report]. https://github.com/wangqiu-syr/sr08-kelley-method
- Wang, Q., Houang, R. T., & Maier, K. S. (2017). Bias reduction rates for latent variable matching versus matching through manifest variables with measurement errors. *Interdisciplinary Education and Psychology, 1*(1), 9.
