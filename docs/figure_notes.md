# Supplementary figures

These four figures are not cited in the report ([report/report.md](../report/report.md)). They are drawn by `R/figures_print.R` from the same per-replication results as the report's figures, and use the report's symbols. Red is $W$, blue the Kelley score and black true $X$ ($\rho = 1$). T is the treated group, C1 the local control group and C2 the non-local pool; $\mu_{\mathrm{C2}}$ is the mean of $X$ in C2, at the C1 mean or at the T mean. MCSE is the Monte Carlo standard error.

**Supplementary Figure S1**

*Distribution of ATT Estimates Across Replications by Reliability and Method*

![Violins of single-replication ATT estimates by reliability and method, at delta1 = 0 and delta1 > 0](figures/figS1_estimates.png)

*Note.* Violins show the distribution of single-replication estimates, pooled over conditions and both C2 locations. The outer 1% of all estimates is trimmed. Each violin uses all replications of its group, with the kernel bandwidth fixed at the rule-of-thumb value for a 20,000-point sample. The bar marks the median. The horizontal line marks the true value 0. Both panels share one vertical scale (outcome units). Pooling over conditions mixes conditions with very different spreads, so a violin's width is not a per-condition standard error. Unlike Figures 2–4 and Supplementary Figures S2–S3, the violins at $\delta_1 = 0$ include the 60 conditions with $a = 0$, whose estimates are all 0, and so do the ranges below. At $\rho = .7$ and $\delta_1 = 0$, the 2.5% to 97.5% range of the estimates is −0.554 to 1.310 for $W$, −0.469 to 0.603 for the Kelley score and −0.010 to 0.032 for true $X$ (docs/figure_numbers.md).

**Supplementary Figure S2**

*Signed ATT Bias With 95% Monte Carlo Confidence Bands, by Reliability, Method and C2 Location*

![Signed ATT bias by reliability with Monte Carlo bands, at delta1 = 0 and delta1 > 0](figures/figS2_bias_mcse.png)

*Note.* This is Figure 2 of the report recomputed from the per-replication results, with 95% Monte Carlo confidence bands (± 1.96 MCSE). As in Figure 2, each point averages 240 conditions at $\delta_1 = 0$, where the 60 conditions with $a = 0$ (constant outcome, every estimate 0) are left out, and 1,500 at $\delta_1 > 0$. Solid lines mark C2 at the T mean and dashed lines C2 at the C1 mean. The bands are narrower than the lines: the largest MCSE of a point is 0.0007, so the largest half-width is about 0.001. The black square is true $X$. The vertical scale is that of Figure 2.

**Supplementary Figure S3**

*Coverage of the 95% Rubin's-Rules Interval With ± 1.96 MCSE Bands*

![Coverage of the 95% interval by reliability with Monte Carlo bands, at delta1 = 0 and delta1 > 0](figures/figS3_coverage_mcse.png)

*Note.* This is Figure 3 of the report recomputed from the per-replication results, with ± 1.96 MCSE bands, over the same conditions as Supplementary Figure S2 (240 at $\delta_1 = 0$, 1,500 at $\delta_1 > 0$). The largest MCSE is 0.12 percentage points, so the bands are hidden by the lines. Line types are as in Supplementary Figure S2. The black square is true $X$. The vertical scale is that of Figure 3. Coverage uses Rubin's total variance only.

**Supplementary Figure S4**

*True-$X$ Gap per C1 Pair Across Replications, by Reliability, Method and Initial Bias $B$*

![True-X gap per C1 pair across replications by reliability, method and B, with 2.5 to 97.5 percent bands](figures/figS4_gap_reps.png)

*Note.* Lines are means over replications and conditions. Shaded bands span the 2.5% to 97.5% quantiles of the replication-level gap (red = $W$, blue = Kelley score). The black square is true $X$, and the dashed line is the theoretical gap for matching on $W$, $(1 - \rho)B$. The panels are $B = .50$ to 1.50, and all share one vertical scale ($X$ units). Quantiles are computed from all replications. At $B = 1$ and $\rho = .7$, the range is 0.154 to 0.452 for $W$ and −0.165 to 0.171 for the Kelley score (docs/figure_numbers.md).
