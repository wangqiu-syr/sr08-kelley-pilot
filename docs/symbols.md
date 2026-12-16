# Symbols in the report and names in the code

The report uses the symbols on the left; the code, its output files (results/me/) and the column names use the names on the right.

| Symbol in the report | Name in the code |
| --- | --- |
| Kelley score | kelley |
| W (matching on the observed score) | W |
| condition | setting |
| base condition (one of the 1,800 Stuart–Rubin conditions) | base_id |
| ρ, reliability | rho |
| μ_C2 = μ_C1 / μ_T, C2 location | mu_C2 = C1 / T ("any" at ρ = 1) |
| δ₀, δ₁ | d0, d1 |
| σ²_T | s2t |
| N_T, N_C1/N_T | Nt, ratio |
| B, a | B, a |
| D, the non-local indicator (D = 1 for C2, 0 for T and C1) | D (argument of mu_y), D12 in the d model |
| d, the local/non-local difference; d = δ₀ + δ₁X | d0 + d1 * x; the fitted value is dhat (d_hat) and the imputed draws d |
| K = ρW + (1 − ρ)·W̄_g, the group-specific Kelley score | the score sc of method "kelley" |
| u, the measurement error | ut, uc (standard normal draws, scaled per group) |
| C2 match (a C2 unit matched to a treated or C1 unit) | twin |
| set of pairs | leg |
| true X (the ρ = 1 benchmark) | oracle, rho = 1 |
| the SR08 engine (sr08-replication v1.1.0) | #8 |
| true-X gap: C1 pairs / C2 matches of T / C1:C2 matches | xgap_c1 / xgap_c2t / xgap_c1c2 |
| standardized true-X gap: C1 pairs / C2 matches of T | smd_c1 / smd_c2t |
| ATT estimate, Rubin's total variance, degrees of freedom | est (q), T (tvar), df |
| bias from C1 pairs / from C2 matches | bias_c1 / bias_c2 |
| error of the imputed d at the C2 matches of T | d_err |
| share of treated units matched in C1 | pct_c1 |
| initial and final integrated squared bias, % ISB reduction | iisb, isb, pct_red |

| Δ | paired difference: W estimate − Kelley-score estimate, same replication (code: D in me_tests.R and the figure scripts) |
