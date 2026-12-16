# Record of the runs

The pilot results in this repository are those of the original runs, made on 7–8 November 2026 in the author's private development repository. Times are US Eastern; the commit identifiers refer to that repository.

| Date and time | Commit or output | What |
| --- | --- | --- |
| 2026-11-07 11:37 | results_stage1.rds | Stage 1: 195 conditions (N_T = 100, N_C1/N_T = 2, δ₁ = 1, a = .5), including the ρ = 1 check |
| 2026-11-07 12:55 | cb56779 | R/sr08_me.R: the measurement-error extension, W vs Kelley score |
| 2026-11-07 13:32 | results_stage2.rds | Stage 2: 5,850 conditions (N_T = 100, N_C1/N_T = 2) |
| 2026-11-07 14:27 | f4c9d74 | Results summary led by true-X gaps and signed bias, split by δ₁ |
| 2026-11-07 20:57 | ea70bbd | Performance indices, first figures, per-replication output (version 4 of the run) |
| 2026-11-07 21:06 | 762ecb4 | Paired W-vs-Kelley tests |
| 2026-11-07 21:06 to 2026-11-08 00:09 | results/me/results_full.rds, me_results.md | Full grid, 23,400 conditions × 500 replications (version 4) |
| 2026-11-08 08:44 | c401d3e | Effect size, MCSE filter and BCa intervals for % measurement-error bias removed |
| 2026-11-08 09:42 | 61a2d94 | Noise-corrected root-mean-square % measurement-error bias removed; percentile and BCa intervals |
| 2026-11-08 10:18 | 559cdcc | Replication-level figures from the per-replication output |

Stage 1 ran from the working copy before the first commit. The full run was launched from a snapshot of R/sr08_me.R identical to the committed file.

## Settings of the full run

- Grid: 1,800 base conditions × (1 + 3 reliabilities × 2 C2 locations × 2 methods) = 23,400 conditions; 500 replications and 50 imputations each.
- Seeds: 2008 for the engine's X draws and imputation streams (L'Ecuyer-CMRG, one stream per base condition), 2009 for the measurement-error and C2-match draws, 2010 for the bootstrap in R/me_tests.R (2,000 draws), 2011 for the subsamples in the original figures of R/me_plots.R. The report's figures (R/figures_print.R) and docs/figure_numbers.md use all replications and draw no random numbers.
- Software: R 4.5.1 with the base `parallel` package; no other packages. The run files do not record sessionInfo(); R 4.5.1 was the installed version.
- Engine: sr08-replication v1.1.0, default mode (caliper inside the greedy loop, intercept in the d model). See docs/engine_check.md.
- Run time: 2 h 53 min for the 23,400 conditions on 13 worker processes, plus about 10 min for the summaries and the ρ = 1 check.

## Summary files

R/me_summarize.R run on results/me/results_full.rds reproduces results/me/me_summary.csv, me_summary_short.csv and me_indices.md exactly.
