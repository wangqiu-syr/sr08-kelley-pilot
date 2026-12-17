# Kelley scores in the Stuart–Rubin local/non-local matching design: A pilot study under equal reliability

Qiu Wang, Syracuse University · Version 1.0.0 · December 2026 · **[Read the report](report/report.md)** ([PDF](report/report.pdf))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25312325.svg)](https://doi.org/10.5281/zenodo.25312325)

This repository is the replication package for the report. The study itself, with its question, design, results and discussion, is in [report/report.md](report/report.md). This README says how to reproduce the numbers in it. The simulation engine is the rebuild of Stuart and Rubin's (2008) simulation, [sr08-replication v1.1.0](https://github.com/wangqiu-syr/sr08-replication) (Wang, 2026a; https://doi.org/10.5281/zenodo.24412461), used unchanged.

## Key findings

Stuart and Rubin (2008) match treated units first to local controls and then, for units with no close local match, to a non-local pool, with an adjustment for the local/non-local difference $d$. This pilot adds measurement error to the matching covariate, with the same reliability $\rho$ in every group. It compares matching on the observed covariate $W$ with matching on the group-specific Kelley score (Kelley, 1947).

- **The gap follows theory.** Matching on $W$ leaves a gap in true $X$ of $(1 - \rho)$ times the group difference in every set of matched pairs, and the gap biases the average treatment effect on the treated (ATT).
- **The Kelley score removes the gap.** It removes the gap in every set of pairs. With a correct $d$ model it cuts the mean absolute ATT bias about threefold and raises coverage at $\rho = .7$ from about 25% to about 80%.
- **Two shortfalls remain.**
  - Bias remains where the outcome is curved and the groups' true-score variances differ.
  - Rubin's standard errors are about 10% too small.
- **Extrapolation dominates when $d$ varies with $X$.** The true $d$ varies with $X$ ($\delta_1$ up to 1.25), but the $d$ model fitted is constant. That model's extrapolation bias is then the largest error for every method. $W$'s smaller signed bias there comes from two errors offsetting, not from better balance.

## Results

ATT estimator at $\rho = .7$ (true $X$: $\rho = 1$), from Table 3 of the report. $\delta_1 = 0$: the $d$ model is correct; $\delta_1 > 0$: $d$ varies with $X$ and the fitted $d$ model is constant. The true ATT is 0.

| $\delta_1$ | C2 location | Method | Bias | \|Bias\| | RMSE | Coverage, % |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | C1 mean | Kelley score | 0.021 | 0.116 | 0.201 | 79.8 |
| 0 | C1 mean | $W$ | 0.141 | 0.372 | 0.404 | 22.2 |
| 0 | T mean | Kelley score | 0.004 | 0.095 | 0.198 | 80.2 |
| 0 | T mean | $W$ | 0.053 | 0.306 | 0.351 | 27.8 |
| 0 | — | true $X$ | 0.004 | 0.005 | 0.008 | — |
| $> 0$ | C1 mean | Kelley score | −0.210 | 0.234 | 0.299 | 45.3 |
| $> 0$ | C1 mean | $W$ | −0.025 | 0.335 | 0.365 | 29.1 |
| $> 0$ | T mean | Kelley score | −0.224 | 0.232 | 0.304 | 44.7 |
| $> 0$ | T mean | $W$ | −0.096 | 0.289 | 0.336 | 34.5 |
| $> 0$ | — | true $X$ | −0.207 | 0.207 | 0.214 | — |

240 conditions per row at $\delta_1 = 0$ and 1,500 at $\delta_1 > 0$, 500 replications each. At $\delta_1 = 0$ the 60 conditions with $a = 0$, where the outcome is constant and every estimate is 0, are left out. Monte Carlo SEs are at most 0.0007 for bias and |bias|, 0.0012 for RMSE and 0.11 percentage points for coverage. True $X$ ($\rho = 1$) is an infeasible reference; because the outcome has no residual variance, its coverage is not a check of its standard error and is not tabulated.

## Repository layout

```
README.md          this file: the replication guide
report/            report.md, report.pdf, figures/ (Figures 1–6, PNG, 300 dpi)
report/pdf/        build scripts for report.pdf (pandoc and Chromium) and their README
R/                 sr08_me.R (the study), me_summarize.R, me_plots.R, me_tests.R,
                   figures_print.R, pilot_measures.R, figure_numbers.R, rho1_release_check.R
engines/sr08/      sr08-replication v1.1.0 engine, unchanged (PROVENANCE.md with SHA-256)
results/me/        summaries (per condition and per cell); per-replication files are not included
docs/              supporting notes
CITATION.cff       citation metadata
LICENSE            MIT, for the code
LICENSE-report     CC BY 4.0, for the report text and figures
```

`docs/` holds the measures with Monte Carlo SEs (Supplementary Tables A–E, `pilot_measures.md`), the numbers quoted from the replication-level figures (`figure_numbers.md`), the four supplementary figures with their notes (`figure_notes.md`, images in `figures/`), the reproduction check on the released engine (`engine_check.md`), the record of the runs (`record_of_runs.md`) and the table of symbols and code names (`symbols.md`).

## Computational requirements

- **R.** R 4.1 or later (the engine uses the native pipe `|>`); the results were produced with R 4.5.1. Packages: base R and the bundled `parallel` package only. The figures use the `cairo` PNG device.
- **Runtime.** The full grid of 23,400 conditions × 500 replications took 2 h 53 min on 13 worker processes (`R/sr08_me.R` uses all cores but one). Stage 1 (195 conditions) takes about 2 minutes. The paired tests with 2,000 bootstrap draws (`R/me_tests.R`) take about 40 minutes; the other scripts take seconds to a few minutes.
- **Randomness.** Seed 2008 for the engine, 2009 for the measurement-error draws, 2010 for the bootstrap in `R/me_tests.R`, 2011 for the subsamples in the original figures of `R/me_plots.R`.
- **Data.** Per-replication results are not posted; the runs regenerate them exactly from the code and seeds.

## Reproduce

The results in `results/me/` are those of the original runs. Rerunning the full grid on the released engine reproduces them: a rerun of six conditions matched all 500 replications of each exactly, and the 1,800 error-free conditions match the engine's published results (`docs/engine_check.md`).

From the repository root:

```sh
# Checks that run from the posted summaries (seconds)
Rscript R/rho1_release_check.R   # rho = 1 conditions vs the engine's published results -> results/me/rho1_check.md
Rscript R/me_summarize.R         # cell summaries from results/me/results_full.rds
                                 #   -> results/me/me_summary.csv, me_summary_short.csv, me_indices.md

# The simulation (about 3 hours on 13 workers; resumes from per-condition checkpoints)
Rscript R/sr08_me.R stage1       # quick check: 195 conditions (about 2 minutes)
Rscript R/sr08_me.R full         # all 23,400 conditions -> results/me/settings_v4/ (per replication, ~1.5 GB),
                                 #   results/me/results_full.rds, me_results.md (includes the rho = 1 check)

# From the per-replication output
Rscript R/me_tests.R             # paired tests, % measurement-error bias removed -> results/me/me_tests.*
Rscript R/me_plots.R             # results/me/reps_extract.rds and the original figures
Rscript R/figures_print.R        # Figures 1-6 of the report -> report/figures/,
                                 #   Supplementary Figures S1-S4 -> docs/figures/
Rscript R/pilot_measures.R       # Supplementary Tables A-E -> docs/pilot_measures.md, pilot_measures_cells.csv
Rscript R/figure_numbers.R       # medians and quantiles quoted in the report -> docs/figure_numbers.md
```

`R/me_summarize.R` run on the posted `results_full.rds` reproduces the posted summary tables exactly. The code uses the names on the right of `docs/symbols.md` (for example, `twin` for a C2 match and `#8` for the engine); the report uses the symbols on the left.

## Acknowledgment

The design follows Stuart and Rubin (2008). The engine is the independent rebuild in sr08-replication; no code from the original 2009 program, or from revisions of it, is used or redistributed here.

## AI assistance

Code, documentation and analyses were developed with Claude (Anthropic) as a coding assistant, under the author's direction. The author designed the study, checked the results and is responsible for the content.

## How to cite

Code and data: Wang, Q. (2026). *Kelley scores in the Stuart–Rubin local/non-local matching design: A pilot study under equal reliability* [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25312325 (all versions; v1.0.0: https://doi.org/10.5281/zenodo.25312326)

Please also cite Stuart and Rubin (2008) and the engine:

> Stuart, E. A., & Rubin, D. B. (2008). Matching with multiple control groups with adjustment for group differences. *Journal of Educational and Behavioral Statistics, 33*(3), 279–306. https://doi.org/10.3102/1076998607306078
>
> Wang, Q. (2026a). *Matching with local and non-local control groups: An R rebuild of Stuart and Rubin's (2008) simulation* (Version 1.1.0) [Computer software and report]. Zenodo. https://doi.org/10.5281/zenodo.24412461

## License

Code: MIT ([LICENSE](LICENSE)). Report text and figures: CC BY 4.0 ([LICENSE-report](LICENSE-report)).
