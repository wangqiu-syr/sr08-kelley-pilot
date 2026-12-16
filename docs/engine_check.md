# Reproduction check on the released engine

The pilot results are those of the original runs. They were made with a development copy of the SR08 engine. This check shows that the released engine, sr08-replication v1.1.0 (engines/sr08/), gives the same results.

## 1. The engine file

- SHA-256 of engines/sr08/R/sr08_appendixB.R: `68889fa6a667ea8a4f59c15f293d73e421f9f7ae8060e130ee38ea91c815af63`, the value recorded for sr08-replication v1.1.0 (engines/sr08/PROVENANCE.md).

## 2. Engine functions the pilot calls

R/sr08_me.R calls six engine functions. Each is identical, line for line, in the released engine and in the development copy used for the original runs. The two files differ only in comments, in the name of one non-default option and in functions the pilot does not call.

| Function | Role | Identical |
| --- | --- | --- |
| sr08_grid | the 1,800 base conditions | yes |
| mu_y | the outcome model | yes |
| greedy_caliper | greedy 1:1 matching, caliper inside the loop | yes |
| sr08_rng | X draws and one imputation stream per base condition | yes |
| sr08_log | progress log | yes |
| sr08_ck | checkpoint file names | yes |

## 3. Rerun of six conditions, compared replication by replication

Six conditions were rerun with R/sr08_me.R on the released engine, with the original seeds (2008, 2009), and compared with the original per-replication output: all 500 replications and every output column.

| Condition id | N_T | N_C1/N_T | δ₁ | B | σ²_T | a | ρ | μ_C2 | Method | Replications identical | Largest absolute difference |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 16225 | 100 | 2 | 0 | 1.00 | 1.0 | .5 | 1 | any | W (= true X) | 500 of 500 | 0 |
| 16286 | 100 | 2 | 1.00 | 1.00 | 1.0 | .5 | .7 | μ_T | W | 500 of 500 | 0 |
| 16287 | 100 | 2 | 1.00 | 1.00 | 1.0 | .5 | .7 | μ_T | Kelley | 500 of 500 | 0 |
| 20003 | 100 | 2 | .50 | 1.50 | .5 | 1 | .8 | μ_C1 | Kelley | 500 of 500 | 0 |
| 12640 | 100 | 5 | 0 | .50 | 1.5 | 0 | .9 | μ_C1 | W | 500 of 500 | 0 |
| 4210 | 200 | 2 | 1.25 | 1.25 | 1.5 | −1 | .7 | μ_T | Kelley | 500 of 500 | 0 |

The per-condition summaries (all columns except run time) were also identical.

## 4. The check at ρ = 1

The 1,800 error-free conditions (ρ = 1) equal the engine's published results table (engines/sr08/results/sr08/results_all.rds, element results_intercept_TRUE) at tolerance 0 in mean initial ISB, mean final ISB, % ISB reduction and share matched in C1. R/rho1_release_check.R repeats this check; its output is results/me/rho1_check.md.
