# Provenance of the SR08 engine

The files in this folder are copied unchanged from wangqiu-syr/sr08-replication, tag **v1.1.0**
(commit 7d92e9eb89a363db97f3796ec438b8689132eb16), read from the tag with `git cat-file`.

| File | SHA-256 |
| --- | --- |
| R/sr08_appendixB.R | 68889fa6a667ea8a4f59c15f293d73e421f9f7ae8060e130ee38ea91c815af63 |
| results/sr08/results_all.rds | 9b3c122862e7a221893daf6a500d4453f2d5bea719a8b20601430f04aacf8bea |
| LICENSE | MIT, as in sr08-replication |

- Code DOI (concept): 10.5281/zenodo.24186060
- Code DOI (version 1.1.0, the release used here): 10.5281/zenodo.24412461
- Report: Wang (2026), EdArXiv, doi:10.35542/osf.io/ehmcu

R/sr08_appendixB.R is the engine; R/sr08_me.R sources it. results_all.rds is the engine's published
results table; the check at ρ = 1 (R/rho1_release_check.R) compares the pilot with its element
results_intercept_TRUE.

Do not edit the files in this folder. Check before each release:
`sha256sum engines/sr08/R/sr08_appendixB.R engines/sr08/results/sr08/results_all.rds`
must give the values above.
