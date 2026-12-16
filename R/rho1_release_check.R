# rho1_release_check.R -- the rho = 1 check against the published SR08 engine results.
# The 1,800 error-free conditions of the pilot (rho = 1, where W = X) must equal the baseline of
# the SR08 engine, sr08-replication v1.1.0: its published results table, results/sr08/results_all.rds
# (element results_intercept_TRUE), copied unchanged into engines/sr08/results/sr08/.
# Reads only; no random numbers. Run from the repository root:
#   Rscript R/rho1_release_check.R      -> prints the check and writes results/me/rho1_check.md

pub <- readRDS(file.path("engines", "sr08", "results", "sr08", "results_all.rds"))$results_intercept_TRUE
me  <- readRDS(file.path("results", "me", "results_full.rds"))
r1  <- me[me$rho == 1, ]; r1 <- r1[order(r1$base_id), ]
pub <- pub[order(pub$id), ]
cols <- c("mean_iisb", "mean_isb", "pct_red", "pct_c1")
stopifnot(all(cols %in% names(pub)), nrow(r1) == nrow(pub), all(r1$base_id == pub$id))
d <- abs(as.matrix(r1[, cols]) - as.matrix(pub[, cols]))
same <- isTRUE(all.equal(r1[, cols], pub[, cols], check.attributes = FALSE, tolerance = 0))

md <- c("# rho = 1 check against sr08-replication v1.1.0", "",
  "Pilot: results/me/results_full.rds, the conditions with rho = 1.",
  "Engine: engines/sr08/results/sr08/results_all.rds, element results_intercept_TRUE.", "",
  paste0("- Conditions compared: ", nrow(r1)),
  paste0("- Columns: ", paste(cols, collapse = ", ")),
  paste0("- Identical (tolerance 0): ", same),
  paste0("- Largest absolute difference per column: ",
         paste(sprintf("%s %.3g", cols, apply(d, 2, max)), collapse = "; ")))
writeLines(md, file.path("results", "me", "rho1_check.md"))
cat(md, sep = "\n")
