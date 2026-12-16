# figure_numbers.R -- numbers quoted in the report that are not in the summary files: medians of the
# ATT estimate (Figure 5, rep_a), medians of the paired difference W - Kelley (Figure 9, rep_e), and
# the 2.5% and 97.5% quantiles of the true-X gap per C1 pair (Figure 10, rep_f). Computed from ALL
# replications in results/me/reps_extract.rds (read-only; built by R/me_plots.R).
# No random numbers are drawn. Writes docs/figure_numbers.md.
# Run from the repository root: Rscript R/figure_numbers.R [results folder, default results/me]
args <- commandArgs(TRUE)
out  <- "docs"; dir.create(out, showWarnings = FALSE)
src  <- if (length(args)) args[1] else file.path("results", "me")
e <- readRDS(file.path(src, "reps_extract.rds")); k <- e$key
k$d1grp <- ifelse(k$d1 == 0, "d1 = 0", "d1 > 0")
r3 <- function(x) sprintf("%.3f", x)
L <- c("# Figure numbers (all replications)", "")

L <- c(L, "## rep_a: median ATT estimate, pooled over conditions and mu_C2", "", "| d1 | rho | method | replications | median | 2.5% | 97.5% |", "| --- | --- | --- | --- | --- | --- | --- |")
for (g in c("d1 = 0", "d1 > 0")) for (rh in c(1, .9, .8, .7)) for (m in c("W", "kelley")) {
  j <- which(k$d1grp == g & k$rho == rh & k$method == m); if (!length(j)) next
  x <- as.vector(e$est[, j]); q <- quantile(x, c(.5, .025, .975))
  L <- c(L, sprintf("| %s | %s | %s | %d | %s | %s | %s |", g, rh, if (rh == 1) "true X" else m, length(x), r3(q[1]), r3(q[2]), r3(q[3])))
}

L <- c(L, "", "## rep_e: paired difference D = W estimate - Kelley estimate (same draws)", "", "| d1 | mu_C2 | rho | pairs | median D | mean D | 2.5% | 97.5% |", "| --- | --- | --- | --- | --- | --- | --- | --- |")
for (g in c("d1 = 0", "d1 > 0")) for (mu in c("T", "C1")) for (rh in c(.9, .8, .7)) {
  jw <- which(k$d1grp == g & k$mu_C2 == mu & k$rho == rh & k$method == "W")
  jk <- match(paste(k$base_id[jw], rh, mu, "kelley"), paste(k$base_id, k$rho, k$mu_C2, k$method))
  D <- as.vector(e$est[, jw] - e$est[, jk]); q <- quantile(D, c(.5, .025, .975))
  L <- c(L, sprintf("| %s | %s | %s | %d | %s | %s | %s | %s |", g, mu, rh, length(D), r3(q[1]), r3(mean(D)), r3(q[2]), r3(q[3])))
}

L <- c(L, "", "## rep_f: true-X gap per C1 pair, pooled over mu_C2 and d1", "", "| B | rho | method | mean | 2.5% | 97.5% |", "| --- | --- | --- | --- | --- | --- |")
for (B in sort(unique(k$B))) for (rh in c(1, .9, .8, .7)) for (m in c("W", "kelley")) {
  j <- which(k$B == B & k$rho == rh & k$method == m); if (!length(j)) next
  x <- as.vector(e$gap[, j]); x <- x[!is.na(x)]; q <- quantile(x, c(.025, .975))
  L <- c(L, sprintf("| %s | %s | %s | %s | %s | %s |", B, rh, if (rh == 1) "true X" else m, r3(mean(x)), r3(q[1]), r3(q[2])))
}
writeLines(L, file.path(out, "figure_numbers.md"))
cat("done\n")
