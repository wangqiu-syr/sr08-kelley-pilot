# Performance measures with Monte Carlo SEs for the measurement-error pilots (Morris, White & Crowther, 2019).
# Reads the per-replication checkpoints (results/me/settings_v4/, read-only) and writes, into docs/:
#   pilot_measures_settings.csv  one row per condition (23,400), each measure with its MCSE
#   pilot_measures_cells.csv     cell summaries (means over conditions; MCSE = sqrt(sum MCSE_s^2) / S)
#   pilot_measures.md            the tables used in the report, and sessionInfo()
# No random numbers are drawn. Run from the repository root after R/sr08_me.R full:
#   Rscript R/pilot_measures.R [results folder, default results/me] [workers, default 6]
args <- commandArgs(TRUE)
out  <- "docs"; dir.create(out, showWarnings = FALSE)
src  <- if (length(args) >= 1) args[1] else file.path("results", "me")
nw   <- if (length(args) >= 2) as.integer(args[2]) else 6L
library(parallel)

one <- function(f) {
  s <- readRDS(f); m <- s$summary; r <- s$reps; n <- nrow(r)
  q <- r$est; Tv <- r$T; cov <- as.numeric(r$lo <= 0 & r$hi >= 0)
  b <- mean(q); es <- sd(q); mse <- mean(q^2); rm <- sqrt(mse)
  mod <- sqrt(mean(Tv)); p <- mean(cov)
  mc_mse <- sqrt(sum((q^2 - mse)^2) / (n * (n - 1)))
  mc_mod <- sqrt(var(Tv) / (4 * n * mean(Tv)))
  sb <- b / es
  g <- function(x) { x <- x[!is.na(x)]; c(mean(x), if (length(x) > 1) sd(x) / sqrt(length(x)) else NA, length(x)) }
  g1 <- g(r$xgap_c1); g2 <- g(r$xgap_c2t); g3 <- g(r$xgap_c1c2)
  data.frame(m[c("id", "base_id", "rho", "mu_C2", "method", "d1", "Nt", "ratio", "B", "s2t", "a")], n = n,
    bias = b, mc_bias = es / sqrt(n),
    sbias = 100 * abs(sb), mc_sbias = 100 * sqrt(1 / n + sb^2 / (2 * (n - 1))),   # |standardized bias|, %
    rmse = rm, mc_rmse = mc_mse / (2 * rm),
    empse = es, mc_empse = es / sqrt(2 * (n - 1)),
    modse = mod, mc_modse = mc_mod,
    ratio_se = mod / es, mc_ratio_se = (mod / es) * sqrt((mc_mod / mod)^2 + 1 / (2 * (n - 1))),
    cover = 100 * p, mc_cover = 100 * sqrt(p * (1 - p) / n),
    ciw = mean(r$hi - r$lo),
    gap_c1 = g1[1], mc_gap_c1 = g1[2], gap_c2t = g2[1], mc_gap_c2t = g2[2], n_c2t = g2[3],
    gap_c1c2 = g3[1], mc_gap_c1c2 = g3[2],
    pct_red = m$pct_red, stringsAsFactors = FALSE)
}

sfile <- file.path(out, "pilot_measures_settings.csv")
if ("reuse" %in% args && file.exists(sfile)) {          # Rscript pilot_measures.R <src> <workers> reuse
  S <- read.csv(sfile, stringsAsFactors = FALSE)
  S$sbias <- 100 * abs(S$bias / S$empse)                 # the saved file may hold the signed version
  write.csv(S, sfile, row.names = FALSE)
} else {
  files <- list.files(file.path(src, "settings_v4"), "^setting_\\d+\\.rds$", full.names = TRUE)
  stopifnot(length(files) == 23400)
  cl <- makeCluster(nw); S <- do.call(rbind, parLapply(cl, files, one)); stopCluster(cl)
  S <- S[order(S$id), ]
  write.csv(S, sfile, row.names = FALSE)
}

# Cell summaries: per-condition measures averaged over the conditions in a cell.
# |bias| is the mean over conditions of |condition bias| (signed bias would cancel across a).
meas <- c("bias", "sbias", "rmse", "empse", "modse", "ratio_se", "cover", "gap_c1", "gap_c2t", "gap_c1c2")
cellsum <- function(d, by) {
  sp <- split(d, d[by], drop = TRUE)
  do.call(rbind, lapply(sp, function(x) {
    o <- x[1, by, drop = FALSE]; o$conditions <- nrow(x)
    # Conditions with EmpSE = 0 (a = 0 and delta1 = 0: Y does not depend on X, every estimate is 0 to
    # machine precision) have no defined standardized bias or SE ratio; they are left out of those two.
    ok <- x$empse > 1e-8; o$n_empse0 <- sum(!ok)
    for (v in meas) {
      keep <- if (v %in% c("sbias", "ratio_se")) ok else rep(TRUE, nrow(x))
      xv <- x[[v]][keep]; mv <- x[[paste0("mc_", v)]][keep]
      o[[v]] <- if (length(xv)) mean(xv, na.rm = TRUE) else NA
      o[[paste0("mc_", v)]] <- if (length(mv)) sqrt(sum(mv^2, na.rm = TRUE)) / sum(!is.na(mv)) else NA
    }
    o$abs_bias <- mean(abs(x$bias)); o$mc_abs_bias <- sqrt(sum(x$mc_bias^2)) / nrow(x)
    o$ciw <- mean(x$ciw); o$pct_red <- mean(x$pct_red); o
  }))
}
S$d1grp <- ifelse(S$d1 == 0, "d1 = 0", "d1 > 0")
# The rho = 1 benchmark (mu_C2 "any", method W) is listed as method "trueX" under both C2 locations.
bench <- S[S$rho == 1, ]; bench$method <- "trueX"
SB <- rbind(S[S$rho < 1, ], transform(bench, mu_C2 = "C1"), transform(bench, mu_C2 = "T"))
C_main <- cellsum(SB, c("d1grp", "mu_C2", "rho", "method"))
C_fail <- cellsum(SB[SB$d1 == 0 & SB$rho %in% c(1, .7), ], c("mu_C2", "rho", "method", "s2t", "a"))
C_s2t  <- cellsum(SB[SB$d1 == 0 & SB$rho %in% c(1, .7), ], c("mu_C2", "rho", "method", "s2t"))
C_main$table <- "main"; C_fail$table <- "s2t_by_a"; C_s2t$table <- "s2t"
fill <- function(d, cols) { for (v in setdiff(cols, names(d))) d[[v]] <- NA; d[cols] }
cols <- unique(c(names(C_main), names(C_fail), names(C_s2t)))
allc <- rbind(fill(C_main, cols), fill(C_fail, cols), fill(C_s2t, cols))
write.csv(allc, file.path(out, "pilot_measures_cells.csv"), row.names = FALSE)

# Markdown tables
f3 <- function(x, m, k = 3) ifelse(is.na(x), "", sprintf(paste0("%.", k, "f (%.", k, "f)"), x, m))
f1 <- function(x, m) sprintf("%.1f (%.1f)", x, m)
lab <- c(trueX = "true X", W = "W", kelley = "Kelley score")
tab <- function(d, keys) {
  d <- d[do.call(order, unname(as.list(d[keys]))), ]
  if (is.null(d$n_empse0)) d$n_empse0 <- as.integer(d$empse <= 1e-8)
  hdr <- c(keys, "conditions", "bias", "|bias|", "|std. bias|, %", "RMSE", "EmpSE", "ModSE", "SE ratio", "coverage, %", "CI width", "EmpSE = 0")
  body <- vapply(seq_len(nrow(d)), function(i) { x <- d[i, ]
    k <- vapply(keys, function(v) if (v == "method") lab[[x[[v]]]] else as.character(x[[v]]), "")
    paste("|", paste(c(k, x$conditions, f3(x$bias, x$mc_bias, 4), f3(x$abs_bias, x$mc_abs_bias, 4),
      f1(x$sbias, x$mc_sbias), f3(x$rmse, x$mc_rmse), f3(x$empse, x$mc_empse), f3(x$modse, x$mc_modse),
      if (x$n_empse0 == x$conditions) "undefined" else f3(x$ratio_se, x$mc_ratio_se, 2),
      f1(x$cover, x$mc_cover), sprintf("%.3f", x$ciw), x$n_empse0), collapse = " | "), "|") }, "")
  c(paste("|", paste(hdr, collapse = " | "), "|"), paste("|", paste(rep("---", length(hdr)), collapse = " | "), "|"), body)
}
gtab <- function(d) {
  d <- d[d$d1grp == "d1 = 0", ]; d <- d[order(d$mu_C2, d$method, -d$rho), ]
  hdr <- c("mu_C2", "method", "rho", "C1 pairs", "C2:T matches", "C1:C2 matches")
  c(paste("|", paste(hdr, collapse = " | "), "|"), paste("|", paste(rep("---", 6), collapse = " | "), "|"),
    vapply(seq_len(nrow(d)), function(i) { x <- d[i, ]
      paste("|", paste(c(x$mu_C2, lab[[x$method]], x$rho, f3(x$gap_c1, x$mc_gap_c1), f3(x$gap_c2t, x$mc_gap_c2t),
        f3(x$gap_c1c2, x$mc_gap_c1c2)), collapse = " | "), "|") }, ""))
}
zip <- S[S$Nt == 100 & S$ratio == 2 & S$B == 1 & S$s2t == 1.5 & S$a == .5 & S$d1 == 0 & S$mu_C2 %in% c("C1", "any") & S$rho %in% c(1, .7), ]
md <- c("# Pilot performance measures (computed from the run v4 per-replication checkpoints)", "",
  sprintf("Written %s by pilot_measures.R from %d conditions x 500 replications. Each entry: estimate (Monte Carlo SE).", format(Sys.time(), "%Y-%m-%d %H:%M"), nrow(S)),
  "Cell entries are means over the conditions in the cell; the MCSE of a cell mean is sqrt(sum of squared condition MCSEs) / number of conditions.",
  "|bias| is the mean over conditions of |condition bias|. |Std. bias| = 100 x |bias| / EmpSE per condition. ModSE = sqrt(mean Rubin T). SE ratio = ModSE / EmpSE.",
  "RMSE and EmpSE are per-condition values averaged over conditions (me_results.md pools them as root mean squares, so its values are larger).",
  "'EmpSE = 0': conditions with a = 0 and delta1 = 0, where Y does not depend on X and every estimate is 0; they are left out of |std. bias| and the SE ratio.",
  "All other outcome columns include them (Stuart and Rubin's convention), so at delta1 = 0 the cells average 300 conditions. The report's Table 3, Figures 2-4 and Section 4.6 leave them out at delta1 = 0 (240 conditions), so its delta1 = 0 bias, |bias|, RMSE and coverage differ from Tables A, C and D. The true-X gaps (Table B) do not depend on the outcome.",
  "Coverage: 95% Rubin's-rules interval qbar +/- t(df) sqrt(T). Truth = 0 in every condition.", "",
  "## Table A. By delta1 group, C2 location, reliability and method", "", tab(C_main, c("d1grp", "mu_C2", "rho", "method")), "",
  "## Table B. True-X gaps by leg, delta1 = 0 (mean per pair (MCSE))", "", gtab(C_main), "",
  "## Table C. delta1 = 0, rho = .7 and true X, by sigma2_T", "", tab(C_s2t, c("mu_C2", "s2t", "rho", "method")), "",
  "## Table D. delta1 = 0, rho = .7 and true X, by sigma2_T and a", "", tab(C_fail, c("mu_C2", "s2t", "a", "rho", "method")), "",
  "## Table E. The condition of Figure rep_d (Nt 100, ratio 2, B 1, sigma2_T 1.5, a .5, delta1 0, mu_C2 = C1)", "",
  tab(transform(zip, conditions = 1, abs_bias = abs(bias), mc_abs_bias = mc_bias, method = ifelse(rho == 1, "trueX", method)), c("rho", "method")), "",
  "## sessionInfo()", "", "```", capture.output(sessionInfo()), "```")
writeLines(md, file.path(out, "pilot_measures.md"), useBytes = TRUE)
cat("done:", nrow(S), "conditions\n")
