# me_summarize.R -- performance indices for the measurement-error study (R/sr08_me.R).
# Author: Qiu Wang. License: MIT. Modelled on the GLW2022 replication's R/summarize.R.
# Run from the repository root after `Rscript R/sr08_me.R full`:
#   Rscript R/me_summarize.R [settings_dir or results_<stage>.rds]   (default results/me/results_full.rds)
# Writes, in results/me/:
#   me_summary.csv        per method x rho x B x s2t x d1 x mu_C2 (pooled over Nt, ratio, a)
#   me_summary_short.csv  per method x rho x B x d1 x mu_C2 (also pooled over s2t)
#
# tau = 0, so the ATT estimate q is its own error. Per cell, pooling the settings in it
# (each 500 replications):
#   bias      mean of q (signed);  abs_bias = |bias|
#   abs_bias_set  mean over the cell's settings of |setting bias|. A cell pools a = -1 ... 1,
#             and with W the bias changes sign with a, so abs_bias (|mean|) understates it;
#             compare methods on abs_bias_set
#   sd        pooled within-setting SD of q, sqrt(mean of per-setting variances), so the
#             spread of the setting means is not counted as sampling variability
#   mse       mean of q^2 (includes that spread)
#   coverage  % of replications whose 95% MI interval (Rubin's T, t reference) covers 0
#   ci_width  mean width of that interval
#   smd_c1, smd_c2t  true-X SMD in C1 pairs and C2:T twins (mean gap / pre-match pooled SD of X)
#   xgap_c1, xgap_c2t  the same gaps in X units; theory_c1, theory_c2t: (1 - rho)(mu_T - mu_g)
#                      for "W", 0 for "kelley"
#   pct_isb   mean over settings of % ISB reduction (as in SR08); isb = mean ISB after
#   bias_c1, bias_c2  the C1-pair and C2-twin parts of bias (they add up to bias)
#   pct_c1    share of treated units with a C1 match;  n_reps, n_settings
# rho = 1 rows (W = X) are shared by both methods and both mu_C2 levels, so they are
# copied to each combination.

me_settings <- function(dir = file.path("results", "me", "results_full.rds")) {
  if (grepl("\\.rds$", dir)) res <- readRDS(dir) else {   # results_<stage>.rds: the same rows, faster
    f <- list.files(dir, pattern = "^setting_[0-9]+\\.rds$", full.names = TRUE)
    if (!length(f)) stop("me_settings: no setting files in ", dir)
    # v3 checkpoints are one-row data frames; v4 are list(summary, reps)
    res <- do.call(rbind, lapply(f, function(x) { x <- readRDS(x); if (is.data.frame(x)) x else x$summary }))
  }
  if (!"n_reps" %in% names(res)) stop(dir, " holds pre-v3 settings (no SD/coverage); rerun R/sr08_me.R")
  r1 <- res[res$rho == 1, ]
  rbind(res[res$rho < 1, ],
        do.call(rbind, lapply(list(c("T", "W"), c("T", "kelley"), c("C1", "W"), c("C1", "kelley")),
                              function(v) transform(r1, mu_C2 = v[1], method = v[2]))))
}

me_cells <- function(res, by) {
  key <- interaction(res[by], drop = TRUE, lex.order = TRUE)
  out <- do.call(rbind, lapply(split(res, key), function(e) {
    mu2 <- if (e$mu_C2[1] == "T") e$B[1] / 2 else -e$B[1] / 2
    w <- e$method[1] == "W"
    data.frame(e[1, by, drop = FALSE],
               n_settings = nrow(e), n_reps = sum(e$n_reps),
               bias = mean(e$bias), abs_bias = abs(mean(e$bias)), abs_bias_set = mean(abs(e$bias)),
               sd = sqrt(mean(e$sd_q^2)), mse = mean(e$mse),
               coverage = mean(e$coverage), ci_width = mean(e$ci_width),
               smd_c1 = mean(e$smd_c1, na.rm = TRUE), smd_c2t = mean(e$smd_c2t, na.rm = TRUE),
               xgap_c1 = mean(e$xgap_c1, na.rm = TRUE), xgap_c2t = mean(e$xgap_c2t, na.rm = TRUE),
               theory_c1  = if (w) mean((1 - e$rho) * e$B) else 0,
               theory_c2t = if (w) mean((1 - e$rho) * (e$B / 2 - mu2)) else 0,
               pct_isb = mean(e$pct_red), isb = mean(e$mean_isb),
               bias_c1 = mean(e$bias_c1), bias_c2 = mean(e$bias_c2),
               pct_c1 = mean(e$pct_c1), row.names = NULL)
  }))
  o <- do.call(order, c(lapply(by, function(v) if (v == "rho") -out[[v]] else out[[v]])))
  out <- out[o, ]; rownames(out) <- NULL; out
}

md_tab <- function(d) c(paste("|", paste(names(d), collapse = " | "), "|"),
                        paste("|", paste(rep("---", ncol(d)), collapse = " | "), "|"),
                        apply(d, 1, function(r) paste("|", paste(trimws(r), collapse = " | "), "|")))

# Markdown section with the indices and the d1 split (appended to docs/me_results.md).
me_indices_md <- function(res, ov, file, fig_dir = "figures") {
  f <- function(x, k) formatC(x, format = "f", digits = k)
  tab <- function(o) data.frame(d1 = o$d1_grp, mu_C2 = o$mu_C2, rho = f(o$rho, 1), method = o$method,
    bias = f(o$bias, 4), `mean abs bias` = f(o$abs_bias_set, 4), SD = f(o$sd, 3), RMSE = f(sqrt(o$mse), 3),
    coverage = f(o$coverage, 1), `CI width` = f(o$ci_width, 3), `SMD C1` = f(o$smd_c1, 3),
    `SMD C2:T` = f(o$smd_c2t, 3), `% ISB red.` = f(o$pct_isb, 1), n_reps = o$n_reps, check.names = FALSE)
  o <- ov[ov$rho < 1 | (ov$mu_C2 == "T" & ov$method == "W"), ]
  o <- o[order(o$d1_grp, o$mu_C2, -o$rho, o$method), ]
  # verdict at the lowest rho, d1 = 0, from the settings (not the pooled cells)
  rl <- min(res$rho); z <- res[res$rho == rl & res$d1 == 0, ]
  key <- c("base_id", "mu_C2"); w <- z[z$method == "W", ]; k <- z[z$method == "kelley", ]
  p <- merge(w, k, by = key, suffixes = c(".w", ".k"))
  n0 <- sum(p$a.w == 0); p <- p[p$a.w != 0, ]      # a = 0: Y does not depend on X, both methods exact (ties)
  pc <- function(x) sprintf("%.0f%%", 100 * mean(x))
  verdict <- sprintf(paste0("At rho = %.1f and d1 = 0 (no extrapolation bias), over %d paired settings with a != 0 (the %d with a = 0 are ties: ",
    "Y does not depend on X, so both methods are exact): Kelley has the smaller |bias| in %s, "),
    rl, nrow(p), n0, pc(abs(p$bias.k) < abs(p$bias.w)))
  verdict <- paste0(verdict, sprintf(paste0(
    "the smaller RMSE in %s, and coverage closer to 95%% in %s. Mean |bias| %.3f (Kelley) vs %.3f (W); RMSE %.3f vs %.3f; coverage %.1f%% vs %.1f%%."),
    pc(p$mse.k < p$mse.w),
    pc(abs(p$coverage.k - 95) < abs(p$coverage.w - 95)), mean(abs(p$bias.k)), mean(abs(p$bias.w)),
    mean(sqrt(p$mse.k)), mean(sqrt(p$mse.w)), mean(p$coverage.k), mean(p$coverage.w)))
  lose <- p[p$mse.k > p$mse.w, ]
  if (nrow(lose)) verdict <- paste0(verdict, sprintf(
    " Kelley's RMSE is larger in %d settings, with s2t in {%s} and B in {%s}: small initial bias, where W's measurement-error bias is small and Kelley's extra variance (fewer C1 matches) and nonlinearity bias weigh more.",
    nrow(lose), paste(sort(unique(lose$s2t.w)), collapse = ", "), paste(sort(unique(lose$B.w)), collapse = ", ")))
  s2 <-me_cells(z, c("s2t", "method", "mu_C2"))
  s2 <- data.frame(s2t = s2$s2t, method = s2$method, mu_C2 = s2$mu_C2, bias = f(s2$bias, 4),
                   `mean abs bias` = f(s2$abs_bias_set, 4), RMSE = f(sqrt(s2$mse), 3), coverage = f(s2$coverage, 1),
                   check.names = FALSE)
  mt <- me_cells(res, c("method", "rho")); mt <- mt[!(mt$rho == 1 & mt$method == "kelley"), ]
  mt <- data.frame(rho = f(mt$rho, 1), method = ifelse(mt$rho == 1, "(W = X)", mt$method), bias = f(mt$bias, 4),
    `mean abs bias` = f(mt$abs_bias_set, 4), SD = f(mt$sd, 3), MSE = f(mt$mse, 4), coverage = f(mt$coverage, 1),
    `CI width` = f(mt$ci_width, 3), `SMD C1` = f(mt$smd_c1, 3), `SMD C2:T` = f(mt$smd_c2t, 3),
    `% ISB red.` = f(mt$pct_isb, 1), check.names = FALSE)
  mt <- mt[order(match(mt$method, c("(W = X)", "W", "kelley")), -as.numeric(mt$rho)), ]
  L <-c("## Performance indices (R/me_summarize.R, R/me_plots.R)", "",
    "Per cell, pooling the settings in it (500 replications each); tau = 0. Bias is the mean estimate; mean abs bias is the mean over settings of |setting bias| (|mean| would let W's bias, which changes sign with a, cancel); SD is the pooled within-setting SD; MSE = mean of q^2; RMSE = sqrt(MSE); coverage and CI width are for the 95% MI interval (Rubin's T, Rubin's df); SMD is the true-X gap over the pre-match pooled SD of X. Full tables: results/me/me_summary.csv (method x rho x B x s2t x d1 x mu_C2) and me_summary_short.csv (pooled over s2t).", "",
    "### Main table: by rho and method (all other factors pooled)", "", md_tab(mt), "",
    "### d1 = 0 vs d1 > 0: does Kelley beat W without extrapolation bias?", "",
    verdict, "",
    "Kelley is not unbiased at d1 = 0: its remaining bias comes from settings with a nonlinear outcome (a != 0) and unequal variances (s2t != 1). The Kelley score balances E[X], but X | K has variance v_g (1 - rho), which differs between T and C1 when s2t != 1, so E[f(X) | K] differs when f is curved. At s2t = 1 Kelley is close to unbiased with near-nominal coverage:", "",
    md_tab(s2), "",
    "With d1 > 0 the d model extrapolates (d imputed too low), giving about -0.21 bias at every rho; W's measurement-error bias has the opposite sign and partly cancels it, so W looks better there for the wrong reason.", "",
    "### Indices by d1, mu_C2, method and rho", "", md_tab(tab(o)), "",
    "### Figures", "",
    sprintf("![signed bias vs rho](%s/me_fig_a_bias.png)", fig_dir), "",
    "(a) Signed ATT bias vs reliability; W red, Kelley blue; mu_C2 = T solid, C1 dashed.", "",
    sprintf("![true-X gap vs rho](%s/me_fig_b_gap.png)", fig_dir), "",
    "(b) True-X gap in C1 pairs vs reliability, by B; dashed: theory (1 - rho) B for W.", "",
    sprintf("![coverage vs rho](%s/me_fig_c_coverage.png)", fig_dir), "",
    "(c) Coverage of the 95% MI interval; dashed line at 95%.", "",
    sprintf("![bias split](%s/me_fig_d_split.png)", fig_dir), "",
    "(d) Bias split: C1 pairs (light) and C2 twins (dark), total as a diamond.", "")
  writeLines(L, file); invisible(file)
}

me_summarize <- function(dir = file.path("results", "me", "results_full.rds"), out_dir = file.path("results", "me")) {
  res <- me_settings(dir)
  full  <- me_cells(res, c("method", "rho", "B", "s2t", "d1", "mu_C2"))
  short <- me_cells(res, c("method", "rho", "B", "d1", "mu_C2"))
  write.csv(full,  file.path(out_dir, "me_summary.csv"), row.names = FALSE)
  write.csv(short, file.path(out_dir, "me_summary_short.csv"), row.names = FALSE)
  res$d1_grp <- ifelse(res$d1 == 0, "d1 = 0", "d1 > 0")
  ov <- me_cells(res, c("d1_grp", "mu_C2", "method", "rho"))
  me_indices_md(res, ov, file.path(out_dir, "me_indices.md"))
  cat(sprintf("%d settings (%d rows with rho = 1 shared); %d cells in me_summary.csv, %d in me_summary_short.csv\n",
              length(unique(res$id)), sum(res$rho == 1), nrow(full), nrow(short)))
  print(format(ov[, c("d1_grp", "mu_C2", "method", "rho", "bias", "abs_bias_set", "sd", "mse", "coverage", "ci_width",
                      "smd_c1", "smd_c2t", "pct_isb")], digits = 3), row.names = FALSE)
  flush(stdout())
  invisible(list(full = full, short = short, d1 = ov))
}

if (sys.nframe() == 0) {
  a <- commandArgs(trailingOnly = TRUE)
  me_summarize(if (length(a)) a[1] else file.path("results", "me", "results_full.rds"))
}
