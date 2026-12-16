# sr08_me.R
# Measurement-error extension of the SR08 Appendix B simulation (#8 = the SR08 engine,
# sr08-replication v1.1.0, engines/sr08/R/sr08_appendixB.R, used unchanged).
# Author: Qiu Wang. License: MIT. Reuses #8's functions; does not change them.
#
# Design (per replication, one setting):
#   True X:   X_T ~ N(B/2, s2t),  X_C1 ~ N(-B/2, 2 - s2t)          (same draws as #8)
#   Outcome:  Y from the TRUE X, exactly as in #8 (tau = 0).
#   Observed: W = X + u, u ~ N(0, s2u_g), s2u_g = Var(X_g) (1 - rho) / rho, so the
#             reliability Var(X_g) / Var(W_g) is rho in both groups.
#   Step 1:   greedy 1:1 caliper matching of T to C1, caliper inside the loop, on a score:
#               method "W":      the observed W;
#               method "kelley": Kelley true score rho W + (1 - rho) mean(W_g), within group;
#             Caliper = 0.2 x SD of the score in T (for "W" this is 0.2 x SD(W_T); for
#             "kelley" it is the same width expressed in W units).
#   C2 pool:  infinite. The C2 population is X ~ N(mu_C2, v_C2) with reliability rho, so
#               X | W ~ N(mu_C2 + rho (W - mu_C2), v_C2 (1 - rho)),
#             with mu_C2 in {mu_T, mu_C1} (factor mu_C2 = "T" / "C1") and v_C2 the
#             variance of that group. Twins are used for matched C1 units (C1:C2, d model)
#             and for treated units without a C1 match (C2:T). A twin is an exact match
#             on the method's score:
#               method "W":      the twin has the partner's W (raw W, as in step 1);
#               method "kelley": the twin's own Kelley score mu_C2 + rho (W_C2 - mu_C2)
#                                equals the partner's Kelley score K_p, i.e.
#                                W_C2 = mu_C2 + (K_p - mu_C2) / rho, so E[X_twin] = K_p.
#   d model:  lm(Y ~ score + D) with an intercept, on the C1 units and their C2 twins,
#             where score is the matching score (W for "W", so this is #8's model on
#             (Y, W, D); the Kelley score for "kelley", on which C1 unit and twin agree
#             exactly); then MI (J = 50) and Rubin's rules exactly as #8 baseline.
# Expected true-X gaps when matching on W: E[X | W, T] - E[X | W, g] = (1 - rho)(mu_T - mu_g):
#   C1 pairs (1 - rho)(mu_T - mu_C1) = (1 - rho) B; C2:T twins (1 - rho)(mu_T - mu_C2);
#   C1:C2 twins (1 - rho)(mu_C1 - mu_C2). Matching on Kelley scores targets 0 for all three.
# Output also splits the signed ATT bias (tau = 0, so the estimate is the bias) into the
#   C1-pair part and the C2-twin part (they add up to the total), and reports the error of
#   the imputed d for the C2:T twins.
# Per setting (v3) it also keeps SD and MSE of the estimate over replications, coverage and
#   mean width of the 95% MI interval (Rubin's T, t reference with Rubin's df), and the
#   true-X SMD (mean gap / pre-match pooled SD of X in T and C1) for C1 pairs and C2:T twins.
#   R/me_summarize.R and R/me_plots.R turn these into tables and figures.
# v4 also saves the per-replication table: id, base_id, rep, rho, mu_C2, method, est (the
#   ATT estimate), T (Rubin's total variance), df (Rubin's df; Inf when the between-
#   imputation variance is 0), lo/hi (95% CI), ubar, bm, true-X gaps and SMDs (C1 pairs,
#   C2:T twins, C1:C2 twins), bias_c1, bias_c2, d_err, pct_c1 (C1 match share), iisb.
#   Settings sharing a base_id share all draws, so W and Kelley pair on (base_id, rep).
#
# Random numbers: X draws and the per-setting imputation stream are #8's (sr08_rng), keyed
# by the matching #8 setting, so rho = 1 reproduces #8 baseline exactly and all rho levels
# share common random numbers. ME and twin draws come from a separate seed (seed + 1).
#
# Grid: the 1,800 Appendix B settings x rho {1,.9,.8,.7} x mu_C2 {T,C1} x method {W,kelley}.
#   At rho = 1, W = X, so mu_C2 and method do not matter: one row (mu_C2 = "any",
#   method = "W"). 1,800 x (1 + 3 x 4) = 23,400 settings, each with a fixed ID, so stages
#   nest and share checkpoints:
#     stage1: Nt = 100, ratio = 2, d1 = 1, a = 0.5       ->    195 settings
#     stage2: Nt = 100, ratio = 2                         ->  5,850 settings
#     full:   everything                                  -> 23,400 settings
# Usage (repo root): Rscript R/sr08_me.R [stage1|stage2|full]
#   -> results/me/settings_v4/setting_XXXXX.rds (list: summary = one row, reps = one row
#      per replication), results/me/progress.log,
#      results/me/results_<stage>.rds, results/me/me_results.md

ENGINE <- file.path("engines", "sr08", "R", "sr08_appendixB.R")   # sr08-replication v1.1.0, unchanged
if (!exists("sr08_rep")) source(ENGINE)

me_grid <- function() {
  b <- sr08_grid(); b$base_id <- seq_len(nrow(b))
  me <- expand.grid(method = c("W", "kelley"), mu_C2 = c("T", "C1"), rho = c(1, .9, .8, .7),
                    stringsAsFactors = FALSE)[, c("rho", "mu_C2", "method")]
  me <- me[me$rho < 1 | (me$mu_C2 == "T" & me$method == "W"), ]
  me$mu_C2[me$rho == 1] <- "any"
  g <- b[rep(seq_len(nrow(b)), each = nrow(me)), ]
  g <- cbind(g, me[rep(seq_len(nrow(me)), times = nrow(b)), ])
  rownames(g) <- NULL; g
}

me_stage_ids <- function(stage, g = me_grid()) switch(stage,
  stage1 = which(g$Nt == 100 & g$ratio == 2 & g$d1 == 1 & g$a == 0.5),
  stage2 = which(g$Nt == 100 & g$ratio == 2),
  full   = seq_len(nrow(g)),
  stop("stage: ", stage))

me_rng <- function(seed = 2008, reps = 500) {
  r <- sr08_rng(seed, reps)                      # #8's X draws and imputation streams
  set.seed(seed + 1)                             # L'Ecuyer-CMRG (set by sr08_rng)
  n <- dim(r$zt); m <- dim(r$zc)
  r$ut <- matrix(rnorm(prod(n)), n[1]); r$uc <- matrix(rnorm(prod(m)), m[1])   # u
  r$et <- matrix(rnorm(prod(n)), n[1]); r$ec <- matrix(rnorm(prod(m)), m[1])   # twin X | W
  r
}

# One replication. xt, xc: true X; ut, uc: N(0,1) for u; et, ec: N(0,1) for twin X | W.
me_rep <- function(xt, xc, ut, uc, et, ec, s, J = 50, caliper_sd = 0.2, a0 = "stuart") {
  my  <- function(x, D) mu_y(x, s$a, s$d0, s$d1, D = D, a0 = a0)
  rho <- s$rho; vt <- s$s2t; vc <- 2 - s$s2t
  yt  <- my(xt, 0); yc1 <- my(xc, 0)                       # Y from the true X
  iisb <- if (s$a == 0 && a0 == "stuart") (mean(xt) - mean(xc))^2 else (mean(yt) - mean(yc1))^2
  if (rho == 1) { wt <- xt; wc <- xc } else {
    wt <- xt + sqrt(vt * (1 - rho) / rho) * ut
    wc <- xc + sqrt(vc * (1 - rho) / rho) * uc
  }
  sc <- switch(s$method,
    W      = list(t = wt, c = wc),
    kelley = list(t = rho * wt + (1 - rho) * mean(wt), c = rho * wc + (1 - rho) * mean(wc)),
    stop("method: ", s$method))
  m <- greedy_caliper(sc$t, sc$c, caliper_sd * sd(sc$t))  # Step 1: C1:T, caliper inside loop
  has1 <- !is.na(m); kc <- m[has1]

  mu2 <- switch(s$mu_C2, T = s$B / 2, C1 = -s$B / 2, any = 0)
  v2  <- switch(s$mu_C2, T = vt, C1 = vc, any = 0)
  twin_x <- function(w, e) if (rho == 1) w else mu2 + rho * (w - mu2) + sqrt(v2 * (1 - rho)) * e
  # the twin's W: same W ("W"), or the W whose C2 Kelley score equals the partner's score
  twin_w <- function(w_p, k_p) if (s$method == "kelley" && rho < 1) mu2 + (k_p - mu2) / rho else w_p
  w2c <- twin_w(wc[kc], sc$c[kc]); w2t <- twin_w(wt[!has1], sc$t[!has1])
  x2c <- twin_x(w2c, ec[kc])                               # C2 twins of matched C1 units
  x2t <- twin_x(w2t, et[!has1])                            # C2 twins of unmatched T

  s12 <- c(sc$c[kc], sc$c[kc]); D12 <- rep(0:1, each = length(kc))   # Step 2: C1:C2
  y12 <- c(yc1[kc], my(x2c, 1))
  y2t <- my(x2t, 1)                                        # Step 3: C2:T
  fit <- lm(y12 ~ s12 + D12)                               # Step 4: d model on (Y, score, D)
  k <- length(coef(fit)); n12 <- length(y12)
  s2hat <- sum(resid(fit)^2) / (n12 - k)
  dhat <- coef(fit)[["D12"]]; vD <- summary(fit)$cov.unscaled["D12", "D12"]

  Q <- U <- dd <- numeric(J); yt_ord <- c(yt[has1], yt[!has1])
  for (j in seq_len(J)) {                                  # Steps 5-7, as #8
    sig2 <- if (length(kc) > 0 && n12 > k) (n12 - k) * s2hat / rchisq(1, n12 - k) else 0
    d <- rnorm(1, dhat, sqrt(vD * sig2)); dd[j] <- d
    y0 <- c(yc1[kc], y2t - d)
    Q[j] <- mean(yt_ord) - mean(y0)
    U[j] <- var(yt_ord - y0) / length(yt_ord)
  }
  qbar <- mean(Q); Nt <- length(xt)
  # Rubin's rules: T = Ubar + (1 + 1/J) Bm, df (J - 1)(1 + Ubar / ((1 + 1/J) Bm))^2
  ubar <- mean(U); bm <- var(Q); tvar <- ubar + (1 + 1 / J) * bm
  df <- if (bm > 0) (J - 1) * (1 + ubar / ((1 + 1 / J) * bm))^2 else Inf
  half <- qt(0.975, df) * sqrt(tvar)
  sdx <- sqrt((var(xt) + var(xc)) / 2)                     # pre-match pooled SD of true X (T, C1)
  c(iisb = iisb, isb = qbar^2, q = qbar, pct_c1 = mean(has1),
    ubar = ubar, bm = bm, tvar = tvar, df = df, lo = qbar - half, hi = qbar + half,
    cover = as.numeric(abs(qbar) <= half), ci_width = 2 * half,       # 95% MI interval covers tau = 0
    smd_c1  = if (length(kc)) mean(xt[has1] - xc[kc]) / sdx else NA_real_,   # true-X SMD, C1 pairs
    smd_c2t = if (any(!has1)) mean(xt[!has1] - x2t) / sdx else NA_real_,     # true-X SMD, C2:T twins
    xgap_init = mean(xt) - mean(xc),                                    # true-X, before
    xgap      = mean(xt) - mean(c(xc[kc], x2t)),                        # true-X, after
    xgap_c1   = if (length(kc)) mean(xt[has1] - xc[kc]) else NA_real_,  # per C1 pair
    xgap_c2t  = if (any(!has1)) mean(xt[!has1] - x2t) else NA_real_,    # per C2:T twin
    xgap_c1c2 = if (length(kc)) mean(xc[kc] - x2c) else NA_real_,       # per C1:C2 twin (d model)
    # signed ATT bias split; bias_c1 + bias_c2 = q (1:1 control group, tau = 0)
    bias_c1   = sum(yt[has1] - yc1[kc]) / Nt,
    bias_c2   = sum(yt[!has1] - y2t) / Nt + mean(dd) * sum(!has1) / Nt,
    # error of the imputed d for C2:T twins: mean draw minus true d0 + d1 X at the twins
    d_err     = if (any(!has1)) mean(dd) - mean(s$d0 + s$d1 * x2t) else NA_real_)
}

me_setting <- function(id, rng, grid = me_grid(), J = 50) {
  s <- grid[id, ]; b <- s$base_id
  assign(".Random.seed", rng$seeds[[b]], envir = globalenv())        # #8's stream for base_id
  Nc <- s$Nt * s$ratio; t0 <- proc.time()[["elapsed"]]
  it <- seq_len(s$Nt); ic <- seq_len(Nc)
  r <- sapply(seq_len(rng$reps), function(k)
    me_rep(xt = s$B / 2 + sqrt(s$s2t) * rng$zt[it, k], xc = -s$B / 2 + sqrt(2 - s$s2t) * rng$zc[ic, k],
           ut = rng$ut[it, k], uc = rng$uc[ic, k], et = rng$et[it, k], ec = rng$ec[ic, k], s = s, J = J))
  # v4: the per-replication table. W and Kelley (and every rho, mu_C2) settings with the
  # same base_id use the same X, u, twin and imputation draws for the same rep, so rows
  # pair on (base_id, rep).
  reps <- data.frame(id = id, base_id = b, rep = seq_len(ncol(r)), rho = s$rho, mu_C2 = s$mu_C2,
                     method = s$method, est = r["q", ], t(r[c("tvar", "df", "lo", "hi", "ubar", "bm",
                     "xgap_c1", "xgap_c2t", "xgap_c1c2", "smd_c1", "smd_c2t", "bias_c1", "bias_c2", "d_err",
                     "pct_c1", "iisb", "xgap_init", "xgap"), ]), row.names = NULL)
  names(reps)[names(reps) == "tvar"] <- "T"
  summary <- data.frame(id = id, s, mean_iisb = mean(r["iisb", ]), mean_isb = mean(r["isb", ]),
             pct_red = 100 * (1 - mean(r["isb", ]) / mean(r["iisb", ])), pct_c1 = mean(r["pct_c1", ]),
             bias = mean(r["q", ]), bias_c1 = mean(r["bias_c1", ]), bias_c2 = mean(r["bias_c2", ]),
             d_err = mean(r["d_err", ], na.rm = TRUE),
             xgap_init = mean(r["xgap_init", ]), xgap = mean(r["xgap", ]),
             xgap_c1 = mean(r["xgap_c1", ], na.rm = TRUE), xgap_c2t = mean(r["xgap_c2t", ], na.rm = TRUE),
             xgap_c1c2 = mean(r["xgap_c1c2", ], na.rm = TRUE),
             # v3: per-setting summaries over replications, for R/me_summarize.R
             n_reps = ncol(r), sd_q = sd(r["q", ]), mse = mean(r["q", ]^2),
             coverage = 100 * mean(r["cover", ]), ci_width = mean(r["ci_width", ]),
             smd_c1 = mean(r["smd_c1", ], na.rm = TRUE), smd_c2t = mean(r["smd_c2t", ], na.rm = TRUE),
             n_c2t = sum(!is.na(r["smd_c2t", ])),
             se_model = mean(sqrt(r["tvar", ])),               # v4: mean model SE, sqrt(Rubin's T)
             sec = proc.time()[["elapsed"]] - t0, row.names = NULL)
  list(summary = summary, reps = reps)
}

# A checkpoint is a one-row data frame (v2, v3) or list(summary, reps) (v4).
me_read_ck <- function(f) { x <- readRDS(f); if (is.data.frame(x)) x else x$summary }

me_ck <- function(out_dir, id) file.path(out_dir, sprintf("setting_%05d.rds", id))

me_worker <- function(id) {
  res <- tryCatch(me_setting(id, rng, grid, J), error = function(e) e)
  if (inherits(res, "error")) {
    sr08_log(log_file, "setting ", sprintf("%05d", id), " ERROR: ", conditionMessage(res)); return(NULL)
  }
  f <- me_ck(out_dir, id); saveRDS(res, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f)
  sr08_log(log_file, "setting ", sprintf("%05d", id), " done in ", sprintf("%.1f", res$summary$sec), "s")
  NULL
}

# Parallel, checkpointed, resumable (one file per setting; meta.rds guards the design).
me_run_par <- function(ids, out_dir, log_file, reps = 500, J = 50, seed = 2008,
                       workers = max(1, parallel::detectCores() - 1)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  meta <- list(reps = reps, J = J, seed = seed, n_grid = nrow(me_grid()), version = 4)  # v2: Kelley twins, bias split; v3: SD, MSE, coverage, SMD; v4: per-rep table
  mf <- file.path(out_dir, "meta.rds")
  if (file.exists(mf)) { if (!identical(readRDS(mf), meta)) stop(out_dir, " holds a different design") } else saveRDS(meta, mf)
  todo <- ids[!file.exists(vapply(ids, function(i) me_ck(out_dir, i), ""))]
  sr08_log(log_file, "start: ", length(ids), " settings, ", length(ids) - length(todo), " already done, ",
           length(todo), " to run on ", workers, " workers")
  if (length(todo)) {
    rng <- me_rng(seed, reps); grid <- me_grid()
    files <- normalizePath(c(ENGINE, file.path("R", "sr08_me.R")), "/", mustWork = TRUE)
    cl <- parallel::makeCluster(min(workers, length(todo))); on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, function(f) { for (x in f) source(x); invisible(NULL) }, files)
    parallel::clusterExport(cl, c("rng", "grid", "J", "out_dir", "log_file"), envir = environment())
    # largest settings first, so the tail of the run is not one slow setting
    g <- me_grid(); todo <- todo[order(-(g$Nt * g$ratio)[todo])]
    parallel::parLapplyLB(cl, todo, me_worker, chunk.size = 1)
  }
  done <- ids[file.exists(vapply(ids, function(i) me_ck(out_dir, i), ""))]
  sr08_log(log_file, "finished: ", length(done), "/", length(ids), " settings on disk")
  do.call(rbind, lapply(done, function(i) me_read_ck(me_ck(out_dir, i))))
}

# rho = 1 rows must equal #8 baseline for the same base setting: the published results table of
# sr08-replication v1.1.0 (results/sr08/results_all.rds, element results_intercept_TRUE), copied
# unchanged into engines/sr08/results/sr08/.
me_check_rho1 <- function(res, base_file = file.path("engines", "sr08", "results", "sr08", "results_all.rds")) {
  r1 <- res[res$rho == 1, ]
  cols <- c("mean_iisb", "mean_isb", "pct_red", "pct_c1")
  pub <- readRDS(base_file)$results_intercept_TRUE
  base <- pub[match(r1$base_id, pub$id), ]
  d <- abs(as.matrix(r1[, cols]) - as.matrix(base[, cols]))
  list(n = nrow(r1), identical = isTRUE(all.equal(r1[, cols], base[, cols], check.attributes = FALSE)),
       max_abs_diff_pct_red = max(d[, "pct_red"]))
}

me_results_md <- function(res, file, stage, check) {
  rd <- function(x, k = 1) round(x, k)
  # rho = 1 rows serve both methods and both mu_C2 values
  r1 <- res[res$rho == 1, ]
  ex <- rbind(res[res$rho < 1, ],
              do.call(rbind, lapply(list(c("T", "W"), c("T", "kelley"), c("C1", "W"), c("C1", "kelley")),
                                    function(v) transform(r1, mu_C2 = v[1], method = v[2]))))
  ex$exp_gap <- (1 - ex$rho) * ex$B
  # theory for each leg: (1 - rho)(mu_T - mu_g) when matching on W; 0 for Kelley scores
  mu_c2 <- ifelse(ex$mu_C2 == "T", ex$B / 2, -ex$B / 2); w <- ex$method == "W"
  ex$th_c1   <- w * (1 - ex$rho) * ex$B
  ex$th_c2t  <- w * (1 - ex$rho) * (ex$B / 2 - mu_c2)
  ex$th_c1c2 <- w * (1 - ex$rho) * (-ex$B / 2 - mu_c2)
  t0 <- aggregate(cbind(pct_red, pct_c1, xgap_init, xgap, xgap_c1, th_c1, xgap_c2t, th_c2t, xgap_c1c2, th_c1c2,
                        bias, bias_c1, bias_c2, d_err) ~ rho + method + mu_C2, data = ex, FUN = mean)
  t0 <- t0[order(t0$mu_C2, t0$method, -t0$rho), ]
  id3 <- data.frame(mu_C2 = t0$mu_C2, method = t0$method, rho = t0$rho)
  t1 <- data.frame(id3, `true-X gap before` = rd(t0$xgap_init, 3), `after (all controls)` = rd(t0$xgap, 3),
                   `C1 pairs` = rd(t0$xgap_c1, 3), `theory` = rd(t0$th_c1, 3),
                   `C2:T twins` = rd(t0$xgap_c2t, 3), `theory ` = rd(t0$th_c2t, 3),
                   `C1:C2 twins` = rd(t0$xgap_c1c2, 3), `theory  ` = rd(t0$th_c1c2, 3), check.names = FALSE)
  t1b <- data.frame(id3, `% ISB red.` = rd(t0$pct_red), `share C1` = rd(t0$pct_c1, 3),
                    `ATT bias` = rd(t0$bias, 4), `from C1 pairs` = rd(t0$bias_c1, 4),
                    `from C2 twins` = rd(t0$bias_c2, 4), `d error at C2:T twins` = rd(t0$d_err, 4),
                    check.names = FALSE)
  # pct_red and C1-pair gap by rho x B, W vs Kelley (mu_C2 pooled; it does not affect step 1)
  t2 <- aggregate(cbind(pct_red, xgap_c1, exp_gap) ~ rho + B + method, data = ex, FUN = mean)
  wide <- function(v, k) {
    w <- reshape(t2[, c("rho", "B", "method", v)], idvar = c("rho", "B"), timevar = "method", direction = "wide")
    w <- w[order(-w$rho, w$B), ]; w[, -(1:2)] <- round(w[, -(1:2)], k); names(w) <- sub(paste0(v, "."), "", names(w)); w }
  gB <- merge(wide("xgap_c1", 3), unique(transform(t2[, c("rho", "B")], `expected (1-rho)B` = round((1 - rho) * B, 3),
                                                     check.names = FALSE)), by = c("rho", "B"))
  gB <- gB[order(-gB$rho, gB$B), ]
  # split by d1: with d1 = 0 the C1-C2 difference is constant, so the d model is exact and
  # the only bias left is from measurement error; with d1 > 0 the d model extrapolates
  ex$d1_grp <- ifelse(ex$d1 == 0, "d1 = 0", "d1 > 0")
  t3 <- aggregate(cbind(bias, bias_c1, bias_c2, pct_red) ~ d1_grp + mu_C2 + method + rho, data = ex, FUN = mean)
  t3 <- t3[order(t3$d1_grp != "d1 = 0", t3$mu_C2, -t3$rho, t3$method), ]
  t3 <- data.frame(d1 = t3$d1_grp, mu_C2 = t3$mu_C2, rho = t3$rho, method = t3$method,
                   `ATT bias` = rd(t3$bias, 4), `from C1 pairs` = rd(t3$bias_c1, 4),
                   `from C2 twins` = rd(t3$bias_c2, 4), `% ISB red.` = rd(t3$pct_red), check.names = FALSE)
  # headline at the lowest reliability
  rl <- min(ex$rho); h <- ex[ex$rho == rl, ]
  hb <- function(sel) aggregate(cbind(xgap_c1, th_c1, xgap_c2t, th_c2t, bias, pct_red) ~ mu_C2 + method, data = h[sel, ], FUN = mean)
  ha <- hb(TRUE); h0 <- hb(h$d1 == 0); hp <- hb(h$d1 > 0)
  key <- function(x) paste(x$mu_C2, x$method)
  hl <- data.frame(mu_C2 = ha$mu_C2, method = ha$method,
                   `C1-pair gap` = rd(ha$xgap_c1, 3), theory = rd(ha$th_c1, 3),
                   `C2:T twin gap` = rd(ha$xgap_c2t, 3), `theory ` = rd(ha$th_c2t, 3),
                   `ATT bias, d1 = 0` = rd(h0$bias[match(key(ha), key(h0))], 4),
                   `ATT bias, d1 > 0` = rd(hp$bias[match(key(ha), key(hp))], 4),
                   `% ISB red., d1 = 0` = rd(h0$pct_red[match(key(ha), key(h0))]),
                   `% ISB red., all` = rd(ha$pct_red), check.names = FALSE)
  hl <- hl[order(hl$mu_C2, hl$method), ]
  kw <- function(col, f) sapply(c("T", "C1"), function(m) f(hl[hl$mu_C2 == m & hl$method == "kelley", col],
                                                           hl[hl$mu_C2 == m & hl$method == "W", col]))
  verdict <- function(col, f) {
    v <- kw(col, f)
    if (all(v)) "beats W under both mu_C2 levels"
    else if (!any(v)) "does NOT beat W under either mu_C2 level"
    else sprintf("beats W only when mu_C2 = %s", paste(names(v)[v], collapse = ", "))
  }
  d0_txt <- sprintf("At d1 = 0, where the d model is exact: on |signed bias| Kelley %s; on %% ISB reduction Kelley %s.",
                    verdict("ATT bias, d1 = 0", function(k, w) abs(k) < abs(w)),
                    verdict("% ISB red., d1 = 0", function(k, w) k > w))
  nset <- nrow(res)
  L <- c("# Measurement error in X: SR08 Appendix B with an error-prone covariate", "",
         paste0("Written ", format(Sys.time(), "%Y-%m-%d %H:%M"), " by `Rscript R/sr08_me.R ", stage, "` from ",
                nset, " settings (", switch(stage, stage1 = "Nt = 100, ratio = 2, d1 = 1, a = 0.5",
                                            stage2 = "Nt = 100, ratio = 2; all d1, a, B, s2t", full = "full grid"),
                "). 500 replications, 50 imputations, seed 2008 (ME draws seed 2009)."), "",
         "## Design", "",
         "- Y is generated from the true X. Matching and the d model use the observed W = X + u, with the error variance set per group so the reliability is rho in T, C1 and C2.",
         "- **W**: match T to C1 on W (caliper 0.2 x SD(W_T), inside the greedy loop). A C2 twin has the same W as its partner.",
         "- **kelley**: match T to C1 on the within-group Kelley score K = rho W + (1 - rho) mean(W_g) (caliper 0.2 x SD(K_T), the same width in W units). A C2 twin has the W whose C2 Kelley score mu_C2 + rho (W_C2 - mu_C2) equals its partner's K, so its expected true X equals the partner's.",
         "- A twin's true X is drawn from X | W in the C2 population centred at mu_C2 (mu_T or mu_C1). The d model is lm(Y ~ score + D) with an intercept on C1 units and their twins (score = W or K).",
         "- **Theory**, matching on W: E[X | W, T] - E[X | W, g] = (1 - rho)(mu_T - mu_g), so the true-X gap is (1 - rho) B in C1 pairs, (1 - rho)(mu_T - mu_C2) for C2:T twins and (1 - rho)(mu_C1 - mu_C2) for C1:C2 twins. Matching on Kelley scores: 0 for all three.",
         "- tau = 0, so the ATT estimate is its bias. It splits exactly into a C1-pair part and a C2-twin part.", "",
         sprintf("**Check, rho = 1 vs #8 baseline** (%d settings): %s; max |difference| in %% ISB reduction %.2g.",
                 check$n, if (check$identical) "identical" else "NOT identical", check$max_abs_diff_pct_red), "",
         sprintf("## Headline (rho = %s)", rl), "",
         "Kelley matching removes the measurement-error gap in true X on every leg; matching on W leaves the theory value. ",
         paste0(d0_txt, " "),
         "At d1 > 0 the d model extrapolates from matched C1 units to unmatched treated units with higher X and imputes d too low, a bias present at rho = 1 too.", "",
         md_table(hl), "",
         "**Caveat on % ISB reduction.** At d1 > 0 the measurement-error bias from matching on W has the opposite sign to the d-model bias, so the two partly cancel and W can show a higher % ISB reduction than Kelley while balancing the true X worse. ISB also counts variance, which grows as rho falls. Judge the methods on the true-X gaps and the signed bias, and on % ISB reduction mainly at d1 = 0.", "",
         "## True-X gaps by leg (signed, mean per pair), next to theory", "",
         md_table(t1), "",
         "## Signed ATT bias by d1: d1 = 0 vs d1 > 0", "",
         md_table(t3), "",
         "## Signed ATT bias split, all d1", "",
         "d error = mean imputed d minus the true d0 + d1 X at the C2:T twins.", "",
         md_table(t1b), "",
         "## True-X gap in C1 pairs by rho and B (mu_C2 pooled)", "", md_table(gB), "",
         "## % ISB reduction by rho and B (see the caveat above)", "", md_table(wide("pct_red", 1)), "")
  writeLines(L, file); invisible(file)
}

if (sys.nframe() == 0) {
  stage <- commandArgs(TRUE); stage <- if (length(stage)) stage[1] else "stage1"
  out <- file.path("results", "me"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  log <- file.path(out, "progress.log")
  sr08_log(log, stage, ": pid ", Sys.getpid())
  res <- me_run_par(me_stage_ids(stage), file.path(out, "settings_v4"), log)
  saveRDS(res, file.path(out, paste0("results_", stage, ".rds")))
  chk <- me_check_rho1(res)
  sr08_log(log, "rho = 1 vs #8 baseline: ", chk$n, " settings, identical = ", chk$identical,
           ", max |diff pct_red| = ", signif(chk$max_abs_diff_pct_red, 3))
  me_results_md(res, file.path(out, "me_results.md"), stage, chk)
  sr08_log(log, stage, " DONE")
}
