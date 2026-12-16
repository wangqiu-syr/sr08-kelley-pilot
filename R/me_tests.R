# me_tests.R -- paired W-vs-Kelley tests and % ME bias removed, from v4 per-replication checkpoints.
# Author: Qiu Wang. License: MIT.
# Run from the repository root after `Rscript R/sr08_me.R full` (v4):
#   Rscript R/me_tests.R [settings_dir] [out_dir] [B_boot]
#   defaults: results/me/settings_v4, results/me, 2000
# Writes, in out_dir:
#   me_tests.csv           one row per rho < 1 x mu_C2 x (d1 = 0, d1 > 0)
#   me_tests_settings.csv  one row per paired setting (base_id x rho x mu_C2), no bootstrap
#   me_tests.md            the group table as markdown
#
# Pairing: settings with the same base_id share every draw (X, u, twins, imputations), so for
# replication k of base setting b, the W, Kelley and rho = 1 estimates form one paired unit.
# (a) Paired test: D_k = est_W - est_Kelley over all units in the group (K units);
#     z = mean(D) / (SD(D) / sqrt(K)), two-sided normal p-value; standardized effect
#     mean(D) / SD(D). SD(D) pools settings, so it also counts between-setting spread of D.
# (b) % ME bias removed = 100 (1 - |b_ME_Kelley| / |b_ME_W|), b_ME = bias - bias at rho = 1
#     (per unit: est_method - est_rho1, same draws). Two versions:
#       pooled:  b_ME = mean over the group's units (signs can cancel across settings);
#                95% percentile CI.
#       setting: 100 (1 - mean_s |b_ME_Kelley,s| / mean_s |b_ME_W,s|) over the settings whose
#                W ME bias is distinguishable from 0: settings with |b_ME_W,s| < 2 MCSE
#                (MCSE = SD(est_W - est_rho1) / sqrt(reps)) are dropped (all a = 0 settings,
#                where Y does not depend on X, fall here); the retained set is fixed before
#                resampling. 95% BCa CI: bias correction from the bootstrap, acceleration from
#                the delete-one-replication jackknife (computed exactly from setting means).
#     Bootstrap: B_boot draws, replications resampled within each setting (stratified), W,
#     Kelley and rho = 1 kept together; set.seed(2010).

me_load_est <- function(dir) {
  f <- list.files(dir, pattern = "^setting_[0-9]+\\.rds$", full.names = TRUE)
  if (!length(f)) stop("me_tests: no setting files in ", dir)
  x <- lapply(f, function(p) {
    ck <- readRDS(p)
    if (is.data.frame(ck)) stop(p, " is a pre-v4 checkpoint (no per-replication table)")
    s <- ck$summary
    list(key = data.frame(id = s$id, base_id = s$base_id, rho = s$rho, mu_C2 = s$mu_C2, method = s$method,
                          d1 = s$d1, a = s$a, B = s$B, s2t = s$s2t, n = nrow(ck$reps)),
         est = ck$reps$est[order(ck$reps$rep)])
  })
  key <- do.call(rbind, lapply(x, `[[`, "key"))
  list(key = key, est = setNames(lapply(x, `[[`, "est"), key$id))
}

me_tests <- function(dir = file.path("results", "me", "settings_v4"), out_dir = file.path("results", "me"),
                     B_boot = 2000, seed = 2010) {
  set.seed(seed)
  L <- me_load_est(dir); k <- L$key
  k$d1_grp <- ifelse(k$d1 == 0, "d1 = 0", "d1 > 0")
  r1 <- k[k$rho == 1, ]
  pairs <- merge(k[k$rho < 1 & k$method == "W", ], k[k$rho < 1 & k$method == "kelley", c("base_id", "rho", "mu_C2", "id")],
                 by = c("base_id", "rho", "mu_C2"), suffixes = c(".w", ".k"))
  pairs$id.1 <- r1$id[match(pairs$base_id, r1$base_id)]
  pairs <- pairs[!is.na(pairs$id.1), ]
  if (!nrow(pairs)) stop("me_tests: no complete (W, Kelley, rho = 1) triples in ", dir)
  E <- function(ids) do.call(cbind, L$est[as.character(ids)])        # reps x settings
  pct <- function(bk, bw) 100 * (1 - abs(bk) / abs(bw))
  q <- function(x) quantile(x, c(0.025, 0.975), names = FALSE, na.rm = TRUE)

  # per paired setting (no bootstrap)
  st <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    p <- pairs[i, ]; w <- L$est[[as.character(p$id.w)]]; kk <- L$est[[as.character(p$id.k)]]; o <- L$est[[as.character(p$id.1)]]
    D <- w - kk; z <- mean(D) / (sd(D) / sqrt(length(D)))
    data.frame(base_id = p$base_id, rho = p$rho, mu_C2 = p$mu_C2, d1 = p$d1, a = p$a, B = p$B, s2t = p$s2t,
               K = length(D), mean_D = mean(D), z = z, p = 2 * pnorm(-abs(z)),
               b_me_W = mean(w - o), b_me_K = mean(kk - o), mcse_b_me_W = sd(w - o) / sqrt(length(w)),
               pct_me_removed = pct(mean(kk - o), mean(w - o)))
  }))

  grp <- unique(pairs[, c("rho", "mu_C2", "d1_grp")])
  grp <- grp[order(grp$d1_grp, grp$mu_C2, -grp$rho), ]
  gt <- do.call(rbind, lapply(seq_len(nrow(grp)), function(g) {
    p <- merge(pairs, grp[g, ]); ns <- nrow(p)
    W <- E(p$id.w); Kk <- E(p$id.k); O <- E(p$id.1); nr <- nrow(W)
    D <- as.vector(W - Kk); z <- mean(D) / (sd(D) / sqrt(length(D)))
    MW <- W - O; MK <- Kk - O                                   # ME bias per unit
    cw0 <- colMeans(MW); mcse <- apply(MW, 2, sd) / sqrt(nr)
    keep <- !(abs(cw0) < 2 * mcse | abs(cw0) < 1e-12)           # W ME bias distinguishable from 0
    a0 <- p$a == 0
    # noise-corrected squared bias per setting: b^2 - MCSE^2, MCSE^2 = var / reps (unbiased for mu^2)
    sq <- function(x, cm) { v <- (colSums(x^2) - nr * cm^2) / (nr - 1); cm^2 - v / nr }
    rms <- function(qk, qw) 100 * (1 - sqrt(max(0, mean(qk))) / sqrt(mean(qw)))
    stat <- function(mw, mk) {                                  # mw, mk: reps x settings
      cw <- colMeans(mw); ck <- colMeans(mk)
      c(pooled = pct(mean(ck), mean(cw)),
        setting = 100 * (1 - mean(abs(ck[keep])) / mean(abs(cw[keep]))),
        rms = rms(sq(mk, ck), sq(mw, cw)))
    }
    est <- stat(MW, MK)
    bs <- replicate(B_boot, {                                   # resample reps within each setting
      idx <- matrix(sample.int(nr, nr * ns, replace = TRUE), nr) + rep((seq_len(ns) - 1) * nr, each = nr)
      stat(matrix(MW[idx], nr), matrix(MK[idx], nr))
    })
    # BCa for the by-setting statistic. Jackknife: delete one replication (one W/Kelley/rho = 1
    # unit) at a time; only its setting's means change, so all K values are computed exactly.
    mw <- MW[, keep, drop = FALSE]; mk <- MK[, keep, drop = FALSE]
    cw <- colMeans(mw); ck <- colMeans(mk); SW <- sum(abs(cw)); SK <- sum(abs(ck))
    cw_j <- (rep(cw, each = nr) * nr - as.vector(mw)) / (nr - 1)
    ck_j <- (rep(ck, each = nr) * nr - as.vector(mk)) / (nr - 1)
    jk <- 100 * (1 - (SK - rep(abs(ck), each = nr) + abs(ck_j)) / (SW - rep(abs(cw), each = nr) + abs(cw_j)))
    bca_ci <- function(th, est, jk) {
      dj <- mean(jk) - jk; acc <- sum(dj^3) / (6 * sum(dj^2)^1.5)
      z0 <- qnorm(min(max(mean(th < est), 1 / B_boot), 1 - 1 / B_boot))
      zq <- qnorm(c(0.025, 0.975)); adj <- pnorm(z0 + (z0 + zq) / (1 - acc * (z0 + zq)))
      list(ci = quantile(th, adj, names = FALSE), z0 = z0, acc = acc)
    }
    b1 <- bca_ci(bs["setting", ], est[["setting"]], jk); bca <- b1$ci; z0 <- b1$z0; acc <- b1$acc
    # RMS version, all settings (the MCSE^2 correction removes the noise bias, so no filter).
    # Jackknife: deleting replication x from a setting changes its mean, sum of squares and MCSE.
    jq <- function(x) {                                         # x: reps x settings -> (b^2 - MCSE^2) after deleting each unit
      cm <- colMeans(x); s2 <- colSums(x^2); xv <- as.vector(x)
      c1 <- (rep(cm, each = nr) * nr - xv) / (nr - 1); s21 <- rep(s2, each = nr) - xv^2
      v1 <- (s21 - (nr - 1) * c1^2) / (nr - 2)
      list(full = sq(x, cm), del = c1^2 - v1 / (nr - 1))
    }
    qw <- jq(MW); qk <- jq(MK); TW <- sum(qw$full); TK <- sum(qk$full)
    jr <- 100 * (1 - sqrt(pmax(0, (TK - rep(qk$full, each = nr) + qk$del) / ns)) /
                     sqrt((TW - rep(qw$full, each = nr) + qw$del) / ns))
    b2 <- bca_ci(bs["rms", ], est[["rms"]], jr)
    rms_W <- sqrt(mean(qw$full)); rms_K <- sqrt(max(0, mean(qk$full)))
    data.frame(grp[g, ], n_settings = ns, K = length(D), mean_D = mean(D), sd_D = sd(D),
               effect = mean(D) / sd(D), z = z, p = 2 * pnorm(-abs(z)), b_me_W = mean(MW), b_me_K = mean(MK),
               pct_me_removed = est[["pooled"]], ci_lo = q(bs["pooled", ])[1], ci_hi = q(bs["pooled", ])[2],
               n_dropped = sum(!keep), n_dropped_a0 = sum(!keep & a0), n_kept = sum(keep),
               abs_b_me_W_set = mean(abs(cw)), abs_b_me_K_set = mean(abs(ck)),
               pct_me_removed_set = est[["setting"]], bca_lo_set = bca[1], bca_hi_set = bca[2],
               bca_z0 = z0, bca_acc = acc,
               rms_b_me_W = rms_W, rms_b_me_K = rms_K, pct_me_removed_rms = est[["rms"]],
               pct_lo_rms = q(bs["rms", ])[1], pct_hi_rms = q(bs["rms", ])[2],
               bca_lo_rms = b2$ci[1], bca_hi_rms = b2$ci[2], bca_z0_rms = b2$z0, bca_acc_rms = b2$acc,
               B_boot = B_boot, row.names = NULL)
  }))

  write.csv(gt, file.path(out_dir, "me_tests.csv"), row.names = FALSE)
  write.csv(st, file.path(out_dir, "me_tests_settings.csv"), row.names = FALSE)
  f <- function(x, d) formatC(x, format = "f", digits = d)
  pf <- function(p) ifelse(p < 1e-4, "<1e-4", formatC(p, format = "g", digits = 2))
  id3 <- data.frame(d1 = gt$d1_grp, mu_C2 = gt$mu_C2, rho = f(gt$rho, 1))
  t1 <- data.frame(id3, settings = gt$n_settings, K = gt$K, `mean D (W - Kelley)` = f(gt$mean_D, 4),
    `SD(D)` = f(gt$sd_D, 4), `mean(D)/SD(D)` = f(gt$effect, 2), z = f(gt$z, 1), p = pf(gt$p), check.names = FALSE)
  t2 <- data.frame(id3, `b_ME W` = f(gt$b_me_W, 4), `b_ME Kelley` = f(gt$b_me_K, 4),
    `pooled [95% percentile CI]` = sprintf("%s [%s, %s]", f(gt$pct_me_removed, 1), f(gt$ci_lo, 1), f(gt$ci_hi, 1)),
    `settings kept (dropped; of which a = 0)` = sprintf("%d (%d; %d)", gt$n_kept, gt$n_dropped, gt$n_dropped_a0),
    `mean abs (lower bound for this measure) [BCa CI] (z0)` = sprintf("%s [%s, %s] (%s)", f(gt$pct_me_removed_set, 1),
      f(gt$bca_lo_set, 1), f(gt$bca_hi_set, 1), f(gt$bca_z0, 2)),
    `RMS b_ME W / Kelley` = sprintf("%s / %s", f(gt$rms_b_me_W, 4), f(gt$rms_b_me_K, 4)),
    `RMS, noise-corrected` = f(gt$pct_me_removed_rms, 1),
    `[percentile CI]` = sprintf("[%s, %s]", f(gt$pct_lo_rms, 1), f(gt$pct_hi_rms, 1)),
    `[BCa CI] (z0)` = sprintf("[%s, %s] (%s)", f(gt$bca_lo_rms, 1), f(gt$bca_hi_rms, 1), f(gt$bca_z0_rms, 2)),
    check.names = FALSE)
  mdt <- function(tb) c(paste("|", paste(names(tb), collapse = " | "), "|"), paste("|", paste(rep("---", ncol(tb)), collapse = " | "), "|"),
                        apply(tb, 1, function(r) paste("|", paste(trimws(r), collapse = " | "), "|")))
  md <- c("## Paired W-vs-Kelley tests and % ME bias removed (R/me_tests.R)", "",
    sprintf("Source: %s, %d paired settings (W, Kelley and rho = 1 share every draw for the same base setting and replication). Bootstrap: %d draws, replications resampled within setting with W, Kelley and rho = 1 kept together, seed %d.",
            dir, nrow(pairs), B_boot, seed), "",
    "### Paired test, D = est_W - est_Kelley", "",
    "z = mean(D) / (SD(D) / sqrt(K)) over the K paired replications in the group, two-sided normal p. With K = 150,000 to 750,000 any real difference is significant; mean(D)/SD(D) is the standardized effect. SD(D) pools settings, so it includes between-setting spread of D.", "",
    mdt(t1), "",
    "### % ME bias removed by Kelley", "",
    "b_ME = estimate minus the rho = 1 estimate on the same draws; % removed = 100 (1 - |b_ME Kelley| / |b_ME W|). **Pooled** uses the group means of b_ME; W's ME bias changes sign across settings (with a), so the pooled |b_ME W| shrinks by cancellation and the pooled % is inflated. **By setting** = 100 (1 - mean |b_ME Kelley,s| / mean |b_ME W,s|) over the settings whose W ME bias is distinguishable from 0 (|b_ME W,s| >= 2 MCSE, MCSE = SD(est_W - est_rho1)/sqrt(500)). At d1 = 0 the dropped settings include every a = 0 setting (Y does not depend on X, b_ME is exactly 0); at d1 > 0, Y depends on X through d1 X, so most a = 0 settings are kept. The by-setting CI is BCa. **Caution:** the by-setting statistic is itself biased downward: noise inflates |setting mean b_ME|, most for Kelley's small biases, so it understates the share removed. The bootstrap shows it (bias-correction z0 = 1.0 to 2.9, i.e. 84% to 99.8% of draws below the estimate), and with z0 > 2 the BCa interval uses extreme tail quantiles and can be degenerate or exclude the estimate (see bca_z0 in me_tests.csv). Read the by-setting values as conservative (lower bounds, roughly) with Monte Carlo uncertainty well under 1 point, not as exact CIs.", "",
    "**RMS, noise-corrected** = 100 (1 - sqrt(mean_s (b_K,s^2 - MCSE_K,s^2)) / sqrt(mean_s (b_W,s^2 - MCSE_W,s^2))), over all settings in the group (no MCSE filter: subtracting MCSE^2 makes each term unbiased for the squared true ME bias, so near-zero settings add no noise bias). It measures root-mean-square rather than mean absolute ME bias, so it weights settings with large bias more. If the Kelley sum is negative it is set to 0 (100% removed). Percentile and BCa CIs from the same bootstrap draws; BCa acceleration from the exact delete-one-replication jackknife; z0 near 0 means the statistic is close to unbiased.", "",
    mdt(t2), "")
  writeLines(md, file.path(out_dir, "me_tests.md"))
  print(t1, row.names = FALSE); print(t2, row.names = FALSE)
  cat(sprintf("wrote %s, me_tests_settings.csv, me_tests.md\n", file.path(out_dir, "me_tests.csv")))
  invisible(list(groups = gt, settings = st))
}

if (sys.nframe() == 0) {
  a <- commandArgs(trailingOnly = TRUE)
  me_tests(dir = if (length(a) >= 1) a[1] else file.path("results", "me", "settings_v4"),
           out_dir = if (length(a) >= 2) a[2] else file.path("results", "me"),
           B_boot = if (length(a) >= 3) as.integer(a[3]) else 2000)
}
