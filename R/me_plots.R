# me_plots.R -- figures for the measurement-error study. Base R graphics, png, res 150.
# Author: Qiu Wang. License: MIT. Modelled on the GLW2022 replication's R/plots.R.
# Run from the repository root after R/me_summarize.R:
#   Rscript R/me_plots.R [folder]                  (default results/me)
# Input:  me_summary_short.csv (method x rho x B x d1 x mu_C2)
# Output: me_fig_a_bias.png      signed ATT bias vs rho; panels d1 = 0 vs d1 > 0
#         me_fig_b_gap.png       true-X gap in C1 pairs vs rho, theory (1 - rho) B dashed; panels by B
#         me_fig_c_coverage.png  coverage of the 95% MI interval vs rho; panels d1 = 0 vs d1 > 0
#         me_fig_d_split.png     bias split, C1 pairs vs C2 twins, by rho and method
# W is red, Kelley blue; mu_C2 = T solid, mu_C2 = C1 dashed. Cells are averaged with equal
# weight (every cell pools the same number of settings).
#
# Replication-level figures, from the v4 per-replication checkpoints (settings_v4/; skipped if
# absent). A compact extract (estimate, CI covers 0, C1-pair true-X gap per replication) is
# cached in reps_extract.rds. W red, Kelley blue, oracle (rho = 1, W = X) black.
#   me_fig_rep_a_estimates.png  estimate distributions (violins) by rho; panels d1 = 0 vs d1 > 0
#   me_fig_rep_b_bias.png       signed bias vs rho with 95% Monte Carlo CI bands
#   me_fig_rep_c_coverage.png   coverage vs rho with +/- 1.96 MCSE bands and a 95% line
#   me_fig_rep_d_zip.png        zip plot of the 500 CIs, one setting (rho .7, B 1, s2t 1.5,
#                               a .5, d1 0, Nt 100, ratio 2, mu_C2 = C1): oracle, W, Kelley
#   me_fig_rep_e_paired_D.png   paired differences D = est_W - est_Kelley by rho
#   me_fig_rep_f_gap.png        true-X gap in C1 pairs vs rho (mean and 2.5-97.5% of reps),
#                               theory (1 - rho) B dashed; panels by B
# Violins and quantiles use a random subsample of up to 20,000 replications per group
# (set.seed(2011)); means, MCSEs and coverage use all replications.

RES <- { a <- commandArgs(trailingOnly = TRUE); if (length(a)) a[1] else file.path("results", "me") }
COL <- c(W = "red", kelley = "blue")
LTY <- c(T = 1, C1 = 2)
RHO <- c(1, 0.9, 0.8, 0.7)

s <- read.csv(file.path(RES, "me_summary_short.csv"), stringsAsFactors = FALSE)
s$d1_grp <- ifelse(s$d1 == 0, "d1 = 0", "d1 > 0")
avg <- function(v, by, data = s) aggregate(data[v], data[by], mean)

open_png <- function(file, w = 1800, h = 800) {
  png(file.path(RES, file), width = w, height = h, res = 150)
}
done <- function(file) { dev.off(); cat(sprintf("wrote %s\n", file.path(RES, file))) }

# lines for method x mu_C2 in one panel
panel_lines <- function(d, v, ylim, ylab, main, ref = NULL) {
  plot(NA, xlim = rev(range(RHO)), ylim = ylim, xaxt = "n", xlab = "reliability rho", ylab = ylab, main = main)
  axis(1, at = RHO)
  if (!is.null(ref)) abline(h = ref, col = "grey30", lwd = 1.5)
  for (m in names(COL)) for (g in names(LTY)) {
    x <- d[d$method == m & d$mu_C2 == g, ]; x <- x[order(-x$rho), ]
    lines(x$rho, x[[v]], type = "o", pch = 16, lwd = 1.8, col = COL[[m]], lty = LTY[[g]])
  }
}
leg_mm <- function(pos = "topleft") legend(pos, bty = "n", cex = 0.8, seg.len = 2.5,
  legend = c("W, mu_C2 = T", "W, mu_C2 = C1", "Kelley, mu_C2 = T", "Kelley, mu_C2 = C1"),
  col = COL[c("W", "W", "kelley", "kelley")], lty = LTY[c("T", "C1", "T", "C1")], lwd = 1.8, pch = 16)

# (a) signed bias vs rho
f <- "me_fig_a_bias.png"; d <- avg("bias", c("d1_grp", "method", "mu_C2", "rho"))
open_png(f); op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
yl <- range(c(0, d$bias))
for (k in c("d1 = 0", "d1 > 0")) {
  panel_lines(d[d$d1_grp == k, ], "bias", yl, "signed ATT bias (tau = 0)", k, ref = 0)
  if (k == "d1 = 0") leg_mm("bottomleft")
}
par(op); done(f)

# (b) true-X gap in C1 pairs vs rho, by B (mu_C2 does not affect step 1: pooled)
f <- "me_fig_b_gap.png"; d <- avg(c("xgap_c1", "theory_c1"), c("B", "method", "rho"))
Bs <- sort(unique(d$B))
open_png(f, w = 2200, h = 650); op <- par(mfrow = c(1, length(Bs)), mar = c(4.5, 4.5, 3, 0.5))
yl <- range(c(0, d$xgap_c1, (1 - RHO) * max(Bs)))
for (b in Bs) {
  plot(NA, xlim = rev(range(RHO)), ylim = yl, xaxt = "n", xlab = "reliability rho",
       ylab = if (b == Bs[1]) "true-X gap, C1 pairs" else "", main = sprintf("B = %.2f", b))
  axis(1, at = RHO); abline(h = 0, col = "grey60")
  lines(RHO, (1 - RHO) * b, lty = 2, lwd = 1.5, col = "black")
  for (m in names(COL)) {
    x <- d[d$B == b & d$method == m, ]; x <- x[order(-x$rho), ]
    lines(x$rho, x$xgap_c1, type = "o", pch = 16, lwd = 1.8, col = COL[[m]])
  }
  if (b == Bs[1]) legend("topleft", bty = "n", cex = 0.8, legend = c("W", "Kelley", "theory (1 - rho) B"),
                         col = c(COL, "black"), lty = c(1, 1, 2), lwd = c(1.8, 1.8, 1.5), pch = c(16, 16, NA))
}
par(op); done(f)

# (c) coverage vs rho
f <- "me_fig_c_coverage.png"; d <- avg("coverage", c("d1_grp", "method", "mu_C2", "rho"))
open_png(f); op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
yl <- c(min(d$coverage, 50), 100)
for (k in c("d1 = 0", "d1 > 0")) {
  panel_lines(d[d$d1_grp == k, ], "coverage", yl, "coverage of 95% MI interval (%)", k)
  abline(h = 95, lty = 2, col = "grey30")
  if (k == "d1 = 0") leg_mm("bottomleft")
}
par(op); done(f)

# (d) bias split by rho and method: bars for C1 pairs (light) and C2 twins (dark), total as a dot
f <- "me_fig_d_split.png"; d <- avg(c("bias", "bias_c1", "bias_c2"), c("d1_grp", "mu_C2", "method", "rho"))
open_png(f, w = 2000, h = 1300); op <- par(mfrow = c(2, 2), mar = c(5.5, 4.5, 3, 1))
yl <- range(c(0, d$bias_c1, d$bias_c2, d$bias)) * 1.1
light <- c(W = "#F4A6A6", kelley = "#A6B8F4")
for (k in c("d1 = 0", "d1 > 0")) for (g in c("T", "C1")) {
  x <- d[d$d1_grp == k & d$mu_C2 == g, ]
  x <- x[order(-x$rho, match(x$method, names(COL))), ]
  m <- rbind(x$bias_c1, x$bias_c2)
  cols <- rbind(light[x$method], COL[x$method])
  bp <- barplot(m, beside = TRUE, col = cols, border = NA, ylim = yl, ylab = "signed ATT bias",
                main = sprintf("%s, mu_C2 = %s", k, g),
                names.arg = sprintf("%.1f\n%s", x$rho, ifelse(x$method == "W", "W", "Kel.")), cex.names = 0.75)
  abline(h = 0)
  points(colMeans(bp), x$bias, pch = 18, cex = 1.4)
  if (k == "d1 = 0" && g == "T")
    legend("topleft", bty = "n", cex = 0.8, ncol = 2,
           legend = c("W: C1 pairs", "W: C2 twins", "Kelley: C1 pairs", "Kelley: C2 twins", "total"),
           fill = c(light[["W"]], COL[["W"]], light[["kelley"]], COL[["kelley"]], NA),
           border = c(rep(NA, 4), NA), pch = c(NA, NA, NA, NA, 18))
}
par(op); done(f)

# ---------------------------------------------------------------------------------------
# Replication-level figures (v4)
V4 <- file.path(RES, "settings_v4")
if (!dir.exists(V4)) {
  cat(sprintf("SKIP replication-level figures: %s not found\n", V4))
} else {
  COLR <- c(W = "red", kelley = "blue", oracle = "black")
  tcol <- function(col, alpha) adjustcolor(col, alpha.f = alpha)
  ext_f <- file.path(RES, "reps_extract.rds")
  if (file.exists(ext_f)) ex <- readRDS(ext_f) else {
    cat("building", ext_f, "from", V4, "...\n"); flush(stdout())
    fs <- list.files(V4, "^setting_[0-9]+\\.rds$", full.names = TRUE)
    l <- lapply(fs, function(p) {
      ck <- readRDS(p); r <- ck$reps[order(ck$reps$rep), ]
      list(k = ck$summary[, c("id", "base_id", "rho", "mu_C2", "method", "d1", "Nt", "ratio", "B", "s2t", "a")],
           est = r$est, cov = r$lo <= 0 & 0 <= r$hi, gap = r$xgap_c1)
    })
    ex <- list(key = do.call(rbind, lapply(l, `[[`, "k")), est = sapply(l, `[[`, "est"),
               cov = sapply(l, `[[`, "cov"), gap = sapply(l, `[[`, "gap"))
    rm(l); saveRDS(ex, ext_f)
  }
  k <- ex$key; k$d1g <- ifelse(k$d1 == 0, "d1 = 0", "d1 > 0"); nr <- nrow(ex$est)
  k$m3 <- ifelse(k$rho == 1, "oracle", k$method)
  set.seed(2011)
  sub <- function(M, cols, n = 20000) { v <- as.vector(M[, cols]); if (length(v) > n) sample(v, n) else v }
  violin <- function(x, v, col, w = 0.17, lim) {
    v <- v[v >= lim[1] & v <= lim[2]]; d <- density(v, n = 256, from = min(v), to = max(v))
    h <- d$y / max(d$y) * w
    polygon(c(x - h, rev(x + h)), c(d$x, rev(d$x)), col = tcol(col, 0.35), border = col)
    segments(x - w * 0.6, median(v), x + w * 0.6, median(v), col = col, lwd = 2)
  }
  xpos <- function(rho) match(rho, RHO)                      # rho 1, .9, .8, .7 -> 1..4
  cm <- colMeans(ex$est); cv <- apply(ex$est, 2, var); pc <- colMeans(ex$cov)
  # rows for (d1g, mu_C2, method, rho), with the rho = 1 (oracle) settings shared
  grp_cols <- function(d1g, mu, m, rho) if (rho == 1) which(k$rho == 1 & k$d1g == d1g) else
    which(k$rho == rho & k$d1g == d1g & k$mu_C2 == mu & k$method == m)
  agg <- do.call(rbind, lapply(c("d1 = 0", "d1 > 0"), function(g) do.call(rbind, lapply(c("T", "C1"), function(mu)
    do.call(rbind, lapply(c("W", "kelley"), function(m) do.call(rbind, lapply(RHO, function(r) {
      j <- grp_cols(g, mu, m, r); S <- length(j)
      data.frame(d1g = g, mu_C2 = mu, method = m, rho = r, S = S, bias = mean(cm[j]),
                 mcse_b = sqrt(sum(cv[j]) / nr) / S, cov = 100 * mean(pc[j]),
                 mcse_c = 100 * sqrt(sum(pc[j] * (1 - pc[j])) / nr) / S)
    }))))))))
  band_panel <- function(d, v, se, ylim, ylab, main, ref = NULL, refcol = "grey30") {
    plot(NA, xlim = rev(range(RHO)), ylim = ylim, xaxt = "n", xlab = "reliability rho", ylab = ylab, main = main)
    axis(1, at = RHO); if (!is.null(ref)) abline(h = ref, col = refcol, lty = if (ref == 95) 2 else 1)
    for (m in c("W", "kelley")) for (g in names(LTY)) {
      x <- d[d$method == m & d$mu_C2 == g, ]; x <- x[order(-x$rho), ]
      polygon(c(x$rho, rev(x$rho)), c(x[[v]] - 1.96 * x[[se]], rev(x[[v]] + 1.96 * x[[se]])),
              col = tcol(COLR[[m]], 0.2), border = NA)
      lines(x$rho, x[[v]], type = "l", lwd = 1.8, col = COLR[[m]], lty = LTY[[g]])
      points(x$rho[x$rho < 1], x[[v]][x$rho < 1], pch = 16, col = COLR[[m]])
    }
    o <- d[d$rho == 1, ][1, ]; points(1, o[[v]], pch = 15, cex = 1.3, col = COLR[["oracle"]])
  }
  leg3 <- function(pos) legend(pos, bty = "n", cex = 0.8, seg.len = 2.5,
    legend = c("oracle (rho = 1)", "W, mu_C2 = T", "W, mu_C2 = C1", "Kelley, mu_C2 = T", "Kelley, mu_C2 = C1"),
    col = c(COLR[["oracle"]], COLR[c("W", "W", "kelley", "kelley")]), lty = c(NA, 1, 2, 1, 2),
    pch = c(15, 16, 16, 16, 16), lwd = 1.8)

  # (a) estimate distributions
  f <- "me_fig_rep_a_estimates.png"; open_png(f, w = 2000, h = 850)
  op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), oma = c(1.5, 0, 0, 0))
  lim <- quantile(sub(ex$est, seq_len(ncol(ex$est)), 2e5), c(0.005, 0.995))
  for (g in c("d1 = 0", "d1 > 0")) {
    plot(NA, xlim = c(0.5, 4.5), ylim = lim, xaxt = "n", xlab = "reliability rho",
         ylab = "ATT estimate (truth = 0)", main = g)
    axis(1, at = 1:4, labels = RHO); abline(h = 0, lwd = 1.5)
    violin(1, sub(ex$est, which(k$rho == 1 & k$d1g == g)), COLR[["oracle"]], lim = lim)
    for (r in RHO[-1]) for (m in c("W", "kelley"))
      violin(xpos(r) + if (m == "W") -0.19 else 0.19, sub(ex$est, which(k$rho == r & k$d1g == g & k$method == m)),
             COLR[[m]], lim = lim)
    if (g == "d1 = 0") legend("bottomleft", bty = "n", cex = 0.8, fill = tcol(COLR, 0.35), border = COLR,
                              legend = c("W", "Kelley", "oracle (rho = 1)"))
  }
  mtext("replications pooled over settings and mu_C2 (outer 1% trimmed); bar = median", side = 1, line = 0.3, outer = TRUE, cex = 0.7)
  par(op); done(f)

  # (b) signed bias with 95% MC CI bands
  f <- "me_fig_rep_b_bias.png"; open_png(f); op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), oma = c(1.5, 0, 0, 0))
  yl <- range(c(0, agg$bias - 2 * agg$mcse_b, agg$bias + 2 * agg$mcse_b))
  for (g in c("d1 = 0", "d1 > 0")) {
    band_panel(agg[agg$d1g == g, ], "bias", "mcse_b", yl, "signed ATT bias (95% Monte Carlo CI band)", g, ref = 0)
    if (g == "d1 = 0") leg3("bottomleft")
  }
  mtext(sprintf("bands = 95%% Monte Carlo CI (all replications); largest half-width %.4f, narrower than the lines", 1.96 * max(agg$mcse_b)), side = 1, line = 0.3, outer = TRUE, cex = 0.7)
  par(op); done(f)

  # (c) coverage with MCSE bands
  f <- "me_fig_rep_c_coverage.png"; open_png(f); op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), oma = c(1.5, 0, 0, 0))
  yl <- c(min(agg$cov - 2 * agg$mcse_c, 50), 100)
  for (g in c("d1 = 0", "d1 > 0")) {
    band_panel(agg[agg$d1g == g, ], "cov", "mcse_c", yl, "coverage of 95% MI interval (%, +/- 1.96 MCSE)", g, ref = 95)
    if (g == "d1 = 0") leg3("bottomleft")
  }
  mtext(sprintf("bands = +/- 1.96 MCSE (all replications); largest half-width %.2f points, narrower than the lines", 1.96 * max(agg$mcse_c)), side = 1, line = 0.3, outer = TRUE, cex = 0.7)
  par(op); done(f)

  # (d) zip plot, one representative setting
  pick <- function(rho, m, mu) which(k$rho == rho & k$B == 1 & k$s2t == 1.5 & k$a == 0.5 & k$d1 == 0 &
                                     k$Nt == 100 & k$ratio == 2 & (rho == 1 | (k$method == m & k$mu_C2 == mu)))
  zids <- c(oracle = k$id[pick(1, "W", "C1")], W = k$id[pick(0.7, "W", "C1")], kelley = k$id[pick(0.7, "kelley", "C1")])
  zr <- lapply(zids, function(i) readRDS(file.path(V4, sprintf("setting_%05d.rds", i)))$reps)
  xl <- range(unlist(lapply(zr, function(r) c(r$lo, r$hi))))
  f <- "me_fig_rep_d_zip.png"; open_png(f, w = 2100, h = 900); op <- par(mfrow = c(1, 3), mar = c(4.5, 4.5, 4, 1), oma = c(1.5, 0, 0, 0))
  for (m in names(zr)) {
    r <- zr[[m]]; z <- abs(r$est) / sqrt(r$T); o <- order(z); r <- r[o, ]; y <- 100 * seq_len(nrow(r)) / nrow(r)
    cv1 <- r$lo <= 0 & 0 <= r$hi; cov <- 100 * mean(cv1); se <- sqrt(cov * (100 - cov) / nrow(r))
    plot(NA, xlim = xl, ylim = c(0, 100), xlab = "95% MI interval for the ATT", ylab = "centile of |z| = |est| / sqrt(T)",
         main = sprintf("%s: coverage %.1f%% (MCSE %.1f)", c(oracle = "oracle, rho = 1", W = "W, rho = 0.7",
                                                             kelley = "Kelley, rho = 0.7")[[m]], cov, se))
    segments(r$lo, y, r$hi, y, col = ifelse(cv1, tcol(COLR[[m]], 0.35), COLR[[m]]), lwd = 1)
    abline(v = 0, lwd = 1.5); abline(h = 95, lty = 2, col = "grey40")
  }
  mtext("setting: Nt = 100, ratio 2, B = 1, s2t = 1.5, a = 0.5, d1 = 0, mu_C2 = C1; faint = covers 0, solid = misses",
        side = 1, line = 0.3, outer = TRUE, cex = 0.7)
  par(op); done(f)

  # (e) paired differences D = est_W - est_Kelley (same draws), by rho
  pr <- merge(k[k$rho < 1 & k$method == "W", c("base_id", "rho", "mu_C2", "d1g")],
              k[k$rho < 1 & k$method == "kelley", c("base_id", "rho", "mu_C2")], by = c("base_id", "rho", "mu_C2"))
  jw <- function(x) match(paste(x$base_id, x$rho, x$mu_C2, "W"), paste(k$base_id, k$rho, k$mu_C2, k$method))
  jk <- function(x) match(paste(x$base_id, x$rho, x$mu_C2, "kelley"), paste(k$base_id, k$rho, k$mu_C2, k$method))
  Dsub <- function(x) sub(ex$est[, jw(x), drop = FALSE] - ex$est[, jk(x), drop = FALSE], seq_len(nrow(x)))
  dl <- list(); for (g in c("d1 = 0", "d1 > 0")) for (mu in c("T", "C1")) for (r in RHO[-1])
    dl[[paste(g, mu, r)]] <- Dsub(pr[pr$d1g == g & pr$mu_C2 == mu & pr$rho == r, ])
  lim <- quantile(unlist(dl), c(0.005, 0.995))
  f <- "me_fig_rep_e_paired_D.png"; open_png(f, w = 2000, h = 850); op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), oma = c(1.5, 0, 0, 0))
  for (g in c("d1 = 0", "d1 > 0")) {
    plot(NA, xlim = c(1.5, 4.5), ylim = lim, xaxt = "n", xlab = "reliability rho", ylab = "D = est_W - est_Kelley", main = g)
    axis(1, at = 2:4, labels = RHO[-1]); abline(h = 0, lwd = 1.5)
    for (r in RHO[-1]) {
      violin(xpos(r) - 0.19, dl[[paste(g, "T", r)]], "grey20", lim = lim)
      violin(xpos(r) + 0.19, dl[[paste(g, "C1", r)]], "grey55", lim = lim)
    }
    if (g == "d1 = 0") legend("topleft", bty = "n", cex = 0.8, fill = tcol(c("grey20", "grey55"), 0.35),
                              border = c("grey20", "grey55"), legend = c("mu_C2 = T", "mu_C2 = C1"))
  }
  mtext("paired replications (same draws) pooled over settings (outer 1% trimmed); bar = median", side = 1, line = 0.3, outer = TRUE, cex = 0.7)
  par(op); done(f)

  # (f) true-X gap in C1 pairs vs rho, by B (mu_C2 does not affect step 1: pooled)
  Bs <- sort(unique(k$B))
  gg <- do.call(rbind, lapply(Bs, function(b) do.call(rbind, lapply(c("oracle", "W", "kelley"), function(m)
    do.call(rbind, lapply(if (m == "oracle") 1 else RHO[-1], function(r) {
      j <- if (m == "oracle") which(k$rho == 1 & k$B == b) else which(k$rho == r & k$B == b & k$method == m)
      v <- sub(ex$gap, j); v <- v[!is.na(v)]
      data.frame(B = b, m = m, rho = r, mean = mean(ex$gap[, j], na.rm = TRUE),
                 lo = quantile(v, 0.025, names = FALSE), hi = quantile(v, 0.975, names = FALSE))
    }))))))
  yl <- range(c(gg$lo, gg$hi, (1 - RHO) * max(Bs)))
  f <- "me_fig_rep_f_gap.png"; open_png(f, w = 2400, h = 700); op <- par(mfrow = c(1, length(Bs)), mar = c(4.5, 4.5, 3, 0.5))
  for (b in Bs) {
    plot(NA, xlim = rev(range(RHO)), ylim = yl, xaxt = "n", xlab = "reliability rho",
         ylab = if (b == Bs[1]) "true-X gap per C1 pair (mean, 2.5-97.5% of reps)" else "", main = sprintf("B = %.2f", b))
    axis(1, at = RHO); abline(h = 0, col = "grey60")
    for (m in c("W", "kelley")) {
      x <- rbind(gg[gg$B == b & gg$m == "oracle", ], gg[gg$B == b & gg$m == m, ]); x <- x[order(-x$rho), ]
      polygon(c(x$rho, rev(x$rho)), c(x$lo, rev(x$hi)), col = tcol(COLR[[m]], 0.15), border = NA)
      lines(x$rho, x$mean, type = "o", pch = 16, lwd = 1.8, col = COLR[[m]])
    }
    o <- gg[gg$B == b & gg$m == "oracle", ]; points(1, o$mean, pch = 15, cex = 1.3, col = COLR[["oracle"]])
    lines(RHO, (1 - RHO) * b, lty = 2, lwd = 1.5, col = "black")
    if (b == Bs[1]) legend("topleft", bty = "n", cex = 0.8, legend = c("oracle (rho = 1)", "W", "Kelley", "theory (1 - rho) B"),
                           col = c(COLR[["oracle"]], COLR[["W"]], COLR[["kelley"]], "black"), lty = c(NA, 1, 1, 2), pch = c(15, 16, 16, NA), lwd = c(NA, 1.8, 1.8, 1.5))
  }
  par(op); done(f)
}
