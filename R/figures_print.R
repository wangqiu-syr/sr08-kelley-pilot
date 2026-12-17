# figures_print.R -- the figures of the report (report/report.md) and of docs/figure_notes.md, for print.
# Draws report Figures 1-6 and Supplementary Figures S1-S4 from the pilot results:
#   6.5 in wide, 300 dpi, base text 9 pt (smallest text 8.1 pt at print size), paper symbols
#   (no code labels), no in-image figure titles, legends in their own row (no overlap),
#   colours as in the original figures: W red, Kelley score blue, true X black.
# Reads results/me/ (read-only); writes PNGs to report/figures/ (Figures 1-6) and docs/figures/ (S1-S4).
#   me_summary_short.csv  cell means by method x rho x B x d1 x mu_C2  (Figure 1)
#   results_full.rds      one row per condition (Figures 2-4)
#   reps_extract.rds      per-replication estimate, CI-covers-0 and C1-pair gap (Figures 6, S1-S4)
#   settings_v4/          per-replication checkpoints of the three Figure 5 conditions
# Figures 2-4, 6, S1, S2 and S3 leave out the 60 conditions with a = 0 at delta1 = 0 (240 conditions remain
# there; all 1,500 at delta1 > 0): with a = 0 and delta1 = 0 the outcome is constant, every estimate
# is 0 and every interval counts as covering, so these conditions carry no information on bias or coverage.
# Differences from the original figures (R/me_plots.R):
#   violins (Figures 6, S1) use ALL replications instead of a 20,000 subsample, so no random numbers
#   are drawn and the bars match the medians in docs/figure_numbers.md. The kernel
#   bandwidth is fixed at the rule-of-thumb value for a 20,000-point sample, so the shapes are
#   smoothed as in the original figures rather than dominated by the spike of exact zeros.
# Run from the repository root after R/sr08_me.R, R/me_summarize.R and R/me_plots.R (which builds
# results/me/reps_extract.rds from settings_v4/):
#   Rscript R/figures_print.R [results folder, default results/me]
args <- commandArgs(TRUE)
src  <- if (length(args)) args[1] else file.path("results", "me")
fig  <- file.path("report", "figures"); dir.create(fig, recursive = TRUE, showWarnings = FALSE)
sup  <- file.path("docs", "figures");   dir.create(sup, recursive = TRUE, showWarnings = FALSE)
fpath <- function(file) file.path(if (startsWith(file, "figS")) sup else fig, file)   # S1-S4 go to docs/figures/
for (f in c("me_summary_short.csv", "results_full.rds", "reps_extract.rds", "settings_v4"))
  if (!file.exists(file.path(src, f))) stop(file.path(src, f), " not found: run R/sr08_me.R full, R/me_summarize.R and R/me_plots.R first")

RHO  <- c(1, 0.9, 0.8, 0.7)
COL  <- c(W = "#D7191C", kelley = "#2C5FB8", truex = "black")
LIGHT <- c(W = "#F2A3A4", kelley = "#A9BFE8")
LTY  <- c(T = 1, C1 = 2)
tcol <- function(col, a) adjustcolor(col, alpha.f = a)
PT   <- 9                                     # base point size; every cex below is >= 0.9

open_png <- function(file, h) png(fpath(file), width = 6.5, height = h, units = "in",
                                  res = 300, pointsize = PT, type = "cairo")
done <- function(file) { dev.off(); cat("wrote", fpath(file), "\n") }
par_std <- function(...) par(cex = 1, cex.axis = 1, cex.lab = 1, cex.main = 1, font.main = 1,
                             mgp = c(2.1, 0.6, 0), tcl = -0.3, las = 1, ...)
xlab_rho <- expression("Reliability, " * rho)
lab_d1 <- list("d1 = 0" = expression(delta[1] == 0 ~ "(d model correct)"),
               "d1 > 0" = expression(delta[1] > 0 ~ "(d model misspecified)"))
ytitle <- function(y) title(ylab = y, line = 3.3)
rho_axis <- function() axis(1, at = RHO, labels = c("1", ".9", ".8", ".7"))
legend_row <- function(...) { par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", bty = "n", cex = 1, xpd = NA, ...) }

# legend entries for method x C2 location
LEG4 <- list(legend = c(expression("W, " * mu[C2] == mu[T]), expression("W, " * mu[C2] == mu[C1]),
                        expression("Kelley score, " * mu[C2] == mu[T]), expression("Kelley score, " * mu[C2] == mu[C1])),
             col = COL[c("W", "W", "kelley", "kelley")], lty = LTY[c("T", "C1", "T", "C1")])

# ---------------------------------------------------------------------------------------------
s <- read.csv(file.path(src, "me_summary_short.csv"), stringsAsFactors = FALSE)
s$d1g <- ifelse(s$d1 == 0, "d1 = 0", "d1 > 0")
avg <- function(v, by) aggregate(s[v], s[by], mean)

lines_panel <- function(d, v, ylim, ylab, main, ref = NULL, reflty = 1) {
  plot(NA, xlim = rev(range(RHO)), ylim = ylim, xaxt = "n", xlab = xlab_rho, ylab = "", main = main); ytitle(ylab)
  rho_axis(); if (!is.null(ref)) abline(h = ref, col = "grey40", lty = reflty)
  for (m in c("W", "kelley")) for (g in names(LTY)) {
    x <- d[d$method == m & d$mu_C2 == g, ]; x <- x[order(-x$rho), ]
    lines(x$rho, x[[v]], type = "o", pch = 16, lwd = 1.6, col = COL[[m]], lty = LTY[[g]])
  }
  o <- d[d$rho == 1, ][1, ]; points(1, o[[v]], pch = 15, cex = 1.2, col = COL[["truex"]])
}
two_panel <- function(file, d, v, ylim, ylab, ref, reflty = 1) {
  open_png(file, 3.4); layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 0.2))
  par_std(mar = c(3.4, 4.6, 1.8, 0.8))
  for (k in names(lab_d1)) lines_panel(d[d$d1g == k, ], v, ylim, ylab, lab_d1[[k]], ref, reflty)
  legend_row(legend = c("True X", LEG4$legend), col = c(COL[["truex"]], LEG4$col),
             lty = c(NA, LEG4$lty), pch = c(15, 16, 16, 16, 16), lwd = 1.6, ncol = 3, seg.len = 2.5)
  done(file)
}

# Figures 2-4 use the informative conditions only (a = 0 left out at delta1 = 0; see the header)
f <- readRDS(file.path(src, "results_full.rds")); f <- f[!(f$d1 == 0 & f$a == 0), ]
f$d1g <- ifelse(f$d1 == 0, "d1 = 0", "d1 > 0")
tx <- f[f$rho == 1, ]                          # true X: one run per base condition, drawn on every line
f <- rbind(f[f$rho < 1, ], do.call(rbind, lapply(c("W", "kelley"), function(m) do.call(rbind,
  lapply(c("T", "C1"), function(mu) transform(tx, method = m, mu_C2 = mu))))))
avg_info <- function(v) aggregate(f[v], f[c("d1g", "method", "mu_C2", "rho")], mean)

# Figure 2: signed bias
d <- avg_info("bias")
two_panel("fig02_bias.png", d, "bias", range(c(0, d$bias)) + c(-0.01, 0.01), "Signed ATT bias", 0)

# Figure 1: true-X gap in C1 pairs by B
d <- avg(c("xgap_c1"), c("B", "method", "rho")); Bs <- sort(unique(d$B))
gap_panels <- function(file, getx, ylim, ylab, bands = NULL) {
  open_png(file, 4.6); layout(matrix(1:6, 2, byrow = TRUE))
  par_std(mar = c(3.4, 4.6, 1.8, 0.6))
  for (b in Bs) {
    plot(NA, xlim = rev(range(RHO)), ylim = ylim, xaxt = "n", xlab = xlab_rho, ylab = "",
         main = bquote(italic(B) == .(sprintf("%.2f", b)))); ytitle(ylab)
    rho_axis(); abline(h = 0, col = "grey60")
    for (m in c("W", "kelley")) {
      x <- getx(b, m)
      if (!is.null(bands)) polygon(c(x$rho, rev(x$rho)), c(x$lo, rev(x$hi)), col = tcol(COL[[m]], 0.15), border = NA)
      lines(x$rho, x$mean, type = "o", pch = 16, lwd = 1.6, col = COL[[m]])
    }
    lines(RHO, (1 - RHO) * b, lty = 2, lwd = 1.4)
    points(1, getx(b, "W")$mean[1], pch = 15, cex = 1.2, col = COL[["truex"]])
  }
  par(mar = c(0, 0, 0, 0)); plot.new()
  leg <- c("True X", "W", "Kelley score", expression("Theory for W, " * (1 - rho) * italic(B)))
  if (!is.null(bands)) leg <- c(leg, "2.5%-97.5% of replications")
  legend("center", bty = "n", legend = leg, col = c(COL[["truex"]], COL[["W"]], COL[["kelley"]], "black", if (!is.null(bands)) "grey50"),
         lty = c(NA, 1, 1, 2, if (!is.null(bands)) NA), pch = c(15, 16, 16, NA, if (!is.null(bands)) 15),
         pt.cex = c(1.2, 1, 1, 1, if (!is.null(bands)) 2), lwd = 1.6, seg.len = 2.5, y.intersp = 1.3)
  done(file)
}
getx2 <- function(b, m) { x <- d[d$B == b & d$method == m, ]; x <- x[order(-x$rho), ]; data.frame(rho = x$rho, mean = x$xgap_c1) }
gap_panels("fig01_gap.png", getx2, c(0, 0.46), "True-X gap, C1 pairs")

# Figure 3: coverage
d <- avg_info("coverage")
two_panel("fig03_coverage.png", d, "coverage", c(20, 100), "Coverage of 95% interval, %", 95, 2)

# Figure 4: bias split into C1-pair and C2-match parts
d <- avg_info(c("bias", "bias_c1", "bias_c2"))
open_png("fig04_split.png", 6.0); layout(matrix(c(1, 2, 3, 4, 5, 5), 3, byrow = TRUE), heights = c(1, 1, 0.22))
par_std(mar = c(4.2, 4.6, 1.8, 0.6))
yl <- range(c(0, d$bias_c1, d$bias_c2, d$bias)) * 1.1
mu_lab <- list(T = quote(mu[C2] == mu[T]), C1 = quote(mu[C2] == mu[C1]))
d1_lab <- list("d1 = 0" = quote(delta[1] == 0), "d1 > 0" = quote(delta[1] > 0))
for (k in names(d1_lab)) for (g in c("T", "C1")) {
  x <- d[d$d1g == k & d$mu_C2 == g & !(d$rho == 1 & d$method == "kelley"), ]
  x <- x[order(-x$rho, match(x$method, c("W", "kelley"))), ]
  cols <- rbind(ifelse(x$rho == 1, "grey75", LIGHT[x$method]), ifelse(x$rho == 1, "grey25", COL[x$method]))
  bp <- barplot(rbind(x$bias_c1, x$bias_c2), beside = TRUE, col = cols, border = NA, ylim = yl,
                ylab = "", names.arg = rep("", nrow(x)),
                main = bquote(.(d1_lab[[k]]) * ",  " * .(mu_lab[[g]]))); ytitle("Signed ATT bias")
  lab <- ifelse(x$rho == 1, "True X", paste0(sub("^0", "", sprintf("%.1f", x$rho)), "\n", ifelse(x$method == "W", "W", "K")))
  mtext(lab, side = 1, at = colMeans(bp), line = ifelse(x$rho == 1, 0.5, 1.1), cex = 0.9, padj = 0)
  abline(h = 0); points(colMeans(bp), x$bias, pch = 18, cex = 1.3)
}
legend_row(legend = c("W: C1 pairs", "W: C2 matches", "K: C1 pairs", "K: C2 matches",
                      "True X: C1 pairs", "True X: C2 matches", "Total bias"),
           fill = c(LIGHT[["W"]], COL[["W"]], LIGHT[["kelley"]], COL[["kelley"]], "grey75", "grey25", NA),
           border = NA, pch = c(rep(NA, 6), 18), ncol = 4, text.width = NULL)
done("fig04_split.png")

# ---------------------------------------------------------------------------------------------
# Replication-level figures
ex <- readRDS(file.path(src, "reps_extract.rds")); k <- ex$key
k$d1g <- ifelse(k$d1 == 0, "d1 = 0", "d1 > 0"); nr <- nrow(ex$est)
cm <- colMeans(ex$est); cv <- apply(ex$est, 2, var); pc <- colMeans(ex$cov)
info <- !(k$a == 0 & k$d1 == 0)                # Figures 6 and S1-S3: a = 0 left out at delta1 = 0
grp <- function(g, mu, m, r) if (r == 1) which(k$rho == 1 & k$d1g == g & info) else
  which(k$rho == r & k$d1g == g & k$mu_C2 == mu & k$method == m & info)
agg <- do.call(rbind, lapply(names(lab_d1), function(g) do.call(rbind, lapply(c("T", "C1"), function(mu)
  do.call(rbind, lapply(c("W", "kelley"), function(m) do.call(rbind, lapply(RHO, function(r) {
    j <- grp(g, mu, m, r); S <- length(j)
    data.frame(d1g = g, mu_C2 = mu, method = m, rho = r, bias = mean(cm[j]), mcse_b = sqrt(sum(cv[j]) / nr) / S,
               cov = 100 * mean(pc[j]), mcse_c = 100 * sqrt(sum(pc[j] * (1 - pc[j])) / nr) / S)
  }))))))))

violin <- function(x, v, col, lim, w = 0.2) {
  md <- median(v)                                  # median of all replications (as in docs/figure_numbers.md)
  v <- v[v >= lim[1] & v <= lim[2]]                 # the shape shows the trimmed range
  bw <- 0.9 * min(sd(v), IQR(v) / 1.34) * 20000^(-1/5)     # bandwidth of a 20,000-point sample (as in the original)
  if (!is.finite(bw) || bw <= 0) bw <- 0.9 * sd(v) * 20000^(-1/5)
  dd <- density(v, bw = bw, n = 512, from = min(v), to = max(v))
  h <- dd$y / max(dd$y) * w
  polygon(c(x - h, rev(x + h)), c(dd$x, rev(dd$x)), col = tcol(col, 0.35), border = col)
  segments(x - w * 0.6, md, x + w * 0.6, md, col = col, lwd = 2)
}
xpos <- function(r) match(r, RHO)

# Supplementary Figure S1: distribution of estimates (all replications, outer 1% trimmed)
lim <- quantile(as.vector(ex$est[, info]), c(0.005, 0.995))
open_png("figS1_estimates.png", 3.4); layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 0.16))
par_std(mar = c(3.4, 4.6, 1.8, 0.8))
for (g in names(lab_d1)) {
  plot(NA, xlim = c(0.5, 4.5), ylim = lim, xaxt = "n", xlab = xlab_rho, ylab = "", main = lab_d1[[g]]); ytitle("ATT estimate (truth = 0)")
  axis(1, at = 1:4, labels = c("1", ".9", ".8", ".7")); abline(h = 0, lwd = 1.2)
  violin(1, as.vector(ex$est[, which(k$rho == 1 & k$d1g == g & info)]), COL[["truex"]], lim)
  for (r in RHO[-1]) for (m in c("W", "kelley"))
    violin(xpos(r) + if (m == "W") -0.19 else 0.19, as.vector(ex$est[, which(k$rho == r & k$d1g == g & k$method == m & info)]), COL[[m]], lim)
}
legend_row(legend = c("True X", "W", "Kelley score"), fill = tcol(COL[c("truex", "W", "kelley")], 0.35),
           border = COL[c("truex", "W", "kelley")], ncol = 3)
done("figS1_estimates.png")

# Supplementary Figures S2 and S3: bias and coverage with Monte Carlo bands
band_fig <- function(file, v, se, ylim, ylab, ref, reflty) {
  open_png(file, 3.4); layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 0.2))
  par_std(mar = c(3.4, 4.6, 1.8, 0.8))
  for (g in names(lab_d1)) {
    dd <- agg[agg$d1g == g, ]
    plot(NA, xlim = rev(range(RHO)), ylim = ylim, xaxt = "n", xlab = xlab_rho, ylab = "", main = lab_d1[[g]]); ytitle(ylab)
    rho_axis(); abline(h = ref, col = "grey40", lty = reflty)
    for (m in c("W", "kelley")) for (mu in names(LTY)) {
      x <- dd[dd$method == m & dd$mu_C2 == mu, ]; x <- x[order(-x$rho), ]
      polygon(c(x$rho, rev(x$rho)), c(x[[v]] - 1.96 * x[[se]], rev(x[[v]] + 1.96 * x[[se]])), col = tcol(COL[[m]], 0.25), border = NA)
      lines(x$rho, x[[v]], lwd = 1.6, col = COL[[m]], lty = LTY[[mu]])
      points(x$rho[x$rho < 1], x[[v]][x$rho < 1], pch = 16, col = COL[[m]])
    }
    points(1, dd[dd$rho == 1, v][1], pch = 15, cex = 1.2, col = COL[["truex"]])
  }
  legend_row(legend = c("True X", LEG4$legend), col = c(COL[["truex"]], LEG4$col),
             lty = c(NA, LEG4$lty), pch = c(15, 16, 16, 16, 16), lwd = 1.6, ncol = 3, seg.len = 2.5)
  done(file)
}
band_fig("figS2_bias_mcse.png", "bias", "mcse_b", range(c(0, agg$bias)) + c(-0.01, 0.01), "Signed ATT bias", 0, 1)
band_fig("figS3_coverage_mcse.png", "cov", "mcse_c", c(20, 100), "Coverage of 95% interval, %", 95, 2)

# Figure 5: zip plot, one condition
pick <- function(rho, m) k$id[which(k$rho == rho & k$B == 1 & k$s2t == 1.5 & k$a == 0.5 & k$d1 == 0 &
                                    k$Nt == 100 & k$ratio == 2 & (rho == 1 | (k$method == m & k$mu_C2 == "C1")))]
zids <- c(truex = pick(1, "W"), W = pick(0.7, "W"), kelley = pick(0.7, "kelley"))
zr <- lapply(zids, function(i) readRDS(file.path(src, "settings_v4", sprintf("setting_%05d.rds", i)))$reps)
xl <- range(unlist(lapply(zr, function(r) c(r$lo, r$hi))))
ttl <- list(truex = quote("True X (" * rho == 1 * ")"), W = quote("W (" * rho * " = .7)"), kelley = quote("Kelley score (" * rho * " = .7)"))
open_png("fig05_zip.png", 3.4); layout(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), heights = c(1, 0.14))
par_std(mar = c(3.4, 4.6, 2.6, 0.6))
for (m in names(zr)) {
  r <- zr[[m]]; r <- r[order(abs(r$est) / sqrt(r$T)), ]; y <- 100 * seq_len(nrow(r)) / nrow(r)
  cv1 <- r$lo <= 0 & 0 <= r$hi
  plot(NA, xlim = xl, ylim = c(0, 100), xlab = "95% interval for the ATT",
       ylab = if (m == "truex") expression("Centile of " * "|" * italic(z) * "|") else "",
       main = bquote(atop(.(ttl[[m]]), "coverage " * .(sprintf("%.1f%%", 100 * mean(cv1))))))
  segments(r$lo, y, r$hi, y, col = ifelse(cv1, tcol(COL[[m]], 0.3), COL[[m]]), lwd = 0.8)
  abline(v = 0, lwd = 1.2); abline(h = 95, lty = 2, col = "grey40")
}
legend_row(legend = c("Interval covers 0 (faint)", "Interval misses 0 (solid)", "95th centile"),
           col = c(tcol("grey20", 0.3), "grey20", "grey40"), lty = c(1, 1, 2), lwd = c(2, 2, 1), ncol = 3, seg.len = 2.5)
done("fig05_zip.png")

# Figure 6: paired differences Delta = W estimate - Kelley-score estimate (all pairs; D in the code)
key <- function(b, r, mu, m) match(paste(b, r, mu, m), paste(k$base_id, k$rho, k$mu_C2, k$method))
Dall <- function(g, mu, r) {
  w <- which(k$rho == r & k$d1g == g & k$mu_C2 == mu & k$method == "W" & info)
  as.vector(ex$est[, w] - ex$est[, key(k$base_id[w], r, mu, "kelley")])
}
dl <- list(); for (g in names(lab_d1)) for (mu in c("T", "C1")) for (r in RHO[-1]) dl[[paste(g, mu, r)]] <- Dall(g, mu, r)
lim <- quantile(unlist(dl, use.names = FALSE), c(0.005, 0.995))
GR <- c(T = "grey20", C1 = "grey60")
open_png("fig06_paired_D.png", 3.4); layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 0.16))
par_std(mar = c(3.4, 4.8, 1.8, 0.8))
for (g in names(lab_d1)) {
  plot(NA, xlim = c(1.5, 4.5), ylim = lim, xaxt = "n", xlab = xlab_rho, ylab = "", main = lab_d1[[g]]); ytitle(expression(Delta == "W estimate" - "Kelley-score estimate"))
  axis(1, at = 2:4, labels = c(".9", ".8", ".7")); abline(h = 0, lwd = 1.2)
  for (r in RHO[-1]) for (mu in c("T", "C1")) violin(xpos(r) + if (mu == "T") -0.19 else 0.19, dl[[paste(g, mu, r)]], GR[[mu]], lim)
}
legend_row(legend = c(expression(mu[C2] == mu[T]), expression(mu[C2] == mu[C1])), fill = tcol(GR, 0.35), border = GR, ncol = 2)
done("fig06_paired_D.png")

# Supplementary Figure S4: true-X gap per C1 pair across replications, mean and 2.5-97.5% quantiles
gg <- do.call(rbind, lapply(Bs, function(b) do.call(rbind, lapply(c("truex", "W", "kelley"), function(m)
  do.call(rbind, lapply(if (m == "truex") 1 else RHO[-1], function(r) {
    j <- if (m == "truex") which(k$rho == 1 & k$B == b) else which(k$rho == r & k$B == b & k$method == m)
    v <- as.vector(ex$gap[, j]); v <- v[!is.na(v)]
    data.frame(B = b, m = m, rho = r, mean = mean(v), lo = quantile(v, 0.025, names = FALSE), hi = quantile(v, 0.975, names = FALSE))
  }))))))
getx10 <- function(b, m) { x <- rbind(gg[gg$B == b & gg$m == "truex", ], gg[gg$B == b & gg$m == m, ]); x[order(-x$rho), ] }
gap_panels("figS4_gap_reps.png", getx10, range(c(gg$lo, gg$hi, 0.46)), "True-X gap per C1 pair", bands = TRUE)
write.csv(gg, file.path(sup, "figS4_values.csv"), row.names = FALSE)

writeLines(c(capture.output(sessionInfo())), file.path(fig, "sessionInfo.txt"))
cat("done\n")
