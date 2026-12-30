# Figure 2. Needs output/03_team_scores.csv and output/03_football_groups.csv (script 03)
d <- read.csv("output/03_team_scores.csv", fileEncoding = "UTF-8"); r <- read.csv("output/03_football_groups.csv")
k <- c("lateral", "backward", "forward", "shot"); lab <- c("Lateral pass", "Backward pass", "Forward pass", "Shot")
men <- d$tournament == "Men 2022"; blue <- "#257de0"; orange <- "#f47230"; ink <- "#191919"; soft <- "#666666"
cairo_pdf("figures/figure2_groups.pdf", width = 6.5, height = 4.7, pointsize = 11.5)   # smallest text, 10 points
layout(matrix(1:2, 1), widths = c(1.75, 1)); par(oma = c(2.3, 0, 0, 0), family = "Helvetica", mgp = c(2.2, .6, 0), tcl = -.25, col.axis = soft, fg = soft)
par(mar = c(4, 6.8, 3.6, .3)); plot(NA, xlim = c(-1.4, 2.4), ylim = c(.4, 4.6), yaxt = "n", ylab = "", xlab = "", bty = "n")
abline(v = 0, col = "#bbbbbb"); set.seed(1); y <- 4:1
for (i in 1:4) for (g in 1:2) { x <- d[[k[i]]][if (g == 1) men else !men]; h <- y[i] + c(.2, -.2)[g]
  points(x, h + runif(32, -.1, .1), pch = c(21, 24)[g], bg = adjustcolor(c(blue, orange)[g], .55), col = "white", cex = c(1, .9)[g], lwd = .5)
  segments(mean(x), h - .17, mean(x), h + .17, col = ink, lwd = 2.2) }
axis(2, y, lab, las = 1, tick = FALSE, col.axis = ink); mtext("Score of each team", 1, 2.1, col = ink); mtext("(log odds ratio)", 1, 3.1, col = ink)
mtext("A. Teams", 3, 2, adj = 0, font = 2, col = ink)
legend(-3.1, 5.32, c("Men, 2022", "Women, 2023", "Mean"), pch = c(21, 24, NA), pt.bg = c(blue, orange, NA), col = c("white", "white", ink), lty = c(NA, NA, 1), lwd = c(.5, .5, 2.2), seg.len = 1, horiz = TRUE, text.width = c(1.15, 1.5, .5), bty = "n", xpd = NA, text.col = ink, cex = .9)
par(mar = c(4, 1, 3.6, 1)); plot(NA, xlim = c(-.45, .45), ylim = c(.4, 4.6), yaxt = "n", ylab = "", xlab = "", bty = "n"); abline(v = 0, col = "#bbbbbb")
segments(r$low, y, r$high, y, col = ink, lwd = 1.5); points(r$diff, y, pch = 21, bg = ink, col = "white", cex = 1.4)
p <- sub("^0", "", sprintf("%.3f", r$p_holm)); for (i in 1:4) text(r$diff[i], y[i] + .27, bquote(italic(p) == .(p[i])), cex = .88, col = ink)
mtext("Men minus women", 1, 2.1, col = ink); mtext("(95% CI)", 1, 3.1, col = ink); mtext("B. Differences", 3, 2, adj = 0, font = 2, col = ink)
# Logo required by the user agreement of StatsBomb. The image is not distributed here: save it as figures/statsbomb_logo.png
logo <- "figures/statsbomb_logo.png"
if (file.exists(logo) && requireNamespace("png", quietly = TRUE)) {
  im <- png::readPNG(logo); par(fig = c(0, 1, 0, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE)
  plot(NA, xlim = c(0, 6.5), ylim = c(0, 4.7), xaxs = "i", yaxs = "i", axes = FALSE, ann = FALSE)
  w <- 1.25; rasterImage(im, 6.4 - w, .06, 6.4, .06 + w * nrow(im) / ncol(im)); text(6.32 - w, .06 + w * nrow(im) / ncol(im) / 2, "Data:", adj = 1, col = ink, cex = .88)
}
invisible(dev.off())
