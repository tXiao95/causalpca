# From the project root: Rscript code/ATL-AA/plot_birthweight_contrasts.R
out_dir <- "results/jasa-initial-submission/ATL-AA"
d <- read.csv(file.path(out_dir, "percentile_contrasts.csv"))
stopifnot(identical(d$contrast, c("90th minus 10th", "75th minus 25th")),
          all(d$lower95 <= d$grams & d$grams <= d$upper95))

# Lay out labels, intervals and estimates in separate regions of one canvas.
pdf(file.path(out_dir, "birthweight_percentile_contrasts.pdf"),
    width = 8.1, height = 1.10, family = "Helvetica", pointsize = 11)
par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
plot.new()
plot.window(c(0, 1), c(0, 1))
map <- function(g) 0.29 + (g + 160) / 200 * 0.41
y <- c(0.62, 0.37)
ink <- "#173F63"
text(0.02, 0.90, "PFAS percentile change", adj = 0, font = 2)
text(0.50, 0.90, "Birthweight change (g)", font = 2)
text(0.715, 0.90, "Estimate (95% CI)", adj = 0, font = 2)
segments(map(0), 0.24, map(0), 0.77, col = "#858B91", lty = 2)
segments(map(d$lower95), y, map(d$upper95), y, col = ink, lwd = 1.8)
for (end in list(d$lower95, d$upper95))
  segments(map(end), y - 0.045, map(end), y + 0.045, col = ink)
points(map(d$grams), y, pch = 19, col = ink)
text(0.02, y, d$contrast, adj = 0)
text(0.715, y, sprintf("%.1f (%.1f, %.1f)", d$grams, d$lower95, d$upper95), adj = 0)
ticks <- c(-150, -100, -50, 0, 25)
segments(map(-150), 0.21, map(25), 0.21, col = "#89919A")
segments(map(ticks), 0.18, map(ticks), 0.21, col = "#89919A")
text(map(ticks), 0.08, ticks, cex = 0.85)
dev.off()
