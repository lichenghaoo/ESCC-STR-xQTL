# The 25 normalized readings come from the experimental worksheet, one row per measurement.
# x_offset reproduces only the horizontal positions of points in the final layout.
d <- read.csv("Fig5g_荧光素酶.csv", fileEncoding = "UTF-8")
repeats <- c(0, 5, 10, 15, 20)
stopifnot(nrow(d) == 25, all(table(factor(d$AC_repeats, repeats), factor(d$replicate, 1:5)) == 1))
groups <- split(d$relative_luminescence, factor(d$AC_repeats, levels = repeats))
means <- vapply(groups, mean, numeric(1))
sem <- vapply(groups, function(x) sd(x) / sqrt(length(x)), numeric(1))
fills <- c("#C9CED5", "#A5B7D7", "#D9B6CF", "#E8AD79", "#D86E74")
dots <- c("#7ECF92", "#527BAE", "#8966A8", "#C88746", "#B74754")
centres <- 77.16 + 28.199 * (0:4)
to_y <- function(value) 629.45 - 78.51 * value
label <- function(x, y, s, size, adj = c(0.5, 0.5), ...) {
  text(x, y, s, cex = size / 12, adj = adj, ...)
}

dir.create("PDF", showWarnings = FALSE)
cairo_pdf("PDF/Fig5g.pdf", width = 204 / 72, height = 171 / 72, family = "Arial", pointsize = 12)
par(mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = "butt", xpd = NA)
plot.new()
plot.window(c(8, 212), c(645, 474))
label(125, 479.5, "Luciferase reporter (ABHD11-AS1 promoter)", 7.67)
segments(71.4, 509.4, 174.5, 509.4, lwd = 1.3, col = "#443F3D")
rect(81.8, 505, 122.7, 513.4, col = "#95C2C7", border = "#00666B", lwd = 1)
rect(130.0, 505, 161.2, 513.4, col = "#F6C77F", border = "#443F3D", lwd = 1)
label(102.2, 509.3, "STR construct", 5.97)
label(145.7, 509.3, "Luciferase", 5.97)
lines(c(91.3, 101.7, 112.1), c(500.4, 507.1, 500.4), col = "#00666B", lwd = 1.55)
label(102.0, 496.4, expression(bold("(AC)"[n])), 5.97, col = "#B5364A")
label(116.5, 496.4, "n = 0,5,10,15,20", 5.97, adj = c(0, 0.5))

rect(centres - 9.4, to_y(means), centres + 9.4, to_y(0), border = NA, col = fills)
segments(centres, to_y(means - sem), centres, to_y(means + sem), lwd = 0.75)
for (v in list(means - sem, means + sem))
  segments(centres - 4.67, to_y(v), centres + 4.67, to_y(v), lwd = 0.75)
ix <- match(d$AC_repeats, repeats)
symbols(centres[ix] + 28.199 * d$x_offset, to_y(d$relative_luminescence),
        circles = rep(1.45, nrow(d)), inches = FALSE, add = TRUE, fg = NA, bg = dots[ix])
segments(58.36, to_y(0), 208.86, to_y(0), lwd = 1.05)
segments(58.36, to_y(0), 58.36, to_y(1.25), lwd = 1.05)
ticks <- seq(0, 1.25, 0.25)
segments(55.97, to_y(ticks), 58.36, to_y(ticks))
label(53.8, to_y(ticks), sprintf("%.2f", ticks), 7.67, adj = c(1, 0.5))
segments(centres, to_y(0), centres, to_y(0) + 2)
for (i in seq_along(repeats)) label(centres[i], 638.6, bquote("(AC)"[.(repeats[i])]), 7.67)
label(26.7, 581.0, "Relative luminescence", 9.38, srt = 90)

# Adjacent-pair annotations transcribed from the experimenter's original plot.
# The original test output and multiplicity adjustment were not provided.
stars <- c("***", "**", "***", "***")
y_top <- c(542.20, 548.01, 553.08, 565.51)
y_left <- c(545.15, 553.79, 558.15, 577.93)
y_right <- c(553.79, 558.19, 577.93, 594.59)
for (i in seq_along(stars)) {
  left <- centres[i] + c(0, 1.22, 1.27, 1.22)[i]
  right <- centres[i + 1] - c(1.27, 1.28, 1.33, 0)[i]
  lines(c(left, left, right, right), c(y_left[i], y_top[i], y_top[i], y_right[i]), lwd = 0.9)
  label(mean(c(left, right)), y_top[i] - 1.8, stars[i], 8.8)
}
invisible(dev.off())
