# Data contain one enrichment odds ratio, confidence interval and one-sided nominal P per row.
plot_immune_forest <- function(d, outfile, guide = rep(1, 3)) {
  cells <- c("CD4+ T cell", "CD8+ T cell", "NK-T cell")
  qt <- c("aQTL", "eQTL", "sQTL", "mQTL")
  stopifnot(nrow(d) == 12L, all(table(factor(d$cell_type, cells), factor(d$QTL_type, qt)) == 1),
            all(is.finite(as.matrix(d[c("OR", "CI_low", "CI_high", "P")]))),
            all(d$CI_low <= d$OR & d$OR <= d$CI_high), all(d$P >= 0 & d$P <= 1))
  dots <- c("#EFB4B5", "#9DB4D4", "#CE9DC9", "#EDB98E")
  line_col <- c("#AD6C75", "#5D7CA0", "#96689D", "#AF7E56")
  p_col <- c("#85585E", "#4E6581", "#78567D", "#8D6543")

  grDevices::cairo_pdf(outfile, width = 575/72, height = 148/72, family = "Arial", pointsize = 10)
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", xpd = NA, lend = "butt")
  plot.new()
  plot.window(c(-6, 569), c(148, 0))
  for (k in seq_along(cells)) {
    tab <- d[d$cell_type == cells[k], ]
    tab <- tab[match(qt, tab$QTL_type), ]
    last_tick <- 2 * ceiling(max(tab$CI_high) / 2)
    left <- 27 + 189 * (k - 1)
    right <- left + 113
    scale_or <- function(a) left + 4 + 104.4 * a / last_tick
    y <- 34 + 23.0 * (0:3)
    top <- 17.5
    bottom <- 119.5
    segments(scale_or(guide[k]), top, scale_or(guide[k]), bottom, col = "grey60", lty = "33", lwd = 0.85)
    segments(scale_or(tab$CI_low), y, scale_or(tab$CI_high), y, col = line_col, lwd = 1.0)
    for (limit in list(tab$CI_low, tab$CI_high)) {
      segments(scale_or(limit), y - 1.85, scale_or(limit), y + 1.85, col = line_col, lwd = 1.0)
    }
    symbols(scale_or(tab$OR), y, circles = rep(2.75, 4), inches = FALSE, add = TRUE, fg = NA, bg = dots)
    rect(left, top, right, bottom, border = "black", lwd = 0.95)
    ticks <- seq(0, last_tick, 2)
    segments(scale_or(ticks), bottom, scale_or(ticks), bottom + 3.3, lwd = 0.85)
    segments(left - 2.8, y, left, y, lwd = 0.85)
    text(scale_or(ticks), bottom + 8.0, ticks, cex = 0.83)
    text(left - 4.2, y, qt, adj = c(1, 0.5), cex = 0.86)
    text((left + right)/2, 8.5, cells[k], cex = 1)
    text((left + right)/2, 139, "Odds ratio (95% CI)", cex = 1)
    text(right + 17, 12.0, "P", font = 3L, cex = 1)
    text(right + 17, y, sprintf("%.4f", tab$P), col = p_col, cex = 0.83)
  }
}

dir.create("PDF", showWarnings = FALSE)
checks <- file.path("PDF", "按数据核对")
dir.create(checks, showWarnings = FALSE)
data <- read.csv("Fig3c_免疫细胞富集.csv", fileEncoding = "UTF-8")
# Use the OR = 1 null reference in all three panels.
plot_immune_forest(data, "PDF/Fig3c.pdf")
plot_immune_forest(data, file.path(checks, "Fig3c_OR1参考线.pdf"))
