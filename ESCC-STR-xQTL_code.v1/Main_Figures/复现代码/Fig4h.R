# Fig4h 精细定位后距离富集 直接使用已保存的平滑曲线。
dir.create("PDF", showWarnings = FALSE)

labs <- c("APA", "Expression", "Splicing", "Methylation")
cols <- c("#CE7183", "#6488BB", "#B56BB6", "#E7A161")
d <- lapply(c("Fig4h_精细定位后距离_APA距离曲线.csv", "Fig4h_精细定位后距离_表达距离曲线.csv",
  "Fig4h_精细定位后距离_剪接距离曲线.csv", "Fig4h_精细定位后距离_甲基化距离曲线.csv"),
  read.csv, check.names = FALSE)

draw <- function() {
  par(family = "Arial", ps = 11, mar = c(4.3, 4.4, 3, 0.7), mgp = c(2.7, 0.65, 0), tcl = -0.25)
  plot.new()
  plot.window(xlim = c(-510, 510), ylim = c(-0.25, 3.92), xaxs = "i", yaxs = "i")
  for (i in 1:4) {
    z <- d[[i]]
    b <- 4 - i
    p <- max(z$smoothed)
    v <- 0.7 * z$smoothed/p
    polygon(c(z$bin_center_kb, rev(z$bin_center_kb)), c(b + v, rep(b, nrow(z))), col = adjustcolor(cols[i],
      0.19), border = NA)
    lines(z$bin_center_kb, b + v, col = cols[i], lwd = 1.15)
    axis(2, at = b + c(0, 0.35, 0.7), labels = sprintf("%.1f", c(0, p/2, p)), las = 1, cex.axis = 0.9)
    text(-477, b + 0.75, labs[i], adj = c(0, 0), cex = 1)
  }
  text(480, 3.75, "PIP > 0.3", adj = c(1, 0), cex = 0.95)
  axis(1, at = seq(-400, 400, 200), cex.axis = 0.95)
  box(lwd = 0.8)
  title(main = "Fine-mapped STR-xQTL", xlab = "Distance to regulatory site (kb)", ylab = "Fold enrichment",
    font.main = 1, cex.main = 1.1)
  mtext("h", 3, line = 1.1, adj = -0.16, cex = 1.35)
}
cairo_pdf("PDF/Fig4h.pdf", width = 4.8, height = 6.2, family = "Arial")
draw()
dev.off()
