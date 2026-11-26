# Pearson's chi-squared test on the two-by-two count table, without continuity correction.
plot_clinical <- function(file, categories, colors, title, outfile) {
  dat <- read.csv(file, fileEncoding = "UTF-8")
  dat$group <- factor(dat$group, levels = c("STR-Ref", "STR-Exp"))
  dat$category <- factor(dat$category, levels = categories)
  counts <- xtabs(n ~ group + category, data = dat)
  stopifnot(nrow(dat) == 4L, all(table(dat$group, dat$category) == 1),
            all(rowSums(counts) == c(40, 108)))
  pct <- 100 * prop.table(counts, margin = 1)
  p <- chisq.test(counts, correct = FALSE)$p.value
  label <- matrix(sprintf("%.1f%%", as.vector(pct)), nrow = nrow(counts), dimnames = dimnames(counts))

  cairo_pdf(outfile, width = 4.35, height = 2.05, family = "Arial", pointsize = 10)
  on.exit(dev.off(), add = TRUE)
  par(mar = c(3.1, 4.7, 1.75, 7.6), xaxs = "i", yaxs = "i", mgp = c(1.85, 0.40, 0),
      tcl = -0.25, xpd = NA, lend = "butt")
  plot.new()
  plot.window(c(-4, 104), c(0.40, 2.54))
  for (i in 1:2) {
    y <- 3 - i
    cut <- c(0, cumsum(pct[i, ]))
    rect(cut[1:2], y - 0.38, cut[2:3], y + 0.38, col = colors, border = "white", lwd = 1.0)
    text((cut[1:2] + cut[2:3]) / 2, y, label[i, ], cex = 0.92)
  }
  segments(-4, 0.4, 104, 0.4, lwd = 1)
  segments(-4, 0.4, -4, 2.54, lwd = 1)
  axis(1, lwd = 0, lwd.ticks = 1, at = seq(0, 100, 25), labels = paste0(seq(0, 100, 25), "%"), cex.axis = 0.86)
  axis(2, lwd = 0, lwd.ticks = 1, at = 2:1, labels = rownames(counts), las = 1, cex.axis = 0.88)
  mtext("Proportion", side = 1, line = 1.95, cex = 0.92)
  mtext(sprintf("%s    \u03c7\u00b2-test; P = %.4f", title, p), side = 3, line = 0.50, cex = 0.92)
  legend(x = 102, y = 1.91, legend = rev(categories), fill = rev(colors), border = NA,
         bty = "n", xpd = NA, x.intersp = 0.45, y.intersp = 1.1, cex = 0.80)
}
dir.create("PDF", showWarnings = FALSE)
checks <- file.path("PDF", "按数据核对")
dir.create(checks, showWarnings = FALSE)
node_categories <- c("Metastasis", "No Metastasis")
node_colors <- c("#487DB2", "#DEEBF7")
plot_clinical("Fig5i_淋巴结.csv", node_categories, node_colors, "Lymph-node status",
              "PDF/Fig5i.pdf")
plot_clinical("Fig5i_淋巴结.csv", node_categories, node_colors, "Lymph-node status",
              file.path(checks, "Fig5i_按人数计算.pdf"))
plot_clinical("Fig5j_TNM分期.csv", c("III/IV", "I/II"), c("#826BA2", "#B5A8CA"),
              "TNM stage", "PDF/Fig5j.pdf")
