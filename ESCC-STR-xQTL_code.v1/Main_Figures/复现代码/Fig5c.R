# Fig5c ABHD11-AS1表达；沿用11月3日的箱线和散点画法。
dir.create("PDF", showWarnings = FALSE)
pts <- read.csv("Fig5c_ABHD11_AS1表达_表达散点.csv")
bs <- boxplot(pts$plot_value ~ factor(pts$NCOPYsum, levels = 19:23), plot = FALSE)

cairo_pdf("PDF/Fig5c.pdf", width = 90/25.4, height = 75/25.4, family = "Arial")
par(family = "Arial", ps = 11, cex = 1, oma = c(0, 0, 0, 0), mgp = c(1.8, 0.45, 0), tcl = -0.18, mar = c(3.8,
  4, 2.8, 0.8))
color <- "#6488BB"
yr <- range(pts$plot_value)
pad <- max(diff(yr) * 0.08, 0.02)
bxp(bs, boxfill = adjustcolor(color, alpha.f = 0.38), outline = FALSE, ylim = yr + c(-pad, 2 * pad),
  xlab = "Sum number of STR units", ylab = "Expression log2(TPM + 1)", cex.axis = 0.74, cex.lab = 0.77,
  las = 1, frame.plot = FALSE)
set.seed(20261027L)
gx <- match(as.character(pts$NCOPYsum), bs$names)
points(gx + runif(nrow(pts), -0.19, 0.19), pts$plot_value, pch = 16, cex = 0.49, col = adjustcolor(color,
  alpha.f = 0.62))
group_max <- vapply(bs$names, function(k) max(pts$plot_value[as.character(pts$NCOPYsum) == k]), numeric(1))
text(seq_along(bs$names), group_max + pad * 0.55, paste0("n=", bs$n), cex = 0.61, adj = c(0.5, 0))
mtext("c", 3, line = 1.25, adj = 0, font = 2, cex = 1.14)
mtext("eQTL of ABHD11-AS1", 3, line = 0.25, adj = 0.5, cex = 0.81)
dev.off()

