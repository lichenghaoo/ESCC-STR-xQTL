# 附图富集的共用画法。
mods <- c("APA", "expression", "splicing", "methylation")
slab <- c(APA = "aSTR", expression = "eSTR", splicing = "sSTR", methylation = "mSTR")
cols <- c(APA = "#CE7183", expression = "#6488BB", splicing = "#B56BB6", methylation = "#E7A161")
elements <- c("3' UTR", "Promoter", "Exon", "Downstream", "5' UTR", "Intron", "Distal Intergenic")
states <- c("Tx", "TxWk", "TssA", "TssFlnk", "EnhG", "EnhWk", "EnhA", "EnhBiv", "TssBiv", "ReprPCWk",
  "ReprPC", "Het", "ZNF/Rpts", "Quies")
lab <- function(letter, title = "") {
  if (nchar(letter))
    mtext(letter, 3, line = 1.25, adj = 0, font = 2, cex = 1.14)
  if (nchar(title))
    mtext(title, 3, line = 0.25, adj = 0.5, cex = 0.81)
}
basepar <- function(ps = 9, mar = c(3.5, 3.6, 2.4, 0.8)) par(family = "Arial", ps = ps, cex = 1, mar = mar,
  mgp = c(1.8, 0.45, 0), tcl = -0.18)
forest <- function(d, categories, color, title, letter = "", range = NULL, small = FALSE) {
  cats <- categories[categories %in% d$category]
  d <- d[match(cats, d$category), ]
  n <- nrow(d)
  if (is.null(range))
    range <- base::range(c(0, d$log_CI_low, d$log_CI_high), finite = TRUE)
  pad <- max(diff(range) * 0.1, 0.12)
  plot(NA, xlim = range + c(-pad, pad), ylim = c(0.5, n + 0.5), axes = FALSE, xlab = "ln(Odds ratio)",
    ylab = "", bty = "n", cex.lab = if (small)
      0.72 else 0.79)
  axis(1, cex.axis = if (small)
    0.68 else 0.73)
  axis(2, at = rev(seq_len(n)), labels = cats, las = 1, tick = FALSE, cex.axis = if (small)
    0.68 else 0.76)
  abline(v = 0, lty = 2, lwd = 0.6, col = "#666666")
  segments(d$log_CI_low, rev(seq_len(n)), d$log_CI_high, rev(seq_len(n)), col = color, lwd = 0.8)
  segments(d$log_CI_low, rev(seq_len(n)) - 0.07, d$log_CI_low, rev(seq_len(n)) + 0.07, col = color,
    lwd = 0.7)
  segments(d$log_CI_high, rev(seq_len(n)) - 0.07, d$log_CI_high, rev(seq_len(n)) + 0.07, col = color,
    lwd = 0.7)
  points(d$logOR, rev(seq_len(n)), pch = 16, col = color, cex = if (small)
    0.62 else 0.77)
  lab(letter, title)
}
a_component <- function(m, letter = "", small = FALSE) {
  d <- primary[primary$modality == m, ]
  r <- range(c(0, primary$log_CI_low, primary$log_CI_high), finite = TRUE)
  forest(d, elements, cols[m], slab[[m]], letter, r, small)
}
a_all <- function() {
  basepar(mar = c(3.7, 6.3, 2.8, 0.6))
  layout(matrix(1:4, 1, 4))
  for (i in seq_along(mods)) a_component(mods[i], if (i == 1)
    "a" else "", TRUE)
}
b_panel <- function() {
  d <- primary
  d$x <- as.numeric(d$category)
  ymax <- max(2, d$OR) * 1.08
  plot(NA, xlim = c(1.8, 6.2), ylim = c(0, ymax), xlab = "Motif length (bp)", ylab = "Odds ratio",
    xaxt = "n", bty = "l", cex.axis = 0.74, cex.lab = 0.8)
  rect(1.8, 1, 6.2, ymax, col = adjustcolor("#F1C89A", alpha.f = 0.13), border = NA)
  abline(h = 1, lty = 2, lwd = 0.7, col = "#CA8757")
  for (m in mods) {
    x <- d[d$modality == m, ]
    rr <- reg[reg$modality == m, ]
    abline(a = rr$intercept, b = rr$slope, col = cols[m], lwd = 0.8)
    points(x$x, x$OR, pch = 16, col = cols[m], cex = 0.68)
  }
  axis(1, at = 2:6, cex.axis = 0.76)
  labels <- vapply(mods, function(m) {
    rr <- reg[reg$modality == m, ]
    paste0(slab[m], ": R²=", sprintf("%.2f", rr$R_squared), ", P=", formatC(rr$P, format = "g",
      digits = 2))
  }, character(1))
  legend("topleft", legend = labels, col = cols[mods], pch = 16, bty = "n", cex = 0.57, pt.cex = 0.7,
    inset = 0.01)
  lab("b", "Motif length")
}
chr_component <- function(m, letter = "", small = FALSE) {
  d <- stats[stats$modality == m, ]
  forest(d, states, cols[m], paste0(slab[m], " chromatin states"), letter, small = small)
}

export_base <- function(path, fun, w, h) {
  cairo_pdf(path, width = w/25.4, height = h/25.4, family = "Arial")
  fun()
  invisible(dev.off())
}
