# Fixed-layout network. Gene memberships and pathway assignments come from the plotting tables.
genes <- read.csv("Fig5b_网络节点与布局.csv", fileEncoding = "UTF-8", na.strings = character())
key <- read.csv("Fig5b_通路图例.csv", fileEncoding = "UTF-8")
stopifnot(nrow(genes) == 18L, !anyDuplicated(genes$gene), !anyDuplicated(key$pathway))
known <- c("", key$pathway)
stopifnot(all(genes$upper_pathway %in% known), all(genes$lower_pathway %in% known))

hub_labels <- data.frame(name = c("expression", "methylation", "APA", "splicing"),
                         x = c(109.231, 41.964, 134.046, 128.962),
                         y = c(219.094, 273.964, 271.129, 317.263))
colour_for <- function(pathway) {
  if (pathway == "") return("#D9D9D9")
  key$color[match(pathway, key$pathway)]
}
badge <- function(x, y, radius, upper, lower) {
  angle <- seq(pi, 2 * pi, length.out = 65)
  polygon(x + radius * cos(angle), y + radius * sin(angle), col = upper, border = NA)
  polygon(x + radius * cos(angle), y - radius * sin(angle), col = lower, border = NA)
}
write_label <- function(x, y, s, size, font = 1L) {
  text(x, y, s, adj = c(0, 0), cex = size / 12, font = font)
}
dir.create("PDF", showWarnings = FALSE)
cairo_pdf("PDF/Fig5b.pdf", width = (237 - 9) / 72, height = (439 - 171) / 72,
          family = "Arial", pointsize = 12)
par(mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = "round", xpd = NA)
plot.new()
plot.window(c(9, 237), c(439, 171))
segments(genes$hub_x, genes$hub_y, genes$x, genes$y, lty = "32", lwd = 1, col = "#848484")
for (i in seq_len(nrow(genes))) {
  badge(genes$x[i], genes$y[i], 5.06, colour_for(genes$upper_pathway[i]),
        colour_for(genes$lower_pathway[i]))
}
write_label(genes$label_x, genes$label_y, genes$gene, 7)
write_label(hub_labels$x, hub_labels$y, hub_labels$name, 12.52, font = 2L)
for (i in seq_len(nrow(key))) {
  badge(key$x[i], key$y[i], 2.535, key$color[i], key$color[i])
}
write_label(key$label_x, key$label_y, key$pathway, 6.27)
invisible(dev.off())
