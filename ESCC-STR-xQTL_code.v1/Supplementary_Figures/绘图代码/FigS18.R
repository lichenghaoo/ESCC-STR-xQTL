## FigS18b
local({
  # FigS18b FUT6 剪接箱线与散点 原始剪接比例；原PPT的log10标签已修正。
  library(ggplot2)
  d <- read_plot("FigS18b_FUT6箱线散点.csv")
  g <- do.call(rbind, lapply(sort(unique(d$NCOPYsum)), function(dosage) {
    value <- d$plot_value[d$NCOPYsum == dosage]
    box <- grDevices::boxplot.stats(value)
    data.frame(NCOPYsum=dosage, n=box$n, lower_whisker=box$stats[1], lower_hinge=box$stats[2],
               median=box$stats[3], upper_hinge=box$stats[4], upper_whisker=box$stats[5])
  }))

  d$group <- factor(d$NCOPYsum, levels = g$NCOPYsum)
  g$group <- factor(g$NCOPYsum, levels = g$NCOPYsum)
  span <- diff(range(d$plot_value))
  g$label_y <- vapply(g$NCOPYsum, function(x) max(d$plot_value[d$NCOPYsum == x]), numeric(1)) + span *
    0.06
  p <- ggplot() +
    geom_boxplot(data = g, aes(x = group, ymin = lower_whisker, lower = lower_hinge, middle = median,
    upper = upper_hinge, ymax = upper_whisker), stat = "identity", width = 0.62, fill = "#B56BB6", alpha = 0.53,
    linewidth = 0.45, staplewidth = 0.45) +
    geom_point(data = d, aes(x = group, y = plot_value), color = "#B56BB6",
    size = 1.45, alpha = 0.72, position = position_jitter(width = 0.16, height = 0, seed = 20261105)) +
    geom_text(data = g, aes(x = group, y = label_y, label = paste0("n=", n)), size = 3.5) +
    scale_y_continuous(expand = expansion(mult = c(0.05,
    0.14))) +
    labs(title = "sQTL of FUT6", tag = "b", x = "Sum number of STR units", y = "Splicing ratio (raw)") +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(panel.border = element_rect(fill = NA,
    linewidth = 0.45), axis.line = element_blank(), axis.text = element_text(color = "black"), plot.title = element_text(hjust = 0.5,
    size = 12), plot.tag = element_text(face = "bold", size = 14), plot.margin = margin(8, 10, 8, 8))
  ggsave("FigS18b.pdf", p, width = 3.6, height = 4.2, device = grDevices::cairo_pdf)
})

## FigS18c
local({
  # FigS18c FUT6 名义P与PIP区域图
  library(ggplot2)
  d <- read_plot("FigS18c_FUT6区域关联.csv")

  target <- d$is_target

  long <- rbind(data.frame(x = d$pos/1e+06, value = -log10(pmax(d$p_nominal, 1e-300)), metric = "-log10(P)",
    target = target), data.frame(x = d$pos/1e+06, value = d$PIP, metric = "PIP", target = target))
  long$metric <- factor(long$metric, levels = c("-log10(P)", "PIP"))
  anchors <- data.frame(x = mean(range(long$x)), value = c(0, 19, 0, 1), metric = factor(rep(c("-log10(P)",
    "PIP"), each = 2), levels = levels(long$metric)))
  labels <- long[long$target, ]
  p <- ggplot(long, aes(x = x, y = value)) +
    geom_blank(data = anchors) +
    geom_point(data = subset(long,
    !target), color = "#A8A9AF", size = 1.4) +
    geom_point(data = subset(long, target), color = "#BF4053",
    size = 2.6) +
    geom_text(data = labels, label = "STR", nudge_x = diff(range(long$x)) * 0.05, hjust = 0,
    size = 3.5) +
    facet_grid(metric ~ ., scales = "free_y", switch = "y") +
    scale_y_continuous(breaks = function(limits) if (max(limits) <
    1.3) c(0, 0.5, 1) else c(0, 19/2, 19), expand = expansion(mult = c(0.03, 0.16))) +
    scale_x_continuous(breaks = seq(5.4,
    6.2, by = 0.2), labels = function(x) sprintf("%.1f", x), expand = expansion(mult = c(0.035, 0.08))) +
    labs(title = "Fine-mapping of FUT6", tag = "c", x = "Chromosome 19 position (Mb)", y = NULL) +
    theme_classic(base_size = 11,
    base_family = "Arial") +
    theme(strip.placement = "outside", strip.background = element_blank(), strip.text.y.left = element_text(angle = 90,
    size = 11), panel.spacing = grid::unit(0.14, "in"), axis.text = element_text(color = "black"), plot.title = element_text(hjust = 0.5,
    size = 12), plot.tag = element_text(face = "bold", size = 14), plot.margin = margin(8, 10, 8, 8))
  ggsave("FigS18c.pdf", p, width = 4.5, height = 4.6, device = grDevices::cairo_pdf)
})

## FigS18e
local({
  # FigS18e ANKRD61 甲基化箱线与散点
  library(ggplot2)
  d <- read_plot("FigS18e_ANKRD61箱线散点.csv")
  g <- do.call(rbind, lapply(sort(unique(d$NCOPYsum)), function(dosage) {
    value <- d$plot_value[d$NCOPYsum == dosage]
    box <- grDevices::boxplot.stats(value)
    data.frame(NCOPYsum=dosage, n=box$n, lower_whisker=box$stats[1], lower_hinge=box$stats[2],
               median=box$stats[3], upper_hinge=box$stats[4], upper_whisker=box$stats[5])
  }))

  d$group <- factor(d$NCOPYsum, levels = g$NCOPYsum)
  g$group <- factor(g$NCOPYsum, levels = g$NCOPYsum)
  span <- diff(range(d$plot_value))
  g$label_y <- vapply(g$NCOPYsum, function(x) max(d$plot_value[d$NCOPYsum == x]), numeric(1)) + span *
    0.06
  p <- ggplot() +
    geom_boxplot(data = g, aes(x = group, ymin = lower_whisker, lower = lower_hinge, middle = median,
    upper = upper_hinge, ymax = upper_whisker), stat = "identity", width = 0.62, fill = "#E7A161", alpha = 0.53,
    linewidth = 0.45, staplewidth = 0.45) +
    geom_point(data = d, aes(x = group, y = plot_value), color = "#E7A161",
    size = 1.45, alpha = 0.72, position = position_jitter(width = 0.16, height = 0, seed = 20261105)) +
    geom_text(data = g, aes(x = group, y = label_y, label = paste0("n=", n)), size = 3.5) +
    scale_y_continuous(expand = expansion(mult = c(0.05,
    0.14))) +
    labs(title = "mQTL of ANKRD61", tag = "e", x = "Sum number of STR units", y = "DNA methylation (raw)") +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(panel.border = element_rect(fill = NA,
    linewidth = 0.45), axis.line = element_blank(), axis.text = element_text(color = "black"), plot.title = element_text(hjust = 0.5,
    size = 12), plot.tag = element_text(face = "bold", size = 14), plot.margin = margin(8, 10, 8, 8))
  ggsave("FigS18e.pdf", p, width = 3.6, height = 4.2, device = grDevices::cairo_pdf)
})

## FigS18f
local({
  # FigS18f ANKRD61 名义P与PIP区域图
  library(ggplot2)
  d <- read_plot("FigS18f_ANKRD61区域关联.csv")

  target <- d$is_target

  long <- rbind(data.frame(x = d$pos/1e+06, value = -log10(pmax(d$p_nominal, 1e-300)), metric = "-log10(P)",
    target = target), data.frame(x = d$pos/1e+06, value = d$PIP, metric = "PIP", target = target))
  long$metric <- factor(long$metric, levels = c("-log10(P)", "PIP"))
  anchors <- data.frame(x = mean(range(long$x)), value = c(0, 6, 0, 1), metric = factor(rep(c("-log10(P)",
    "PIP"), each = 2), levels = levels(long$metric)))
  labels <- long[long$target, ]
  p <- ggplot(long, aes(x = x, y = value)) +
    geom_blank(data = anchors) +
    geom_point(data = subset(long,
    !target), color = "#A8A9AF", size = 1.4) +
    geom_point(data = subset(long, target), color = "#BF4053",
    size = 2.6) +
    geom_text(data = labels, label = "STR", nudge_x = diff(range(long$x)) * 0.05, hjust = 0,
    size = 3.5) +
    facet_grid(metric ~ ., scales = "free_y", switch = "y") +
    scale_y_continuous(breaks = function(limits) if (max(limits) <
    1.3) c(0, 0.5, 1) else c(0, 6/2, 6), expand = expansion(mult = c(0.03, 0.16))) +
    scale_x_continuous(breaks = seq(5.6,
    6.4, by = 0.2), labels = function(x) sprintf("%.1f", x), expand = expansion(mult = c(0.035, 0.08))) +
    labs(title = "Fine-mapping of ANKRD61", tag = "f", x = "Chromosome 7 position (Mb)", y = NULL) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(strip.placement = "outside", strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 90, size = 11), panel.spacing = grid::unit(0.14, "in"),
    axis.text = element_text(color = "black"), plot.title = element_text(hjust = 0.5, size = 12), plot.tag = element_text(face = "bold",
      size = 14), plot.margin = margin(8, 10, 8, 8))
  ggsave("FigS18f.pdf", p, width = 4.5, height = 4.6, device = grDevices::cairo_pdf)
})

## FigS18g
local({
  # FigS18g 癌旁距离分布 使用现存癌旁距离缓存；表达中位线与PPT尚未完全对齐。
  TITLE <- "Distance to STRs before fine-mapping (Normal)"
  LETTER <- "g"
  OUTFILE <- "FigS18g.pdf"
  coordinates <- read_plot("FigS18g_距离曲线.csv")
  ridge <- coordinates[coordinates$layer == "density", ]
  quant <- coordinates[coordinates$layer == "quantile", ]
  med <- coordinates[coordinates$layer == "median", ]
  colors <- c("#933F42","#CFC5BB","#6386A5","#757877")
  draw_layer <- function(d, median_lines = FALSE) {
    for (k in 4:1) {
      z <- d[d$group == k, ]
      z <- z[order(z$x), ]
      co <- colors[k]
      polygon(c(z$x, rev(z$x)), c(z$ymax, rev(z$group)), col = adjustcolor(co, 0.5), border = NA)
      lines(z$x, z$ymax, col = co, lwd = 1)
      if (median_lines) {
        v <- med[med$group == k, ]
        segments(v$x, v$group, v$x, v$ymax, col = colors[k], lwd = 1.1)
      }
    }
  }
  draw <- function() {
    par(family = "Arial", ps = 11, mar = c(4.2, 6.8, 3.8, 2), mgp = c(2.7, 0.6, 0), tcl = -0.25)
    plot.new()
    plot.window(xlim = c(-600, 600), ylim = c(0.4, 5.9), xaxs = "i", yaxs = "i")
    draw_layer(ridge)
    draw_layer(quant, TRUE)
    axis(1, at = c(-300, 0, 300), labels = c("−300", "0", "300"), cex.axis = 1.1)
    axis(1, at = seq(-450, 450, 150), labels = FALSE, tcl = -0.15)
    axis(2, at = 1:4, labels = c("Exp", "APA", "Splicing", "Methylation"), las = 1, cex.axis = 1.05)
    box(bty = "l", lwd = 0.9)
    title(xlab = "Distance (Kb)", cex.lab = 1.22)
    mtext(TITLE, 3, line = 1.45, cex = 1.05)
    mtext(LETTER, 3, line = 2.1, adj = 0, cex = 1.6)
  }
  cairo_pdf(OUTFILE, width = 7.2, height = 4.8, family = "Arial")
  draw()
  dev.off()
})

## FigS18h
local({
  # FigS18h 肿瘤距离分布 使用已保存的肿瘤距离密度和中位线。
  TITLE <- "Distance to STRs before fine-mapping (Tumor)"
  LETTER <- "h"
  OUTFILE <- "FigS18h.pdf"
  coordinates <- read_plot("FigS18h_距离曲线.csv")
  ridge <- coordinates[coordinates$layer == "density", ]
  quant <- coordinates[coordinates$layer == "quantile", ]
  med <- coordinates[coordinates$layer == "median", ]
  colors <- c("#933F42","#CFC5BB","#6386A5","#757877")
  draw_layer <- function(d, median_lines = FALSE) {
    for (k in 4:1) {
      z <- d[d$group == k, ]
      z <- z[order(z$x), ]
      co <- colors[k]
      polygon(c(z$x, rev(z$x)), c(z$ymax, rev(z$group)), col = adjustcolor(co, 0.5), border = NA)
      lines(z$x, z$ymax, col = co, lwd = 1)
      if (median_lines) {
        v <- med[med$group == k, ]
        segments(v$x, v$group, v$x, v$ymax, col = colors[k], lwd = 1.1)
      }
    }
  }
  draw <- function() {
    par(family = "Arial", ps = 11, mar = c(4.2, 6.8, 3.8, 2), mgp = c(2.7, 0.6, 0), tcl = -0.25)
    plot.new()
    plot.window(xlim = c(-600, 600), ylim = c(0.4, 5.9), xaxs = "i", yaxs = "i")
    draw_layer(ridge)
    draw_layer(quant, TRUE)
    axis(1, at = c(-300, 0, 300), labels = c("−300", "0", "300"), cex.axis = 1.1)
    axis(1, at = seq(-450, 450, 150), labels = FALSE, tcl = -0.15)
    axis(2, at = 1:4, labels = c("Exp", "APA", "Splicing", "Methylation"), las = 1, cex.axis = 1.05)
    box(bty = "l", lwd = 0.9)
    title(xlab = "Distance (Kb)", cex.lab = 1.22)
    mtext(TITLE, 3, line = 1.45, cex = 1.05)
    mtext(LETTER, 3, line = 2.1, adj = 0, cex = 1.6)
  }
  cairo_pdf(OUTFILE, width = 7.2, height = 4.8, family = "Arial")
  draw()
  dev.off()
})
