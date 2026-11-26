# Fig4g SERPINB5 名义P与PIP区域图
# 上轨：INT及协变量模型的QTL pval_nominal；下轨：原始表型、无协变量的旧PIP。
dir.create("PDF", showWarnings = FALSE)

library(ggplot2)
d <- read.csv("Fig4g_SERPINB5_区域P与PIP.csv", check.names = FALSE)

target <- d$type == "STR" & d$variant_id == "18:63468251:63468271:AAC"

long <- rbind(data.frame(x = d$pos/1e+06, value = -log10(pmax(d$pval_nominal, 1e-300)), metric = "-log10(P)",
  target = target), data.frame(x = d$pos/1e+06, value = d$PIP, metric = "PIP", target = target))
long$metric <- factor(long$metric, levels = c("-log10(P)", "PIP"))
anchors <- data.frame(x = mean(range(long$x)), value = c(0, 7, 0, 1), metric = factor(rep(c("-log10(P)",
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
  1.3) c(0, 0.5, 1) else c(0, 7/2, 7), expand = expansion(mult = c(0.03, 0.16))) +
  scale_x_continuous(breaks = seq(63,
  64, by = 0.2), labels = function(x) sprintf("%.1f", x), expand = expansion(mult = c(0.035, 0.08))) +
  labs(title = "Fine-mapping of SERPINB5", tag = "g", x = "Chromosome 18 position (Mb)", y = NULL) +
  theme_classic(base_size = 11, base_family = "Arial") +
  theme(strip.placement = "outside", strip.background = element_blank(),
  strip.text.y.left = element_text(angle = 90, size = 11), panel.spacing = grid::unit(0.14, "in"),
  axis.text = element_text(color = "black"), plot.title = element_text(hjust = 0.5, size = 12), plot.tag = element_text(face = "bold",
    size = 14), plot.margin = margin(8, 10, 8, 8))
ggsave("PDF/Fig4g.pdf", p, width = 4.5, height = 4.6, device = grDevices::cairo_pdf)
