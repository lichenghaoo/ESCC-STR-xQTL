library(ggplot2)
library(grid)
dir.create("PDF", showWarnings = FALSE)
data <- read.csv("Fig2b_NN.csv", check.names = FALSE)
trend <- read.csv("Fig2b_癌旁趋势图例_R2_P.csv", check.names = FALSE)
cols <- c(aSTR = "#f1c0be", eSTR = "#acbedc", sSTR = "#DEAAD4", mSTR = "#F1C89A")
themesmall <- theme(axis.text = element_text(colour = "black", size = 10),
                    axis.title = element_text(size = 11),
                    plot.title = element_text(size = 12, hjust = 0.5),
                    plot.subtitle = element_text(size = 9, hjust = 0.5),
                    legend.text = element_text(size = 9), legend.title = element_text(size = 9))
data$phenotype <- factor(data$phenotype, levels = names(cols))
trend$phenotype <- factor(trend$phenotype, levels = names(cols))
# 使用已经保存的回归系数绘制直线
line_data <- trend[rep(seq_len(nrow(trend)), each = 80), ]
line_data$length <- rep(seq(2, 6, length.out = 80), nrow(trend))
line_data$OR <- line_data$intercept + line_data$slope * line_data$length
labels <- parse(text = sprintf('plain("%s")~"("*R^2~"="~"%.2f"*","~italic(P)~"="~"%.3f"*")"',
                               trend$phenotype, trend$R2, trend$P))
upper <- max(2.5, ceiling(max(data$OR) * 1.06 * 2) / 2)

p <- ggplot(data, aes(length, OR, colour = phenotype)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1, ymax = Inf, fill = "#F1C89A", alpha = 0.15) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "#e66c2a") +
  geom_point(size = 2.5) +
  geom_smooth(data = line_data, stat = "identity", se = FALSE, linewidth = 0.6) +
  scale_colour_manual(values = cols, breaks = names(cols), labels = labels) +
  scale_x_continuous(breaks = 2:6) +
  scale_y_continuous(breaks = seq(0.5, upper, 0.5), expand = expansion(mult = 0)) +
  coord_cartesian(ylim = c(0.5, upper)) +
  labs(x = "Motif length (bp)", y = "Odds Ratio", colour = NULL) +
  theme_classic() + themesmall +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2.5, linewidth = 0.6))) +
  theme(aspect.ratio = 1.37,
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        axis.line = element_blank(),
        legend.position = "inside", legend.position.inside = c(0.025, 0.985),
        legend.justification = c(0, 1), legend.direction = "vertical",
        legend.background = element_rect(fill = NA, colour = NA),
        legend.key = element_rect(fill = NA, colour = NA),
        legend.text = element_text(size = 11, colour = "black"),
        legend.key.width = unit(0.28, "in"), legend.key.height = unit(0.29, "in"),
        legend.margin = margin(0, 0, 0, 0))

# 保存图片
ggsave("PDF/Fig2b_motif长度.pdf", plot = p, width = 6, height = 6, device = cairo_pdf, bg = "white")
