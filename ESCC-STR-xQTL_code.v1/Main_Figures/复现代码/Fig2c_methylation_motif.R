library(ggplot2)
library(grid)
dir.create("PDF", showWarnings = FALSE)
# 读取已选定的motif
motif <- read.csv("Fig2c_motif_selected_display_top5.csv", check.names = FALSE)
mSTR_motif_or_results_top10 <- motif[motif$modality == "methylation", ]
mSTR_motif_or_results_top10$Motif <- factor(mSTR_motif_or_results_top10$category, levels = mSTR_motif_or_results_top10$category)
mSTR_motif_or_results_top10$sig <- "Significant"

p <- ggplot(mSTR_motif_or_results_top10, aes(x = Motif, y = OR, fill = sig)) + 
  geom_bar(stat = "identity") + 
  annotate(geom = 'rect', xmin = -Inf, xmax = Inf, ymin = 1, ymax = 1,
           fill = "#e66c2a", alpha = 0.2, color = '#ffd2ba') +  
  geom_hline(yintercept = 1, linetype = "dashed", color = "#e66c2a", size = 0.8) +
  scale_fill_manual(values = c("Significant" = "#F1C89A", "Not significant" = "grey80")) +

  labs(title = "STR-mQTL Motif unit", x = "Motif unit", y = "Odds Ratio") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(hjust = 0.8, size = 14, angle = 30),
    axis.text.y = element_text(size = 15),
    axis.title.x = element_text(size = 15),
    axis.title.y = element_text(size = 15),
    axis.line = element_line(size = 1),
    axis.ticks = element_line(color = "black", size = 1),
    axis.ticks.length = unit(3, "pt"),
    plot.title = element_text(hjust = 0.5, size = 15),
    legend.title = element_blank(),
    legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank()
  ) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(title = "mSTR: selected display")

# 保存图片
ggsave("PDF/Fig2c_methylation_motif.pdf", plot = p, width = 6.5, height = 4.8, device = cairo_pdf, bg = "white")
