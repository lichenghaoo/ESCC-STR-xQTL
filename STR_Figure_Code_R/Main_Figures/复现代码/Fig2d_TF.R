library(ggplot2)
library(dplyr)
dir.create("PDF", showWarnings = FALSE)
OR_long_plot <- read.csv("Fig2d_original_method_plot_data.csv", check.names = FALSE)
OR_long_plot$phenotype <- factor(OR_long_plot$phenotype, levels = c("aSTR", "eSTR", "sSTR", "mSTR"))
TF_order <- OR_long_plot %>%
  group_by(TF_name) %>% slice_max(logOR, n = 1, with_ties = FALSE) %>%
  ungroup() %>% arrange(phenotype, desc(logOR))
OR_long_plot$TF_name <- factor(OR_long_plot$TF_name, levels = TF_order$TF_name)

p <- ggplot(OR_long_plot, aes(x = phenotype, y = TF_name, fill = logOR)) +
  geom_tile(color = NA) +
  scale_fill_gradient2(low = "#000547", mid = "white", high = "#CC6285", midpoint = 1, space = "Lab") +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(hjust = 0.5, colour = "black", size = 12),
        axis.text.y = element_text(colour = "black", size = 12),
        panel.border = element_blank())

# 保存图片
ggsave("PDF/Fig2d_TF热图.pdf", plot = p, width = 7, height = 7, device = cairo_pdf, bg = "white")
