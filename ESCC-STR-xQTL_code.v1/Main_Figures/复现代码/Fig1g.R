###Fig1g
library(ggplot2)
library(dplyr)
dir.create("PDF", showWarnings = FALSE)
four_phenotype_h2 <- read.csv("Fig1g_STR_four_phenotype_h2_data.csv",header = T)
# 固定排序
four_phenotype_h2$phenotype <- factor(
  four_phenotype_h2$phenotype,
  levels = c("APA", "Gene", "Splicing", "CpG")
)
# ============================================================
# 4. 计算每组平均值、中位数和数量
# ============================================================
mean_h2_phenotype <- four_phenotype_h2 %>%
  group_by(phenotype) %>%
  summarise(
    N = n(),
    mean_h2 = mean(h2),
    median_h2 = median(h2),
    sd_h2 = sd(h2),
    N_zero = sum(h2 == 0),
    .groups = "drop"
  )

print(mean_h2_phenotype)
# ============================================================
# 5. 四种分子表型的配色
# ============================================================
h2_colors <- c(
  "APA"      = "#F1C0BE",
  "Gene"     = "#ACBEDC",
  "Splicing" = "#DEAAD4",
  "CpG"      = "#F1C89A"
)
# ============================================================
# 6. 绘制遗传力密度分布图
# ============================================================
p <- ggplot(
  four_phenotype_h2,
  aes(x = h2, fill = phenotype, color = phenotype)
) +
  
  geom_density(
    alpha = 0.6,
    adjust = 1.5,
    bw = 0.1,
    linewidth = 0.8
  ) +
  
  # 各组遗传力均值（虚线）
  geom_vline(
    data = mean_h2_phenotype,
    aes(
      xintercept = mean_h2,
      color = phenotype
    ),
    linetype = "dashed",
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  
  # 均值标注，置于每组图的右上角
  geom_text(
    data = mean_h2_phenotype,
    aes(
      x = 0.97,
      y = Inf,
      label = paste0(
        "Mean = ", sprintf("%.3f", mean_h2)
      )
    ),
    inherit.aes = FALSE,
    hjust = 1,
    vjust = 1.5,
    size = 3.5,
    color = "black"
  ) +
  
  facet_grid(
    phenotype ~ .,
    scales = "free_y",
    switch = "y"
  ) +
  
  scale_fill_manual(values = h2_colors) +
  scale_color_manual(values = h2_colors) +
  
  coord_cartesian(xlim = c(0, 1)) +
  
  labs(
    x = "cis-STR heritability",
    y = NULL
  ) +
  
  theme_bw() +
  
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    
    text = element_text(color = "black"),
    
    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 11
    ),
    
    axis.text = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    
    legend.position = "none",
    
    panel.grid = element_blank(),
    
    panel.spacing = grid::unit(0.2, "lines")
  )

ggsave(
  filename = "PDF/Fig1g.pdf",
  plot = p,
  width = 4.5,
  height = 5,
  units = "in",
  device = grDevices::cairo_pdf
)