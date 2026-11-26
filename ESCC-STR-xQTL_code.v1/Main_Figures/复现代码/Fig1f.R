###Fig1f
library(ggplot2)
dir.create("PDF", showWarnings = FALSE)
dat <- read.csv("Fig1f_LD_STR_SNP_vs_SNP_SNP.csv")
# 画图
pdf(file = "PDF/Fig1f_STR-SNP_LD_R2_compare_0_200kb.pdf",width = 6,height = 5)
ggplot(dat, aes(x = distance_kb, y = mean_R2, color = type, shape = type)) +
  geom_point(size = 2.6) +
  # 如果想要平滑趋势线，可以加：
  geom_smooth(se = FALSE, method = "loess", span = 0.6) +
  scale_shape_manual(values = c("SNP-SNP" = 16, "STR-SNP" = 17)) +
  scale_x_continuous(breaks = c(10, 50, 100, 150, 200), limits = c(0, 210)) +
  labs(x = "Distance (kb)", y = expression(LD~(r^2)), color = NULL, shape = NULL) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = c(0.75, 0.85),
    legend.background = element_blank(),
    axis.text = element_text(color = "black"),
    axis.line = element_line(linewidth = 0.5)
  )

dev.off()