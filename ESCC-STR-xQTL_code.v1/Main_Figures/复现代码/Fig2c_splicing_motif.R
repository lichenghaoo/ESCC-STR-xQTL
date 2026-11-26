library(ggplot2)
library(grid)
dir.create("PDF", showWarnings = FALSE)
# 读取已选定的motif
motif <- read.csv("Fig2c_motif_selected_display_top5.csv", check.names = FALSE)
sSTR_motif_OR_results_top10 <- motif[motif$modality == "splicing", ]
sSTR_motif_OR_results_top10$Motif <- factor(sSTR_motif_OR_results_top10$category, levels = sSTR_motif_OR_results_top10$category)
sSTR_motif_OR_results_top10$sig <- "Significant"

p <- ggplot(sSTR_motif_OR_results_top10, aes(x = Motif, y = OR, fill = Motif)) + 
  geom_bar(stat = "identity",fill = "#DEAAD4") + 
  annotate(geom = 'rect', xmin = -Inf, xmax = Inf,    #设置y>1背景图层的颜色、范围、透明度       
           ymin =1, ymax=1,           
           fill = "#e66c2a", alpha = 0.2, color = '#ffd2ba')+  
  geom_hline(yintercept = 1,linetype = "dashed",     #设置y=1的虚线        
             color = "#e66c2a",size=0.8)+
  scale_y_continuous(breaks = seq(0,6,1),                     
                     expand = c(0,0.01), limits = c(0,6))+

  theme_minimal() + 
  labs(title = "STR-sQTL Motif unit", x = "Motif unit", y = "Odds Ratio") +
  theme_minimal() +  # 使用无边框的主题
  theme(
    axis.text.x = element_text(hjust = 0.8, size = 14,angle = 30),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 15),
    axis.title.y = element_text(size = 15),
    axis.line = element_line(size = 1),  # 仅保留坐标轴线
    plot.title = element_text(hjust = 0.5, size = 15),
    legend.position = "none",
    legend.title = element_blank(),
    legend.background = element_rect(fill = 'transparent'),
    legend.text = element_text(size = 14),
    panel.grid.major = element_blank(),  # 删除大网格线
    panel.grid.minor = element_blank(),  # 删除小网格线
    panel.background = element_blank()   # 删除背景色
  ) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(title = "sSTR: selected display")

# 保存图片
ggsave("PDF/Fig2c_splicing_motif.pdf", plot = p, width = 6.5, height = 4.8, device = cairo_pdf, bg = "white")
