library(dplyr)
library(ggplot2)


dir.create("PDF", showWarnings = FALSE)

plot_data <- read.csv(
  "Fig4i_GO_BP_source_data_new.csv",
  stringsAsFactors = FALSE,
  na.strings = "NA"
)

qtl_order <- c("aQTL", "eQTL", "sQTL", "mQTL")

go_info <- distinct(plot_data, go_id, GO_label)

selected_go_ids <- as.character(go_info$go_id)

# 从 CSV 直接读取 GO 名称
go_labels <- setNames(
  go_info$GO_label,
  go_info$go_id
)

plot_data <- plot_data %>%
  mutate(
    logP = -log10(p),
    QTL_type = factor(
      QTL_type,
      levels = qtl_order
    ),
    go_id = factor(
      as.character(go_id),
      levels = rev(selected_go_ids)
    )
  )



p_go <- ggplot(
  plot_data,
  aes(x = QTL_type, y = go_id)
) +
  
  # 没有富集数据的位置画灰色圆点
  geom_point(
    data = plot_data %>% filter(is.na(logP)),
    color = "#E0E0E0",
    size = 1.5,
    shape = 16
  ) +
  
  # 有富集结果的位置画气泡
  geom_point(
    data = plot_data %>% filter(is.finite(logP)),
    aes(
      size = logP,
      color = logP
    ),
    shape = 16,
    alpha = 1
  ) +
  
  scale_size_continuous(
    name = expression(-log[10](P)),
    range = c(1, 8)
  ) +
  
  scale_color_gradient(
    low = "#C7C7C7",
    high = "#E84E32",
    name = expression(-log[10](P))
  ) +
  
  scale_x_discrete(
    limits = qtl_order
  ) +
  
  scale_y_discrete(
    limits = rev(selected_go_ids),
    labels = function(x) unname(go_labels[as.character(x)])
  ) +
  
  labs(
    title = "GO Biological Processes across STR-xQTL",
    x = NULL,
    y = NULL
  ) +
  
  theme_classic() +
  
  theme(
    plot.title = element_text(
      size = 15,
      hjust = 0.5
    ),
    
    axis.text.x = element_text(
      size = 14,
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 10,
      color = "black"
    ),
    
    axis.ticks = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),
    
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    
    panel.grid = element_blank(),
    
    plot.margin = margin(10, 15, 10, 10)
  )

p_go
ggsave("PDF/Fig4i.pdf", p_go, width =10.6, height = 8.6, device = grDevices::cairo_pdf)

