####Fig2f
library(ggbreak)
library(ggplot2)
dir.create("PDF", showWarnings = FALSE)
plot_df <- read.csv("Fig2f_bmediatR3_画图数据.csv")
plot_df$Type <- factor(
  plot_df$Type,
  levels = c("Methylation", "Splicing", "APA")
)
plot_df$Model <- factor(
  plot_df$Model,
  levels = c("co-local","partial med","complete med")
)
cairo_pdf("PDF/Fig2f.pdf", width = 7, height = 4, family = "Arial")
ggplot(
  plot_df,
  aes(
    x = Type,
    y = Num,
    fill = Model
  )
) +
  geom_bar(
    stat = "identity",
    width = 0.8,
    position = position_dodge(width = 0.9)
  ) +
  geom_text(
    aes(label = Label),
    position = position_dodge(width = 0.9),
    hjust = -0.1,
    size = 4
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "co-local" = "#A29EC1",
      "partial med" = "#609ACA",
      "complete med" = "#EC6A90"
    )
  ) +
  theme_classic() +
  labs(
    x = "",
    y = "Number of triplets"
  )
dev.off()
