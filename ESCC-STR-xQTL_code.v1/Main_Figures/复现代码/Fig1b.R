library(ggplot2)
library(ggbreak)
dir.create("PDF", showWarnings = FALSE)
# 读取作图数据
QTL_Num <- read.csv("Fig1b_current_QTL_summary.csv", check.names = FALSE)
mods <- c(APA = "aSTR", expression = "eSTR", splicing = "sSTR", methylation = "mSTR")
cols <- c(aSTR = "#f1c0be", eSTR = "#acbedc", sSTR = "#DEAAD4", mSTR = "#F1C89A")

QTL_Num$TR_xQTL <- factor(mods[QTL_Num$modality], levels = unname(mods))
QTL_Num$Num <- QTL_Num$pairs

# 显著关联数量
p <- ggplot(QTL_Num, aes(TR_xQTL, Num, fill = TR_xQTL)) +
  geom_col() +
  geom_text(aes(label = format(Num, big.mark = ",", trim = TRUE)), vjust = -0.2, size = 5) +
  scale_fill_manual(values = unname(cols)) +
  scale_x_discrete(labels = c(aSTR = "aQTL", eSTR = "eQTL", sSTR = "sQTL", mSTR = "mQTL")) +
  scale_y_continuous(limits = c(0, 23000)) +
  scale_y_break(c(7000, 17000), scales = "fixed", expand = expansion(add = c(0, 500)), space = 0.13) +
  labs(title = "STR-xQTL counts", x = "QTL type", y = "Significant STR record-phenotype pairs") +
  theme_minimal() +
  theme(axis.text = element_text(size = 13, color = "black"),
        axis.title = element_text(size = 13),
        axis.line = element_line(linewidth = 0.5),
        plot.title = element_text(hjust = 0.5),
        legend.position = "none", panel.grid = element_blank())

# 保存图片
ggsave("PDF/Fig1b_关联数量.pdf", plot = p, width = 5.7, height = 5.2, device = cairo_pdf, bg = "white")
