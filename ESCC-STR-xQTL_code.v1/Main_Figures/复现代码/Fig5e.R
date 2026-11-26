# Fig5e 共定位；沿用10月31日的ggplot散点主体，原脚本此图编号为d。
library(ggplot2)
dir.create("PDF", showWarnings = FALSE)
d <- read.csv("Fig5e_ABHD11_AS1共定位_698个共享SNP.csv")
s <- read.csv("Fig5e_ABHD11_AS1共定位_共定位统计.csv")
d$lead <- d$variant_id == s$GWAS_lead_variant
lead <- d[d$lead, ]
lead$label <- paste0("GWAS lead SNP: ", s$GWAS_lead_rsid, "\nP = ", format(s$GWAS_lead_P, scientific = TRUE))

p <- ggplot(d, aes(x = log10p_GWAS, y = log10p_eQTL, color = R2)) +
  geom_point(aes(shape = lead), size = 2) +
  geom_text(data = lead, aes(label = label), hjust = 1, vjust = -0.8, color = "red", size = 3) +
  scale_shape_manual(values = c(`FALSE` = 16,
  `TRUE` = 17), guide = "none") +
  scale_color_gradientn(colors = c("blue", "green", "yellow", "red"),
  limits = c(0, 1), name = expression(r^2)) +
  guides(color = guide_colourbar(display = "rectangles")) +
  scale_x_continuous(limits = c(0, 7), breaks = 0:7) +
  scale_y_continuous(expand = expansion(mult = c(0.04,
  0.13))) +
  labs(x = expression(-log[10](P) ~ "of ESCC GWAS"), y = expression(-log[10](P) ~ "of eQTL"),
  title = sprintf("PP4 = %.2f", s$PP4)) +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5),
  plot.margin = margin(8, 14, 7, 7))

ggsave("PDF/Fig5e.pdf", p, width = 5.2, height = 4, device = cairo_pdf)
