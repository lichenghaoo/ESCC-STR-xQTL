# PIP特征图的配色和主题。
mods <- c("APA", "expression", "splicing", "methylation")
cols <- c(APA = "#CC6677", expression = "#4477AA", splicing = "#AA4499", methylation = "#DD9944")
nlab <- c(APA = "APA", expression = "Expression", splicing = "Splicing", methylation = "Methylation")
base <- theme_classic(base_family = "Arial", base_size = 10) +
  theme(text = element_text(colour = "black"),
  axis.text = element_text(colour = "black"), axis.line = element_line(linewidth = 0.4), axis.ticks = element_line(linewidth = 0.35),
  axis.title = element_text(size = 10), plot.title = element_text(size = 11, face = "bold"), plot.tag = element_text(size = 14,
    face = "bold"), strip.background = element_blank(), strip.text = element_text(size = 9.3, lineheight = 1.1),
  panel.spacing = unit(1.05, "lines"), legend.position = "none", legend.title = element_blank(), plot.margin = margin(7,
    12, 7, 7))
