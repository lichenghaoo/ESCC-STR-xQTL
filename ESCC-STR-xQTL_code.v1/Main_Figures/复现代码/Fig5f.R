# Fig5f 名义P与PIP；沿用10月31日的ggplot绘图主体。
library(ggplot2)
dir.create("PDF", showWarnings = FALSE)
f <- read.csv("Fig5f_ABHD11_AS1精细定位_1268个变异的P与PIP.csv")

ftheme <- theme(axis.text.x = element_text(hjust = 0.5, size = 14, colour = "black"), axis.text.y = element_text(size = 14,
  colour = "black"), axis.title.x = element_text(size = 15, colour = "black"), axis.title.y = element_text(size = 15,
  colour = "black"), axis.line = element_line(linewidth = 0.5), plot.title = element_text(hjust = 0.5,
  size = 15), legend.position = "none", legend.title = element_blank(), legend.background = element_rect(fill = "transparent"),
  legend.text = element_text(size = 14, colour = "black"), panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
  panel.background = element_blank(), plot.margin = margin(7, 15, 6, 7))
pu <- ggplot(f, aes(x = pos, y = -log10(P_nominal), color = type)) +
  geom_point(size = 2) +
  scale_color_manual(values = c(SNP = "gray",
  STR = "#B8292C")) +
  geom_text(data = f[f$type == "STR", , drop = FALSE], aes(label = "STR"), vjust = -0.7,
  color = "#B8292C", size = 3.2) +
  scale_x_continuous(labels = function(x) sprintf("%.2f", x/1e+06)) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.14))) +
  labs(title = "Fine-mapping of ABHD11-AS1",
  x = "Chromosome 7 position (Mb)", y = "-log10(P)") + ftheme
pl <- ggplot(f, aes(x = pos, y = PIP, color = type)) +
  geom_point(size = 2) +
  scale_color_manual(values = c(SNP = "gray",
  STR = "#B8292C")) +
  geom_text(data = f[f$type == "STR", , drop = FALSE], aes(label = "STR"), vjust = -0.7,
  color = "#B8292C", size = 3.2) +
  scale_x_continuous(labels = function(x) sprintf("%.2f", x/1e+06)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), expand = expansion(mult = c(0.01,
    0.03))) +
  labs(title = "Fine-mapping of ABHD11-AS1", x = "Chromosome 7 position (Mb)", y = "Causal probability (PIP)") +
  ftheme

cairo_pdf("PDF/Fig5f.pdf", width = 4, height = 6, family = "Arial")
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
gu <- ggplotGrob(pu)
gl <- ggplotGrob(pl)
widths <- grid::unit.pmax(gu$widths, gl$widths)
gu$widths <- gl$widths <- widths
grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
grid::grid.draw(gu)
grid::popViewport()
grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
grid::grid.draw(gl)
grid::popViewport()
dev.off()
