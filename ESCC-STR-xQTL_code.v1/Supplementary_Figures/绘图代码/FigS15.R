source(file.path(code_dir, "overlap_ternary.R"), encoding="UTF-8")

## FigS15a
local({
  library(VennDiagram)
  library(grid)
  library(ggplot2)

  d <- read_plot("FigS15a_基因交集.csv")
  vp <- venn_counts(d, c("aGene","mGene","eGene","sGene"), fill=c("#f1c0be","#F1C89A","#acbedc","#DEAAD4"),
                    alpha=.5,cex=1.5,cat.cex=1.2,fontfamily="sans",cat.fontfamily="sans",
                    main="Four QTL genes overlap (Tumor)",main.fontfamily="sans")
  p <- do.call(grobTree, as.list(vp))

  # 保存图片
  ggsave("FigS15a_肿瘤靶基因交集.pdf", plot = p, width = 5.6, height = 5.6, device = cairo_pdf, bg = "white")
})

## FigS15b
local({
  grDevices::cairo_pdf("FigS15b_画图代码.pdf", width=13.2, height=6.7, onefile=TRUE)
  library(dplyr)
  library(ggplot2)
  plot_data <- read_plot("FigS15b_GO气泡图.csv")
  qtl_order <- c("aQTL","eQTL","sQTL","mQTL")
  selected_go_ids <- unique(plot_data$GO_label)
  display <- unique(plot_data[c("GO_label","label_colour")])
  go_labels <- setNames(selected_go_ids, selected_go_ids)
  plot_data$go_id <- factor(plot_data$GO_label, levels=rev(selected_go_ids))
  plot_data$QTL_type <- factor(plot_data$QTL_type, levels=qtl_order)
  #绘制 GO bubble plot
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
      title = "GO Biological Processes across tumor STR-xQTL",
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

  colour_labels <- function(g) {
    if (inherits(g,"text") && length(g$label)) {
      pos <- match(as.character(g$label),display$GO_label)
      if(all(!is.na(pos))) g$gp$col <- display$label_colour[pos]
    }
    if(length(g$grobs)) g$grobs <- lapply(g$grobs,colour_labels)
    if(length(g$children)) for(i in seq_along(g$children)) g$children[[i]] <- colour_labels(g$children[[i]])
    g
  }
  grid::grid.newpage()
  grid::grid.draw(colour_labels(ggplotGrob(p_go)))

  if (dev.cur() > 1) dev.off()
})

## FigS15c
local({
# Data contain one enrichment odds ratio, confidence interval and one-sided nominal P per row.
plot_immune_forest <- function(d, outfile, guide = rep(1, 3)) {
  cells <- c("CD4+ T cell", "CD8+ T cell", "NK-T cell")
  qt <- c("aQTL", "eQTL", "sQTL", "mQTL")
  stopifnot(nrow(d) == 12L, all(table(factor(d$cell_type, cells), factor(d$QTL_type, qt)) == 1),
            all(is.finite(as.matrix(d[c("OR", "CI_low", "CI_high", "P")]))),
            all(d$CI_low <= d$OR & d$OR <= d$CI_high), all(d$P >= 0 & d$P <= 1))
  dots <- c("#EFB4B5", "#9DB4D4", "#CE9DC9", "#EDB98E")
  line_col <- c("#AD6C75", "#5D7CA0", "#96689D", "#AF7E56")
  p_col <- c("#85585E", "#4E6581", "#78567D", "#8D6543")

  grDevices::cairo_pdf(outfile, width = 575/72, height = 148/72, family = "Arial", pointsize = 10)
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", xpd = NA, lend = "butt")
  plot.new()
  plot.window(c(-6, 569), c(148, 0))
  for (k in seq_along(cells)) {
    tab <- d[d$cell_type == cells[k], ]
    tab <- tab[match(qt, tab$QTL_type), ]
    last_tick <- 2 * ceiling(max(tab$CI_high) / 2)
    left <- 27 + 189 * (k - 1)
    right <- left + 113
    scale_or <- function(a) left + 4 + 104.4 * a / last_tick
    y <- 34 + 23.0 * (0:3)
    top <- 17.5
    bottom <- 119.5
    segments(scale_or(guide[k]), top, scale_or(guide[k]), bottom, col = "grey60", lty = "33", lwd = 0.85)
    segments(scale_or(tab$CI_low), y, scale_or(tab$CI_high), y, col = line_col, lwd = 1.0)
    for (limit in list(tab$CI_low, tab$CI_high)) {
      segments(scale_or(limit), y - 1.85, scale_or(limit), y + 1.85, col = line_col, lwd = 1.0)
    }
    symbols(scale_or(tab$OR), y, circles = rep(2.75, 4), inches = FALSE, add = TRUE, fg = NA, bg = dots)
    rect(left, top, right, bottom, border = "black", lwd = 0.95)
    ticks <- seq(0, last_tick, 2)
    segments(scale_or(ticks), bottom, scale_or(ticks), bottom + 3.3, lwd = 0.85)
    segments(left - 2.8, y, left, y, lwd = 0.85)
    text(scale_or(ticks), bottom + 8.0, ticks, cex = 0.83)
    text(left - 4.2, y, qt, adj = c(1, 0.5), cex = 0.86)
    text((left + right)/2, 8.5, cells[k], cex = 1)
    text((left + right)/2, 139, "Odds ratio (95% CI)", cex = 1)
    text(right + 17, 12.0, "P", font = 3L, cex = 1)
    text(right + 17, y, sprintf("%.4f", tab$P), col = p_col, cex = 0.83)
  }
}
  d <- read_plot("FigS15c_免疫细胞富集.csv")
  plot_immune_forest(d, "FigS15c_免疫细胞富集.pdf")
})
