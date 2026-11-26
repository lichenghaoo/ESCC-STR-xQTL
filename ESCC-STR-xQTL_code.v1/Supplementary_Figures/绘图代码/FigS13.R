source(file.path(code_dir, "overlap_ternary.R"), encoding="UTF-8")

## FigS13a
local({
  library(ggplot2)
  library(patchwork)
  types <- c("aSTR","eSTR","sSTR","mSTR")
  set_cols <- c(aSTR="#f1c0be",eSTR="#acbedc",sSTR="#DEAAD4",mSTR="#F1C89A")
  d <- read_plot("FigS13a-b_四类位点交集.csv")
  members <- strsplit(d$sets, " & ", fixed=TRUE)
  for (type in types) d[[type]] <- as.integer(vapply(members, function(x) type %in% x, logical(1)))
  d$order <- seq_len(nrow(d))
  sizes <- data.frame(type=types, count=vapply(types, function(type) sum(d$count[d[[type]] == 1]), numeric(1)))
      sizes$y <- 5 - match(sizes$type, types)
      cells <- do.call(rbind, lapply(seq_along(types), function(i) {
        data.frame(order = d$order, y = 5-i, present = d[[types[i]]])
      }))
      active <- cells[cells$present == 1, ]
      lines <- aggregate(y ~ order, active, range)
      stripes <- data.frame(y = c(1, 3))
      style <- theme_classic(base_size = 10, base_family = "Arial") +
        theme(axis.text = element_text(colour = "black"),
              axis.line = element_line(linewidth = 0.4),
              axis.ticks = element_line(linewidth = 0.4),
              plot.margin = margin(5, 6, 5, 6))

      bars <- ggplot(d, aes(order, count)) +
        geom_col(width = 0.7, fill = "#555555") +
        geom_text(aes(label = format(count, big.mark = ",", trim = TRUE)),
                  vjust = -0.4, size = 2.8, colour = "black") +
        scale_x_continuous(limits = c(0.5, 15.5), expand = c(0, 0)) +
        scale_y_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.13))) +
        labs(x = NULL, y = "STRs in exclusive intersection") + style +
        theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

      matrix_plot <- ggplot() +
        geom_rect(data = stripes, aes(xmin = 0.5, xmax = 15.5, ymin = y-0.5, ymax = y+0.5),
                  fill = "#F3F3F3", colour = NA) +
        geom_point(data = cells, aes(order, y), colour = "#DCDCDC", size = 2.4) +
        geom_segment(data = lines, aes(x = order, xend = order, y = y[, 1], yend = y[, 2]),
                     linewidth = 0.65, colour = "#555555") +
        geom_point(data = active, aes(order, y), size = 2.8, colour = "#555555") +
        scale_x_continuous(limits = c(0.5, 15.5), expand = c(0, 0)) +
        scale_y_continuous(limits = c(0.5, 4.5), expand = c(0, 0)) +
        theme_void() + theme(plot.margin = margin(5, 6, 5, 6))

      set_plot <- ggplot(sizes, aes(-count, y, fill = type)) +
        geom_col(orientation = "y", width = 0.62) +
        geom_text(aes(label = format(count, big.mark = ",", trim = TRUE)), hjust = 1.1, size = 3) +
        scale_fill_manual(values = set_cols, guide = "none") +
        scale_x_continuous(labels = function(x) format(abs(x), big.mark = ",", trim = TRUE),
                           expand = expansion(mult = c(0.32, 0)), breaks = scales::breaks_pretty(n = 3)) +
        scale_y_continuous(breaks = 1:4, labels = rev(types), limits = c(0.5, 4.5), expand = c(0, 0)) +
        labs(x = NULL, y = NULL) + style +
        theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
              axis.text.y = element_text(size = 10))

  fig <- wrap_plots(plot_spacer(), bars, set_plot, matrix_plot, ncol=2, widths=c(1.4,4.7), heights=c(3,1.25))
  ggsave("FigS13a_UpSet.pdf",fig,width=10.5,height=5.5,device=cairo_pdf)
})

## FigS13b
local({
  library(VennDiagram)
  library(grid)
  d <- read_plot("FigS13a-b_四类位点交集.csv")
  order_word <- c("aSTR","mSTR","eSTR","sSTR")
  colors <- c(aSTR="#E1A6A4",eSTR="#8EA9CF",sSTR="#BA90BC",mSTR="#E6B784")
  p <- venn_counts(d,order_word,fill=unname(colors[order_word]),
    alpha=.54,lwd=1,cex=.82,cat.cex=.9,margin=.12,main=NULL)
  cairo_pdf("FigS13b_Venn.pdf",width=5,height=4.5)
  grid.newpage();grid.draw(p);grid.text("Four xQTL STR overlap",y=.055);dev.off()
})

## FigS13c
local({
  plot_ternary("13c")
})

## FigS13d画图数据和代码
local({
  grDevices::cairo_pdf("FigS13d画图数据和代码_new.pdf", width=7.4, height=5.7, onefile=TRUE)

  library(ggplot2)
  library(ggpubr)

  #读取画图数据
  dat <- read_plot("FigS13d_TREX1散点.csv")
  geno_levels <- sort(unique(as.numeric(dat$geno_new)))

  dat$geno_new <- factor(
    dat$geno_new,
    levels = geno_levels
  )

  ####Fig3  CpG 甲基化 vs 表达，按基因型上色####

  gene_name <- "TREX1"
  lev <- levels(dat$geno_new)

  if (length(lev) == 3) {
    pal <- c("#CC79A7", "#F1C89A", "#377EB8")
  } else if (length(lev) == 2) {
    pal <- c("#F1C89A", "#377EB8")
  } else {
    pal <- colorRampPalette(
      c("#377EB8", "#AAD1F0", "#F1C89A", "#CC79A7")
    )(length(lev))
  }

  names(pal) <- lev

  p3 <- ggplot(
    dat,
    aes(
      x = CpG_level,
      y = Gene_expression
    )
  ) +
    
    geom_point(
      aes(colour = geno_new),
      size = 2,
      alpha = 0.85
    ) +
    
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      colour = "grey30",
      linewidth = 0.7
    ) +
    
    stat_cor(
      method = "pearson",
      size = 4.5,
      label.x.npc = "left",
      label.y.npc = "top"
    ) +
    
    scale_color_manual(
      values = pal, labels=function(x) ifelse(x=="31","≥31",x),
      name = "STR genotype"
    ) +
    
    labs(x="DNA methylation",y="Gene expression") +
    
    theme_classic() +
    
    theme(
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      
      plot.title = element_text(
        hjust = 0.5,
        size = 15,
        face = "bold"
      ),
      
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 12),
      
      legend.background = element_rect(
        fill = "transparent",
        colour = NA
      ),
      
      legend.key = element_blank()
    )

  print(p3)

  if (dev.cur() > 1) dev.off()
})
