## FigS19a
local({
  # FigS19a 基因组元件富集
  options(stringsAsFactors = FALSE)
  source(file.path(code_dir,"FigS19_functions.R"), encoding = "UTF-8", local = TRUE)
  stats <- primary <- read_plot("FigS19a_元件富集.csv")
  export_base("FigS19a_genomic_annotations.pdf", a_all, 183, 70)
})

## FigS19b
local({
  # FigS19b motif长度富集
  options(stringsAsFactors = FALSE)
  source(file.path(code_dir,"FigS19_functions.R"), encoding = "UTF-8", local = TRUE)
  stats <- primary <- read_plot("FigS19b_基序长度富集.csv")
  reg <- read_plot("FigS19b_趋势线.csv")
  export_base("FigS19b_motif_length.pdf", function() {
    basepar(ps = 11, mar = c(3.8, 4, 2.8, 0.8))
    b_panel()
  }, 110, 115)
})

## FigS19c
local({
  # FigS19c motif家族富集
  options(stringsAsFactors = FALSE)
  library(ggplot2)
  library(grid)
  d <- read_plot("FigS19c_基序家族富集.csv")
  colors <- c(APA = "#E58B87", expression = "#89A3CD", splicing = "#D28AC4", methylation = "#E79F57")
  titles <- c(APA = "APA (aSTR)", expression = "Expression (eSTR)", splicing = "Splicing (sSTR)", methylation = "Methylation (mSTR)")
  make_plot <- function(z, ymax = NULL) {
    m <- unique(z$modality)
    z$display_motif <- factor(z$category, levels = z$category)
    p <- ggplot(z, aes(x = display_motif, y = OR)) +
    geom_col(fill = colors[[m]], width = 0.72) +
    geom_hline(yintercept = 1,
      linetype = "dashed", color = "#e66c2a", linewidth = 0.65) +
    labs(title = titles[[m]], subtitle = "Exploratory enrichment (OR > 1, nominal P < 0.05)",
      x = "Motif family", y = "Odds Ratio") +
    theme_minimal(base_family = "sans", base_size = 11) +
    theme(axis.text.x = element_text(hjust = 0.9, size = 11, angle = 35, color = "black"), axis.text.y = element_text(size = 10,
        color = "black"), axis.title = element_text(size = 11, color = "black"), axis.line = element_line(linewidth = 0.5,
        color = "black"), axis.ticks = element_line(linewidth = 0.5, color = "black"), axis.ticks.length = grid::unit(3,
        "pt"), plot.title = element_text(hjust = 0.5, size = 14, color = "black"), plot.subtitle = element_text(hjust = 0.5,
        size = 8.5, color = "black"), legend.position = "none", panel.grid = element_blank(), panel.background = element_blank(),
        plot.margin = margin(8, 8, 8, 8))
    if (is.null(ymax)) {
      p <- p + scale_y_continuous(expand = expansion(mult = c(0, 0.16)))
    } else {
      p <- p + scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = c(0, 0)))
    }

    p
  }

  plots <- list()
  for (m in names(titles)) {
    z <- d[d$modality == m, ]
    plots[[m]] <- make_plot(z)
  }
  cairo_pdf("FigS19c_all_modalities_exploratory.pdf", width = 10.4, height = 8.4, family = "Arial")
  grid.newpage()
  for (i in seq_along(plots)) print(plots[[i]], newpage = FALSE, vp = viewport(x = if (i%%2) 0.25 else 0.75,
    y = if (i <= 2) 0.75 else 0.25, width = 0.5, height = 0.5))
  dev.off()
})

## FigS19d
local({
  # FigS19d APA染色质状态富集
  options(stringsAsFactors = FALSE)
  source(file.path(code_dir,"FigS19_functions.R"), encoding = "UTF-8", local = TRUE)
  stats <- primary <- read_plot("FigS19d-g_染色质状态富集.csv")
  export_base("FigS19d_APA_chromatin.pdf", function() {
    basepar(ps = 11, mar = c(3.8, 6.1, 2.8, 0.8))
    chr_component("APA", "d")
  }, 120, 150)
})

## FigS19e
local({
  # FigS19e 表达染色质状态富集
  options(stringsAsFactors = FALSE)
  source(file.path(code_dir,"FigS19_functions.R"), encoding = "UTF-8", local = TRUE)
  stats <- primary <- read_plot("FigS19d-g_染色质状态富集.csv")
  export_base("FigS19e_expression_chromatin.pdf", function() {
    basepar(ps = 11, mar = c(3.8, 6.1, 2.8, 0.8))
    chr_component("expression", "e")
  }, 120, 150)
})

## FigS19f
local({
  # FigS19f 剪接染色质状态富集
  options(stringsAsFactors = FALSE)
  source(file.path(code_dir,"FigS19_functions.R"), encoding = "UTF-8", local = TRUE)
  stats <- primary <- read_plot("FigS19d-g_染色质状态富集.csv")
  export_base("FigS19f_splicing_chromatin.pdf", function() {
    basepar(ps = 11, mar = c(3.8, 6.1, 2.8, 0.8))
    chr_component("splicing", "f")
  }, 120, 150)
})

## FigS19g
local({
  # FigS19g 甲基化染色质状态富集
  options(stringsAsFactors = FALSE)
  source(file.path(code_dir,"FigS19_functions.R"), encoding = "UTF-8", local = TRUE)
  stats <- primary <- read_plot("FigS19d-g_染色质状态富集.csv")
  export_base("FigS19g_methylation_chromatin.pdf", function() {
    basepar(ps = 11, mar = c(3.8, 6.1, 2.8, 0.8))
    chr_component("methylation", "g")
  }, 120, 150)
})
