source(file.path(code_dir, "overlap_ternary.R"), encoding="UTF-8")

## FigS14a
local({
  plot_ternary("14a")
})

## FigS14b-e画图数据和代码
local({
  grDevices::cairo_pdf("FigS14b-e画图数据和代码.pdf", width=7.4, height=5.7, onefile=TRUE)
  library(ggpubr)
  set.seed(20261121)

  #### FigS14b 剪接比例 vs 表达，按基因型上色####
  library(ggplot2)
  dat <- read_plot("FigS14b-e_RMDN1散点.csv")
  geno_levels <- sort(unique(as.numeric(dat$geno_new)))
  dat$geno_new <- factor(
    dat$geno_new,
    levels = geno_levels
  )
  dat_clean <- na.omit(dat)
  gene_name <- "RMDN1"

  lev <- levels(dat$geno_new)
  if (length(lev) == 3) {
    pal <- c("#8E5BA6", "#DEC6E9", "#AAD1F0")
  } else if (length(lev) == 2) {
    pal <- c("#DEC6E9", "#AAD1F0")
  } else {
    pal <- colorRampPalette(
      c("#377EB8", "#AAD1F0", "#DEC6E9", "#8E5BA6")
    )(length(lev))
  }

  names(pal) <- lev

  p3 <- ggplot(
    dat,
    aes(
      x = splicing_level,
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
      values = pal, labels=function(x) ifelse(x=="32","≤32",x),
      name = "STR genotype"
    ) +
    
    labs(x="Splicing level",y="Gene expression") +
    
    theme_classic() +
    
    theme(
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      
      plot.title = element_text(
        hjust = 0.5,
        size = 5,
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

  ####FigS14c-e数据####
  library(ggplot2)
  library(ggpubr)
  dat <- read_plot("FigS14b-e_RMDN1散点.csv")
  geno_levels <- sort(unique(as.numeric(dat$geno_new)))
  group_n <- table(dat$geno_new)

  group_max <- tapply(
    dat$Gene_expression,
    dat$geno_new,
    max,
    na.rm = TRUE
  )

  y_min <- min(dat$Gene_expression, na.rm = TRUE)
  y_max <- max(dat$Gene_expression, na.rm = TRUE)
  y_range <- y_max - y_min
  if (y_range == 0) y_range <- 1

  n_y <- group_max + 0.05 * y_range
  y_limits <- c(
    y_min - 0.05 * y_range,
    y_max + 0.20 * y_range
  )

  boxplot(
    Gene_expression ~ geno_new,
    data = dat,
    col = "#acbedc",
    border = "black",
    outline = FALSE,
    boxwex = 0.65,
    xlab = "Sum number of STR units",
    names = ifelse(as.character(sort(unique(dat$geno_new)))=="32","≤32",as.character(sort(unique(dat$geno_new)))),
    ylab = "Gene expression",
    main = paste0("eQTL of ", gene_name),
    ylim = y_limits,
    las = 1,
    cex.axis = 1.1,
    cex.lab = 1.2,
    cex.main = 1.3
  )

  stripchart(
    Gene_expression ~ geno_new,
    data = dat,
    vertical = TRUE,
    method = "jitter",
    jitter = 0.15,
    pch = 21,
    cex = 0.8,
    bg = adjustcolor("#365F91", alpha.f = 0.5),
    col = adjustcolor("#365F91", alpha.f = 0.7),
    add = TRUE
  )

  text(
    x = seq_along(geno_levels),
    y = n_y,
    labels = paste0("n=", as.integer(group_n)),
    cex = 0.8,
    font = 2,
    col = "black"
  )

  ####FigS14d  sQTL / 剪接 —— 紫色####

  library(ggplot2)
  library(ggpubr)

  group_max <- tapply(
    dat$splicing_level,
    dat$geno_new,
    max,
    na.rm = TRUE
  )

  y_min <- min(dat$splicing_level, na.rm = TRUE)
  y_max <- max(dat$splicing_level, na.rm = TRUE)
  y_range <- y_max - y_min
  if (y_range == 0) y_range <- 1

  n_y <- group_max + 0.05 * y_range
  y_limits <- c(
    y_min - 0.05 * y_range,
    y_max + 0.20 * y_range
  )

  boxplot(
    splicing_level ~ geno_new,
    data = dat,
    col = "#DEAAD4",
    border = "black",
    outline = FALSE,
    boxwex = 0.65,
    xlab = "Sum number of STR units",
    names = ifelse(as.character(sort(unique(dat$geno_new)))=="32","≤32",as.character(sort(unique(dat$geno_new)))),
    ylab = "Splicing",
    main = paste0("sQTL of ", gene_name),
    ylim = y_limits,
    las = 1,
    cex.axis = 1.1,
    cex.lab = 1.2,
    cex.main = 1.3
  )

  stripchart(
    splicing_level ~ geno_new,
    data = dat,
    vertical = TRUE,
    method = "jitter",
    jitter = 0.15,
    pch = 21,
    cex = 0.8,
    bg = adjustcolor("#99548F", alpha.f = 0.5),
    col = adjustcolor("#99548F", alpha.f = 0.7),
    add = TRUE
  )

  text(
    x = seq_along(geno_levels),
    y = n_y,
    labels = paste0("n=", as.integer(group_n)),
    cex = 0.8,
    font = 2,
    col = "black"
  )

  ####FigS14e  排除剪接影响后的 eQTL —— 残差 vs 基因型####

  ct <- cor.test(
    dat_clean$resid_exp,
    as.numeric(dat_clean$geno_new)
  )
  cat("\n=== 残差表达 vs TR 长度 (Pearson) ===\n")
  print(ct)

  geno_levels <- levels(dat_clean$geno_new)

  group_n <- table(dat_clean$geno_new)

  group_max <- tapply(
    dat_clean$resid_exp,
    dat_clean$geno_new,
    max,
    na.rm = TRUE
  )

  y_min <- min(dat_clean$resid_exp, na.rm = TRUE)
  y_max <- max(dat_clean$resid_exp, na.rm = TRUE)

  y_range <- y_max - y_min
  if (y_range == 0) y_range <- 1

  n_y <- group_max + 0.05 * y_range

  y_limits <- c(
    y_min - 0.05 * y_range,
    y_max + 0.20 * y_range
  )

  R_value <- unname(ct$estimate)
  P_value <- ct$p.value

  stat_label <- paste0(
    "Pearson R = ", signif(R_value, 3),
    "    P = ", format(P_value, scientific = TRUE, digits = 3)
  )

  boxplot(
    resid_exp ~ geno_new,
    data = dat_clean,
    col = "#ACBEDC",
    border = "black",
    outline = FALSE,
    boxwex = 0.65,
    xlab = "Sum number of STR units",
    names = ifelse(as.character(sort(unique(dat$geno_new)))=="32","≤32",as.character(sort(unique(dat$geno_new)))),
    ylab = "Residual expression",
    main = paste0("eQTL of ", gene_name, " (splicing removed)"),
    ylim = y_limits,
    las = 1,
    cex.axis = 1.1,
    cex.lab = 1.2,
    cex.main = 1.1
  )

  stripchart(
    resid_exp ~ geno_new,
    data = dat_clean,
    vertical = TRUE,
    method = "jitter",
    jitter = 0.15,
    pch = 21,
    cex = 0.8,
    bg = adjustcolor("#365F91", alpha.f = 0.5),
    col = adjustcolor("#365F91", alpha.f = 0.7),
    add = TRUE
  )

  text(
    x = seq_along(geno_levels),
    y = n_y,
    labels = paste0("n=", as.integer(group_n)),
    cex = 0.8,
    font = 2,
    col = "black"
  )

  cat("\n=== All four figures generated ===\n")

  if (dev.cur() > 1) dev.off()
})

## FigS14f
local({
  plot_ternary("14f")
})

## FigS14g-j画图数据和代码
local({
  grDevices::cairo_pdf("FigS14g-j画图数据和代码.pdf", width=7.4, height=5.7, onefile=TRUE)
  library(ggpubr)
  set.seed(20261121)
  ####FigS14g  APA 水平 vs 表达，按基因型上色####
  library(ggplot2)
  dat <- read_plot("FigS14g-j_MXRA7散点.csv")

  geno_levels <- sort(unique(as.numeric(dat$geno_new)))
  dat$geno_new <- factor(
    dat$geno_new,
    levels = geno_levels
  )

  dat_clean <- dat
  gene_name <- "MXRA7"
  lev <- levels(dat$geno_new)

  if (length(lev) == 3) {
    pal <- c("#B75D5D", "#FFA5A5", "#A1C7A5")
  } else if (length(lev) == 2) {
    pal <- c("#B75D5D", "#598C74")
  } else {
    pal <- colorRampPalette(
      c("#598C74", "#A1C7A5", "#E7A6A0", "#C77778")
    )(length(lev))
  }

  names(pal) <- lev

  p3 <- ggplot(
    dat,
    aes(
      x = apa_level,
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
      values = pal,
      name = "STR genotype"
    ) +
    
    labs(x="APA level",y="Gene expression") +
    
    theme_classic() +
    
    theme(
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      
      plot.title = element_text(
        hjust = 0.5,
        size = 5,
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
  #### FigS14h-j数据####
  library(ggplot2)
  library(ggpubr)
  dat <- read_plot("FigS14g-j_MXRA7散点.csv")
  geno_levels <- sort(unique(as.numeric(dat$geno_new)))
  group_n <- table(dat$geno_new)

  group_max <- tapply(
    dat$Gene_expression,
    dat$geno_new,
    max,
    na.rm = TRUE
  )

  y_min <- min(dat$Gene_expression, na.rm = TRUE)
  y_max <- max(dat$Gene_expression, na.rm = TRUE)
  y_range <- y_max - y_min
  if (y_range == 0) y_range <- 1

  n_y <- group_max + 0.05 * y_range
  y_limits <- c(
    y_min - 0.05 * y_range,
    y_max + 0.20 * y_range
  )

  boxplot(
    Gene_expression ~ geno_new,
    data = dat,
    
    col = "#acbedc",
    border = "black",
    outline = FALSE,
    boxwex = 0.65,
    
    xlab = "Sum number of STR units",
    ylab = "Gene expression",
    main = paste0("eQTL of ", gene_name),
    
    ylim = y_limits,
    las = 1,
    cex.axis = 1.1,
    cex.lab = 1.2,
    cex.main = 1.3
  )

  stripchart(
    Gene_expression ~ geno_new,
    data = dat,
    vertical = TRUE,
    method = "jitter",
    jitter = 0.15,
    pch = 21,
    cex = 0.8,
    bg = adjustcolor("#365F91", alpha.f = 0.5),
    col = adjustcolor("#365F91", alpha.f = 0.7),
    add = TRUE
  )

  text(
    x = seq_along(geno_levels),
    y = n_y,
    labels = paste0("n=", as.integer(group_n)),
    cex = 0.8,
    font = 2,
    col = "black"
  )

  #### FigS14i  aQTL —— 粉色####

  group_n <- table(dat$geno_new)

  group_max <- tapply(
    dat$apa_level,
    dat$geno_new,
    max,
    na.rm = TRUE
  )

  y_min <- min(dat$apa_level, na.rm = TRUE)
  y_max <- max(dat$apa_level, na.rm = TRUE)
  y_range <- y_max - y_min
  if (y_range == 0) y_range <- 1

  n_y <- group_max + 0.05 * y_range
  y_limits <- c(
    y_min - 0.05 * y_range,
    y_max + 0.20 * y_range
  )

  boxplot(
    apa_level ~ geno_new,
    data = dat,
    
    col = "#f1c0be",
    border = "black",
    outline = FALSE,
    boxwex = 0.65,
    
    xlab = "Sum number of STR units",
    ylab = "APA level",
    main = paste0("aQTL of ", gene_name),
    
    ylim = y_limits,
    las = 1,
    cex.axis = 1.1,
    cex.lab = 1.2,
    cex.main = 1.3
  )

  stripchart(
    apa_level ~ geno_new,
    data = dat,
    vertical = TRUE,
    method = "jitter",
    jitter = 0.15,
    pch = 21,
    cex = 0.8,
    bg = adjustcolor("#B75D5D", alpha.f = 0.5),
    col = adjustcolor("#B75D5D", alpha.f = 0.7),
    add = TRUE
  )

  text(
    x = seq_along(geno_levels),
    y = n_y,
    labels = paste0("n=", as.integer(group_n)),
    cex = 0.8,
    font = 2,
    col = "black"
  )

  #### FigS14j  排除 APA 影响后的 eQTL —— 残差 vs 基因型####

  ct <- cor.test(
    dat_clean$resid_exp,
    as.numeric(dat_clean$geno_new)
  )

  cat("\n=== 残差表达 vs TR 长度 (Pearson) ===\n")
  print(ct)

  geno_levels <- levels(dat_clean$geno_new)

  group_n <- table(dat_clean$geno_new)

  group_max <- tapply(
    dat_clean$resid_exp,
    dat_clean$geno_new,
    max,
    na.rm = TRUE
  )

  y_min <- min(dat_clean$resid_exp, na.rm = TRUE)
  y_max <- max(dat_clean$resid_exp, na.rm = TRUE)

  y_range <- y_max - y_min
  if (y_range == 0) y_range <- 1

  n_y <- group_max + 0.05 * y_range

  y_limits <- c(
    y_min - 0.05 * y_range,
    y_max + 0.20 * y_range
  )

  R_value <- unname(ct$estimate)
  P_value <- ct$p.value

  stat_label <- paste0(
    "Pearson R = ", signif(R_value, 3),
    "    P = ", format(P_value, scientific = TRUE, digits = 3)
  )
  boxplot(
    resid_exp ~ geno_new,
    data = dat_clean,
    
    col = "#ACBEDC",
    border = "black",
    outline = FALSE,
    boxwex = 0.65,
    
    xlab = "Sum number of STR units",
    ylab = "Residual expression",
    main = paste0("eQTL of ", gene_name, " (APA removed)"),
    
    ylim = y_limits,
    las = 1,
    cex.axis = 1.1,
    cex.lab = 1.2,
    cex.main = 1.1
  )

  stripchart(
    resid_exp ~ geno_new,
    data = dat_clean,
    vertical = TRUE,
    method = "jitter",
    jitter = 0.15,
    pch = 21,
    cex = 0.8,
    bg = adjustcolor("#365F91", alpha.f = 0.5),
    col = adjustcolor("#365F91", alpha.f = 0.7),
    add = TRUE
  )

  text(
    x = seq_along(geno_levels),
    y = n_y,
    labels = paste0("n=", as.integer(group_n)),
    cex = 0.8,
    font = 2,
    col = "black"
  )

  cat("\n=== All four figures generated ===\n")

  if (dev.cur() > 1) dev.off()
})
