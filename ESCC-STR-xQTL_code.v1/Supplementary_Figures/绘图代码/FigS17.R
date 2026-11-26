## FigS17a
local({
  # FigS17a PIP与motif长度
  options(stringsAsFactors = FALSE)
  library(ggplot2)
  library(grid)
  source(file.path(code_dir,"FigS17_style.R"), encoding = "UTF-8", local = TRUE)
  z <- read_plot("FigS17a_PIP散点.csv")
  cc <- read_plot("FigS17a-c_Spearman相关.csv")
  cc <- cc[cc$panel == "a", ]
  z$modality <- factor(z$modality, levels = mods)
  cc <- cc[match(mods, cc$modality), ]

  lab <- setNames(paste0(nlab[mods], "\nSpearman ρ = ", sprintf("%.3f", cc$coefficient)), mods)
  ss <- read_plot("FigS17a_分组均值及区间.csv")
  ss$modality <- factor(ss$modality, levels = mods)
  p <- ggplot(z, aes(x, PIP, color = modality)) +
    geom_point(position = position_jitter(width = 0.13, height = 0,
    seed = 20261027), size = 0.42, alpha = 0.16, stroke = 0) +
    geom_errorbar(data = ss, aes(x = x_median,
    ymin = CI_low, ymax = CI_high, color = modality), inherit.aes = FALSE, width = 0.1, linewidth = 0.65) +
    geom_point(data = ss, aes(x = x_median, y = PIP_mean, color = modality), inherit.aes = FALSE, shape = 21,
      fill = "white", size = 2.2, stroke = 0.8) +
    scale_color_manual(values = cols, guide = "none") +
    scale_x_continuous(limits = c(1.7, 6.3), breaks = 2:6, expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(limits = c(-0.025, 1.025), breaks = c(0, 0.25, 0.5, 0.75, 1), expand = expansion(mult = 0)) +
    facet_grid(~modality, labeller = as_labeller(lab)) + base + labs(tag = "a", x = "Motif length (bp)",
    y = "STR-level PIP")
  cairo_pdf("FigS17a_motif_length.pdf", width = 10.8, height = 3.02, family = "Arial")
  print(p)
  dev.off()
})

## FigS17b
local({
  # FigS17b PIP与重复次数
  options(stringsAsFactors = FALSE)
  library(ggplot2)
  library(grid)
  source(file.path(code_dir,"FigS17_style.R"), encoding = "UTF-8", local = TRUE)
  z <- read_plot("FigS17b_PIP散点.csv")
  cc <- read_plot("FigS17a-c_Spearman相关.csv")
  cc <- cc[cc$panel == "b", ]
  z$modality <- factor(z$modality, levels = mods)
  cc <- cc[match(mods, cc$modality), ]

  lab <- setNames(paste0(nlab[mods], "\nSpearman ρ = ", sprintf("%.3f", cc$coefficient)), mods)
  p <- ggplot(z, aes(x, PIP, color = modality)) +
    geom_point(position = position_identity(), size = 0.42,
    alpha = 0.16, stroke = 0) +
    scale_color_manual(values = cols, guide = "none") +
    scale_x_continuous(limits = c(0,
    30), breaks = seq(0, 30, 5), expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(limits = c(-0.025,
    1.025), breaks = c(0, 0.25, 0.5, 0.75, 1), expand = expansion(mult = 0)) +
    facet_grid(~modality,
    labeller = as_labeller(lab)) + base + labs(tag = "b", x = "Median allele repeat count", y = "STR-level PIP")
  cairo_pdf("FigS17b_allele_repeat_median.pdf", width = 10.8, height = 3.02, family = "Arial")
  print(p)
  dev.off()
})

## FigS17c
local({
  # FigS17c PIP与重复次数SD
  options(stringsAsFactors = FALSE)
  library(ggplot2)
  library(grid)
  source(file.path(code_dir,"FigS17_style.R"), encoding = "UTF-8", local = TRUE)
  z <- read_plot("FigS17c_PIP散点.csv")
  cc <- read_plot("FigS17a-c_Spearman相关.csv")
  cc <- cc[cc$panel == "c", ]
  z$modality <- factor(z$modality, levels = mods)
  cc <- cc[match(mods, cc$modality), ]

  lab <- setNames(paste0(nlab[mods], "\nSpearman ρ = ", sprintf("%.3f", cc$coefficient)), mods)
  p <- ggplot(z, aes(x, PIP, color = modality)) +
    geom_point(position = position_identity(), size = 0.42,
    alpha = 0.16, stroke = 0) +
    scale_color_manual(values = cols, guide = "none") +
    scale_x_continuous(limits = c(0,
    13), breaks = seq(0, 12, 2), expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(limits = c(-0.025,
    1.025), breaks = c(0, 0.25, 0.5, 0.75, 1), expand = expansion(mult = 0)) +
    facet_grid(~modality,
    labeller = as_labeller(lab)) + base + labs(tag = "c", x = "Allele repeat-count SD", y = "STR-level PIP")
  cairo_pdf("FigS17c_allele_repeat_sd.pdf", width = 10.8, height = 3.02, family = "Arial")
  print(p)
  dev.off()
})
