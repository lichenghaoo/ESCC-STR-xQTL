## FigS05a-f
local({
  library(ggplot2)
  library(patchwork)

  theme_set(
    theme_classic(base_size = 10, base_family = "sans") +
      theme(plot.title = element_text(size = 11, face = "plain", hjust = 0.5),
            plot.tag = element_text(size = 12, face = "plain"),
            legend.position = "bottom", legend.text = element_text(size = 8),
            legend.key.width = grid::unit(0.35, "cm"),
            axis.text = element_text(colour = "black"))
  )

  cols <- c("ESCC normal" = "#2F7E82", "ESCC tumor" = "#C98538", "1KGP EAS" = "#AF5067")
  labels <- c(normal = "ESCC normal", tumor = "ESCC tumor", EAS = "1KGP EAS")
  s <- read_plot("FigS05a-c_各样本位点数.csv")
  m <- read_plot("FigS05e_基序长度占比.csv")
  cr <- read_plot("FigS05d_分型率累计分布.csv")
  hl <- read_plot("FigS05f_等位基因长度累计分布.csv")
  s$cohort <- factor(labels[s$cohort], levels = names(cols))
  m$cohort <- factor(labels[m$cohort], levels = names(cols))
  cr$cohort <- factor(labels[cr$cohort], levels = names(cols))
  hl$cohort <- factor(labels[hl$cohort], levels = names(cols))

  # Each cohort uses its own final EnsembleTR CR80 locus set.
  p1 <- ggplot(s, aes(cohort, callable / 1e5, colour = cohort)) +
    geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.45) +
    geom_point(position = position_jitter(width = 0.13, height = 0, seed = 20260920),
               size = 0.5, alpha = 0.2) +
    scale_colour_manual(values = cols, guide = "none") +
    labs(x = NULL, y = expression("Loci per sample (" %*% 10^5 * ")"), title = "Callable STRs") +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))

  p3 <- ggplot(s, aes(cohort, called_at_polymorphic_loci / 1e5, colour = cohort)) +
    geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.45) +
    geom_point(position = position_jitter(width = 0.13, height = 0, seed = 20260920),
               size = 0.5, alpha = 0.2) +
    scale_colour_manual(values = cols, guide = "none") +
    labs(x = NULL, y = expression("Loci per sample (" %*% 10^5 * ")"), title = "Callable polymorphic STRs") +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))

  p4 <- ggplot(cr, aes(callrate, cdf, colour = cohort)) +
    geom_step(linewidth = 0.6) +
    scale_colour_manual(values = cols, name = NULL) +
    coord_cartesian(xlim = c(0.8, 1)) +
    labs(x = "Locus call rate", y = "Cumulative proportion of loci", title = "Call-rate distribution")

  p5 <- ggplot(m, aes(factor(period), proportion, fill = cohort)) +
    geom_col(position = "dodge", width = 0.8) +
    scale_fill_manual(values = cols, name = NULL) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1),
                       limits = c(0, 0.6), breaks = seq(0, 0.6, 0.1),
                       expand = expansion(mult = c(0, 0.015))) +
    labs(x = "Motif length (bp)", y = "Proportion of polymorphic STRs",
         title = "Polymorphic STR motif lengths")

  ha <- hl
  p6 <- ggplot(ha, aes(allele_bp, cdf, colour = cohort)) +
    geom_step(linewidth = 0.6) +
    scale_x_continuous(trans = scales::pseudo_log_trans(base = 10),
                       breaks = c(0, 10, 30, 100, 300, 1000)) +
    scale_colour_manual(values = cols, name = NULL) +
    labs(x = "Allele length (bp)", y = "Cumulative allele proportion", title = "Allele-length distribution")

  {
    draws <- read_plot("FigS05c_EAS抽样分位数.csv")
    draws$x <- 3 + seq(-0.24, 0.24, length.out = nrow(draws))
    escc <- s[s$cohort != "1KGP EAS", ]
    escc$x <- as.integer(escc$cohort)
    poly_range <- range(s$called_at_polymorphic_loci) / 1e5
    full_poly <- p3 + coord_cartesian(ylim = poly_range) + labs(subtitle = NULL)

    # Each EAS mark uses the median and quartiles of the 155 individuals in one draw.
    subset_poly <- ggplot(escc, aes(x, called_at_polymorphic_loci / 1e5,
                                    colour = cohort, group = cohort)) +
      geom_boxplot(width = 0.5, outlier.shape = NA, linewidth = 0.45) +
      geom_point(position = position_jitter(width = 0.13, height = 0, seed = 20260920),
                 size = 0.5, alpha = 0.2) +
      geom_linerange(data = draws, aes(x = x, ymin = q25 / 1e5,
                                      ymax = q75 / 1e5),
                     inherit.aes = FALSE, colour = cols[["1KGP EAS"]], linewidth = 0.45) +
      geom_point(data = draws, aes(x, median / 1e5),
                 inherit.aes = FALSE, colour = cols[["1KGP EAS"]], shape = 18, size = 1.25) +
      scale_x_continuous(breaks = 1:3, labels = c("ESCC normal","ESCC tumor","1KGP EAS\n(subsample)"), limits = c(0.4, 3.6), expand = expansion(0)) +
      scale_colour_manual(values = cols, guide = "none") +
      coord_cartesian(ylim = poly_range) +
      labs(x = NULL, y = expression("Loci per sample (" %*% 10^5 * ")"), title = "Callable polymorphic STRs",
           subtitle = NULL) +
      theme(axis.text.x = element_text(angle = 20, hjust = 1))

    p <- (p1 | full_poly | subset_poly) / (p4 | p5 | p6) &
      theme(plot.subtitle = element_text(size = 9, hjust = 0.5))
    p <- p + plot_annotation(tag_levels = "a")
    ggsave("FigS05.pdf", p, width=12, height=8, device=cairo_pdf)
  }
})
