## FigS06a-b
local({
  library(ggplot2)
  library(patchwork)

  theme_set(
    theme_classic(base_size = 10, base_family = "sans") +
      theme(plot.title = element_text(size = 11, face = "plain"),
            plot.tag = element_text(size = 12, face = "plain"),
            legend.position = "bottom", axis.text = element_text(colour = "black"),
            strip.background = element_rect(fill = "white", colour = "black", linewidth = 0.35),
            strip.text = element_text(size = 10, face = "plain"))
  )

  cols <- c("ESCC normal" = "#2F7E82", "ESCC tumor" = "#C98538", "1KGP EAS" = "#AF5067")
  labels <- c(normal = "ESCC normal", tumor = "ESCC tumor", EAS = "1KGP EAS")
  di <- read_plot("FigS06a_相对参考长度计数.csv")
  dh <- read_plot("FigS06b_重复数差值累计分布.csv")
  di$cohort <- factor(labels[di$cohort], levels = names(cols))
  dh$cohort <- factor(labels[dh$cohort], levels = names(cols))

  # CR80 loci; each complete diploid genotype contributes two observed alleles.
  di$fraction <- di$n / ave(di$n, di$cohort, di$period, FUN = sum)
  di$direction <- factor(di$direction, levels = c("Shorter", "Reference length", "Longer"))
  # The panel heading pools allele counts over motif lengths before taking percentages.
  cohort_title <- vapply(names(labels), function(key) {
    rows <- di[di$cohort == labels[[key]], ]
    pct <- function(direction) 100 * sum(rows$n[rows$direction == direction]) / sum(rows$n)
    sprintf("%s: <span style='color:#185FAF'>%.2f%%</span>/<span style='color:#DF2629'>%.2f%%</span>",
            labels[[key]], pct("Shorter"), pct("Longer"))
  }, character(1))
  panel_title <- paste0("Overall allele proportions(<span style='color:#185FAF'>Shorter</span>/",
                        "<span style='color:#DF2629'>Longer</span>) : ", paste(cohort_title, collapse=" | "))

  p1 <- ggplot(di, aes(cohort, fraction, fill = direction)) +
    geom_col(width = 0.65) +
    facet_wrap(~ period, nrow = 1, labeller = as_labeller(function(x) paste0("motif: ", x))) +
    scale_fill_manual(values = c("Shorter" = "#56759D", "Reference length" = "#BFC7C7", "Longer" = "#B65F56"),
                      name = NULL) +
    scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25)) +
    labs(x = NULL, y = "Allele proportion", title = panel_title) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))

  p1 <- p1 + theme(plot.title = ggtext::element_markdown(size=11, margin=margin(b=4)))

  p2 <- ggplot(dh, aes(delta_ru, cdf, colour = cohort)) +
    geom_step(linewidth = 0.55) +
    facet_wrap(~ period, nrow = 1, labeller = as_labeller(function(x) paste0("motif: ", x))) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_x_continuous(trans = scales::pseudo_log_trans(base = 10), breaks = c(-100, -10, 0, 10, 100)) +
    labs(x = "Per-allele repeat-number difference from reference", y = "Cumulative allele proportion") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  p <- p1 / p2 + plot_annotation(tag_levels = "a")
  ggsave("FigS06.pdf",p,width=13,height=7.8,device=cairo_pdf)
})
