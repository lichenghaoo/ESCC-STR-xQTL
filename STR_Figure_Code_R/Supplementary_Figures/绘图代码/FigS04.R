## FigS04a-c
local({
  library(ggplot2)
  library(patchwork)

  theme_set(
    theme_classic(base_size = 10, base_family = "sans") +
      theme(plot.title = element_text(size = 11, face = "plain", hjust = 0.5),
            plot.subtitle = element_text(size = 8, hjust = 0.5),
            plot.tag = element_text(size = 12, face = "plain"),
            legend.position = "bottom", axis.text = element_text(colour = "black"))
  )

  b <- read_plot("FigS04a-c_二维分箱.csv")
  corr <- read_plot("FigS04a-c_相关系数.csv")
  scatter_plot <- function(metric, title) {
    cc <- corr[corr$metric == metric, ]
    ggplot(b[b$metric == metric, ], aes(x, y, fill = n)) +
      geom_tile(width = 1 / 80, height = 1 / 80) +
      geom_abline(slope = 1, intercept = 0, colour = "#666666", linetype = 2, linewidth = 0.3) +
      scale_fill_gradient(low = "#DAEEEA", high = "#00565E", trans = "log10", name = "Count",
                          labels = scales::label_number(accuracy = 1, big.mark = "")) +
      coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
      labs(x = "ESCC normal", y = "1KGP EAS", title = title) +
      annotate("text", x=.015,y=.975, hjust=0, vjust=1, label=sprintf("r = %.3f",cc$pearson),size=3)
  }

  p1 <- scatter_plot("H_exp", "Expected heterozygosity")
  p2 <- scatter_plot("H_obs", "Observed heterozygosity")
  p3 <- scatter_plot("allele_frequency", "Nonmodal allele frequency")
  p <- (p1 | p2 | p3) + plot_annotation(tag_levels = "a")

  ggsave("FigS04.pdf",p,width=12,height=4.6,device=cairo_pdf)
})
