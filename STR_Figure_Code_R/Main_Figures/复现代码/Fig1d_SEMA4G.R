dir.create("PDF", showWarnings = FALSE)
# SEMA4G 癌旁箱线图
sig_pairs <- read.csv("Fig1d_normal_SEMA4G_model_statistics.csv", header=TRUE, check.names=FALSE)
sig_pairs$slope <- sig_pairs$stored_beta
sig_pairs$pval_nominal <- sig_pairs$stored_p
sig_pairs$qval <- sig_pairs$phenotype_qval
sig_pairs$motif <- sub("^.*:", "", sig_pairs$variant_id)
sig_pairs$motif_len <- nchar(sig_pairs$motif)
splicing_QTL <- sig_pairs
sqtl_SEMA4G <- read.csv(
  "Fig1d_normal_SEMA4G_scatter_points.csv",
  header = TRUE
)

sqtl_SEMA4G <- sqtl_SEMA4G[
  complete.cases(sqtl_SEMA4G[, c("plot_value", "NCOPYsum")]),
]

geno_levels <- sort(unique(sqtl_SEMA4G$NCOPYsum))

sqtl_SEMA4G$NCOPYsum <- factor(
  sqtl_SEMA4G$NCOPYsum,
  levels = geno_levels
)

group_n <- table(sqtl_SEMA4G$NCOPYsum)

s <- "10:100870256:100870277:AG"
g <- "10:100983817:100984034:clu_9614_-"

stat_row <- sig_pairs[1, ]

stat_row <- stat_row[1, ]

beta <- stat_row$slope
P_nominal <- stat_row$pval_nominal
Q_value <- stat_row$qval
motif <- stat_row$motif

group_max <- tapply(
  sqtl_SEMA4G$plot_value,
  sqtl_SEMA4G$NCOPYsum,
  max,
  na.rm = TRUE
)

y_min <- min(sqtl_SEMA4G$plot_value)
y_max <- max(sqtl_SEMA4G$plot_value)

y_range <- y_max - y_min
if (y_range == 0) y_range <- 1

n_y <- group_max + 0.05 * y_range

y_limits <- c(
  y_min - 0.05 * y_range,
  y_max + 0.20 * y_range
)

pdf(file = "PDF/Fig1d_SEMA4G.pdf", width = 4, height = 5)
par(mar = c(5.1, 4.5, 6.3, 1.6))
set.seed(20261026)
boxplot(
  plot_value ~ NCOPYsum,
  data = sqtl_SEMA4G,

  col = "#DEAAD4",
  border = "black",
  outline = FALSE,
  boxwex = 0.65,

  xlab = "Sum number of STR units",
  ylab = "Splicing ratio",
  main = "",

  ylim = y_limits,
  las = 1,
  cex.axis = 1.1,
  cex.lab = 1.2,
  cex.main = 1.3
)

title(main="sQTL of SEMA4G", line=4.5, cex.main=1.3)

stripchart(
  plot_value ~ NCOPYsum,
  data = sqtl_SEMA4G,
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

mtext(
  paste0(
    "STR: ", s,
    "\n",
    "   Motif: ", motif,
    "   Beta(INT)=", signif(beta, 3),
    "\n",
    "p=", signif(P_nominal, 3),
    "   q=", signif(Q_value, 3)
  ),
  side = 3,
  line = 0.3,
  cex = 0.8
)
dev.off()
