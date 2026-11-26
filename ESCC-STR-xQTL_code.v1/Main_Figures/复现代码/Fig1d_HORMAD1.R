dir.create("PDF", showWarnings = FALSE)
# HORMAD1 癌旁箱线图
sig_pairs <- read.csv("Fig1d_normal_HORMAD1_model_statistics.csv", header=TRUE, check.names=FALSE)
sig_pairs$slope <- sig_pairs$stored_beta
sig_pairs$pval_nominal <- sig_pairs$stored_p
sig_pairs$qval <- sig_pairs$phenotype_qval
sig_pairs$motif <- sub("^.*:", "", sig_pairs$variant_id)
sig_pairs$motif_len <- nchar(sig_pairs$motif)
exp_QTL <- sig_pairs
exp_QTL$gene_name <- sub("^[^|]*\\|([^|]+)\\|.*$", "\\1", exp_QTL$phenotype_id)
eqtl_HORMAD1 <- read.csv(
  "Fig1d_normal_HORMAD1_scatter_points.csv",
  header = TRUE
)

eqtl_HORMAD1 <- eqtl_HORMAD1[
  complete.cases(eqtl_HORMAD1[, c("plot_value", "NCOPYsum")]),
]

geno_levels <- sort(unique(eqtl_HORMAD1$NCOPYsum))

eqtl_HORMAD1$NCOPYsum <- factor(
  eqtl_HORMAD1$NCOPYsum,
  levels = geno_levels
)

group_n <- table(eqtl_HORMAD1$NCOPYsum)

s <- "1:150753941:150753965:AAAAC"
g <- "ENSG00000143452"

stat_row <- sig_pairs[1, ]

stat_row <- stat_row[1, ]

beta <- stat_row$slope
P_nominal <- stat_row$pval_nominal
Q_value <- stat_row$qval
motif <- stat_row$motif

group_max <- tapply(
  eqtl_HORMAD1$plot_value,
  eqtl_HORMAD1$NCOPYsum,
  max,
  na.rm = TRUE
)

y_min <- min(eqtl_HORMAD1$plot_value)
y_max <- max(eqtl_HORMAD1$plot_value)

y_range <- y_max - y_min
if (y_range == 0) y_range <- 1

n_y <- group_max + 0.05 * y_range

y_limits <- c(
  y_min - 0.05 * y_range,
  y_max + 0.20 * y_range
)

pdf(file = "PDF/Fig1d_HORMAD1.pdf", width = 4, height = 5)
par(mar = c(5.1, 4.5, 6.3, 1.6))
set.seed(20261025)
boxplot(
  plot_value ~ NCOPYsum,
  data = eqtl_HORMAD1,

  col = "#acbedc",
  border = "black",
  outline = FALSE,
  boxwex = 0.65,

  xlab = "Sum number of STR units",
  ylab = "Expression log2(TPM + 1)",
  main = "",

  ylim = y_limits,
  las = 1,
  cex.axis = 1.1,
  cex.lab = 1.2,
  cex.main = 1.3
)

title(main="eQTL of HORMAD1", line=4.5, cex.main=1.3)

stripchart(
  plot_value ~ NCOPYsum,
  data = eqtl_HORMAD1,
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
