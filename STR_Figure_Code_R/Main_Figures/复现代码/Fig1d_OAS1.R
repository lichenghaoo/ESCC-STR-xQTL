dir.create("PDF", showWarnings = FALSE)
# OAS1 癌旁箱线图
sig_pairs <- read.csv("Fig1d_normal_OAS1_model_statistics.csv", header=TRUE, check.names=FALSE)
sig_pairs$slope <- sig_pairs$stored_beta
sig_pairs$pval_nominal <- sig_pairs$stored_p
sig_pairs$qval <- sig_pairs$phenotype_qval
sig_pairs$motif <- sub("^.*:", "", sig_pairs$variant_id)
sig_pairs$motif_len <- nchar(sig_pairs$motif)
apa_QTL <- sig_pairs
apa_QTL$gene_name <- sub("^[^|]*\\|([^|]+)\\|.*$", "\\1", apa_QTL$phenotype_id)
aqtl_OAS1 <- read.csv(
  "Fig1d_normal_OAS1_scatter_points.csv",
  header = TRUE
)

aqtl_OAS1 <- aqtl_OAS1[
  complete.cases(aqtl_OAS1[, c("plot_value", "NCOPYsum")]),
]

geno_levels <- sort(unique(aqtl_OAS1$NCOPYsum))

aqtl_OAS1$NCOPYsum <- factor(
  aqtl_OAS1$NCOPYsum,
  levels = geno_levels
)

group_n <- table(aqtl_OAS1$NCOPYsum)

s <- "12:112924467:112924476:TA"
g <- "NM_002534.4|OAS1|chr12|+"

stat_row <- sig_pairs[1, ]

stat_row <- stat_row[1, ]

beta <- stat_row$slope
P_nominal <- stat_row$pval_nominal
Q_value <- stat_row$qval
motif <- stat_row$motif
motif_len <- stat_row$motif_len

group_max <- tapply(
  aqtl_OAS1$plot_value,
  aqtl_OAS1$NCOPYsum,
  max,
  na.rm = TRUE
)

y_min <- min(aqtl_OAS1$plot_value)
y_max <- max(aqtl_OAS1$plot_value)

y_range <- y_max - y_min
if (y_range == 0) y_range <- 1

n_y <- group_max + 0.05 * y_range

y_limits <- c(
  y_min - 0.05 * y_range,
  y_max + 0.20 * y_range
)

pdf(file = "PDF/Fig1d_OAS1.pdf", width = 4, height = 5)
par(mar = c(5.1, 4.5, 6.3, 1.6))
set.seed(20261024)
boxplot(
  plot_value ~ NCOPYsum,
  data = aqtl_OAS1,

  col = "#f1c0be",
  border = "black",
  outline = FALSE,
  boxwex = 0.65,

  xlab = "Sum number of STR units",
  ylab = "APA level",
  main = "",

  ylim = y_limits,
  las = 1,
  cex.axis = 1.1,
  cex.lab = 1.2,
  cex.main = 1.3
)

title(main="aQTL of OAS1", line=4.5, cex.main=1.3)

stripchart(
  plot_value ~ NCOPYsum,
  data = aqtl_OAS1,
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
