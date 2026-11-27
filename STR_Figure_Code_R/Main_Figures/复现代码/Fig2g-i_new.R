library(ggplot2)
library(ggpubr)
dir.create("PDF", showWarnings = FALSE)
# ============================================================
# 1. 读取画图数据
# ============================================================

dat <- read.csv("Fig2g-i_TREX1_source_data.csv",
  stringsAsFactors = FALSE
)

plot_stats <- read.csv("Fig2g-i_TREX1_plot_stats.csv",
  stringsAsFactors = FALSE
)

# ============================================================
# 2. 恢复原来的基因型分组
# ============================================================

geno_levels <- sort(unique(as.numeric(dat$geno_new)))

dat$geno_new <- factor(
  dat$geno_new,
  levels = geno_levels
)

# Fig4 直接使用 CSV 中保存的残差
dat_clean <- dat

# ============================================================
# 3. 提取 eQTL 和 mQTL 统计结果
# ============================================================

eq <- plot_stats[
  plot_stats$QTL_type == "eQTL",
  ,
  drop = FALSE
]

aq <- plot_stats[
  plot_stats$QTL_type == "cQTL",
  ,
  drop = FALSE
]

stopifnot(nrow(eq) == 1, nrow(aq) == 1)

# 恢复原来画图使用的统计变量
eq$slope <- eq$beta
eq$pval_nominal <- eq$P
eq$qval <- eq$q

aq$slope <- aq$beta
aq$pval_nominal <- aq$P
aq$qval <- aq$q

# ============================================================
# 4. 从 CSV 提取位点信息
# ============================================================

# STR 位点
s <- eq$STR_ID[1]

# eQTL 对应 ENSG ID
g <- eq$phenotype_ID[1]

# mQTL 对应 CpG ID
CpG_id <- aq$phenotype_ID[1]

# STR motif
motif <- eq$motif[1]
motif_len <- eq$motif_len[1]

# 基因名称
gene_name <- "TREX1"

# 检查两类 QTL 是否对应同一个 STR
stopifnot(
  eq$STR_ID[1] == aq$STR_ID[1],
  eq$motif[1] == aq$motif[1],
  eq$motif_len[1] == aq$motif_len[1],
  grepl("^ENSG", g)
)

cat("STR:", s, "\n")
cat("Gene:", g, gene_name, "\n")
cat("CpG:", CpG_id, "\n")
cat("Motif:", motif, "\n")


# ============================================================
# Fig2g  eQTL
# ============================================================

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
pdf(
  "PDF/Fig2g.pdf",
  width = 4.5,
  height = 4.5
)
boxplot(
  Gene_expression ~ geno_new,
  data = dat,
  
  col = "#acbedc",
  border = "black",
  outline = FALSE,
  boxwex = 0.65,
  
  xlab = "Sum number of STR units",
  ylab = paste0("Expression", expression(log[2] ~ (TPM + 1))),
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

mtext(
  paste0(
    "STR: ", s,
    "\n",
    "   Motif: ", motif, " (", motif_len, " bp)",
    "   Beta=", signif(eq$slope, 4),
    "   p=", signif(eq$pval_nominal, 4),
    "   q=", signif(eq$qval, 4)
  ),
  side = 3,
  line = 0.3,
  cex = 0.8
)
dev.off()


# ============================================================
# Fig2h  mQTL / 甲基化 —— 橙色
# ============================================================

group_max <- tapply(
  dat$CpG_level,
  dat$geno_new,
  max,
  na.rm = TRUE
)

y_min <- min(dat$CpG_level, na.rm = TRUE)
y_max <- max(dat$CpG_level, na.rm = TRUE)

y_range <- y_max - y_min
if (y_range == 0) y_range <- 1

n_y <- group_max + 0.05 * y_range

y_limits <- c(
  y_min - 0.05 * y_range,
  y_max + 0.20 * y_range
)
pdf(
  "PDF/Fig2h.pdf",
  width = 4.5,
  height = 4.5
)
boxplot(
  CpG_level ~ geno_new,
  data = dat,
  
  col = "#F1C89A",
  border = "black",
  outline = FALSE,
  boxwex = 0.65,
  
  xlab = "Sum number of STR units",
  ylab = "CpG methylation",
  main = paste0("mQTL of ", gene_name),
  
  ylim = y_limits,
  las = 1,
  cex.axis = 1.1,
  cex.lab = 1.2
)

stripchart(
  CpG_level ~ geno_new,
  data = dat,
  vertical = TRUE,
  method = "jitter",
  jitter = 0.15,
  pch = 21,
  cex = 0.8,
  bg = adjustcolor("#BF803D", alpha.f = 0.5),
  col = adjustcolor("#BF803D", alpha.f = 0.7),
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
    "CpG: ", CpG_id,
    "\n",
    "Beta=", signif(aq$slope, 3),
    "   P=", signif(aq$pval_nominal, 3),
    "   q=", signif(aq$qval, 3)
  ),
  side = 3,
  line = 0.3,
  cex = 0.80
)
dev.off()
# ============================================================
# Fig2i  排除 CpG 影响后的 eQTL —— 残差 vs 基因型
# ============================================================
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
pdf(
  "PDF/Fig2i.pdf",
  width = 4.5,
  height = 4.5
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
  main = paste0("eQTL of ", gene_name, " (CpG removed)"),
  
  ylim = y_limits,
  las = 1,
  cex.axis = 1,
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

mtext(
  paste0(stat_label),
  side = 3,
  line = 0.3,
  cex = 0.8
)
dev.off()