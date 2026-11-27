####Fig4f  SERPINB5 expression####
# 1. 读取数据
dir.create("PDF", showWarnings = FALSE)

eqtl_SERPINB5 <- read.csv("Fig4f_SERPINB5_source_data.csv",
                          stringsAsFactors = FALSE
)

plot_stats <- read.csv("Fig4f_SERPINB5_plot_stats.csv",
                       stringsAsFactors = FALSE
)

eqtl_SERPINB5 <- eqtl_SERPINB5[
  complete.cases(eqtl_SERPINB5[, c("plot_value", "NCOPYsum")]),
]

# 按 STR 重复次数排序
geno_levels <- sort(unique(eqtl_SERPINB5$NCOPYsum))

eqtl_SERPINB5$NCOPYsum <- factor(
  eqtl_SERPINB5$NCOPYsum,
  levels = geno_levels
)

# 每组样本数
group_n <- table(eqtl_SERPINB5$NCOPYsum)

# 2. 提取 QTL 统计信息
stat_row <- plot_stats[
  plot_stats$QTL_type == "eQTL",
]

stopifnot(nrow(stat_row) == 1)

s <- stat_row$STR_ID[1]
g <- stat_row$phenotype_ID[1]

beta <- stat_row$beta[1]
P_nominal <- stat_row$P[1]
Q_value <- stat_row$q[1]
motif <- stat_row$motif[1]
motif_len <- stat_row$motif_len[1]

# 3. 计算 n 标签的位置
group_max <- tapply(
  eqtl_SERPINB5$plot_value,
  eqtl_SERPINB5$NCOPYsum,
  max,
  na.rm = TRUE
)

y_min <- min(eqtl_SERPINB5$plot_value)
y_max <- max(eqtl_SERPINB5$plot_value)

y_range <- y_max - y_min
if (y_range == 0) y_range <- 1

n_y <- group_max + 0.05 * y_range

y_limits <- c(
  y_min - 0.05 * y_range,
  y_max + 0.20 * y_range
)


# 4. 使用 boxplot() 画图
pdf("PDF/Fig4f.pdf",width = 4.5,height = 6)
boxplot(
  plot_value ~ NCOPYsum,
  data = eqtl_SERPINB5,
  
  col = "#acbedc",
  border = "black",
  outline = FALSE,
  boxwex = 0.65,
  
  xlab = "Sum number of STR units",
  ylab = "Expression log2(TPM + 1)",
  main = "eqtl of SERPINB5",
  
  ylim = y_limits,
  las = 1,
  cex.axis = 1.1,
  cex.lab = 1.2,
  cex.main = 1.3
)

# 添加每个样本的散点
stripchart(
  plot_value ~ NCOPYsum,
  data = eqtl_SERPINB5,
  vertical = TRUE,
  method = "jitter",
  jitter = 0.15,
  pch = 21,
  cex = 0.8,
  bg = adjustcolor("#365F91", alpha.f = 0.5),
  col = adjustcolor("#365F91", alpha.f = 0.7),
  add = TRUE
)

# 在每个箱线图上方显示 n=xxx
text(
  x = seq_along(geno_levels),
  y = n_y,
  labels = paste0("n=", as.integer(group_n)),
  cex = 0.8,
  font = 2,
  col = "black"
)

# 添加 QTL 统计信息
mtext(
  paste0(
    "STR: ", s,
    "\n",
    "   Motif: ", motif,
    "   Beta=", signif(beta, 3),
    "   p=", signif(P_nominal, 3),
    "   q=", signif(Q_value, 3)
  ),
  side = 3,
  line = 0.3,
  cex = 0.8
)
dev.off()