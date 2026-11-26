library(VennDiagram)
library(grid)
dir.create("PDF", showWarnings = FALSE)
# 四类STR–基因对
STR_genes_list <- list(
  aSTR = read.csv("Fig1e_aSTR_STR_gene_pairs.csv", header = FALSE, check.names = FALSE)[[1]],
  mSTR = read.csv("Fig1e_mSTR_STR_gene_pairs.csv", header = FALSE, check.names = FALSE)[[1]],
  eSTR = read.csv("Fig1e_eSTR_STR_gene_pairs.csv", header = FALSE, check.names = FALSE)[[1]],
  sSTR = read.csv("Fig1e_sSTR_STR_gene_pairs.csv", header = FALSE, check.names = FALSE)[[1]]
)
venn.plot <- venn.diagram(
  x = STR_genes_list, category.names = c("aSTR", "mSTR", "eSTR", "sSTR"),
  force.unique = TRUE, filename = NULL,
  fill = c("#f1c0be", "#F1C89A", "#acbedc", "#DEAAD4"),
  alpha = 0.5, cex = 1.5, cat.cex = 1.2,
  main = "Four QTL STR-Gene Overlap", disable.logging = TRUE
)
cairo_pdf("PDF/Fig1e_STR基因对交集.pdf", width = 5, height = 5)
grid.draw(venn.plot)
dev.off()
