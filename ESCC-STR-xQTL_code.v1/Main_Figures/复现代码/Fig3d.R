library(ComplexHeatmap)
library(grid)
dir.create("PDF", showWarnings = FALSE)

mutations <- read.csv("Fig3d_normal_mutation_matrix.csv", check.names = FALSE)
source <- read.csv("Fig3d_normal_frequencies_and_membership.csv", check.names = FALSE)
top_data <- read.csv("Fig3d_top_mutation_counts_displayed_order.csv", check.names = FALSE)
mutation_palette <- read.csv("Fig3d_mutation_palette.csv", check.names = FALSE)
membership_palette <- read.csv("Fig3d_QTL_membership_palette.csv", check.names = FALSE)
rownames(mutations) <- mutations$gene
mat <- as.matrix(mutations[, top_data$sample, drop = FALSE])
mat[is.na(mat)] <- ""
genes <- rownames(mat)
source <- source[match(genes, source$gene), ]
membership <- as.matrix(source[, c("aQTL", "eQTL", "sQTL", "mQTL")])
rownames(membership) <- genes
mut_cols <- setNames(mutation_palette$hex, mutation_palette$mutation_class)
burden_types <- names(mut_cols)[names(mut_cols) %in% names(top_data)]
burden_tab <- as.matrix(top_data[, burden_types, drop = FALSE])
rownames(burden_tab) <- top_data$sample
burden_total <- top_data$total_nonsyn_mutations
gene_mut_label <- paste0(source$rounded_percent, "%")
val <- unique(as.vector(mat))
val <- val[val != ""]

# 突变类别的方格颜色
alter_fun <- list(background = function(x, y, w, h) grid.rect(x, y, w * 0.95, h * 0.95,
                  gp = gpar(fill = "#FFFFFF", col = NA)))
for (mt in names(mut_cols)) alter_fun[[mt]] <- local({
  color <- mut_cols[mt]
  function(x, y, w, h) grid.rect(x, y, w * 0.95, h * 0.95, gp = gpar(fill = color, col = NA))
})
used_cols <- mut_cols[names(mut_cols) %in% union(val, burden_types)]
body_cols <- mut_cols[names(mut_cols) %in% val]
mutation_legend <- Legend(title = "Mutation class", labels = names(used_cols),
                         legend_gp = gpar(fill = unname(used_cols), col = NA),
                         labels_gp = gpar(fontsize = 9), title_gp = gpar(fontsize = 10))
top_max <- max(burden_total)
top_track <- HeatmapAnnotation(
  `TMB (count)` = anno_barplot(burden_tab, bar_width = 1, border = FALSE,
    gp = gpar(fill = unname(mut_cols[burden_types]), col = NA),
    ylim = c(0, top_max), axis_param = list(side = "left", at = c(0, top_max),
      labels = c("0", as.character(top_max)), gp = gpar(fontsize = 9))),
  height = unit(1.2, "cm"), annotation_label = "TMB
(count)",
  annotation_name_side = "left", annotation_name_rot = 90,
  annotation_name_gp = gpar(fontsize = 8.5))

ht <- oncoPrint(mat, name = "Mutations", alter_fun = alter_fun, col = body_cols,
  alter_fun_is_vectorized = FALSE,
  remove_empty_columns = TRUE, remove_empty_rows = TRUE,
  show_column_names = FALSE, show_row_names = FALSE, show_pct = FALSE,
  top_annotation = top_track, row_order = seq_along(genes), column_order = seq_len(ncol(mat)),
  right_annotation = rowAnnotation(
    freq = anno_text(gene_mut_label, just = "right", location = unit(1, "npc"), gp = gpar(fontsize = 10)),
    `No. of samples` = anno_oncoprint_barplot(), annotation_width = unit(c(0.65, 1.9), "cm"),
    show_annotation_name = c(FALSE, TRUE), annotation_name_side = "top",
    annotation_name_rot = 0, annotation_name_gp = gpar(fontsize = 10)),
  column_title = sprintf("Altered in %d (%.2f%%) of %d samples", ncol(mat),
                         100 * ncol(mat) / source$cohort_samples[1], source$cohort_samples[1]),
  column_title_gp = gpar(fontsize = 12), show_heatmap_legend = FALSE)

member_ht <- Heatmap(membership, name = "QTL membership",
  col = c("0" = "white", setNames(membership_palette$hex, as.character(1:4))),
  cluster_rows = FALSE, cluster_columns = FALSE, row_order = seq_len(nrow(membership)),
  show_heatmap_legend = FALSE, show_column_names = TRUE, column_names_rot = 45,
  column_names_gp = gpar(fontsize = 10), show_row_names = TRUE, row_names_side = "left",
  row_names_gp = gpar(fontsize = 11, fontface = "italic"),
  rect_gp = gpar(col = "#070304", lwd = 0.5), width = unit(1.4, "cm"))

cairo_pdf("PDF/Fig3d_突变瀑布图.pdf", width = 12, height = 6)
draw(member_ht + ht, main_heatmap = "Mutations", heatmap_legend_side = "right", merge_legends = TRUE,
     heatmap_legend_list = list(mutation_legend), ht_gap = unit(1.5, "mm"))
decorate_annotation("No. of samples", {
  grid.text("No. of samples", x = unit(0.5, "npc"), y = unit(1, "npc") + unit(6, "mm"),
            just = "bottom", gp = gpar(fontsize = 10))
})
dev.off()
