library(dplyr)
library(tidyr)
library(textshape)
library(purrr)
library(tibble)
library(ggplot2)
library(ComplexHeatmap) 
library(circlize)
library(data.table)

ROOT <- getwd()
DIR <- file.path(ROOT, "processed_intermediate/lincs")
output_dir <- file.path(ROOT, "figure", "Figure6")

ct_list_pbmc <- c("B", "CD4T", "CD8T", "DC", "Mono", "NK")
ct_list_glom <- c("Endo","Podo","MC","MNP","NK","NKT","CD8T","Th_cell","Bcell")
ct_list_tub<- c("PT","LOH","DCT","CDICA","CDICB","MNP","Plasmacytoid_DC","NK","NKT","CD8T","Th_cell","Bcell")

pbmc_dir <- file.path(DIR, "pbmcRes_sle.RData")
pbmc_output_dir <- file.path(output_dir, "sle_pbmc_zscore_heatmap.pdf")
load(pbmc_dir)
result_sle_pbmc_z <- result
pdf(pbmc_output_dir, width = 6, height = 12)
Heatmap(result_sle_pbmc_z, name = "rank zscore",
  col = colorRamp2(breaks = c(-2, 0, 2), colors = c("#246906", "#ffeb3d", "#b2182b")),
  cluster_rows = TRUE, cluster_columns = FALSE,
  column_order = ct_list_pbmc,
  clustering_method_rows = "complete",
  show_row_dend = FALSE, show_column_dend = FALSE,
  row_dend_width = unit(3, "cm"),
  row_names_gp = gpar(fontsize = 11),
  column_names_gp = gpar(fontsize = 11),
  column_names_rot = 45,
  rect_gp = gpar(col = "gray90", lwd = 0.3),
  border = FALSE
)
dev.off()
#table
pbmc_sle_all_dir <- file.path(DIR, "pbmc_sle_all.txt")
pbmc_sle_all <- fread(pbmc_sle_all_dir)
result_sle_pbmc_z <- as.data.frame(result_sle_pbmc_z)
result_sle_pbmc_z$pert_iname <- rownames(result_sle_pbmc_z)

combined_pbmc <- merge(
  x = pbmc_sle_all,
  y = result_sle_pbmc_z,
  by = "pert_iname",
  all.x = TRUE)
combined_pbmc_dir <- file.path(output_dir, "sle_pbmc_zscore.csv")
write.csv(combined_pbmc,combined_pbmc_dir ,row.names = FALSE)

#glom
glom_dir <- file.path(DIR, "glomRes_sle.RData")
glom_output_dir <- file.path(output_dir, "sle_glom_zscore_heatmap.pdf")
load(glom_dir)
result_sle_glom <- result
result_sle_glom_z <- (result_sle_glom - rowMeans(result_sle_glom)) / apply(result_sle_glom,1,sd)
pdf(glom_output_dir, width = 6, height = 12)
Heatmap(result_sle_glom_z, name = "rank zscore",
  col = colorRamp2(breaks = c(-2, 0, 2), colors = c("#246906", "#ffeb3d", "#b2182b")),
  cluster_rows = TRUE, cluster_columns = FALSE,
  column_order = ct_list_glom,
  clustering_distance_rows = function(x) as.dist(1 - cor(t(x))),
  clustering_method_rows = "complete",
  show_row_dend = FALSE, show_column_dend = FALSE,
  row_dend_width = unit(3, "cm"),
  row_names_gp = gpar(fontsize = 11),
  column_names_gp = gpar(fontsize = 11),
  column_names_rot = 45,
  rect_gp = gpar(col = "gray90", lwd = 0.3),
  border = FALSE
)
dev.off()
#table
glom_sle_all_dir <- file.path(DIR, "glom_sle_all.txt")
result_sle_glom <- result
glom_sle_all <- fread(glom_sle_all_dir)
result_sle_glom <- as.data.frame(result_sle_glom)
result_sle_glom$pert_iname <- rownames(result_sle_glom)
combined_glom <- merge(
  x = glom_sle_all,
  y = result_sle_glom,
  by = "pert_iname",
  all.x = TRUE
)
combined_glom_dir <- file.path(output_dir, "sle_glom_zscore.csv")
write.csv(combined_glom,combined_glom_dir,row.names = FALSE)


#tub
tub_dir <- file.path(DIR, "tubRes_sle.RData")
tub_output_dir <- file.path(output_dir, "sle_tub_zscore_heatmap.pdf")
load(tub_dir)
result_sle_tub <- result
result_sle_tub_z <- (result_sle_tub - rowMeans(result_sle_tub)) / apply(result_sle_tub,1,sd)

pdf(tub_output_dir, width = 6, height = 12)
Heatmap(result_sle_tub_z, name = "rank zscore",
  col = colorRamp2(breaks = c(-2, 0, 2), colors = c("#246906", "#ffeb3d", "#b2182b")),
  cluster_rows = TRUE, cluster_columns = FALSE,
  column_order = ct_list_tub,
  clustering_distance_rows = function(x) as.dist(1 - cor(t(x))),
  clustering_method_rows = "complete",
  show_row_dend = FALSE, show_column_dend = FALSE,
  row_dend_width = unit(3, "cm"),
  row_names_gp = gpar(fontsize = 11),
  column_names_gp = gpar(fontsize = 11),
  column_names_rot = 45,
  rect_gp = gpar(col = "gray90", lwd = 0.3),
  border = FALSE
)
dev.off()
tub_sle_all_dir <- file.path(DIR, "tub_sle_all.txt")
result_sle_tub <- result
tub_sle_all <- fread(tub_sle_all_dir)
result_sle_tub <- as.data.frame(result_sle_tub)
result_sle_tub$pert_iname <- rownames(result_sle_tub)
combined_tub <- merge(
  x = tub_sle_all,
  y = result_sle_tub,
  by = "pert_iname",
  all.x = TRUE
)
combined_tub_dir <- file.path(output_dir, "sle_tub_zscore.csv")
write.csv(combined_tub,combined_tub_dir,row.names = FALSE)

