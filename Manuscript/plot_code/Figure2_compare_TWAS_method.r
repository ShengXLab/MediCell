#Run with conda r4.4.3
library(stringr)
library(dplyr)
library(tidyr)
library(ggVennDiagram)
library(ggplot2)
library(reshape2)
library(patchwork)
library(UpSetR)
library(grid)
library(data.table)
library(dendextend)

ROOT <- ".."
DIR <- file.path(ROOT, "processed_intermediate/")
output_dir <- file.path(ROOT, "figure", "Figure2")
index_dir <- paste0(DIR,"index/")
gene_pos_dir <- paste0(index_dir,"gene_pos_grch37.82.csv")
gene_pos_df <- read.csv(gene_pos_dir)
mhc_genes <- gene_pos_df$gene_name[gene_pos_df$chr %in% "6" & as.numeric(gene_pos_df$start) >= 28477797 & as.numeric(gene_pos_df$end) <= 33448354]

#pred is from MediCell;TWAS_ct(gdtruth) is from Reference(see Method);scpred is from scPrediXcan
TWAS_dir <- file.path(DIR, "TWAS_output")
TWAS_Pred_dir <- file.path(TWAS_dir, "SLE", "pbmc", "summary", "Bonfsig_allcelltype_result.csv")
TWAS_Pred <- read.csv(TWAS_Pred_dir)
twas_pred_filtered <- TWAS_Pred[!TWAS_Pred$gene_name %in% mhc_genes, ]

TWAS_ct_dir <- file.path(TWAS_dir, "Reference", "pbmc", "summary", "Bonfsig_allcelltype_result.csv")
TWAS_ct <- read.csv(TWAS_ct_dir)
TWAS_ct_filtered <- TWAS_ct[!TWAS_ct$gene_name %in% mhc_genes, ]
celltype_mapping <- list(
  "DC" = c("DC"),
  "Mono" = c("MonoC","MonoNC"),
  "NK" = c("NKmat","NKact"),
  "CD4T" = c("CD4all","CD4effCM","CD4TGFbStim"),
  "CD8T" = c("CD8all","CD8eff","CD8unknown"),
  "B" = c("BimmNaive", "Bmem", "Plasma")
)
celltype_mapping_df <- data.frame(
  detailed_celltype = unlist(celltype_mapping),
  main_celltype = rep(names(celltype_mapping), 
                      sapply(celltype_mapping, length)),
  stringsAsFactors = FALSE
)
TWAS_ct_filtered$cell_type_14 <- TWAS_ct_filtered$cell_type
TWAS_ct_filtered$cell_type <- celltype_mapping_df$main_celltype[
  match(TWAS_ct_filtered$cell_type_14, celltype_mapping_df$detailed_celltype)
]

scpredixcan_dir <- file.path(TWAS_dir, "scPrediXcan", "pbmc", "summary", "Bonfsig_allcelltype_result.csv")
scpredixcan <- read.csv(scpredixcan_dir)
colnames(scpredixcan)[colnames(scpredixcan) %in% c("gene_name","gene_id","cell_type")] <- c("gene_id","gene_name","cell_type_21")
scpredixcan_filtered <- scpredixcan[!scpredixcan$gene_name %in% mhc_genes, ]
scpredixcan_filtered <- scpredixcan_filtered[!grepl("^ENSG", scpredixcan_filtered$gene_name), ]
celltype_mapping <- list(
  "DC" = c("conventional_dendritic cell", "dendritic_cell", "plasmacytoid_dendritic_cell"),
  "Mono" = c("CD14-low_CD16-positive_monocyte", "CD14-positive_monocyte"),
  "NK" = c("CD16-negative_CD56-bright_natural_killer_cell_human", 
           "natural_killer_cell"),
  "CD4T" = c("CD4-positive_alpha-beta_cytotoxic_T_cell",
             "CD4-positive_alpha-beta_T_cell",
             "central_memory_CD4-positive_alpha-beta_T_cell",
             "effector_memory_CD4-positive_alpha-beta_T_cell",
             "naive_thymus-derived_CD4-positive_alpha-beta_T_cell",
             "regulatory_T_cell"),
  "CD8T" = c("CD8-positive_alpha-beta_T_cell",
             "central_memory_CD8-positive_alpha-beta_T_cell",
             "effector_memory_CD8-positive_alpha-beta_T_cell",
             "naive_thymus-derived_CD8-positive_alpha-beta_T_cell"),
  "B" = c("memory_B_cell", "naive_B_cell", "transitional_stage_B_cell")
)
celltype_mapping_df <- data.frame(
  detailed_celltype = unlist(celltype_mapping),
  main_celltype = rep(names(celltype_mapping), 
                      sapply(celltype_mapping, length)),
  stringsAsFactors = FALSE
)
scpredixcan_filtered$cell_type <- celltype_mapping_df$main_celltype[
  match(scpredixcan_filtered$cell_type_21, celltype_mapping_df$detailed_celltype)
]

set_pred <- unique(twas_pred_filtered$gene_name)
set_ct <- unique(TWAS_ct_filtered$gene_name) 
set_scpred <- unique(scpredixcan_filtered$gene_name)
all_genes <- unique(c(set_pred, set_ct, set_scpred))
comb_matrix <- data.frame(
  gene = all_genes,
  in_pred = as.integer(all_genes %in% set_pred),
  in_ct = as.integer(all_genes %in% set_ct),
  in_scpred = as.integer(all_genes %in% set_scpred)
)
comb_matrix$combination <- paste0(
  comb_matrix$in_pred,
  comb_matrix$in_ct,
  comb_matrix$in_scpred
)
comb_counts <- table(comb_matrix$combination)
max_length <- max(comb_counts) + 1
dt <- as.data.table(comb_matrix)

long_data <- comb_matrix %>%
  group_by(combination) %>%
  dplyr::mutate(row_num = row_number() + 1) %>%
  ungroup() %>%
  select(combination, gene, row_num)
count_rows <- data.frame(
  combination = names(comb_counts),
  gene = as.character(comb_counts),
  row_num = 1
)
all_data <- bind_rows(count_rows, long_data)
wide_data <- all_data %>%
  pivot_wider(
    id_cols = row_num,
    names_from = combination,
    values_from = gene,
    values_fill = NA
  ) %>%
  arrange(row_num) %>%
  select(-row_num)
wide_data <- cbind(
  row_type = c("count", rep("gene", nrow(wide_data)-1)),
  wide_data
)
colnames(wide_data) <- c("Method","scPrediXcan","gdTruthct","gdTruthct_scPrediXcan",
                         "MediCell","MediCell_scPrediXcan","MediCell_gdTruth","all")

gene_lists <- list(
  "MediCell" = unique(twas_pred_filtered$gene_name),
  "gdTruth_ct" = unique(TWAS_ct_filtered$gene_name),
  "scPredXcan" = unique(scpredixcan_filtered$gene_name)
)
upset_bonfp_dir <- paste0(output_dir,"/upset_gdTruth_MediCell_scPredXcan.pdf")
pdf(upset_bonfp_di, width = 8, height = 6)
upset(fromList(gene_lists), 
      order.by = "freq",
      mb.ratio = c(0.6, 0.4),
      text.scale = c(2.0, 2.0, 1.5, 1.5, 2.0, 2.0))
dev.off()
#table
cols <- c("in_pred", "in_ct", "in_scpred")
method <- comb_matrix[, cols]
comb_matrix_onltmethod <- data.frame(
  gene = comb_matrix$gene,
   methods = apply(method, 1, \(x) paste(names(x)[x == 1], collapse = ","))
)
upset_bonfp_df_dir <- paste0(output_dir,"/gene_comparison_onlymethod.csv")
write.csv(comb_matrix_onltmethod, upset_bonfp_df_dir, row.names = FALSE)

#heatmap
common <- na.omit(wide_data$all[-1])
gdTruthct_scPrediXcan <- na.omit(wide_data$gdTruthct_scPrediXcan[-1])
MediCell_scPrediXcan <- na.omit(wide_data$MediCell_scPrediXcan[-1])
MediCell_gdTruth <- na.omit(wide_data$MediCell_gdTruth[-1])
target_genes <- unique(c(common,MediCell_gdTruth,MediCell_scPrediXcan,gdTruthct_scPrediXcan))
target_genes <- factor(target_genes, levels = target_genes)

cell_order <- c("CD4T", "CD8T", "NK", "B", "Mono", "DC")
method_colors <- c("scPrediXcan" = "#a774c9", "MediCell" = "#f67d25", "Pseudobulk" = "#89c760")
get_sig_matrix <- function(dt, method_name){
  dt <- as.data.table(dt)
  dt[, bonferroni_p := pvalue * ngeneindb]
  dt[, sig := as.integer(bonferroni_p < 0.05)]
  dt <- dt[gene_name %in% target_genes & cell_type %in% cell_order]
  dt <- dt[, .(gene_name, cell_type, sig)]
  setnames(dt, "sig", paste0("sig_", method_name))
  return(dt)
}
sig_MediCell <- get_sig_matrix(twas_pred_filtered, "MediCell")
sig_gdTruthct <- get_sig_matrix(TWAS_ct_filtered, "gdTruthct")
sig_scPred <- get_sig_matrix(scpredixcan_filtered, "scPrediXcan")

comb <- merge(sig_MediCell, sig_gdTruthct, by = c("gene_name","cell_type"), all = TRUE)
comb <- merge(comb, sig_scPred, by = c("gene_name","cell_type"), all = TRUE)
comb[is.na(comb)] <- 0

dt_long <- melt(
  comb,
  id.vars = c("gene_name", "cell_type"),
  measure.vars = c("sig_MediCell", "sig_gdTruthct", "sig_scPrediXcan"),
  variable.name = "method_raw",
  value.name = "is_sig"
)
dt_long[, method := fcase(
  method_raw == "sig_MediCell", "MediCell",
  method_raw == "sig_gdTruthct", "Pseudobulk",
  method_raw == "sig_scPrediXcan", "scPrediXcan"
)]
method_order <- c("Pseudobulk", "MediCell", "scPrediXcan")
dt_long$method <- factor(dt_long$method, levels = method_order)
dt_long[, cell_method := paste0(cell_type, "_", method)]
full_grid_long <- expand.grid(
  gene_name = target_genes,
  cell_type = cell_order,
  method = method_order,
  stringsAsFactors = FALSE
)
setDT(full_grid_long)
full_grid_long[, cell_method := paste0(cell_type, "_", method)]
plot_data <- merge(
  full_grid_long[, .(gene_name, cell_type, method, cell_method)],
  dt_long[, .(gene_name, cell_method, is_sig)],
  by = c("gene_name", "cell_method"),
  all.x = TRUE
)
plot_data[is.na(is_sig), is_sig := 0]
level_vec <- c()
for(ct in cell_order){
  for(m in method_order){
    level_vec <- c(level_vec, paste0(ct, "_", m))
  }
}
plot_data[, cell_method := factor(cell_method, levels = level_vec)]
plot_data$gene_name <- factor(plot_data$gene_name, levels = rev(target_genes))
plot_data$ct_index <- match(plot_data$cell_type, cell_order)

heatmap_dir <- paste0(output_dir,"/gene_cell_method_separate_heatmap_check.pdf")
pdf(heatmap_dir, width = 10, height = 6)
ggplot(plot_data, aes(x = cell_method, y = gene_name)) +
  geom_tile(aes(fill = ifelse(is_sig == 1, method, NA)), color = "gray90", size = 0.3) +
  geom_vline(xintercept = seq(3.5, 15.5, by=3), linewidth=0.7, color="black") +
  scale_x_discrete(expand = c(-0.001, -0.001)) +
  scale_y_discrete(expand = c(-0.001, -0.001)) +
  scale_fill_manual(values = method_colors, na.value = "white", name = "Method", drop = FALSE) +
  labs(x = "Cell type & Method", y = "Gene") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 11),
    axis.title = element_text(size = 14),
    legend.position = "bottom",
    panel.grid = element_blank()
  )
dev.off()

get_z_matrix <- function(dt, method_name){
  dt <- as.data.table(dt)
  dt <- dt[gene_name %in% target_genes & cell_type %in% cell_order]
  dt <- dt[, .(gene_name, cell_type, zscore)]
  dt <- dt[, .(zscore = mean(zscore)), by = .(gene_name, cell_type)]
  setnames(dt, "zscore", paste0("z_", method_name))
  return(dt)
}
z_MediCell   <- get_z_matrix(twas_pred_filtered, "MediCell")
z_gdTruthct  <- get_z_matrix(TWAS_ct_filtered, "gdTruthct")
z_scPred     <- get_z_matrix(scpredixcan_filtered, "scPrediXcan")
comb_zscore <- expand.grid(
  gene_name = target_genes,
  cell_type = cell_order,
  stringsAsFactors = FALSE
)
setDT(comb_zscore)
comb_zscore <- merge(comb_zscore, z_MediCell, by=c("gene_name","cell_type"), all.x=T)
comb_zscore <- merge(comb_zscore, z_gdTruthct, by=c("gene_name","cell_type"), all.x=T)
comb_zscore <- merge(comb_zscore, z_scPred, by=c("gene_name","cell_type"), all.x=T)
plot_data_zscore <- melt(
  comb_zscore,
  id.vars = c("gene_name", "cell_type"),
  measure.vars = c("z_MediCell", "z_gdTruthct", "z_scPrediXcan"),
  variable.name = "Method",
  value.name = "zscore"
)
plot_data_zscore <- plot_data_zscore[!is.na(zscore)]
plot_data_zscore[, Method := gsub("z_", "", Method)]

shape_map <- c("MediCell" = 16, "gdTruthct" = 15, "scPrediXcan" = 17)
method_colors <- c("MediCell" = "#f67d25", "gdTruthct" = "#89c760", "scPrediXcan" = "#a774c9")
plot_data_zscore$cell_type <- factor(plot_data_zscore$cell_type, levels = cell_order)
plot_data_zscore$gene_name <- factor(plot_data_zscore$gene_name, levels = rev(target_genes))
plot_data_zscore$Method <- factor(plot_data_zscore$Method)

lollipop_plot_dir <- paste0(output_dir, "/gene_cell_zscore_lollipop.pdf")
pdf(lollipop_plot_dir, width=20, height=7)
ggplot(plot_data_zscore, aes(x = zscore, y = gene_name)) +
  geom_vline(xintercept = 0, color="black", linewidth=0.8) +
  geom_linerange(aes(xmin=0, xmax=zscore), linewidth=0.6, alpha=0.6) +
  geom_point(aes(shape = Method, color = Method), size = 4.5, stroke=1, alpha=0.95) +
  facet_wrap(~cell_type, nrow = 1, ncol = 6, scales = "free_y", strip.position = "top") +
  scale_color_manual(values = method_colors, name="Method") +
  scale_shape_manual(values = shape_map, name="Method") +
  labs(x = "Z-score", y = "Gene") +
  theme_bw() +
  theme(
    strip.text = element_text(size=16),
    strip.background = element_rect(fill="#f7f7f7", color="black"),
    axis.text.y = element_text(size=16),
    axis.text.x = element_text(size=16),
    axis.title = element_text(size=16),
    legend.position = "bottom",
    legend.box = "vertical",
    panel.spacing = unit(0.3, "lines")
  )
dev.off()

#table
plot_data_zscore_wide <- plot_data_zscore %>%
  pivot_wider(
    names_from = Method,
    values_from = zscore
  ) %>%
  filter(rowSums(is.na(across(c(MediCell, gdTruthct, scPrediXcan)))) < 3)
lollipop_df_dir <- paste0(output_dir, "/gene_cell_zscore_lollipop.csv")
write.csv(plot_data_zscore_wide, file = lollipop_df_dir, row.names = F)

