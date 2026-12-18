#Run with conda r4.4.3
library(ggplot2)
library(dplyr)
library(extrafont)
library(patchwork)
library(cluster)
library(Seurat)
library(pheatmap)
library(tidyr)
library(cowplot)

ROOT <- ".."
DIR <- file.path(ROOT, "processed_intermediate/")
output_dir <- file.path(ROOT, "figure", "Figure2")
index_dir <- paste0(DIR,"index/")
gene_pos_dir <- paste0(index_dir,"gene_pos_grch37.82.csv")
gene_pos_df <- read.csv(gene_pos_dir)
mhc_genes <- gene_pos_df$gene_name[gene_pos_df$chr %in% "6" & as.numeric(gene_pos_df$start) >= 28477797 & as.numeric(gene_pos_df$end) <= 33448354]
TWAS_dir <- paste0(DIR,"TWAS_output/SLE/glom/summary/Bonfsig_allcelltype_result.csv")
glom_twas <- read.csv(TWAS_dir)
ct_order_glom <- c("Endo", "Podo", "MC", "MNP", "NK", "NKT", "CD8T", "Th_cell", "Bcell")
glom_twas$cell_type <- factor(glom_twas$cell_type, levels = rev(ct_order_glom))
glom_twas_filtered <- glom_twas[!glom_twas$gene_name %in% mhc_genes, ]

gene_pos_df$chr <- factor(gene_pos_df$chr,
                          levels = c(1:22, "X", "Y", "MT", "M"))
gene_pos_filtered <- gene_pos_df %>%
  filter(gene_name %in% glom_twas_filtered$gene_name)
gene_pos_ordered <- gene_pos_filtered %>%
  arrange(chr, start)
gene_order <- unique(gene_pos_ordered$gene_name)

# YoungscRNAseqKidneyAddImmune_findallmarkers_wf.RData is access-restricted; raw data cannot be shared publicly
scRNA_raw_dir <- file.path(ROOT, "raw_data", "scRNA_seq", "YoungscRNAseqKidneyAddImmune_findallmarkers_wf.RData")
load(scRNA_raw_dir)
myNew@meta.data$myCT <- gsub("Plasmacytoid_DC", "pDC", myNew@meta.data$myCT)

cells_to_keep <- colnames(myNew)[myNew$myCT %in% ct_order_glom]
gene_clean <- toupper(gsub("\\_.*", "", rownames(myNew)))
twas_gene_upper <- toupper(glom_twas_filtered$gene_name)
genes_to_keep <- rownames(myNew)[gene_clean %in% twas_gene_upper]

tmp_seu <- myNew[, cells_to_keep]
Idents(tmp_seu) <- tmp_seu$myCT
avg_res <- AverageExpression(tmp_seu, assays = "RNA", layer = "data", weighted = FALSE, return.seurat = FALSE)$RNA
avg_df_full <- as.data.frame(avg_res)
avg_df_full$gene <- rownames(avg_df_full)
genes_use <- unique(genes_to_keep)
avg_df_sub <- avg_df_full[avg_df_full$gene %in% genes_use, ]
rownames(avg_df_sub) <- avg_df_sub$gene
avg_df_sub <- avg_df_sub[, ct_order_glom]
avg_expr_df <- avg_df_sub
avg_expr_scaled <- t(scale(t(avg_expr_df)))

twas_wide <- glom_twas_filtered %>%
  select(gene_name, cell_type, effect_size) %>%
  pivot_wider(names_from = cell_type, values_from = effect_size, values_fill = 0)
twas_wide <- twas_wide[match(gene_order, twas_wide$gene_name), ]
twas_matrix <- as.matrix(twas_wide[, -1])
rownames(twas_matrix) <- twas_wide$gene_name
twas_matrix <- twas_matrix[, ct_order_glom]
cell_types <- colnames(avg_expr_scaled)
genes <- rownames(avg_expr_scaled)

mean_expr_across_celltypes <- rowMeans(avg_expr_df)
sd_expr_across_celltypes <- apply(avg_expr_df, 1, sd)
specific_genes_matrix <- matrix(FALSE, nrow = nrow(avg_expr_df), ncol = ncol(avg_expr_df),
                                 dimnames = list(rownames(avg_expr_df), colnames(avg_expr_df)))
for(i in 1:nrow(avg_expr_df)) {
  for(j in 1:ncol(avg_expr_df)) {
    if(avg_expr_df[i,j] > (mean_expr_across_celltypes[i] + sd_expr_across_celltypes[i])) {
      specific_genes_matrix[i,j] = TRUE
    }
  }
}
specific_genes_long <- as.data.frame(as.table(specific_genes_matrix))
colnames(specific_genes_long) <- c("gene", "cell_type", "is_specific")
specific_genes_long <- specific_genes_long[specific_genes_long$is_specific, ]
specific_genes_long <- specific_genes_long[specific_genes_long$gene %in% gene_order &
                                             specific_genes_long$cell_type %in% ct_order_glom, ]

heatmap_data <- data.frame(
  cell_type = rep(colnames(avg_expr_scaled), each = nrow(avg_expr_scaled)),
  gene = rep(rownames(avg_expr_scaled), times = ncol(avg_expr_scaled)),
  zscore = as.vector(avg_expr_scaled)
)
heatmap_data$cell_type <- factor(heatmap_data$cell_type, levels = rev(ct_order_glom))
heatmap_data$gene <- factor(heatmap_data$gene, levels = gene_order)

cell_count <- aggregate(gene_name ~ cell_type, data = glom_twas_filtered, FUN = function(x) length(unique(x)))
colnames(cell_count)[2] <- "gene_count"
ct_order_with_count <- paste0(ct_order_glom, " (", cell_count$gene_count[match(ct_order_glom, cell_count$cell_type)], ")")

#Two genes detected in deconvoluted bulk TWAS results are absent from the scRNA-seq expression matrix used for plotting; retained in the table but excluded from heatmap
rmgene <- setdiff(glom_twas_filtered$gene_name,heatmap_data$gene)
glom_twas_filtered <- glom_twas_filtered[!glom_twas_filtered$gene_name %in% rmgene,]
heatmap_data <- heatmap_data[!heatmap_data$gene %in% rmgene,]
gene_order <- gene_order[!gene_order %in% rmgene]

summary_plot_dir <- paste0(output_dir,"/SLE_glom_combined_heatmap_dotplot_bonfp.pdf")
pdf(summary_plot_dir, width = 45, height = 15)
TWAS_p <- ggplot(glom_twas_filtered, aes(x = gene_name, y = cell_type,
                                         fill = ifelse(effect_size > 0, "Positive", "Negative"),
                                         size = 20)) +
  geom_point(shape = 21, color = "#FFFFFF", size = 14, position = position_nudge(x = 0)) +
  scale_x_discrete(limits = gene_order, expand = c(0.01, 0.01), drop = FALSE) +
  scale_y_discrete(limits = rev(ct_order_glom), labels = rev(ct_order_with_count)) +
  scale_fill_manual(
    name = "Effect direction",
    values = c("Negative" = "#894297", "Positive" = "#f67d25"),
    guide = guide_legend(
      override.aes = list(size = 6),
      order = 1
    )
  ) +
  labs(title = "Glomerulus") +
  theme_bw(base_size = 24) +
  theme(
    axis.text.x = element_text(angle=90, hjust=1, size=1, color="transparent"),
    axis.text.y = element_text(size = 20, margin = margin(r = 5)),
    axis.title = element_blank(),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 20),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.spacing.x = unit(1, "cm"),
    plot.margin = margin(l = 1, b = 0)
  )

# heatmap
heatmap_p <- ggplot(heatmap_data, aes(x = gene, y = cell_type, fill = zscore)) +
  geom_tile(color = "#FFFFFF", linewidth = 0.2, width = 1, height = 1.0) +
  geom_text(data = specific_genes_long,
            aes(x = gene, y = cell_type, label = "*"),
            color = "#000000", size = 8, inherit.aes = FALSE) +
  scale_fill_gradientn(
    colors = colorRampPalette(c("#894297","#FFFFFF","#f67d25"))(100),
    limits = c(-2.5, 2.5),
    oob = scales::squish,
    name = "Expression Z-score"
  ) +
  scale_x_discrete(limits = gene_order, expand = c(0.01, 0.01), drop = FALSE) +
  scale_y_discrete(limits = rev(ct_order_glom)) +
  theme_bw(base_size = 20) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 20), 
        axis.text.y = element_text(size = 20), 
        axis.title = element_blank(), 
        legend.title = element_text(size = 20), 
        legend.text = element_text(size = 16), 
        panel.grid = element_blank(), 
        panel.border = element_blank(), 
        axis.ticks = element_blank(), 
        plot.margin = margin(t = 0, l = 5, r = 5) )

final_layout_detailed <- TWAS_p / heatmap_p + plot_layout(heights = c(2, 1.5), guides = "collect") & theme(legend.position = "bottom")
print(final_layout_detailed)
dev.off()
